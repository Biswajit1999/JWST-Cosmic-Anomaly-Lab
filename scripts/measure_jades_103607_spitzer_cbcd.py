"""Reconstruct an IRAC visit from its individual artifact-corrected frames."""

import json
import re
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from itertools import batched

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.votable import parse
from astropy.time import Time
from astropy.wcs import WCS
from check_jades_103607_chandra_spitzer_history import irac_aperture
from check_jades_103607_independent_2026 import footprint
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_spitzer_aors import (
    GRID,
    OUT,
    PROTECTED,
    RADIUS,
    ROOT,
    SCALE,
    SOURCE,
    WIDTH,
    WINDOWS,
    N,
    query,
    reference,
)
from measure_jades_103607_spitzer_neighbor import evaluate
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

MIN_EDGE_ARCSEC = 45
MIN_FRAMES = 5
PRODUCT = re.compile(
    r"^https://irsa\.ipac\.caltech\.edu/data/SPITZER/SHA/archive/proc/IRAC\d+/"
    r"r(?P<aor>\d+)/ch(?P<channel>[12])/bcd/(?P<stem>SPITZER_[^/]+)_(?P<kind>cbcd|bimsk)\.fits$"
)


def inventory(cache, sky, aor, channel, day):
    window = next(window for window in WINDOWS if window[0] <= day < window[1])
    _, queries = query(cache, sky, window)
    return collect_frames(sky, queries, (aor, channel), day), queries


def collect_frames(sky, queries, visit=None, day=None):
    found = {}
    for item in queries:
        if item["statuses"] != ["OK"] or (day and not item["window"][0] <= day < item["window"][1]):
            continue
        path = ROOT / item["response"]["path"]
        rows = parse(path).get_first_table().to_table(use_names_over_ids=True)
        for row in rows:
            url = str(row["access_url"])
            match = PRODUCT.fullmatch(url)
            if not match:
                continue
            identity = (match["aor"], match["channel"])
            if visit and identity != visit:
                continue
            frame = found.setdefault(match["stem"], dict(
                products={}, aor=identity[0], channel=identity[1], programme=str(row["proposal_id"]),
            ))
            frame["products"][match["kind"]] = url
            if match["kind"] == "cbcd":
                region = str(row["s_region"]).replace("POLYGON ICRS ", "POLYGON ")
                inside, margin = footprint(region, sky)
                frame.update(mjd=[float(row["t_min"]), float(row["t_max"])],
                             inside=inside, edge_arcsec=margin)
    native = [f for f in found.values() if "mjd" in f]
    return sorted(native, key=lambda f: f["mjd"][0])


def cache_name(url):
    return f"cross_detector/spitzer_cbcd/{url.rsplit('/', 1)[1]}"


def request_frame(cache, frame):
    responses = {}
    try:
        for role, url in frame["products"].items():
            if (cache.raw / cache_name(url)).is_file():
                responses[role] = None
                continue
            response = requests.get(url, timeout=(10, 18))
            responses[role] = response
            response.raise_for_status()
        return responses, None
    except requests.RequestException as exc:
        for response in responses.values():
            if response is not None:
                response.close()
        return {}, str(exc)


def frame_image(cache, frame, responses, grid, aor, channel):
    files, images, headers = {}, {}, {}
    try:
        for role, url in frame["products"].items():
            local = cache.fetch(url, cache_name(url), survey="Spitzer Heritage Archive",
                                version="IRAC corrected exposure and imask",
                                kind="observed_exposure_fits", response=responses[role])
            files[role] = receipt(local, url)
            with fits.open(local) as hdul:
                images[role], headers[role] = hdul[0].data.copy(), hdul[0].header.copy()
    finally:
        for response in responses.values():
            if response is not None:
                response.close()
    h, m = headers["cbcd"], headers["bimsk"]
    if (str(h["AORKEY"]) != aor or str(h["CHNLNUM"]) != channel or
            any(h[k] != m[k] for k in ("DCEID", "AORKEY", "CHNLNUM", "MJD_OBS")) or
            images["cbcd"].shape != images["bimsk"].shape or h["BUNIT"].lower() != "mjy/sr"):
        raise ValueError("IRAC science and mask headers disagree")
    x, y = WCS(h, fix=False).celestial.world_to_pixel(grid)
    science = images["cbcd"]
    valid = np.isfinite(science) & (images["bimsk"] == 0)
    pixels = map_coordinates(np.where(valid, science, 0), (y, x), order=1, cval=0, prefilter=False)
    support = map_coordinates(valid.astype(float), (y, x), order=1, cval=0, prefilter=False)
    pixels = np.divide(pixels, support, out=np.full_like(pixels, np.nan), where=support >= .75)
    delta = GRID * SCALE
    local = np.hypot(delta[:, None], delta[None, :]) <= 4.2
    local_fraction = float(np.isfinite(pixels[local]).mean())
    frame.update(files=files, exposure_id=h["DCEID"], utc_start=Time(h["MJD_OBS"], format="mjd").isot,
                 integration_s=h["EXPTIME"], local_valid_grid_fraction=local_fraction)
    status = "used" if local_fraction >= .5 else "insufficient valid target neighbourhood pixels"
    if status == "used":
        pixels = (pixels - np.nanmedian(pixels)) * (SCALE * u.arcsec).to_value(u.rad)**2 * 1e15
    return dict(frame, status=status), pixels


def split_results(baseline, observed):
    output, panels = {}, {}
    if len(observed) < 2 * MIN_FRAMES:
        return output, panels
    for name, frames in (("All frames", observed), ("Odd frames", observed[::2]), ("Even frames", observed[1::2])):
        cube = np.ma.masked_invalid(frames)
        enough = cube.count(axis=0) >= MIN_FRAMES
        stacked = np.where(enough, np.ma.median(cube, axis=0).filled(np.nan), np.nan)
        if not np.isfinite(irac_aperture(stacked, enough, N, N)):
            continue
        result, raw, corrected = evaluate(baseline, stacked, PROTECTED)
        nominal = next(row for row in result["template_checks"] if row["fwhm_arcsec"] == WIDTH)
        if np.isfinite(nominal["point_amplitude_njy"]) and nominal["control_scatter_njy"] > 0:
            output[name] = dict(frame_count=len(frames), center_sample_count=int(cube.count(axis=0)[N, N]),
                                nominal=nominal, **result)
            panels[name] = (stacked, raw, corrected)
    return output, panels


def plot(stem, day, visit_label, channel, results, panels):
    fig = Figure(figsize=(8.9, 2.5 * len(results)), layout="constrained")
    crop = np.s_[N - 15:N + 16, N - 15:N + 16]
    edge = 15.5 * SCALE
    for row, (label, stamps) in zip(fig.subplots(len(results), 3, squeeze=False), panels.items(), strict=True):
        m = results[label]["nominal"]
        for i, (axis, image) in enumerate(zip(row, stamps, strict=True)):
            stamp = image[crop]
            limit = np.nanpercentile(np.abs(stamp), 98)
            axis.imshow(stamp, origin="lower", extent=(-edge, edge, -edge, edge),
                        cmap="magma" if i == 0 else "RdBu_r", vmin=-limit, vmax=limit)
            axis.add_patch(Circle((0, 0), RADIUS, fill=False, color="#00cad5" if i == 0 else "#244957"))
            axis.set(title=(label, "Minus August 2004", "After matching")[i], xticks=[], yticks=[])
        row[-1].set_xlabel(f"{m['point_amplitude_njy']:+.0f} ± {m['control_scatter_njy']:.0f} nJy")
    band = {"1": "3.6", "2": "4.5"}[channel]
    fig.suptitle(f"Spitzer/IRAC {band} µm detector frames · {day} · {visit_label}")
    save_figure(fig, FIGURES / stem)


def read_frames(cache, frames, grid):
    measured, images = [], []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for batch in batched(frames, 6):
            downloads = pool.map(lambda frame: request_frame(cache, frame), batch)
            for frame, (responses, error) in zip(batch, downloads, strict=True):
                if error:
                    result = dict(frame, status="transfer failed", archive_error=error)
                else:
                    result, pixels = frame_image(cache, frame, responses, grid, frame["aor"], frame["channel"])
                    if result["status"] == "used":
                        images.append(pixels)
                measured.append(result)
                print(result["mjd"][0], result["status"], flush=True)
    return measured, images


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("aor")
    parser.add_argument("channel", choices=("1", "2"))
    parser.add_argument("utc_day")
    args = parser.parse_args()
    aor, channel, day = args.aor, args.channel, args.utc_day
    if not aor.isdecimal() or not re.fullmatch(r"2011-02-\d{2}", day):
        parser.error("Expected a numerical AOR and a February 2011 UTC date")
    stem = f"module_b_001_spitzer_cbcd_{aor}_ch{channel}"
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    sky = SkyCoord(*position, unit="deg")
    east, north = np.meshgrid(-GRID * SCALE, GRID * SCALE)
    grid = sky.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    candidates, queries = inventory(cache, sky, aor, channel, day)
    usable = [frame for frame in candidates if frame["inside"] and frame["edge_arcsec"] >= MIN_EDGE_ARCSEC
              and set(frame["products"]) == {"cbcd", "bimsk"}]
    baseline, reference_files = reference(cache, channel, grid)
    print(f"{len(usable)} of {len(candidates)} native frames meet footprint and file-pair checks", flush=True)
    measured, images = read_frames(cache, usable, grid)
    results, panels = split_results(baseline, images)
    if results:
        plot(stem, day, f"AOR {aor}", channel, results, panels)
    write_json(OUT / f"{stem}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), aor=aor, channel=channel, utc_day=day,
        position_icrs_deg=position, position_source_sha256=text_digest(SOURCE), metadata_queries=queries,
        reference=reference_files, archive_frames=candidates, frame_attempts=measured,
        minimum_edge_margin_arcsec=MIN_EDGE_ARCSEC, minimum_contributors_per_stack_pixel=MIN_FRAMES,
        measurements=results, scope="Single visit. The detector images use the zero-valued imask pixels "
        "and the sky grid from the released WCS. We require at least 75 percent unmasked interpolation "
        "weight per resampled pixel and fit only stacks with complete aperture and annulus coverage. "
        "Odd and even subsets use disjoint usable frames "
        "within the same visit and share the same 2004 reference. Local scatter includes "
        "unresolved structure. The reconstruction omits a drizzle kernel and pipeline rejection weights.",
    ))


if __name__ == "__main__":
    main()
