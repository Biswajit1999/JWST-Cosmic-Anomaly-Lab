"""Test individual Spitzer/IRAC visits around the 2006 and 2011 residuals."""

import json
import re
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from pathlib import PurePosixPath
from urllib.parse import urlencode, urlsplit

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.votable import parse
from astropy.time import Time
from astropy.wcs import WCS
from check_jades_103607_chandra_spitzer_history import irac_aperture
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.dates import DateFormatter
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_spitzer_epochs import (
    GOODS_IRSA,
    GRID,
    RADIUS,
    SCALE,
    SHA,
    SOURCE,
    released_grid,
)
from measure_jades_103607_spitzer_neighbor import evaluate
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_spitzer_aors"
WINDOWS = (
    ("2006-02-05", "2006-02-13"),
    ("2011-01-13", "2011-01-24"),
    ("2011-01-24", "2011-01-31"),
    ("2011-01-31", "2011-02-15"),
    ("2011-02-15", "2011-02-22"),
    ("2011-02-22", "2011-03-01"),
    ("2011-03-01", "2011-03-11"),
)
MAXREC = 10000
PRODUCT = re.compile(
    r"^https://irsa\.ipac\.caltech\.edu/data/SPITZER/SHA/archive/proc/IRAC\d+/"
    r"r(?P<aor>\d+)/ch(?P<channel>[12])/pbcd/[^/]+_(?P<kind>maic|mcov)\.fits$"
)
N = len(GRID) // 2
WIDTH = 1.93
PROTECTED = 7.2
IMAGE_TIMEOUT = (12, 25)


def query(cache, sky, window, *, min_fov_deg=None):
    limits = Time(window, scale="utc").mjd
    params = dict(
        POS=f"CIRCLE {sky.ra.deg:.10f} {sky.dec.deg:.10f} 0.00028",
        COLLECTION="spitzer_sha", INSTRUMENT="IRAC", CALIB=2,
        BAND="3.1e-6 5.0e-6", FORMAT="image/fits",
        TIME=f"{limits[0]:.8f} {limits[1]:.8f}", RESPONSEFORMAT="VOTABLE", MAXREC=MAXREC,
    )
    suffix = ""
    if min_fov_deg is not None:
        params["FOV"] = f"{min_fov_deg:g} +Inf"
        suffix = f"_fov{min_fov_deg:g}"
    url = SHA + "?" + urlencode(params)
    path = cache.fetch(
        url, f"metadata/{TAG}_{window[0]}_{window[1]}{suffix}.xml",
        survey="Spitzer Heritage Archive", version="IRSA SIA2 position and time query",
        kind="archive_metadata",
    )
    vot = parse(path)
    statuses = {i.value for r in vot.resources for i in r.infos if i.name == "QUERY_STATUS"}
    table = vot.get_first_table().to_table(use_names_over_ids=True)
    entry = dict(window=list(window), rows=len(table), statuses=sorted(statuses), response=receipt(path, url))
    if "OVERFLOW" in statuses or len(table) >= MAXREC:
        first, last = map(int, limits)
        if last - first <= 1:
            raise ValueError(f"IRSA response overflows in a single UTC day {window}")
        split = Time((first + last) // 2, format="mjd", scale="utc").isot[:10]
        lower, lo_report = query(cache, sky, (window[0], split), min_fov_deg=min_fov_deg)
        upper, hi_report = query(cache, sky, (split, window[1]), min_fov_deg=min_fov_deg)
        return lower + upper, [entry, *lo_report, *hi_report]
    if statuses != {"OK"}:
        raise ValueError(f"Failed Spitzer query for {window}: {statuses}")
    products = []
    for row in table:
        match = PRODUCT.fullmatch(str(row["access_url"]))
        if match:
            products.append(dict(
                **match.groupdict(), url=str(row["access_url"]), programme=str(row["proposal_id"]),
                mjd=[float(row["t_min"]), float(row["t_max"])],
            ))
    entry["matching_image_products"] = len(products)
    print(window, len(table), len(products), flush=True)
    return products, [entry]


def group_products(products):
    groups = {}
    for product in {p["url"]: p for p in products}.values():
        key = (product["aor"], product["channel"])
        groups.setdefault(key, []).append(product)
    return sorted(groups.values(), key=lambda rows: (min(p["mjd"][0] for p in rows), rows[0]["channel"]))


def image(cache, row, grid, coverage=False, response=None):
    url = row["url"]
    name = PurePosixPath(urlsplit(url).path).name
    cache_name = f"cross_detector/{name}"
    for attempt in range(2):
        try:
            if response is None and not (cache.raw / cache_name).is_file():
                response = requests.get(
                    url, stream=True, timeout=IMAGE_TIMEOUT,
                    headers={"User-Agent": cache.session.headers["User-Agent"]},
                )
            try:
                path = cache.fetch(
                    url, cache_name, survey="Spitzer Heritage Archive",
                    version="IRAC AOR Post-BCD", kind="observed_epoch_fits", response=response,
                )
            finally:
                if response is not None:
                    response.close()
            break
        except (requests.exceptions.ChunkedEncodingError, requests.exceptions.ConnectionError,
                requests.exceptions.Timeout):
            if attempt == 1:
                raise
            response = None
    with fits.open(path, memmap=True) as hdul:
        header = hdul[0].header
        if str(header["AORKEY"]) != row["aor"] or str(header["CHNLNUM"]) != row["channel"]:
            raise ValueError(f"Wrong AOR or channel in {name}")
        wcs = WCS(header, fix=False).celestial
        x, y = wcs.world_to_pixel(grid)
        if not coverage and header["BUNIT"].replace(" ", "").lower() not in {"mjy/sr", "mjy/ster"}:
            raise ValueError(f"Unexpected IRAC flux unit in {name}")
        values = map_coordinates(hdul[0].data, (y, x), order=0 if coverage else 1,
                                 mode="constant", cval=np.nan, prefilter=False)
        meta = dict(unit=header["BUNIT"], mjd_obs=header["MJD_OBS"])
    return values, (x, y), dict(**receipt(path, url), **meta)


def reference(cache, channel, grid):
    parts = [released_grid(cache, f"{GOODS_IRSA}/s_irac_{channel}_s2_v0.30_{kind}.fits", grid)
             for kind in ("sci", "exp")]
    pixels, header, sci_ranges = parts[0]
    exposure, _, cov_ranges = parts[1]
    if header["BUNIT"] != "DN/sec" or header["FLUXCONV"] <= 0:
        raise ValueError("Unexpected GOODS reference calibration")
    return np.where(exposure > 0, pixels * header["FLUXCONV"] * 1000, np.nan), sci_ranges + cov_ranges


def prepare_coverage(cache, group):
    """Overlap archive response latency while keeping one writer for the download manifest."""
    urls = [p["url"] for p in group if p["kind"] == "mcov"]
    if len(urls) != 1:
        return None
    url = urls[0]
    name = PurePosixPath(urlsplit(url).path).name
    if (cache.raw / "cross_detector" / name).is_file():
        return None
    try:
        response = requests.get(
            url, timeout=IMAGE_TIMEOUT,
            headers={"User-Agent": cache.session.headers["User-Agent"]},
        )
        if response.ok:
            return response
        response.close()
    except requests.RequestException:
        pass
    # A failed prefetch can be retried by image() without holding other completed transfers open.
    return None


def measure(cache, group, grid, baseline, coverage_response=None):
    first = group[0]
    row = {key: first[key] for key in ("aor", "channel", "programme", "mjd")}
    row["products"] = {kind: [p["url"] for p in group if p["kind"] == kind] for kind in ("maic", "mcov")}
    if any(len(urls) != 1 for urls in row["products"].values()):
        return dict(row, status="missing or ambiguous paired products"), None
    products = {p["kind"]: p for p in group}
    try:
        coverage, cov_grid, row["coverage"] = image(
            cache, products["mcov"], grid, coverage=True, response=coverage_response
        )
    except requests.RequestException as exc:
        return dict(row, status="coverage download failed", archive_error=str(exc)), None
    value = coverage[N, N]
    row["coverage_count_at_position"] = float(value) if np.isfinite(value) else None
    if not np.isfinite(irac_aperture(coverage, coverage, N, N)):
        return dict(row, status="incomplete aperture or annulus coverage"), None
    try:
        science, sci_grid, row["science"] = image(cache, products["maic"], grid)
    except requests.RequestException as exc:
        return dict(row, status="science download failed", archive_error=str(exc)), None
    if not np.allclose(cov_grid, sci_grid, rtol=0, atol=0.002):
        raise ValueError(f"Inconsistent science and coverage astrometry for AOR {row['aor']}")
    use = np.isfinite(science) & (coverage > 0)
    flux = np.where(use, science * (SCALE * u.arcsec).to_value(u.rad)**2 * 1e15, np.nan)
    if not np.isfinite(irac_aperture(flux, coverage, N, N)):
        return dict(row, status="invalid science pixels in aperture or annulus"), None
    try:
        fit, raw, corrected = evaluate(baseline, flux, PROTECTED)
    except ValueError as exc:
        if not str(exc).startswith("Insufficient "):
            raise
        return dict(row, status=str(exc)), None
    nominal = next(m for m in fit["template_checks"] if m["fwhm_arcsec"] == WIDTH)
    if not np.isfinite(nominal["point_amplitude_njy"]) or nominal["control_scatter_njy"] <= 0:
        return dict(row, status="invalid point-source fit or control scatter"), None
    row.update(status="measured", nominal=nominal, variants=fit["template_checks"], registration=fit["fit"])
    return row, (flux, raw, corrected)


def plot(records, panels, epochs, stem):
    active = [row for row in records if row["status"] == "measured"]
    if not active:
        return
    peak = max(active, key=lambda r: r["nominal"]["point_amplitude_njy"] / r["nominal"]["control_scatter_njy"])
    fig = Figure(figsize=(9.4, 5.3), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.1, 1))
    for ax, year in zip(top.subplots(1, len(epochs), squeeze=False)[0], epochs, strict=True):
        dates = WINDOWS[0] if year == "2006" else (WINDOWS[1][0], WINDOWS[-1][1])
        lo, hi = Time(dates, scale="utc").mjd
        for channel, label, color in (("1", "3.6 µm", "#0072b2"), ("2", "4.5 µm", "#d55e00")):
            rows = [r for r in active if r["channel"] == channel and lo <= r["mjd"][0] <= hi]
            if rows:
                ax.errorbar(Time([np.mean(r["mjd"]) for r in rows], format="mjd").datetime,
                            [r["nominal"]["point_amplitude_njy"] / 1000 for r in rows],
                            yerr=[r["nominal"]["control_scatter_njy"] / 1000 for r in rows],
                            label=label, color=color, fmt="o", capsize=3, ms=4)
        ax.axhline(0, color=".55", lw=.8)
        if year == "2011":
            ax.axvline(Time("2011-01-27").datetime, color=".45", ls=":", label="VISTA residual")
        ax.set(xlim=Time(dates).datetime, title=year, xlabel="Spitzer visit midpoint (UTC)",
               ylabel="Fitted flux difference (µJy)")
        ax.xaxis.set_major_formatter(DateFormatter("%d %b"))
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="best", frameon=False, fontsize=8)
    crop = np.s_[N-15:N+16, N-15:N+16]
    edge = 15.5 * SCALE
    labels = ("Observed single visit", "Minus August 2004", "After matching")
    for i, (panel, pixels) in enumerate(zip(bottom.subplots(1, 3),
                                           panels[(peak["aor"], peak["channel"])], strict=True)):
        vmax = np.nanpercentile(abs(pixels[crop]), 98)
        panel.imshow(pixels[crop], origin="lower", extent=(-edge, edge, -edge, edge),
                     cmap="magma" if i == 0 else "RdBu_r", vmin=-vmax, vmax=vmax)
        panel.add_patch(Circle((0, 0), RADIUS, fill=False, color="#62d3d3" if i == 0 else "#244957", lw=1))
        panel.set(title=labels[i], xticks=[], yticks=[])
    date = Time(peak["mjd"][0], format="mjd").isot[:10]
    fig.suptitle("Spitzer/IRAC visits near JADES 103607")
    bottom.suptitle(f"AOR {peak['aor']} · Channel {peak['channel']} · {date}", fontsize=10)
    save_figure(fig, FIGURES / stem)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", choices=("2006", "2011"), help="Measure one of the two archival windows.")
    epoch = parser.parse_args().epoch
    epochs = (epoch,) if epoch else ("2006", "2011")
    stem = f"{TAG}_{epoch}" if epoch else TAG
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    sky = SkyCoord(*position, unit="deg")
    east, north = np.meshgrid(-GRID * SCALE, GRID * SCALE)
    grid = sky.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    queries, products = [], []
    for window in WINDOWS:
        if window[0][:4] not in epochs:
            continue
        found, audit = query(cache, sky, window)
        queries.extend(audit)
        products.extend(found)
    groups = group_products(products)
    ref = {ch: reference(cache, ch, grid) for ch in sorted({g[0]["channel"] for g in groups})}
    records, panels = [], {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        for batch in batched(groups, 6):
            pending = [pool.submit(prepare_coverage, cache, group) for group in batch]
            try:
                for group, download in zip(batch, pending, strict=True):
                    record, stamps = measure(cache, group, grid, ref[group[0]["channel"]][0], download.result())
                    records.append(record)
                    if stamps is not None:
                        panels[record["aor"], record["channel"]] = stamps
                    print(record["aor"], record["channel"], record["status"], flush=True)
            finally:
                for download in pending:
                    if (response := download.result()) is not None:
                        response.close()
    plot(records, panels, epochs, stem)
    write_json(OUT / f"{stem}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_icrs_deg=position,
        position_source_sha256=text_digest(SOURCE), queries=queries, visits=records,
        references={ch: files for ch, (_, files) in ref.items()},
        scope="IRSA single AOR mosaics at the target near the 2006 SIMPLE and 2011 VISTA dates. "
              "Differences within each channel share an August 2004 reference. "
              "Scatter and injection sensitivity come from local controls and one Gaussian source model. "
              "AOR times bound the visit and do not provide an exact local integration time. "
              "Failed transfers record unmeasured products.",
    ))


if __name__ == "__main__":
    main()
