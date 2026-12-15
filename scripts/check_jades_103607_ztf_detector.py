"""Compare native detector positions and historical ZTF sampling at JADES 103607."""

import csv
import json
from collections import defaultdict
from itertools import combinations, product
from urllib.parse import urlencode

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from measure_jades_103607_ztf_october import COLUMNS, IBE, receipt
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

STEM = "module_b_001_ztf_detector"
SOURCE = OUT / "module_b_001_ztf_october.json"
DETECTOR = (252, 2, 3)
BANDS = ("zg", "zr", "zi")


def detector_id(row):
    return tuple(int(row[key]) for key in ("field", "ccdid", "qid"))


def native_images(cache, rows, sky):
    images = []
    details = []
    for row in rows:
        url = row["science"]["url"].partition("?")[0]
        path = cache.fetch(
            url, "ztf/near_event/native/" + url.rsplit("/", 1)[-1],
            survey="ZTF / IRSA", version="public calibrated IBE",
            kind="observed_native_science_quadrant",
        )
        with fits.open(path) as hdus:
            image, header = hdus[0].data, hdus[0].header
            native_xy = np.array(WCS(header).celestial.world_to_pixel(sky))
            cutout = ROOT / row["science"]["path"]
            cutout_header = fits.getheader(cutout)
            shift = np.array([header[f"CRPIX{i}"] - cutout_header[f"CRPIX{i}"] for i in (1, 2)])
            if (
                abs(float(row["obsjd"]) - header["OBSJD"]) > 1e-7
                or header["FILTER"][-1] != row["filtercode"][-1]
                or tuple(int(header[k]) for k in ("FIELDID", "CCDID", "QID")) != DETECTOR
                or not np.allclose(native_xy, np.array(row["x_y_pixels"]) + shift, atol=.01, rtol=0)
            ):
                raise ValueError(f"Native quadrant and recorded cutout disagree for {path.name}")
            images.append(image.copy())
        details.append(dict(
            expid=row["expid"], band=row["filtercode"], midpoint_utc=row["mid_utc"],
            x_y_native_zero_based=native_xy.tolist(), cutout_origin_shift_pixels=shift.tolist(),
            nearest_native_pixel=np.rint(native_xy).astype(int).tolist(),
            seeing_arcsec=row["header_seeing_arcsec"], pixel_scale_arcsec=row["pixel_scale_arcsec"],
            nearest_cutout_mask_word=row["mask_word_at_nearest_pixel"], native_science=receipt(path, url),
        ))
    return images, details


def historical_triplets(cache, sky):
    cutoff = Time("2026-10-01", scale="utc").jd
    params = dict(
        POS=f"{sky.ra.deg},{sky.dec.deg}", INTERSECT="CENTER", CT="csv",
        COLUMNS=",".join(COLUMNS), WHERE=f"obsjd < {cutoff:.1f}",
    )
    url = IBE + "?" + urlencode(params)
    path = cache.fetch(
        url, f"metadata/{STEM}_history.csv", survey="ZTF / IRSA",
        version="IBE calibrated science quadrants", kind="observed_detector_footprint_metadata",
    )
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if not set(COLUMNS).issubset(reader.fieldnames or []):
            raise ValueError("Unexpected archive table")
        rows = list(reader)
    if not rows or len({row["expid"] for row in rows}) != len(rows):
        raise ValueError("Missing or duplicate exposures at the target")
    samples = {}
    for label, subset in (
        ("all_detectors", rows),
        ("same_field_ccd_quadrant", [row for row in rows if detector_id(row) == DETECTOR]),
    ):
        by_date = defaultdict(lambda: defaultdict(list))
        good = [row for row in subset if int(row["infobits"]) == 0]
        for row in good:
            by_date[row["obsdate"][:10]][row["filtercode"]].append(float(row["obsjd"]))
        spans = {}
        for date, bands in sorted(by_date.items()):
            if all(bands[band] for band in BANDS):
                spans[date] = 24 * min(max(t) - min(t) for t in product(*(bands[band] for band in BANDS)))
        samples[label] = dict(
            archive_exposures=len(subset), zero_infobits_exposures=len(good),
            zero_infobits_per_band={band: sum(row["filtercode"] == band for row in good) for band in BANDS},
            utc_dates_with_good_data=len(by_date), utc_dates_with_all_three_bands_min_span_hours=spans,
            utc_dates_with_three_bands_within_three_hours=[date for date, span in spans.items() if span <= 3],
        )
    return dict(
        archive=receipt(path, url),
        observed_start_range_utc=[min(row["obsdate"] for row in rows), max(row["obsdate"] for row in rows)],
        comparison=samples,
    )


def predicted_asteroids(cache, rows, sky):
    searches = []
    for row in rows:
        midpoint = Time(row["mid_utc"], scale="utc", precision=0)
        dec = sky.dec.to_string(unit=u.deg, sep="-", precision=4, pad=True)
        params = {
            "mpc-code": "I41", "obs-time": midpoint.isot,
            "fov-ra-center": sky.ra.to_string(unit=u.hourangle, sep="-", precision=4, pad=True),
            "fov-dec-center": dec.replace("-", "M", 1) if dec.startswith("-") else dec,
            "fov-ra-hwidth": .025, "fov-dec-hwidth": .025,
            "two-pass": "true", "mag-required": "true", "vmag-lim": 22,
            "suppress-first-pass": "true", "sb-kind": "a",
        }
        url = "https://ssd-api.jpl.nasa.gov/sb_ident.api?" + urlencode(params)
        path = cache.fetch(
            url, f"metadata/{STEM}_asteroids_{row['filtercode']}.json",
            survey="NASA JPL Small-Body Identification", version="1.1",
            kind="topocentric_asteroid_ephemeris_search",
        )
        response = json.loads(path.read_text(encoding="utf-8"))
        matches = response.get("data_second_pass", [])
        count = response.get("n_second_pass")
        if count is None and response.get("warning") == "no matching records":
            count = 0
        if (
            response.get("signature", {}).get("version") != "1.1"
            or response.get("summary", {}).get("mpc-code") != "I41"
            or count != len(matches)
        ):
            raise ValueError(f"Unexpected JPL response for {row['filtercode']}")
        searches.append(dict(
            band=row["filtercode"], topocentric_midpoint_utc=midpoint.isot, n_asteroids=count,
            fields=response.get("fields_second"), integrated_matches=matches, archive=receipt(path, url),
        ))
    return searches


def plot_detector(images, details):
    positions = np.array([row["x_y_native_zero_based"] for row in details])
    left, bottom = np.floor(positions.min(axis=0)).astype(int) - 12
    right, top = np.ceil(positions.max(axis=0)).astype(int) + 13
    fig = Figure(figsize=(10, 3.65), layout="constrained")
    axes = fig.subplots(1, 3, sharex=True, sharey=True)
    for index, (ax, image, row) in enumerate(zip(axes, images, details, strict=True)):
        stamp = image[bottom:top, left:right]
        low, high = np.nanpercentile(stamp, [12, 98])
        ax.imshow(
            stamp, origin="lower", cmap="gray", vmin=low, vmax=high,
            extent=(left - .5, right - .5, bottom - .5, top - .5),
        )
        for other, (x, y) in enumerate(positions):
            ax.plot(x, y, marker="+" if index == other else "o", ls="none",
                    mfc="none", color="#f9b34c" if index == other else "#62d4ff", ms=8)
        ax.set_title(f"ZTF {row['band'][-1]}  |  {row['midpoint_utc'][11:19]} UTC")
        ax.set_xlabel("Native quadrant x (pixel)")
    axes[0].set_ylabel("Native quadrant y (pixel)")
    fig.suptitle("Observed ZTF frames on 3 October 2026 · field 252, CCD 2, quadrant 3\n"
                 "Cross: JWST sky coordinate in this exposure  |  Circles: other exposure positions")
    save_figure(fig, FIGURES / STEM)


def main():
    data = json.loads(SOURCE.read_text(encoding="utf-8"))
    sky = SkyCoord(*data["position_icrs_deg"], unit="deg")
    rows = [row for row in data["measurements"] if row["start_utc"].startswith("2026-10-03")]
    if tuple(row["filtercode"] for row in rows) != BANDS or any(detector_id(row) != DETECTOR for row in rows):
        raise ValueError("Unexpected ZTF exposure triplet")
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    images, details = native_images(cache, rows, sky)
    separations = [
        dict(
            bands=[a["band"], b["band"]],
            separation_pixels=float(np.linalg.norm(
                np.subtract(a["x_y_native_zero_based"], b["x_y_native_zero_based"])
            )),
        )
        for a, b in combinations(details, 2)
    ]
    history = historical_triplets(cache, sky)
    asteroids = predicted_asteroids(cache, rows, sky)
    plot_detector(images, details)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), source_sha256=text_digest(SOURCE),
        position_icrs_deg=data["position_icrs_deg"], field_ccd_quadrant=DETECTOR,
        exposures=details, detector_separations=separations, historical_sampling=history,
        asteroid_searches=asteroids,
        scope=(
            "Native coordinates test a fixed-pixel explanation for the three fitted excesses. "
            "Historical metadata tests sampling before October, with no inference about flux or recurrence. "
            "JPL searches catalogued asteroids with predicted V magnitude through 22 at the three "
            "exposure midpoints. These tests do not assign a physical counterpart to the optical lead."
        ),
    ))


if __name__ == "__main__":
    main()
