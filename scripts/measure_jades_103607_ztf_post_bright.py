"""Measure released ZTF frames between the October and November JWST visits."""

import csv
import json
from datetime import datetime
from urllib.parse import urlencode

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from download_jades_103607_spherex import IRSA
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_ztf_october import (
    BAD_BITS,
    COLORS,
    COLUMNS,
    IBE,
    SOURCE,
    WINDOW,
    evaluate,
    jointly_positive_nights,
    receipt,
)
from measure_jwst_epoch_candidate import verified_path
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_ztf_post_bright"
PRIOR = OUT / "module_b_001_ztf_october.json"
BRIGHT_VISIT, FADED_VISIT = "jw12577001001", "jw12577004001"


def public_rows(cache, sky, *, stem=TAG, version="2026-12-17 IBE calibrated science quadrants"):
    lo, hi = Time(WINDOW, scale="utc").jd
    query = dict(
        POS=f"{sky.ra.deg},{sky.dec.deg}", COLUMNS=",".join(COLUMNS), INTERSECT="CENTER",
        CT="csv", WHERE=f"obsjd >= {lo:.1f} AND obsjd < {hi:.1f}",
    )
    url = f"{IBE}?{urlencode(query)}"
    path = cache.fetch(
        url, f"metadata/{stem}_center.csv", survey="ZTF / IRSA",
        version=version,
        kind="observed_detector_footprint_metadata",
    )
    archive = receipt(path, url)
    snapshot = next(r["accessed_utc"] for r in reversed(cache.records)
                    if r["path"] == archive["path"] and r["sha256"] == archive["sha256"])
    with path.open(encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle)
        if not set(COLUMNS).issubset(table.fieldnames or ()):
            raise ValueError("Unexpected ZTF archive result schema")
        rows = sorted(table, key=lambda row: float(row["obsjd"]))
    if len({row["expid"] for row in rows}) != len(rows):
        raise ValueError("Repeated exposure at the target")
    observed = datetime.fromisoformat(snapshot)
    selected = [row for row in rows if row["ipac_pub_date"] not in ("", "null")
                and datetime.fromisoformat(row["ipac_pub_date"]) <= observed and int(row["infobits"]) == 0]
    return rows, selected, archive, snapshot


def mid_ir_coverage(cache, sky):
    lo, hi = Time(["2026-10-01", "2026-12-01"], scale="utc").mjd
    columns = "a.uri,p.time_bounds_lower,p.time_bounds_upper,p.energy_bandpassname"
    adql = (
        f"SELECT TOP 1000 {columns} FROM spherex.artifact a JOIN spherex.plane p ON a.planeid=p.planeid "
        f"WHERE CONTAINS(POINT('ICRS',{sky.ra.deg},{sky.dec.deg}),p.poly)=1 "
        f"AND p.time_bounds_upper >= {lo} AND p.time_bounds_lower < {hi}"
    )
    url = f"{IRSA}/TAP/sync?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql))
    path = cache.fetch(
        url, f"metadata/{TAG}_spherex.csv", survey="SPHEREx / IRSA",
        version="2026-12-17 public spectral-plane archive",
        kind="observed_spectral_image_footprints",
    )
    with path.open(encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle)
        if set(table.fieldnames or ()) != {key.split(".")[1] for key in columns.split(",")}:
            raise ValueError("Unexpected SPHEREx response schema")
        rows = list(table)
    if len(rows) >= 1000 or len({row["uri"] for row in rows}) != len(rows):
        raise ValueError("Truncated or repeated SPHEREx rows")
    return dict(archive=receipt(path, url), window_utc=["2026-10-01", "2026-12-01"], covering_rows=rows)


def plot(rows, images, previous, first, *, figure_path=FIGURES / TAG):
    figure = Figure(figsize=(11, 6), layout="constrained")
    grid = figure.add_gridspec(2, len(images), height_ratios=(1., 1.15))
    for col, (row, (pixels, flags, (x, y), scale)) in enumerate(zip(rows, images, strict=True)):
        ax = figure.add_subplot(grid[0, col])
        half = int(18 / scale)
        ix, iy = round(x), round(y)
        stamp = np.s_[iy-half:iy+half+1, ix-half:ix+half+1]
        data = np.where((flags[stamp] & BAD_BITS) == 0, pixels[stamp], np.nan)
        low, high = np.nanpercentile(data, (4, 99))
        ax.imshow(data, vmin=low, vmax=high, cmap="gray_r", origin="lower")
        ax.add_patch(Circle((half+x-ix, half+y-iy), 2.4/scale, fc="none", ec="#7626ad", lw=1.3))
        ax.set_title(f"{row['filtercode'][-1]} · {row['start_utc'][5:10]} {row['start_utc'][11:16]} UTC", fontsize=10)
        ax.set(xticks=[], yticks=[])
    ax = figure.add_subplot(grid[1, :])
    for band, color in COLORS.items():
        old = [row for row in previous if row["filtercode"] == band]
        new = [row for row in rows if row["filtercode"] == band]
        for sample, filled in ((old, False), (new, True)):
            if sample:
                times = [datetime.fromisoformat(row["mid_utc"]) for row in sample]
                phot = [row["photometry"]["moffat"] for row in sample]
                ax.errorbar(
                    times, [r["signed_ujy"] for r in phot], [r["local_mad_ujy"] for r in phot],
                    fmt="o", color=color, mfc=color if filled else "none", capsize=3,
                    label=band[-1] if filled else None,
                )
    ax.axhline(0, color=".4", lw=.8)
    ax.axvline(first.to_datetime(), color=".3", ls="--",
               label="First bright JWST exposure")
    ax.set(xlabel="2026 date (UTC)", ylabel="Signed point-source flux (µJy)")
    ax.legend(ncol=4)
    figure.suptitle("ZTF coverage of the JADES 103607 position before and after the bright JWST visit")
    save_figure(figure, figure_path)


def exposure_window(jwst, visit):
    paths = {item["path"]: item for band in jwst["bands"].values() for row in band["inventory"]
             if row["visit"] == visit for item in row["products"]}
    spans = []
    for item in paths.values():
        header = fits.getheader(verified_path(item))
        start, end = header["EXPSTART"], header["EXPEND"]
        if header["TIMESYS"] != "UTC" or start >= end:
            raise ValueError(f"Unexpected JWST exposure times in {item['path']}")
        spans.append((start, end))
    return Time([min(x[0] for x in spans), max(x[1] for x in spans)], format="mjd", scale="utc")


def main():
    jwst = json.loads(SOURCE.read_text(encoding="utf-8"))
    prior = json.loads(PRIOR.read_text(encoding="utf-8"))
    sky = SkyCoord(*jwst["icrs_deg"], unit="deg")
    first, last = exposure_window(jwst, BRIGHT_VISIT)
    fade, _ = exposure_window(jwst, FADED_VISIT)
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    archive_rows, selected, archive, snapshot = public_rows(cache, sky)
    previous_ids = {row["expid"] for row in prior["measurements"]}
    if not previous_ids <= {row["expid"] for row in selected}:
        raise ValueError("The refresh lost exposures from the previous public snapshot")
    rows, images = [], []
    for entry in selected:
        if entry["expid"] in previous_ids:
            continue
        start = Time(float(entry["obsjd"]), format="jd", scale="utc")
        if not last < start < fade:
            continue
        row, image = evaluate(entry, cache, sky, first)
        row["hours_after_last_bright_jwst"] = float((start - last).to_value("hour"))
        rows.append(row)
        images.append(image)
        print(row["start_utc"], row["filtercode"], row["photometry"]["moffat"]["signed_ujy"], flush=True)
    if not rows:
        raise ValueError("No public optical observations between the JWST visits")
    all_measured = prior["measurements"] + rows
    comparison, _ = jointly_positive_nights(all_measured)
    plot(rows, images, prior["measurements"], first)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        first_optical_result_sha256=text_digest(PRIOR), jwst_inventory_sha256=text_digest(SOURCE),
        position_icrs_deg=jwst["icrs_deg"], ztf_archive=archive, ztf_archive_retrieved_utc=snapshot,
        ztf_returned_metadata=archive_rows, ztf_search_window_utc=WINDOW,
        ztf_fits=rows, bright_jwst_start_end_utc=[first.isot, last.isot], faded_jwst_start_utc=fade.isot,
        multiband_night_comparison=comparison, spherex_public_archive=mid_ir_coverage(cache, sky),
        scope="Forced fluxes in public calibrated ZTF science images between the two JWST visits. "
        "Photometry uses the same masks, models, local control method and nominal zero-colour AB conversion "
        "as the earlier ZTF analysis. The paired SPHEREx query is a public footprint inventory.",
    ))


if __name__ == "__main__":
    main()
