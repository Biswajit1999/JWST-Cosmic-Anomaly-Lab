"""Check the Swift BAT field of view during the January 2011 infrared sequence."""

import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import FK5, SkyCoord
from astropy.io import fits
from astropy.time import Time
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter
from measure_jades_103607_swift_bat_coverage import (
    ARCHIVE,
    MAX_POINTING_DEG,
    clock,
    coding_contours,
    log_query,
)
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_swift_bat_vista_2011"
SOURCE = OUT / "module_b_001_maxi_vista_2011.json"


def pointing(cache, row, target, polygons, windows):
    archive_start = Time(row["start_time"], format="mjd", scale="utc")
    archive_stop = Time(row["stop_time"], format="mjd", scale="utc")
    obsid = row["obsid"]
    month = archive_start.isot[:7].replace("-", "_")
    filename = f"sw{obsid}sao.fits.gz"
    url = f"{ARCHIVE}{month}/{obsid}/auxil/{filename}"
    path = cache.fetch(
        url,
        f"swift_bat/{filename}",
        survey="NASA Swift BAT",
        version="HEASARC observation products",
        kind="observed_instrument_fits",
    )
    with fits.open(path) as hdus:
        attitude = hdus["PREFILTER"]
        header, data = attitude.header, attitude.data
        if (
            str(header["OBS_ID"]) != obsid
            or header["TIMESYS"] != "TT"
            or header.get("TIMEZERO", 0) != 0
        ):
            raise ValueError(f"Unexpected Swift pointing identity or time reference for {obsid}")
        ref = clock(header)
        lo, hi = (archive_start - ref).sec, (archive_stop - ref).sec
        selected = (data["TIME"] + 1 > lo) & (data["TIME"] < hi)
        times = np.asarray(data["TIME"][selected], dtype=float)
        if not len(times) or np.any(np.diff(times) < 0.999):
            raise ValueError(f"Swift samples are missing or overlap for {obsid}")
        live = data[selected]
        valid = (
            np.isfinite(live["RA"])
            & np.isfinite(live["DEC"])
            & np.isfinite(live["ROLL"])
            & (live["RA"] >= 0)
            & (live["RA"] < 360)
            & (np.abs(live["DEC"]) <= 90)
        )
        times, live = times[valid], live[valid]
        bore = SkyCoord(live["RA"], live["DEC"], unit="deg", frame=FK5())
        separation = bore.separation(target)
        local = SkyCoord(0, 0, unit="deg", frame=FK5()).directional_offset_by(
            bore.position_angle(target) - live["ROLL"] * u.deg, separation
        )
        xy = np.column_stack((local.ra.wrap_at(180 * u.deg).deg, local.dec.deg))
        in_fov = (separation.deg < 90) & polygons[5].contains_points(xy)
        result = []
        for infrared in windows:
            begin, end = (Time(infrared[k], scale="utc") for k in ("begin_utc", "end_utc"))
            a, b = max(lo, (begin - ref).sec), min(hi, (end - ref).sec)
            weights = np.maximum(0, np.minimum(times + 1, b) - np.maximum(times, a))
            if a < b:
                duration = float(weights.sum())
                over = weights > 0
                result.append(
                    dict(
                        id=infrared["id"],
                        log_overlap_s=b - a,
                        valid_pointing_sample_s=duration,
                        unverified_pointing_s=max(0.0, b - a - duration),
                        at_least_5pct_planning_coding_s=float(weights[in_fov].sum()),
                        minimum_boresight_offset_deg=float(separation.deg[over].min())
                        if over.any()
                        else None,
                    )
                )
        plot_times = (ref + times * u.s).utc
    return dict(
        obsid=obsid,
        dph_name=row["filename"],
        orbit=receipt(path, url),
        logged_interval_utc=[archive_start.isot, archive_stop.isot],
        overlaps=result,
    ), (
        plot_times,
        separation.deg,
    )


def plot(entries, windows, date):
    day = Time(date, scale="utc")
    fig = Figure(figsize=(9.5, 3.6), layout="constrained")
    ax = fig.subplots()
    for row, (times, offsets) in entries:
        ax.plot((times - day).sec / 60, offsets, lw=1.8, label=row["obsid"])
    for row in windows:
        lo, hi = (Time([row["begin_utc"], row["end_utc"]], scale="utc") - day).sec / 60
        if row["label"] == "WISE frameset":
            ax.axvline((lo + hi) / 2, color="#7c3aed", ls="--", lw=1.1, label="WISE frameset")
        else:
            ax.axvspan(lo, hi, color="#60a5fa", alpha=0.18)
    ax.axhline(
        MAX_POINTING_DEG, color="#64748b", ls=":", lw=1.1, label="Bound on 5% coding contour"
    )
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda value, _: f"{int(value // 60):02d}:{int(value % 60):02d}")
    )
    ax.legend(ncol=3, fontsize=8)
    ax.set(
        xlabel=f"{date} UTC · shaded intervals are VISTA pawprints",
        ylabel="BAT boresight offset (degrees)",
        title="Observed Swift spacecraft pointings during the infrared sequence",
    )
    return fig


def main():
    inputs = json.loads(SOURCE.read_text(encoding="utf-8"))
    date = inputs["utc_date"]
    windows = inputs["infrared_windows"]
    target = SkyCoord(*inputs["target_icrs_deg"], unit="deg").transform_to(FK5())
    exposures = [dict(interval_utc=[r["begin_utc"], r["end_utc"]], band=r["id"]) for r in windows]
    intervals = [Time(e["interval_utc"], scale="utc").mjd for e in exposures]
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    rows, archive = log_query(cache, date.replace("-", ""), exposures)
    contours, calibration = coding_contours(cache)
    matched = [
        row
        for row in rows
        if row["operation_mode"] == "Survey"
        and any(row["stop_time"] > lo and row["start_time"] < hi for lo, hi in intervals)
    ]
    entries = []
    for row in matched:
        measured, trace = pointing(cache, row, target, contours, windows)
        print(row["obsid"], measured["overlaps"], flush=True)
        entries.append((measured, trace))
    fig_path = FIGURES / f"{TAG}.png"
    if entries:
        save_figure(plot(entries, windows, date), fig_path)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            timing_source_sha256=digest(SOURCE),
            utc_date=date,
            target_icrs_deg=inputs["target_icrs_deg"],
            infrared_windows=windows,
            archive_query=archive,
            log_rows=rows,
            planning_contours=calibration,
            survey_pointings=[r for r, _ in entries],
            figure=dict(path=fig_path.relative_to(ROOT).as_posix(), sha256=digest(fig_path))
            if entries
            else None,
            source_flux_limit=None,
            scope="Temporal intersections use the BAT survey log. Spacecraft PREFILTER samples are held "
            "fixed for one second and checked against the standard planning contour. "
            "This measures geometry and does not infer a source count rate or live exposure.",
        ),
    )


if __name__ == "__main__":
    main()
