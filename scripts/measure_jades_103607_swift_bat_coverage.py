"""Measure Swift BAT survey coverage during the JADES 103607 JWST visits."""

import json
import re
from urllib.parse import urlencode
from xml.etree import ElementTree

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import FK5, SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from check_jades_103607_independent_2026 import HEASARC
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.path import Path as PlotPath
from measure_jades_103607_fermi import SOURCE, exact_jwst_windows

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_swift_bat_coverage"
ARCHIVE = "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/"
CONTOURS = "https://swift.gsfc.nasa.gov/proposals/bat_cal/"
MAX_POINTING_DEG = 70
TIME_MARGIN_H = .5
EARTH_SCREEN_KM = 6378.1 + 5.0
ENERGY_KEV = (16, 49)
SURVEY_MIN_ENABLED = 22_000
SURVEY_MIN_ELEVATION_DEG = 30.0
FIELDS = (
    "obsid", "ra", "dec", "start_time", "stop_time", "exposure", "operation_mode",
    "pointing_mode", "filename", "roll_angle", "name",
)


def log_query(cache, label, exposures):
    rows = [r["interval_utc"] for r in exposures]
    lo = float(Time(min(row[0] for row in rows)).mjd - TIME_MARGIN_H/24)
    hi = float(Time(max(row[1] for row in rows)).mjd + TIME_MARGIN_H/24)
    query = (
        f"SELECT TOP 500 {','.join(FIELDS)} FROM swiftbalog "
        f"WHERE stop_time>{lo:.10f} AND start_time<{hi:.10f} ORDER BY start_time"
    )
    url = HEASARC + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=query))
    path = cache.fetch(url, f"metadata/module_b_001_swift_bat_products_{label}.vot", survey="NASA Swift BAT",
                       version="HEASARC public instrument log", kind="archive_metadata")
    status = [info.attrib.get("value") for info in ElementTree.parse(path).findall(".//{*}INFO")
              if info.attrib.get("name") == "QUERY_STATUS"]
    if status != ["OK"]:
        raise ValueError(f"Unexpected Swift BAT archive status {status}")
    table = Table.read(path, format="votable", use_names_over_ids=True)
    if len(table) >= 500 or set(table.colnames) != set(FIELDS):
        raise ValueError("Incomplete or unexpected BAT instrument log")
    rows = json.loads(table.to_pandas().to_json(orient="records", double_precision=15))
    return rows, receipt(path, url)


def observing_set(cache, row):
    when = Time(row["start_time"], format="mjd").isot
    obsid = row["obsid"]
    prefix = when[:7].replace("-", "_") + f"/{obsid}/"
    survey = ARCHIVE + prefix + "bat/survey/"
    path = cache.fetch(survey, f"metadata/module_b_001_swift_bat_products_{obsid}_survey.html", survey="NASA Swift BAT",
                       version="HEASARC survey directory", kind="archive_listing")
    suffix = row["filename"].split("bsvpbo")[-1]
    listing = path.read_text(encoding="utf-8")
    names = [name for name in set(re.findall(r'href="([^"]+\.dph\.gz)"', listing))
             if name.startswith(f"sw{obsid}bsv") and name.endswith(suffix + ".gz")]
    if len(names) != 1:
        raise ValueError(f"No unique archived DPH matches {row['filename']}")
    products = {}
    for role, remote in (
        ("dph", "bat/survey/" + names[0]),
        ("attitude", f"auxil/sw{obsid}pat.fits.gz"),
        ("orbit", f"auxil/sw{obsid}sao.fits.gz"),
        ("detector_enable", f"bat/hk/sw{obsid}bdecb.hk.gz"),
    ):
        url = ARCHIVE + prefix + remote
        path = cache.fetch(url, "swift_bat/" + remote.rsplit("/", 1)[1], survey="NASA Swift BAT",
                           version="HEASARC observation products", kind="observed_instrument_fits")
        with fits.open(path) as hdus:
            if len(hdus) < 2:
                raise ValueError(f"Unexpected Swift {role} product")
        products[role] = receipt(path, url)
    return products


def clock(header):
    return Time(header["MJDREFI"], header["MJDREFF"], format="mjd", scale=header["TIMESYS"].lower())


def coding_contours(cache):
    polygons, provenance = {}, {}
    for level in (5, 50, 95):
        name = f"pcode_contours_{level:02d}.fits"
        url = CONTOURS + name
        path = cache.fetch(url, f"swift_bat/calibration/{name}", survey="NASA Swift BAT",
                           version="BAT proposal planning partial-coding contours",
                           kind="instrument_calibration_fits")
        with fits.open(path) as hdus:
            points = hdus[1].data
            polygons[level] = PlotPath(np.column_stack((points["RA"], points["DEC"])))
            if level == 5 and np.max(np.rad2deg(np.arctan(np.hypot(
                points["IMX"], points["IMY"],
            )))) >= MAX_POINTING_DEG:
                raise ValueError("The 5% coding contour exceeds the pointing search radius")
        provenance[str(level)] = receipt(path, url)
    return polygons, provenance


def screen_histograms(histogram, orbit, enable, exposures, ref):
    if abs((clock(enable.header) - ref).sec) > 1e-6:
        raise ValueError("Swift DPH and detector-enable time references differ")
    maps = enable.data
    rows = []
    for index, row in enumerate(histogram.data):
        start = float(row["TIME"])
        stop = start + float(row["EXPOSURE"])
        samples = orbit[(orbit["TIME"] >= start) & (orbit["TIME"] < stop)]
        if len(samples) != row["EXPOSURE"]:
            raise ValueError("Expected one Swift orbit sample per histogram second")
        active = (maps["TIME"] <= start) & (maps["DATA_FLAGS"] == 0)
        candidates = maps[active]
        enabled = None
        changed_during = bool(np.any((maps["TIME"] > start) & (maps["TIME"] < stop)))
        if len(candidates):
            selected = candidates[np.argmax(candidates["TIME"])]
            enabled = int(np.count_nonzero(selected["FLAG"] == enable.header["GOODVAL"]))
        band_overlap = {}
        for exposure in exposures:
            a, b = (Time(exposure["interval_utc"], scale="utc") - ref).sec
            overlap = min(stop, b) - max(start, a)
            if overlap > 0:
                band = exposure["band"]
                band_overlap[band] = band_overlap.get(band, 0.) + float(overlap)
        flags = int(row["DATA_FLAGS"])
        saa = int(np.count_nonzero(samples["SAA"]))
        elevation = float(np.min(samples["ELV"]))
        rows.append(dict(
            index=index, interval_utc=(ref + np.array([start, stop]) * u.s).utc.isot.tolist(),
            exposure_s=stop-start, data_flags=flags, saa_samples=saa,
            minimum_boresight_elevation_deg=elevation, prior_map_enabled=enabled,
            enable_map_changes_during_row=changed_during, exact_jwst_overlap_s=band_overlap,
            excludes_saa_and_low_boresight_elevation=(
                not saa and elevation > SURVEY_MIN_ELEVATION_DEG
            ),
            meets_standard_enabled_detector_minimum=(
                None if enabled is None or changed_during else enabled >= SURVEY_MIN_ENABLED
            ),
        ))
    return rows


def measure_snapshot(row, exposures, target, polygons):
    products = row["products"]
    with (
        fits.open(ROOT / products["dph"]["path"]) as dph,
        fits.open(ROOT / products["orbit"]["path"]) as orbit,
        fits.open(ROOT / products["detector_enable"]["path"]) as detectors,
    ):
        histogram = dph["BAT_DPH"]
        gti = dph["GTI"].data
        ref = clock(histogram.header)
        prefilter = orbit["PREFILTER"]
        if abs((clock(prefilter.header) - ref).sec) > 1e-6:
            raise ValueError("Swift DPH and orbit time references differ")
        starts = np.asarray(gti["START"], dtype=float)
        stops = np.asarray(gti["STOP"], dtype=float)
        time = np.asarray(prefilter.data["TIME"], dtype=float)
        used = np.any((time[:, None] >= starts) & (time[:, None] < stops), axis=1)
        data = prefilter.data[used]
        if len(data) < sum(stops - starts) - len(starts) or np.max(np.diff(time[used])) > 1.01:
            raise ValueError("Incomplete spacecraft sampling of the BAT GTI")
        earth = SkyCoord(data["EARTH_RA"], data["EARTH_DEC"], unit="deg", frame=FK5())
        orbit_radius = np.linalg.norm(data["POSITION"], axis=1)
        limb = earth.separation(target).deg - np.rad2deg(np.arcsin(EARTH_SCREEN_KM / orbit_radius))
        bore = SkyCoord(data["RA"], data["DEC"], unit="deg", frame=FK5())
        local = SkyCoord(0, 0, unit="deg", frame=FK5()).directional_offset_by(
            bore.position_angle(target) - data["ROLL"] * u.deg, bore.separation(target),
        )
        xy = np.column_stack((local.ra.wrap_at(180 * u.deg).deg, local.dec.deg))
        coding = {level: polygon.contains_points(xy) for level, polygon in polygons.items()}
        lowest_coding = max([0] + [level for level, inside in coding.items() if inside.all()])
        useful = (limb > 0) & coding[5]
        bands = {}
        for exposure in exposures:
            a, b = (Time(exposure["interval_utc"], scale="utc") - ref).sec
            overlap = np.maximum(0, np.minimum(stops, b) - np.maximum(starts, a)).sum()
            if overlap > 0:
                band = exposure["band"]
                bands[band] = bands.get(band, 0.) + float(overlap)
        energy = dph["EBOUNDS"].data
        mask = (energy["E_MIN"] >= ENERGY_KEV[0]) & (energy["E_MAX"] <= ENERGY_KEV[1])
        if not mask.any() or np.any(histogram.data["DATA_FLAGS"] != 0):
            raise ValueError("Unexpected BAT survey energy bounds or nonzero detector flags")
        live = float(np.sum(histogram.data["EXPOSURE"]))
        if not np.isclose(live, np.sum(stops - starts), atol=.01, rtol=0):
            raise ValueError("BAT histogram exposure and GTIs differ")
        image = histogram.data["DPH_COUNTS"][..., mask].sum(axis=(0, 3)) / live
        histogram_screen = screen_histograms(histogram, data, detectors["Det_Enable_Map"], exposures, ref)
        return dict(
            observed_product=products["dph"]["path"],
            gti_utc=(ref + np.column_stack((starts, stops)) * u.s).utc.isot.tolist(),
            histogram_rows=len(histogram.data), exposure_s=live, orbit_samples=len(data),
            earth_limb_clearance_deg=[float(limb.min()), float(limb.max())],
            inside_planning_contour_samples={str(k): int(v.sum()) for k, v in coding.items()},
            minimum_planning_coding_pct=lowest_coding,
            earth_clear_and_inside_5pct_all_samples=bool(useful.all()),
            exact_jwst_overlap_s=bands,
            histogram_screen=histogram_screen,
        ), image


def plot_detector_rates(snapshots):
    fig, axes = plt.subplots(1, len(snapshots), figsize=(11, 3.4), layout="constrained")
    rates = [image for _, image in snapshots]
    vmax = float(np.percentile(np.concatenate([x[x > 0] for x in rates]), 99))
    for ax, (record, image) in zip(axes, snapshots, strict=True):
        rate = ax.imshow(image, origin="lower", cmap="magma", vmin=0, vmax=vmax)
        start = record["gti_utc"][0][0][11:19]
        overlap = sum(record["exact_jwst_overlap_s"].values())
        affected = any(row["saa_samples"] for row in record["histogram_screen"])
        qualifier = " · SAA" if affected else ""
        ax.set_title(f"{start} UTC · {record['exposure_s']:.0f} s BAT{qualifier}\n{overlap:.1f} s overlap with JWST")
        ax.set(xlabel="Detector column", ylabel="Detector row")
    fig.colorbar(rate, ax=axes, fraction=.02, label="Counts s⁻¹ per detector bin")
    lo, hi = ENERGY_KEV
    fig.suptitle(f"Observed Swift BAT detector planes near the JADES 103607 visit · {lo}–{hi} keV")
    path = ROOT / "figures/jwst_cross_detector" / f"{TAG}.png"
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return path.relative_to(ROOT).as_posix()


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    sky = SkyCoord(*position, unit="deg").transform_to(FK5())
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    windows = {}
    snapshots = []
    polygons, calibration = coding_contours(cache)
    for label in ("oct", "nov"):
        exposures = exact_jwst_windows(label)
        rows, log = log_query(cache, label, exposures)
        candidates = []
        for row in rows:
            if row["operation_mode"] != "Survey" or None in (row["ra"], row["dec"]):
                continue
            pointing = SkyCoord(row["ra"], row["dec"], unit="deg")
            distance = float(sky.separation(pointing).deg)
            if distance <= MAX_POINTING_DEG:
                candidates.append(dict(row, pointing_offset_deg=distance))
        print(label, len(rows), "log rows;", len(candidates), "nearby survey records", flush=True)
        for row in candidates:
            row["products"] = observing_set(cache, row)
            measurement, image = measure_snapshot(row, exposures, sky, polygons)
            row["measurement"] = measurement
            snapshots.append((measurement, image))
            print(row["obsid"], measurement["exact_jwst_overlap_s"],
                  measurement["minimum_planning_coding_pct"], flush=True)
        windows[label] = dict(log=log, log_rows=len(rows), jwst_exposures=exposures, candidates=candidates)

    if not np.isfinite(position).all():
        raise ValueError("Nonfinite target coordinates")
    if not snapshots:
        raise ValueError("No BAT survey snapshots available to plot")
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_source_sha256=text_digest(SOURCE), position_icrs_deg=position, windows=windows,
        time_margin_hours=TIME_MARGIN_H, geometrical_prescreen_deg=MAX_POINTING_DEG,
        planning_contours=calibration, earth_screen_radius_km=EARTH_SCREEN_KM,
        detector_rate_energy_kev=ENERGY_KEV, detector_figure=plot_detector_rates(snapshots),
        survey_min_enabled_detectors=SURVEY_MIN_ENABLED,
        survey_min_boresight_elevation_deg=SURVEY_MIN_ELEVATION_DEG,
        source_count_rate=None, source_flux_limit=None,
    ))


if __name__ == "__main__":
    main()
