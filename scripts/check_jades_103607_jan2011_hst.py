"""Check Hubble exposure footprints near the strongest historical VISTA residual."""

import json
import re
from urllib.parse import urlencode

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse
from astropy.time import Time
from check_jades_103607_independent_2026 import footprint
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from measure_jades_103607_video_h import TAG as VIDEO_TAG

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_jan2011_hst_coverage"
SOURCE = OUT / f"{VIDEO_TAG}.json"
TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
# Keep individual archive requests short. Boundaries are UTC and the stop time is exclusive.
WINDOWS = (("2011-01-13", "2011-01-24"), ("2011-01-24", "2011-01-31"),
           ("2011-01-31", "2011-02-15"), ("2011-02-15", "2011-03-01"),
           ("2011-03-01", "2011-03-11"))
NATIVE = re.compile(r"[a-z][a-z0-9]{8}$")
FIELDS = ("obs_id", "s_ra", "s_dec", "instrument_name", "t_min", "t_max", "t_exptime", "em_min", "em_max", "s_region")


def search(cache, sky, window):
    lo, hi = Time(window, scale="utc").mjd
    ra, dec = sky.ra.deg, sky.dec.deg
    query = (f"SELECT DISTINCT TOP 1500 {','.join(FIELDS)} FROM ivoa.obscore "
             f"WHERE obs_collection='HST' AND t_min >= {lo:.8f} AND t_min < {hi:.8f} "
             f"AND s_ra BETWEEN {ra-.09:.10f} AND {ra+.09:.10f} "
             f"AND s_dec BETWEEN {dec-.08:.10f} AND {dec+.08:.10f} AND calib_level=2 ORDER BY t_min")
    url = f"{TAP}?{urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='votable', QUERY=query))}"
    path = cache.fetch(url, f"metadata/{TAG}_{window[0]}.xml", survey="HST MAST VO-TAP CAOM",
                       version="Public archive calibration-level 2", kind="observed_exposure_footprint_metadata")
    vot = parse(path)
    problems = [i.value for r in vot.resources for i in r.infos if i.name == "QUERY_STATUS" and i.value != "OK"]
    table = vot.get_first_table().to_table(use_names_over_ids=True)
    if problems or len(table) >= 1500 or set(table.colnames) != set(FIELDS):
        raise ValueError(f"Failed or incomplete HST archive response for {window}")
    rows = []
    for record in table:
        row = {name: (None if np.ma.is_masked(record[name]) else
                      record[name].item() if isinstance(record[name], np.generic) else record[name]) for name in FIELDS}
        if not lo <= row["t_min"] < hi:
            raise ValueError("HST exposure time lies outside archive bounds")
        row["main_archive_dataset"] = bool(NATIVE.fullmatch(row["obs_id"]))
        row["start_utc"] = Time(row["t_min"], format="mjd", scale="utc").isot
        row["contains_target"], row["footprint_edge_arcsec"] = footprint(row["s_region"] or "", sky)
        rows.append(row)
    print(f"{window[0]} through {window[1]} exclusive: {len(rows)} rows", flush=True)
    return dict(window_utc=window, response=receipt(path, url), adql=query, rows=rows)


def main():
    video = json.loads(SOURCE.read_text(encoding="utf-8"))
    date_utc = video["peak_controls"]["strongest_date_utc"]
    if not WINDOWS[1][0] <= date_utc < WINDOWS[1][1]:
        raise ValueError("VISTA maximum changed to a date outside the checked event window")
    cache = DownloadCache(ROOT, 42_000*1024**2)
    target = SkyCoord(*video["position_icrs_deg"], unit="deg")
    record = [search(cache, target, window) for window in WINDOWS]
    rows = [row for window in record for row in window["rows"]]
    # The same archive can expose both the HST pipeline record and an HLA release of one exposure.
    native = [row for row in rows if row["main_archive_dataset"] and row["contains_target"] is True]
    by_id = {row["obs_id"]: row for row in native}
    if len(by_id) != len(native) or not native:
        raise ValueError("The control dates require distinct covering HST pipeline exposures")
    target_time = Time(date_utc, scale="utc").mjd
    closest = {}
    for row in sorted(native, key=lambda r: abs(r["t_min"]-target_time)):
        closest.setdefault(row["instrument_name"], row)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), video_input_sha256=text_digest(SOURCE),
        position_icrs_deg=video["position_icrs_deg"], vista_residual_date_utc=date_utc,
        center_box_half_width_deg=[.09, .08], query_windows=record, covering_native_exposures=native,
        nearest_covering_exposure_by_instrument=closest,
        window_around_vista_rows=len(record[1]["rows"]),
        scope="MAST calibrated-product metadata, using a center box and the published detector polygons. "
              "Image validity and flux sensitivity require pixel measurements. A footprint miss supplies "
              "no flux bound. HLA rows can repeat an HST pipeline integration and are counted separately from it.",
    ))


if __name__ == "__main__":
    main()
