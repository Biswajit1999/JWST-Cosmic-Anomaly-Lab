"""Refresh public DECam and SPHEREx coverage around the 2026 JWST transient."""

import csv
import json
from collections import Counter
from datetime import date, timedelta
from urllib.parse import urlencode

from astropy.coordinates import SkyCoord
from astropy.time import Time
from check_jades_103607_decam_2026 import SOURCE, URL, decode_row, query_body
from check_jades_103607_decam_2026 import TAG as PRIOR_TAG
from download_jades_103607_spherex import IRSA
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_optical_nir_20261211"
PRIOR = OUT / f"{PRIOR_TAG}.json"
BOUNDS = ("2026-10-01", "2026-10-15", "2026-11-01", "2026-11-15", "2026-11-27", "2026-12-11")


def decam(cache, sky):
    receipts, chips = [], []
    for start, end in zip(BOUNDS[:-1], BOUNDS[1:], strict=True):
        body = query_body(sky.ra.deg, sky.dec.deg)
        # Date-only archive bounds use observing dates, which can span parts of two UTC days.
        padded_start = (date.fromisoformat(start)-timedelta(days=1)).isoformat()
        padded_end = (date.fromisoformat(end)+timedelta(days=1)).isoformat()
        body["search"][1] = ["file:dateobs_center", padded_start, padded_end]
        filename = f"metadata/{TAG}_decam_{start}_padded.json"
        path = cache.fetch(URL, filename, survey="NSF NOIRLab Astro Data Archive",
                           version="Public advanced search HDU metadata dated 11 December 2026",
                           kind="observed_detector_footprint_metadata", json_payload=body)
        metadata, *rows = json.loads(path.read_text(encoding="utf-8"))
        if (metadata["PARAMETERS"]["json_payload"] != body or len(rows) >= 2000
                or metadata.get("META", {}).get("endpoint") != "adv_search/find"):
            raise ValueError(f"Unexpected NOIRLab response for {start}")
        fit = [decode_row(row, sky) for row in rows if start <= row["file:dateobs_center"][:10] < end]
        chips.extend(fit)
        product = receipt(path, URL)
        retrieved = next(row["accessed_utc"] for row in reversed(cache.records)
                         if row["path"] == product["path"] and row["sha256"] == product["sha256"] and row["url"] == URL)
        receipts.append(dict(interval=[start, end], response=product, request=body, chip_rows=len(fit), retrieved_utc=retrieved))
        print(f"DECam {start} to {end}: {len(fit)} chip records", flush=True)
    if len(chips) != len({(row["md5sum"], row["hdu_idx"]) for row in chips}):
        raise ValueError("Repeated DECam image detector")
    hits = sorted((r for r in chips if r["contains_target"]), key=lambda r: (r["dateobs_center"], r["md5sum"]))
    prior = json.loads(PRIOR.read_text(encoding="utf-8"))
    baseline = {r["md5sum"] for r in prior["containing_chip_rows"]}
    current = {r["md5sum"] for r in hits}
    snapshot_date = max(row["retrieved_utc"][:10] for row in receipts)
    available = {row["md5sum"] for row in hits if row["release_date"] and row["release_date"] <= snapshot_date}
    return dict(archive_queries=receipts, chip_rows_screened=len(chips),
                chip_rows_unclassified=sum(r["contains_target"] is None for r in chips),
                containing_exposures=len(current), additional_exposures=len(current-baseline),
                prior_exposures_missing_in_refresh=sorted(baseline-current), snapshot_date_utc=snapshot_date,
                public_exposures_by_release_date=len(available),
                nights=dict(Counter(r["dateobs_center"][:10] for r in hits)),
                containing_chip_rows=hits,
                scope="Calibrated chip geometry and scheduled public release dates. This table has no pixel measurements.")


def spherex(cache, sky):
    start, end = Time(["2026-09-01", BOUNDS[-1]], scale="utc").mjd
    fields = "a.uri,p.time_bounds_lower,p.time_bounds_upper,p.energy_bandpassname"
    query = (f"SELECT TOP 1000 {fields} FROM spherex.artifact a JOIN spherex.plane p ON a.planeid=p.planeid "
             f"WHERE CONTAINS(POINT('ICRS',{sky.ra.deg},{sky.dec.deg}),p.poly)=1 "
             f"AND p.time_bounds_upper >= {start} AND p.time_bounds_lower < {end}")
    args = urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    url = f"{IRSA}/TAP/sync?{args}"
    path = cache.fetch(url, f"metadata/{TAG}_spherex.csv", survey="SPHEREx", version="IRSA DR1 and QR3 on 11 December 2026",
                       kind="observed_spectral_image_footprints")
    with path.open(encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle)
        if set(table.fieldnames or ()) != {v.split(".", 1)[1] for v in fields.split(",")}:
            raise ValueError("SPHEREx query returned unexpected columns")
        rows = list(table)
    if len(rows) >= 1000 or len({r["uri"] for r in rows}) != len(rows):
        raise ValueError("Truncated or repeated SPHEREx footprint rows")
    for row in rows:
        lo, hi = (float(row[key]) for key in ("time_bounds_lower", "time_bounds_upper"))
        row["window_utc"] = Time([lo, hi], format="mjd", scale="utc").isot.tolist()
    return dict(archive=receipt(path, url), window_utc=["2026-09-01", BOUNDS[-1]], rows=rows,
                overlapping_october_november=int(sum(row["window_utc"][1] >= BOUNDS[0] + "T00"
                                                      and row["window_utc"][0] < "2026-12-01T00" for row in rows)))


def main():
    sky = SkyCoord(*json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"], unit="deg")
    cache = DownloadCache(ROOT, 42_000*1024**2)
    output = dict(executed_utc=utcnow(), script_sha256=text_digest(__file__), position_sha256=text_digest(SOURCE),
                  prior_decam_sha256=text_digest(PRIOR), position_icrs_deg=[sky.ra.deg, sky.dec.deg],
                  spherex=spherex(cache, sky), decam=decam(cache, sky))
    output["executed_utc"] = utcnow()
    write_json(OUT / f"{TAG}.json", output)


if __name__ == "__main__":
    main()
