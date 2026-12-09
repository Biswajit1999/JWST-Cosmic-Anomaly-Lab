"""Retrieve early NTT/SOFI observations and independent VLT reference images."""

import csv
import io
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from math import cos, radians
from urllib.parse import urlencode

import requests
from download_jades_103607_isaac_epochs import PORTAL
from download_jades_103607_lco_eso import ESO
from download_jades_103607_muse_eso import SODA, path_slug
from download_jades_103607_vlt_nir import SOURCE, STORAGE_MIB
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_sofi_products"
REFERENCE_IDS = {
    "J": "ADP.2014-12-12T10:41:19.493",
    "H": "ADP.2014-12-12T10:41:19.447",
    "Ks": "ADP.2014-12-12T10:41:18.987",
}
RAW_FIELDS = "dp_id,ra,dec,filter_path,date_obs,exposure,prog_id,dp_tech,dp_type,target"
SEQUENCES = {
    "1998-08-04": ("SOFI_AXAF4", 51029, 60),
    "2001-02-06": ("CAL2C_2_1", 51946, 20),
}


def archive_response(url, kind):
    # Read in each worker so later transfers do not sit idle with a streaming socket.
    response = requests.get(url, timeout=(15, 35))
    response.raise_for_status()
    if kind != "archive_metadata" and "octet-stream" not in response.headers.get("Content-Type", ""):
        raise ValueError(f"ESO did not return binary data for {url}")
    return response


def cached_fetch(cache, pool, work):
    indexed = {(row["url"], row["path"]) for row in cache.records}
    records = {}
    for batch in batched(work, 5):
        pending = []
        for key, url, filename, kind in batch:
            hit = (url, "data/raw/" + filename) in indexed and (cache.raw / filename).is_file()
            pending.append((key, url, filename, kind,
                            None if hit else pool.submit(archive_response, url, kind)))
        for key, url, filename, kind, future in pending:
            for attempt in range(3):
                try:
                    response = None
                    if future is not None:
                        response = future.result() if attempt == 0 else archive_response(url, kind)
                    path = cache.fetch(
                        url, filename, survey="ESO", version="SOFI historical archive",
                        kind=kind, response=response,
                    )
                except requests.RequestException:
                    if attempt == 2:
                        raise
                    print(f"Retrying ESO product {key}", flush=True)
                else:
                    records[key] = receipt(path, url)
                    break
        if len(work) > 5:
            print(f"{len(records)}/{len(work)} observed image products", flush=True)
    return records


def tap_url(query):
    return ESO + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))


def metadata(cache, pool, position):
    ra, dec = position
    scope = {}
    queries = []
    for date, (target, day, _) in SEQUENCES.items():
        query = f"SELECT {RAW_FIELDS} FROM dbo.raw WHERE instrument='SOFI' AND dp_cat='SCIENCE' " \
                f"AND target='{target}' AND mjd_obs>={day} AND mjd_obs<{day+1} ORDER BY mjd_obs,dp_id"
        queries.append((date, tap_url(query), f"metadata/{TAG}_{date}.csv", "archive_metadata"))
    phase3 = (
        "SELECT TOP 120 dp_id,obs_collection,instrument_name,em_min,em_max,t_min,t_max,t_exptime "
        "FROM ivoa.ObsCore WHERE INTERSECTS(s_region,"
        f"POINT('ICRS',{ra:.9f},{dec:.9f}))=1 AND instrument_name='SOFI' "
        "AND dataproduct_type='image' ORDER BY t_min"
    )
    queries.append(("phase3", tap_url(phase3), f"metadata/{TAG}_phase3.csv", "archive_metadata"))
    november = (
        f"SELECT TOP 500 {RAW_FIELDS} FROM dbo.raw WHERE instrument='SOFI' AND dp_cat='SCIENCE' "
        "AND target='SOFI_AXAF2' AND mjd_obs>=51126 AND mjd_obs<51128 ORDER BY mjd_obs,dp_id"
    )
    queries.append(("november1998", tap_url(november), f"metadata/{TAG}_november1998.csv",
                    "archive_metadata"))
    results = cached_fetch(cache, pool, queries)
    for key, product in results.items():
        response = (ROOT / product["path"]).read_text(encoding="utf-8-sig")
        table = csv.DictReader(io.StringIO(response))
        rows = list(table)
        required = {"dp_id", "obs_collection"} if key == "phase3" else set(RAW_FIELDS.split(","))
        if not required <= set(table.fieldnames or []):
            raise ValueError(f"Unexpected SOFI TAP response for {key}")
        if key in SEQUENCES and len(rows) != SEQUENCES[key][2]:
            raise ValueError(f"SOFI exposure count changed for {key}: {len(rows)}")
        if key == "november1998" and (not rows or len(rows) >= 500):
            raise ValueError("Incomplete November 1998 SOFI listing")
        scope[key] = dict(archive=product, rows=rows)
    return scope


def november_inventory(rows, position):
    ra, dec = position
    dates = sorted({row["dp_id"][5:15] for row in rows})
    summary = []
    for date in dates:
        group = [row for row in rows if row["dp_id"][5:15] == date]
        # The representative header WCS axes are approximately east/west and north/south.
        # This screen uses the untrimmed 1024-pixel detector and does not qualify coverage.
        half_side = 1024 * 0.29 / 2
        candidates = []
        for row in group:
            east = (float(row["ra"]) - ra) * cos(radians(dec)) * 3600
            north = (float(row["dec"]) - dec) * 3600
            if max(abs(east), abs(north)) <= half_side:
                candidates.append(row["dp_id"])
        summary.append(dict(utc_date=date, filter_paths=sorted({r["filter_path"] for r in group}),
                            total_frames=len(group), nominal_square_candidate_ids=candidates))
    return dict(
        per_date=summary, assumed_full_side_arcsec=2 * half_side,
        status="pointing-center screen only; no images measured",
    )


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    with ThreadPoolExecutor(max_workers=5) as pool:
        scope = metadata(cache, pool, position)
        work = []
        for band, id_ in REFERENCE_IDS.items():
            query = urlencode(dict(ID=f"ivo://eso.org/ID?{id_}",
                                   CIRCLE=f"{position[0]} {position[1]} 0.036"))
            work.append((band, SODA + "?" + query, f"sofi_history/{path_slug(id_)}_ref.fits",
                         "calibrated_vlt_reference_cutout"))
        frames = [row for date in reversed(SEQUENCES) for row in scope[date]["rows"]]
        for row in frames:
            id_ = row["dp_id"]
            work.append((id_, PORTAL + id_, f"sofi_history/{path_slug(id_)}.fits",
                         "raw_sofi_science_image"))
        products = cached_fetch(cache, pool, work)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(), script_sha256=text_digest(__file__),
            position_icrs_deg=position, position_source_sha256=text_digest(SOURCE),
            query_receipts={key: query["archive"] for key, query in scope.items()},
            phase3_position_matches=scope["phase3"]["rows"],
            november_1998_inventory=november_inventory(scope["november1998"]["rows"], position),
            reference={band: dict(id=id_, **products[band]) for band, id_ in REFERENCE_IDS.items()},
            raw=[dict(metadata=r, image=products[r["dp_id"]]) for r in frames],
        ),
    )


if __name__ == "__main__":
    main()
