"""Inventory 2002 VIMOS pre-images and acquire early calibrated VIMOS cutouts."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched

import requests
from download_jades_103607_isaac_epochs import PORTAL
from download_jades_103607_muse_eso import path_slug, request_cutout
from download_jades_103607_vlt_nir import SOURCE, STORAGE_MIB, cutout_url
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_vimos_products"
HEADER = "https://archive.eso.org/hdr?DpId="
RAW_DAYS = ("2002-12-18", "2003-01-03")
CALIBRATED_END = "2006-01-01"
RAW_PIXELS = (
    "VIMOS.2002-12-21T02:29:25.289",
    "VIMOS.2002-12-21T02:34:30.009",
    "VIMOS.2002-12-21T02:39:35.978",
)


PHASE3_SELECTION = OUT / "module_b_001_vimos_phase3_selection.csv"
CENTER_BOUNDS = [52.98867, 53.38867, -28.01254, -27.61254]
PREIMAGES = {
    "I": ("01:55:40.087", "01:55:40.088", "01:55:58.895", "01:55:58.896",
          "02:29:25.288", "02:29:25.289", "02:29:44.041", "02:29:44.042"),
    "V": ("02:02:12.188", "02:02:12.189", "02:02:30.973", "02:02:30.974",
          "02:34:30.008", "02:34:30.009", "02:34:48.765", "02:34:48.766"),
    "U": ("02:07:18.085", "02:07:18.086", "02:07:36.861", "02:07:36.862",
          "02:39:35.977", "02:39:35.978", "02:39:54.713", "02:39:54.714"),
}
TAP = "https://archive.eso.org/tap_obs/sync"
RAW_DISCOVERY_QUERY = (
    "SELECT dp_id,filter_path,exposure,dp_tech FROM dbo.raw WHERE instrument='VIMOS' "
    "AND dp_cat='SCIENCE' AND mjd_obs>=52626 AND mjd_obs<52642 "
    "AND ra BETWEEN 52.98867 AND 53.38867 AND dec BETWEEN -28.01254 AND -27.61254 "
    "ORDER BY mjd_obs, dp_id"
)
CALIBRATED_DISCOVERY_QUERY = (
    "SELECT TOP 100 dp_id,obs_collection,instrument_name,em_min,em_max,t_min,t_max "
    "FROM ivoa.ObsCore WHERE "
    "INTERSECTS(s_region,POINT('ICRS',53.188669833,-27.812539403))=1 "
    "AND instrument_name='VIMOS' AND dataproduct_type='image' ORDER BY t_min"
)


def acquire(cache, products):
    rows = {}
    indexed = {(r["url"], r["path"]) for r in cache.records}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for batch in batched(products, 5):
            pending = []
            for key, id_, url, filename, kind in batch:
                cached = (url, "data/raw/" + filename) in indexed and (cache.raw / filename).is_file()
                if cached:
                    response = None
                elif key == "header":
                    response = pool.submit(requests.get, url, timeout=(20, 65), stream=True)
                else:
                    response = pool.submit(request_cutout, url)
                pending.append((key, id_, url, filename, kind, response))
            for key, id_, url, filename, kind, response in pending:
                try:
                    path = cache.fetch(
                        url, filename, survey="VLT/VIMOS", version="ESO archive",
                        kind=kind, response=response.result() if response else None,
                    )
                except requests.RequestException as error:
                    status = error.response.status_code if error.response is not None else None
                    rows[(key, id_)] = dict(url=url, http_status=status, error=type(error).__name__)
                else:
                    rows[(key, id_)] = receipt(path, url)
            print(f"{len(rows)}/{len(products)} archive responses", flush=True)
    return rows


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    raw = sorted(
        (dict(dp_id="VIMOS.2002-12-21T" + time, filter_path=band, prog_id="60.A-9031(A)")
         for band, times in PREIMAGES.items() for time in times),
        key=lambda row: row["dp_id"],
    )
    with PHASE3_SELECTION.open(encoding="utf-8", newline="") as stream:
        calibrated = list(csv.DictReader(stream))
    work = []
    for row in raw:
        id_ = row["dp_id"]
        slug = path_slug(id_)
        work.append(("header", id_, HEADER + id_, f"metadata/{slug}.html", "raw_fits_header"))
    for id_ in RAW_PIXELS:
        work.append(("raw", id_, PORTAL + id_, f"vimos_2002/{path_slug(id_)}.fits", "raw_detector_image"))
    for row in calibrated:
        id_ = row["dp_id"]
        work.append(("cutout", id_, cutout_url(id_, position),
                     f"vimos_history/{path_slug(id_)}.fits", "calibrated_image_cutout"))
    products = acquire(cache, work)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(), script_sha256=text_digest(__file__),
            position_source_sha256=text_digest(SOURCE), position_icrs_deg=position,
            raw_query_scope=dict(start_end_utc=RAW_DAYS, rectangle_deg=CENTER_BOUNDS),
            calibrated_query_scope=dict(latest_start_exclusive_utc=CALIBRATED_END,
                                        includes_goods_coadds=True),
            discovery_tap_endpoint=TAP, raw_discovery_adql=RAW_DISCOVERY_QUERY,
            calibrated_discovery_adql=CALIBRATED_DISCOVERY_QUERY,
            calibrated_selection_sha256=text_digest(PHASE3_SELECTION),
            selection_note="Pinned IDs from earlier live TAP queries. The time-ordered "
            "Phase 3 top-100 response extends to MJD 55797.33768357, beyond the pilot cutoff.",
            raw=[dict(metadata=r, header=products[("header", r["dp_id"])],
                      pixels=products.get(("raw", r["dp_id"]))) for r in raw],
            calibrated=[dict(metadata=r, science=products[("cutout", r["dp_id"])])
                        for r in calibrated],
        ),
    )


if __name__ == "__main__":
    main()
