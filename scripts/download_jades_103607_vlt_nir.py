"""Pin early GOODS/ISAAC and deep HUGS infrared images at JADES 103607."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from urllib.parse import urlencode

import requests
from download_jades_103607_muse_eso import SODA, path_slug, request_cutout
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_vlt_nir_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
ESO = "https://archive.eso.org/tap_obs/sync"
RADIUS_DEG = 0.007
STORAGE_MIB = 40_000
PRODUCTS = ("GOODS_ISAAC", "HUGS")
HUGS_POSITION_PRODUCTS = (
    "ADP.2014-09-29T13:05:48.740",
    "ADP.2014-09-29T13:05:48.790",
    "ADP.2014-09-29T13:05:48.797",
    "ADP.2014-09-29T13:05:48.693",
    "ADP.2014-09-29T13:05:48.687",
    "ADP.2014-09-29T13:05:48.783",
    "ADP.2014-09-29T13:05:48.767",
    "ADP.2014-09-29T13:05:48.777",
)
FIELDS = {
    "GOODS_ISAAC": "dp_id,instrument_name,obs_collection,t_min,t_max,t_exptime,em_min,em_max,s_ra,s_dec,s_region",
    "HUGS": "dp_id,obs_collection,dataproduct_type,s_ra,s_dec,t_min,t_max,t_exptime,em_min,em_max,s_region",
}


def observations(cache, point, collection):
    ra, dec = point
    conditions = f"obs_collection='{collection}'"
    if collection == "HUGS":
        conditions += " AND dataproduct_type='image'"
    conditions += f" AND 1=INTERSECTS(s_region,POINT('ICRS',{ra},{dec}))"
    query = f"SELECT {FIELDS[collection]} FROM ivoa.ObsCore WHERE {conditions} ORDER BY t_min"
    url = ESO + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    filename = f"vlt_nir/{collection}_exact_position.csv"
    indexed = any(r["url"] == url and r["path"] == "data/raw/" + filename for r in cache.records)
    response = None
    if not indexed or not (cache.raw / filename).is_file():
        response = requests.get(url, timeout=(25, 60))
    path = cache.fetch(
        url,
        filename,
        survey="ESO Phase 3",
        version=collection,
        kind="archive_geometry_inventory",
        response=response,
    )
    with path.open(encoding="utf-8-sig") as f:
        table = csv.DictReader(f)
        if not set(FIELDS[collection].split(",")) <= set(table.fieldnames or ()):
            raise ValueError(f"Unexpected ESO archive response for {collection}")
        rows = [row for row in table if row["em_min"] and row["t_exptime"]]
    if not rows or len(rows) >= 300:
        raise ValueError(f"Incomplete or empty ESO inventory for {collection}")
    return rows, receipt(path, url)


def cutout_url(id_, position):
    ra, dec = position
    return (
        SODA
        + "?"
        + urlencode(dict(ID=f"ivo://eso.org/ID?{id_}", CIRCLE=f"{ra} {dec} {RADIUS_DEG}"))
    )


def acquire(cache, work, position):
    entries = []
    indexed = {(r["url"], r["path"]) for r in cache.records}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for group in batched(work, 3):
            batch = []
            for row in group:
                id_ = row["dp_id"]
                url = cutout_url(id_, position)
                filename = f"vlt_nir/{path_slug(id_)}.fits"
                cached = (url, f"data/raw/{filename}") in indexed and (
                    cache.raw / filename
                ).is_file()
                pending = None if cached else pool.submit(request_cutout, url)
                batch.append((row, url, filename, pending))
            for row, url, filename, pending in batch:
                response = pending.result() if pending is not None else None
                path = cache.fetch(
                    url,
                    filename,
                    survey="ESO Phase 3",
                    version=row["obs_collection"],
                    kind="calibrated_image_cutout",
                    response=response,
                )
                entries.append(dict(metadata=row, science=receipt(path, url)))
                print(
                    f"{len(entries)}/{len(work)} {row['dp_id']} ({row['obs_collection']})",
                    flush=True,
                )
    return entries


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    entries, sources = [], {}
    for collection in PRODUCTS:
        try:
            rows, product = observations(cache, position, collection)
            sources[collection] = dict(status="archived live response", product=product)
        except requests.RequestException as error:
            if collection != "HUGS":
                raise
            # These IDs came from the 3 December exact-position HUGS query.
            # The byte-level checks still use primary archive data for each ID.
            rows = [dict(dp_id=id_, obs_collection="HUGS") for id_ in HUGS_POSITION_PRODUCTS]
            sources[collection] = dict(
                status="reused exact-position IDs from 3 December 2026",
                reason=type(error).__name__,
                product=None,
            )
        entries.extend(acquire(cache, rows, position))
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(__file__),
            source_sha256=text_digest(SOURCE),
            position_icrs_deg=position,
            cutout_radius_deg=RADIUS_DEG,
            inventory_receipts=sources,
            products=entries,
            scope="Exact-position Phase 3 geometry candidates in two imaging releases. "
            "Footprints refer to archival metadata. Pixel validity and coadd overlap require the FITS files.",
        ),
    )


if __name__ == "__main__":
    main()
