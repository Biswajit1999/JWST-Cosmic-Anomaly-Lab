"""Inventory and pin ESO MUSE Phase 3 cube cutouts at the transient position."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from urllib.parse import urlencode
from xml.etree import ElementTree

import requests
from download_jades_103607_lco_eso import ESO
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_muse_eso_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
DATALINK = "https://archive.eso.org/datalink/links"
SODA = "https://dataportal.eso.org/dataPortal/soda/sync"
STORAGE_MIB = 40_000
RADIUS_DEG = .003
BAND_METERS = "4.75e-7 9.35e-7"
MAX_CUBES = 100


def inventory(cache, ra, dec):
    fields = "dp_id,instrument_name,dataproduct_type,obs_collection,proposal_id,s_ra,s_dec,t_min,t_max,t_exptime,s_region"
    query = (
        f"SELECT TOP {MAX_CUBES} {fields} FROM ivoa.ObsCore WHERE instrument_name='MUSE' "
        f"AND 1=INTERSECTS(s_region,POINT('ICRS',{ra},{dec})) ORDER BY t_min"
    )
    request = ESO + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    path = cache.fetch(request, "musewide/eso_covering_muse_phase3.csv", survey="ESO",
                       version="public ObsCore exact position", kind="archive_geometry_inventory")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream)
        if not set(fields.split(",")) <= set(table.fieldnames or []):
            raise ValueError("ESO TAP did not return the requested MUSE columns")
        rows = list(table)
    if not rows or len(rows) >= MAX_CUBES or any(r["dataproduct_type"] != "cube" for r in rows):
        raise ValueError("Unexpected or incomplete MUSE product inventory")
    return rows, receipt(path, request)


def path_slug(product):
    return product.replace(":", "-")


def check_link(cache, id_):
    url = DATALINK + "?" + urlencode(dict(ID=id_))
    path = cache.fetch(url, f"musewide/datalink_{path_slug(id_)}.xml",
                       survey="ESO", version="public Phase 3", kind="cube_progenitor_inventory")
    tree = ElementTree.parse(path)
    rows = [[value.text for value in node] for node in tree.findall(".//{*}TR")]
    service = [node.get("value") for node in tree.findall(".//{*}PARAM") if node.get("name") == "accessURL"]
    if SODA not in service or not any("#cutout" in row for row in rows):
        raise ValueError(f"Missing ESO SODA service declaration for {id_}")
    raw = [row[1].rsplit("/", 1)[-1] for row in rows if "#progenitor" in row]
    return dict(product=receipt(path,url), raw_exposure_ids=raw)


def request_cutout(url):
    response = requests.get(url, timeout=(20, 110), stream=True)
    try:
        response.raise_for_status()
        if "octet-stream" not in response.headers.get("Content-Type", ""):
            raise ValueError(f"ESO SODA did not deliver a binary cutout: {url}")
    except Exception:
        response.close()
        raise
    return response


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, STORAGE_MIB*1024**2)
    rows, geometry = inventory(cache, *position)
    products = []
    existing = {(row["url"], row["path"]) for row in cache.records}
    requests_ = []
    for row in rows:
        id_ = row["dp_id"]
        query = dict(ID=f"ivo://eso.org/ID?{id_}",
                     CIRCLE=f"{position[0]} {position[1]} {RADIUS_DEG}", BAND=BAND_METERS)
        url = SODA + "?" + urlencode(query)
        path = f"musewide/eso_{path_slug(id_)}.fits"
        requests_.append((row, check_link(cache, id_), url, path))
    with ThreadPoolExecutor(max_workers=2) as pool:
        for group in batched(requests_, 2):
            pending = {url: pool.submit(request_cutout, url) for _, _, url, path in group
                       if (url, f"data/raw/{path}") not in existing or not (cache.raw/path).is_file()}
            for row, link, url, path in group:
                response = pending[url].result() if url in pending else None
                pinned = cache.fetch(url, path, survey="ESO", version="MUSE Phase 3 SODA",
                                     kind="public_integral_field_cube_cutout", response=response)
                products.append(dict(metadata=row, datalink=link, cutout=receipt(pinned, url)))
                print(f"{len(products)}/{len(rows)} {row['dp_id']} · {pinned.stat().st_size/1e6:.1f} MB", flush=True)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), position_icrs_deg=position, source_sha256=text_digest(SOURCE),
        script_sha256=text_digest(__file__), search=geometry, cutout_radius_deg=RADIUS_DEG,
        band_meters=BAND_METERS, storage_cap_mib=STORAGE_MIB, products=products,
        scope="Four observed Phase 3 footprints in the current exact-position inventory. "
        "The cutout footprint metadata alone cannot establish local pixel validity. "
        "Exposure identifiers distinguish duplicate processing and separate observations.",
    ))


if __name__ == "__main__":
    main()
