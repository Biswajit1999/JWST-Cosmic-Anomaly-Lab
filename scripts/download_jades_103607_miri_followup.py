"""Pin MAST MIRI mosaics and the MIRAGE and MEOW detector products."""

import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from urllib.parse import urlencode
from xml.etree import ElementTree

import requests
from astropy.coordinates import SkyCoord
from check_jades_103607_independent_2026 import footprint
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_miri_followup_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
S3 = "https://stpubdata.s3.us-east-1.amazonaws.com/"
PUBLIC = "jwst/public/"
MAST = "https://mast.stsci.edu/api/v0/invoke"
VISITS = ("jw05407042001", "jw05407044001", "jw10202005001", "jw10202006001")
STORAGE_MIB = 38_000
BANDS = ("F560W", "F770W", "F1000W")


def mast_search(cache, sky, label, criteria, radius_deg=None):
    filters = [{"paramName": key, "values": values} for key, values in criteria.items()]
    params = dict(columns="*", filters=filters)
    service = "Mast.Caom.Filtered"
    if radius_deg is not None:
        params["position"] = f"{sky.ra.deg}, {sky.dec.deg}, {radius_deg}"
        service += ".Position"
    request = dict(service=service, params=params, format="json", pagesize=500, page=1)
    path = cache.fetch(MAST, f"miri_followup/{label}_mast_20261202.json",
                       survey="MAST JWST", version="2 December 2026 CAOM snapshot",
                       kind="public_image_inventory", form_payload={"request": json.dumps(request)})
    body = json.loads(path.read_text(encoding="utf-8"))
    if body.get("status") != "COMPLETE" or len(body["data"]) >= request["pagesize"]:
        raise ValueError(f"Unexpected or truncated MAST response for {label}: {body.get('status')}")
    rows = []
    for item in body["data"]:
        region = item.get("s_region") or ""
        covers, margin = footprint(region, sky)
        rows.append(dict(
            name=item["obs_id"], calibration_level=item["calib_level"], filters=item["filters"],
            start_mjd_utc=item["t_min"], end_mjd_utc=item["t_max"], rights=item["dataRights"],
            data_url=item.get("dataURL"), obsid=item["obsid"], region=region,
            covers_position=covers, signed_margin_arcsec=margin,
        ))
    return dict(receipt=receipt(path, MAST), request=request, rows=rows)


def s3_listing(cache, label, prefix):
    entries, keys = [], []
    params = {"list-type": "2", "prefix": prefix}
    while True:
        url = S3 + "?" + urlencode(params)
        path = cache.fetch(url, f"miri_followup/{label}_s3_page_{len(entries)}.xml",
                           survey="MAST JWST public S3", version="2 December 2026",
                           kind="observed_visit_file_inventory")
        tree = ElementTree.parse(path)
        keys.extend(node.text for node in tree.findall("./{*}Contents/{*}Key"))
        entries.append(receipt(path, url))
        if tree.findtext("./{*}IsTruncated") == "false":
            return keys, entries
        params["continuation-token"] = tree.findtext("./{*}NextContinuationToken")
        if not params["continuation-token"]:
            raise ValueError(f"S3 listing was truncated without a continuation token: {prefix}")


def mosaic_key(row):
    name = row["data_url"].split("/")[-1]
    parts = name.split("_")[0].split("-")
    if len(parts) != 2 or not name.endswith("_i2d.fits"):
        raise ValueError(f"Unexpected MIRI association name: {name}")
    program, obs = parts
    return f"{PUBLIC}{program}/L3/t/{obs}/{name}"


def acquire(cache, kind_by_key):
    source = []
    known = {(r["url"], r["path"]) for r in cache.records}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for group in batched(sorted(kind_by_key), 4):
            pending = {}
            for key in group:
                url = S3 + key
                name = key.rsplit("/", 1)[-1]
                relative = f"miri_followup/{name}"
                if (url, f"data/raw/{relative}") not in known or not (cache.raw / relative).is_file():
                    pending[key] = pool.submit(requests.get, url, timeout=(20, 90))
            for key in group:
                url = S3 + key
                name = key.rsplit("/", 1)[-1]
                response = pending[key].result() if key in pending else None
                if response is not None:
                    response.raise_for_status()
                    if not response.content.startswith(b"SIMPLE  "):
                        raise ValueError(f"Expected a FITS object: {name}")
                path = cache.fetch(url, f"miri_followup/{name}", survey="MAST JWST public S3",
                                   version="public pipeline files", kind=kind_by_key[key], response=response)
                source.append(dict(name=name, kind=kind_by_key[key], product=receipt(path, url)))
                print(f"{len(source)}/{len(kind_by_key)} {name}", flush=True)
    return source


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    sky = SkyCoord(*position, unit="deg")
    cache = DownloadCache(ROOT, STORAGE_MIB*1024**2)
    collections = dict(obs_collection=["JWST"], instrument_name=["MIRI/IMAGE"])
    history = mast_search(
        cache, sky, "history",
        dict(collections, calib_level=[3], dataproduct_type=["image"], filters=list(BANDS)), 1/60,
    )
    mirage = mast_search(cache, sky, "mirage", dict(collections, proposal_id=["10202"]))
    mirage_mosaics = mast_search(
        cache, sky, "mirage_grism_geometry",
        dict(obs_collection=["JWST"], obs_id=["jw10202-o005_t001_nircam_f444w-grismr"]),
    )
    mosaics = {
        mosaic_key(r): "miri_visit_mosaic"
        for query in (history, mirage)
        for r in query["rows"]
        if r["calibration_level"] == 3 and r["filters"] in BANDS
        and r["covers_position"] is True and r["rights"] == "PUBLIC"
    }
    late_observation = "jw10202/L3/t/o006"
    late_paths, late_listing = s3_listing(cache, "mirage_o006", f"{PUBLIC}{late_observation}/")
    mosaics.update({key: "miri_visit_mosaic" for key in late_paths
                    if key.endswith(tuple(f"_miri_{band.lower()}_i2d.fits" for band in BANDS))})
    visits = {}
    native = {}
    for visit in VISITS:
        paths, entries = s3_listing(cache, visit, f"{PUBLIC}{visit[:7]}/{visit}/{visit}")
        keys = [path for path in paths if path.endswith("_mirimage_cal.fits")]
        visits[visit] = dict(s3_listing=entries, public_calibrated_files=len(keys))
        native.update({key: "miri_native_detector" for key in keys})
    if not all(record["public_calibrated_files"] for record in visits.values()):
        raise ValueError("Public MIRI detector files are missing for one visit")
    products = acquire(cache, mosaics | native)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), position_icrs_deg=position, position_sha256=text_digest(SOURCE),
        script_sha256=text_digest(__file__), raw_storage_cap_mib=STORAGE_MIB,
        mast_history=history, mast_programme=mirage, mast_mirage_stage3=mirage_mosaics,
        visits=visits, newest_association_object_listing=late_listing, products=products,
        scope="MAST public stage-3 MIRI imaging in three bands with covering polygons and "
        "public products from recent MIRAGE and historical MEOW visits. Pixel validity is tested separately.",
    ))


if __name__ == "__main__":
    main()
