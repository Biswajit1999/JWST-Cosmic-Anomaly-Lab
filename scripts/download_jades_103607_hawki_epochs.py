"""Cache public HAWK-I Ks observing blocks surrounding the 2011 VISTA residual."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from pathlib import Path
from urllib.parse import urlencode

import astropy.units as u
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time
from download_jades_103607_muse_eso import DATALINK, path_slug
from download_jades_103607_omegacam import cutout_url, datalink_products, fetch
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_hawki_2011_products"
SOURCE = OUT / "module_b_001_video_h_history.json"
TAP = "https://archive.eso.org/tap_obs/sync"
INTERVAL = ("2010-10-01", "2011-03-01")
RADIUS = 0.007
VERSION = "ESO HAWK-I CASU Phase 3 observing-block stack"


def save(cache, url, key, kind, response=None):
    path = cache.fetch(
        url,
        f"hawki_epochs/{key}",
        survey="ESO VLT/HAWK-I",
        version=VERSION,
        kind=kind,
        response=response,
    )
    return receipt(path, url)


def query_rows(cache, query, filename, columns):
    url = f"{TAP}?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    meta = save(cache, url, filename, "observed_footprint_metadata")
    with (ROOT / meta["path"]).open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source)
        if set(reader.fieldnames or ()) != set(columns.split(",")):
            raise ValueError(f"Unexpected ESO footprint response for {filename}")
        rows = list(reader)
    if len(rows) >= 500 or len({r["dp_id"] for r in rows}) != len(rows):
        raise ValueError(f"Truncated or duplicated ESO footprint response for {filename}")
    return rows, dict(archive=meta, query=query)


def footprint(target):
    return f"1=INTERSECTS(s_region,POINT('ICRS',{target.ra.deg:.10f},{target.dec.deg:.10f}))"


def vista_day_inventory(cache, target, day):
    start = Time(day, scale="utc")
    stop = start + 1 * u.day
    params = "dp_id,obs_collection,instrument_name,dataproduct_type,dataproduct_subtype,t_min,t_max,em_min,em_max"
    query = (
        f"SELECT TOP 500 {params} FROM ivoa.ObsCore "
        f"WHERE t_max>={start.mjd:.8f} AND t_min<{stop.mjd:.8f} "
        f"AND {footprint(target)} ORDER BY t_min,dp_id"
    )
    rows, metadata = query_rows(cache, query, "eso_phase3_vista_residual_utc_day.csv", params)
    day_tile_links = {}
    for row in rows:
        if (
            row["dataproduct_type"] == "image"
            and row["dataproduct_subtype"] != "pawprint"
            and start.mjd <= float(row["t_min"]) <= float(row["t_max"]) < stop.mjd
        ):
            dp_id = row["dp_id"]
            link = save(
                cache,
                f"{DATALINK}?" + urlencode(dict(ID=dp_id)),
                f"{path_slug(dp_id)}_links.xml",
                "same_night_image_datalink",
            )
            day_tile_links[dp_id] = datalink_products(link)
    return dict(metadata, date_utc=day, rows=rows, same_night_derived_images=day_tile_links)


def inventory(cache, target):
    params = "dp_id,obs_id,t_min,t_max,t_exptime,em_min,em_max"
    start, stop = Time(INTERVAL, scale="utc").mjd
    query = (
        f"SELECT TOP 500 {params} FROM ivoa.ObsCore "
        "WHERE obs_collection='HAWKI' AND dataproduct_subtype='pawprint' "
        f"AND t_min>={start:.8f} AND t_min<{stop:.8f} "
        f"AND {footprint(target)} "
        "ORDER BY t_min,dp_id"
    )
    rows, metadata = query_rows(cache, query, "hawki_2010_2011_inventory.csv", params)
    if not rows:
        raise ValueError("Empty ESO HAWK-I observing-block inventory")
    ks = []
    for row in rows:
        if (
            not 1.95e-6 <= float(row["em_min"]) <= 2.02e-6
            or not 2.24e-6 <= float(row["em_max"]) <= 2.34e-6
        ):
            continue
        row["utc_start"], row["utc_end"] = Time(
            [float(row["t_min"]), float(row["t_max"])],
            format="mjd",
            scale="utc",
        ).isot.tolist()
        ks.append(row)
    return ks, dict(metadata, all_filter_rows=len(rows))


def obtain(cache, jobs):
    products = {}
    indexed = {(r["url"], r["path"]) for r in cache.records}
    with ThreadPoolExecutor(max_workers=6) as pool:
        for batch in batched(jobs.items(), 6):
            active = {}
            for key, (url, name, kind) in batch:
                cached = (url, f"data/raw/hawki_epochs/{name}") in indexed
                pending = (
                    None
                    if cached and (cache.raw / "hawki_epochs" / name).exists()
                    else pool.submit(fetch, url, None)
                )
                active[key] = url, name, kind, pending
            for key, (url, name, kind, pending) in active.items():
                try:
                    response = pending.result() if pending is not None else None
                    if response is not None and response.status_code == 204:
                        response.close()
                        products[key] = dict(status="no archive pixels", url=url)
                    else:
                        products[key] = dict(
                            status="downloaded", **save(cache, url, name, kind, response)
                        )
                except requests.RequestException as e:
                    products[key] = dict(
                        status="archive request failed", url=url, reason=type(e).__name__
                    )
            print(
                f"Retrieved {sum(r['status'] == 'downloaded' for r in products.values())} "
                f"of {len(products)} checked HAWK-I products",
                flush=True,
            )
    return products


def main():
    source = json.loads(SOURCE.read_text(encoding="utf-8"))
    sky = SkyCoord(*source["position_icrs_deg"], unit="deg")
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    rows, metadata = inventory(cache, sky)
    same_date = vista_day_inventory(cache, sky, source["peak_controls"]["strongest_date_utc"])
    jobs = {
        r["dp_id"]: (
            f"{DATALINK}?" + urlencode(dict(ID=r["dp_id"])),
            f"{path_slug(r['dp_id'])}_links.xml",
            "archive_datalink",
        )
        for r in rows
    }
    dl = obtain(cache, jobs)
    inputs = {key: datalink_products(row) for key, row in dl.items() if row.get("path")}
    cutouts = {}
    for key in (r["dp_id"] for r in rows):
        cutouts[key, "science"] = (
            cutout_url(key, sky, RADIUS),
            f"{path_slug(key)}_science.fits",
            "science_cutout",
        )
        entry = inputs.get(key, {}).get("auxiliaries", {}).get("weight")
        if entry:
            cutouts[key, "weight"] = (
                cutout_url(entry["id"], sky, RADIUS),
                f"{path_slug(entry['id'])}_weight.fits",
                "confidence_cutout",
            )
    pixels = obtain(cache, cutouts)
    output = [
        dict(
            metadata=r,
            datalink=inputs.get(r["dp_id"]),
            science=pixels.get((r["dp_id"], "science")),
            confidence=pixels.get((r["dp_id"], "weight")),
        )
        for r in rows
    ]
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            source_sha256=text_digest(SOURCE),
            target_icrs_deg=source["position_icrs_deg"],
            interval_utc=INTERVAL,
            inventory=metadata,
            eso_phase3_on_vista_utc_date=same_date,
            science_cutout_radius_deg=RADIUS,
            products=output,
        ),
    )


if __name__ == "__main__":
    main()
