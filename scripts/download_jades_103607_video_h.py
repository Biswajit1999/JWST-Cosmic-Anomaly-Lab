"""Download the VIDEO H-band science and confidence cutouts at JADES 103607."""

import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.parse import urlencode

import requests
from astropy.coordinates import SkyCoord
from check_jades_103607_vista_video import SODA
from check_jades_103607_vista_video import TAG as INVENTORY_TAG
from download_jades_103607_muse_eso import DATALINK, path_slug
from download_jades_103607_omegacam import cutout_url, datalink_products, fetch
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_video_h_products"
INVENTORY = OUT / f"{INVENTORY_TAG}.json"
RADIUS_DEG = .010


def archive_job(url, name):
    return url, f"cross_detector/vista_video/{name}"


def download(cache, jobs):
    indexed = {(row["url"], row["path"]) for row in cache.records}
    records = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        pending = {}
        for key, (url, path) in jobs.items():
            if (url, f"data/raw/{path}") in indexed and (cache.raw/path).is_file():
                records[key] = dict(receipt(cache.raw/path, url), status="downloaded")
            else:
                pending[pool.submit(fetch, url, None)] = key, url, path
        for flight in as_completed(pending):
            key, url, path = pending[flight]
            try:
                response = flight.result()
                if response.status_code == 204:
                    records[key] = dict(url=url, status="no cutout returned", http_status=204)
                else:
                    cached = cache.fetch(url, path, survey="ESO VISTA VIDEO", version="DR5 H-band pawprint",
                                         kind="observed_cutout_or_datalink_metadata", response=response)
                    records[key] = dict(receipt(cached, url), status="downloaded")
            except requests.RequestException as error:
                status = error.response.status_code if error.response is not None else None
                records[key] = dict(url=url, status="request failed", http_status=status, error=type(error).__name__)
            print(f"{len(records)} of {len(jobs)} checked: {key} {records[key]['status']}", flush=True)
    return records


def main():
    inventory = json.loads(INVENTORY.read_text(encoding="utf-8"))
    target = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    rows = [row for row in inventory["observations"] if row["band"] == "H"]
    cache = DownloadCache(ROOT, 42_000*1024**2)
    jobs = {}
    for row in rows:
        key = row["product_id"]
        args = urlencode(dict(ID=key))
        jobs[key+":datalink"] = archive_job(f"{DATALINK}?{args}", f"{path_slug(key)}_datalink.xml")
        # Reuse the SODA query precision and file names of the initial VISTA pilot.
        params = urlencode(dict(ID=f"ivo://eso.org/ID?{key}",
                                CIRCLE=f"{target.ra.deg:.10f} {target.dec.deg:.10f} {RADIUS_DEG:.3f}"))
        jobs[key+":science"] = archive_job(f"{SODA}?{params}", f"{path_slug(key)}_cutout.fits")
    first = download(cache, jobs)
    links = {}
    for row in rows:
        key = row["product_id"]
        result = first[key+":datalink"]
        links[key] = datalink_products(result) if "path" in result else dict(datalink=result, auxiliaries={}, progenitors=[])
    quality = {
        key: archive_job(cutout_url(link["auxiliaries"]["weight"]["id"], target, RADIUS_DEG),
                         f"{path_slug(link['auxiliaries']['weight']['id'])}_confidence.fits")
        for key, link in links.items()
        if "weight" in link["auxiliaries"] and "path" in first[key+":science"]
    }
    confidence = download(cache, quality)
    products = []
    for row in rows:
        key = row["product_id"]
        products.append(dict(row, science=first[key+":science"], links=links[key], confidence=confidence.get(key)))
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), inventory_sha256=text_digest(INVENTORY),
        position_icrs_deg=inventory["position_icrs_deg"], products=products,
        requested_cutout_radius_deg=RADIUS_DEG,
    ))


if __name__ == "__main__":
    main()
