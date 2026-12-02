"""Pin public SPHEREx Level 2 cutouts covering JADES 103607."""

import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched
from pathlib import PurePosixPath
from urllib.parse import urlencode

import pandas as pd
import requests
from astropy.time import Time
from check_jades_103607_einstein_probe import POSITION
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_spherex_products"
IRSA = "https://irsa.ipac.caltech.edu"
STORAGE_MIB = 36_500
SIDE_DEG = .065
REQUEST_WORKERS = 6
EVENT_WINDOW = ("2026-10-01", "2026-11-30")


def survey_table(cache, ra, dec):
    adql = (
        "SELECT a.uri,p.time_bounds_lower,p.time_bounds_upper,p.energy_bandpassname "
        "FROM spherex.artifact a JOIN spherex.plane p ON a.planeid=p.planeid "
        f"WHERE CONTAINS(POINT('ICRS',{ra},{dec}),p.poly)=1"
    )
    args = urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql))
    url = f"{IRSA}/TAP/sync?{args}"
    path = cache.fetch(url, "spherex/jades103607_covering_planes.csv", survey="SPHEREx",
                       version="IRSA live DR1 and QR3", kind="exposure_inventory")
    rows = pd.read_csv(path).sort_values(["time_bounds_lower", "uri"])
    if rows["uri"].duplicated().any() or not rows["uri"].str.match(
        r"^ibe/data/spherex/(dr1|qr3)/level2/.*\.fits$"
    ).all():
        raise ValueError("Unexpected or duplicate artifact in the SPHEREx spectral-image query")
    return rows, receipt(path, url)


def read_response(url):
    try:
        response = requests.get(url, timeout=(20, 65))
        response.raise_for_status()
        if not response.content.startswith(b"SIMPLE  "):
            return None, "response is not a FITS file"
    except requests.RequestException as exc:
        status = exc.response.status_code if exc.response is not None else None
        return None, f"HTTP {status}" if status is not None else type(exc).__name__
    return response, None


def download_rows(cache, table, position, save):
    args = urlencode(dict(center=f"{position[0]},{position[1]}d", size=SIDE_DEG))
    products = []
    data = []
    for row in table.itertuples(index=False):
        artifact = PurePosixPath(row.uri)
        release = artifact.parts[3]
        relative = f"spherex/{release}/{artifact.name}"
        url = f"{IRSA}/{artifact}?{args}"
        lo, hi = float(row.time_bounds_lower), float(row.time_bounds_upper)
        data.append(dict(
            release=release, uri=str(artifact), detector=row.energy_bandpassname,
            mjd=[lo, hi], utc=Time([lo, hi], format="mjd", scale="utc").isot.tolist(),
            url=url, relative=relative,
        ))
    cached = {(entry["url"], entry["path"]) for entry in cache.records}
    with ThreadPoolExecutor(max_workers=REQUEST_WORKERS) as pool:
        for batch in batched(data, 2*REQUEST_WORKERS):
            requests_by_url = {
                row["url"]: pool.submit(read_response, row["url"])
                for row in batch
                if (row["url"], f"data/raw/{row['relative']}") not in cached
                or not (cache.raw / row["relative"]).is_file()
            }
            for row in batch:
                flight = requests_by_url.get(row["url"])
                response, error = flight.result() if flight is not None else (None, None)
                if error is not None:
                    products.append(dict(row, status="unavailable", reason=error, product=None))
                    continue
                path = cache.fetch(
                    row["url"], row["relative"], survey="SPHEREx", version=row["release"],
                    kind="public_target_spectral_image_cutout", response=response,
                )
                products.append(dict(row, status="available", product=receipt(path, row["url"])))
            print(f"{len(products)} / {len(data)} cutouts checked "
                  f"({sum(p['status']=='available' for p in products)} saved)", flush=True)
            save(products)
    return products


def main():
    position = json.loads(POSITION.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    table, product = survey_table(cache, *position)

    def save(products):
        start, end = Time(EVENT_WINDOW, scale="utc").mjd
        write_json(OUT / f"{TAG}.json", dict(
            executed_utc=utcnow(), icrs_deg=position, position_sha256=text_digest(POSITION),
            script_sha256=text_digest(__file__), geometry_inventory=product,
            cutout_size_deg=SIDE_DEG, raw_storage_cap_mib=STORAGE_MIB,
            event_window_utc_inclusive_start_exclusive_stop=EVENT_WINDOW,
            event_window_matching_planes=int(
                ((table["time_bounds_upper"] >= start) & (table["time_bounds_lower"] < end)).sum()
            ),
            inventory_planes=len(table), products=products,
        ))

    download_rows(cache, table, position, save)


if __name__ == "__main__":
    main()
