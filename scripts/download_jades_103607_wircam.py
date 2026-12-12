"""Inventory CFHT WIRCam observations and retrieve selected calibrated cutouts."""

import json
import re
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from urllib.parse import urlencode, urlsplit
from xml.etree import ElementTree

import numpy as np
import requests
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from check_jades_103607_gemini_cadc import TAP
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_wircam_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
ORIGIN = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca"
SODA = ORIGIN + "/caom2ops/sync"
CIRCLE_DEG = .011
N_PER_NIGHT = 12
WINDOW = ("2026-10-01", "2026-12-01")
PAST_EVENT = "2011-02-06"
BANDS_UM = {"J": (1.17, 1.34), "H": (1.48, 1.78),
            "Ks": (1.98, 2.32), "H2": (2.11, 2.15)}


def tap_url(query):
    return TAP + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=query))


def transfer(url, expect_fits):
    for _ in range(2):
        try:
            response = requests.get(url, timeout=(10, 45))
            if response.status_code == 404:
                return None, "HTTP 404"
            response.raise_for_status()
            if expect_fits and not response.content.startswith(b"SIMPLE  ="):
                return None, "archive did not return FITS"
            # CADC serves cutouts through temporary grants in the redirected path.
            # The stable archive request is sufficient to reproduce this cutout.
            if expect_fits:
                if urlsplit(response.url).scheme != "https":
                    return None, "unexpected FITS transport"
                response.url = url
            return response, None
        except requests.RequestException as error:
            failure = type(error).__name__
    return None, failure


def fetch(cache, url, name, version, kind, response=None):
    path = cache.fetch(url, name, survey="CADC CFHT WIRCam", version=version,
                       kind=kind, response=response)
    return path, receipt(path, url)


def read_tap(cache, label, query):
    url = tap_url(query)
    name = f"metadata/{TAG}_{label}.vot"
    path, source = fetch(cache, url, name, "CADC ObsCore", "archive_coverage_query")
    status = [node.get("value") for node in ElementTree.parse(path).findall(".//{*}INFO")
              if node.get("name") == "QUERY_STATUS"]
    if status != ["OK"]:
        raise ValueError(f"Unexpected CADC status for {label}: {status}")
    return Table.read(path, format="votable", use_names_over_ids=True), source


def rows_for_json(table):
    return json.loads(table.to_pandas().to_json(orient="records", double_precision=15))


def choose_nights(history):
    product = np.array([v.split("/")[-1] for v in history["obs_publisher_did"]])
    if len(history) >= 16000 or len(set(product)) != len(history):
        raise ValueError("Incomplete or duplicate CADC product inventory")
    date = np.array([v[:10] for v in Time(history["t_min"], format="mjd", scale="utc").isot])
    plans = []
    bands = {}
    for band, (a, b) in BANDS_UM.items():
        lower, upper = history["em_min"] * 1e6, history["em_max"] * 1e6
        within = (np.abs(lower-a) < .008) & (np.abs(upper-b) < .012)
        if not within.any():
            raise ValueError(f"No archive entries for expected WIRCam band {band}")
        p = within & np.char.endswith(product, "p")
        dated, count = np.unique(date[p], return_counts=True)
        by_date = dict(zip(dated.tolist(), count.tolist(), strict=True))
        bands[band] = dict(detrended_unique=int(np.count_nonzero(within & np.char.endswith(product, "s"))),
                           sky_subtracted_unique=int(np.count_nonzero(p)), sky_subtracted_utc_nights=by_date)
        if band == "H":
            nights = dated
        elif band == "J":
            nights = [max((d for d in dated if d.startswith(year)), key=by_date.get)
                      for year in ("2008", "2013")]
        elif band == "Ks":
            nights = [max(d for d in dated if d < PAST_EVENT), min(d for d in dated if d > PAST_EVENT)]
        else:
            nights = []
        for night in nights:
            ids = product[p & (date == night)]
            selected = np.linspace(0, len(ids)-1, min(N_PER_NIGHT, len(ids)), dtype=int)
            plans.extend(dict(band=band, date=str(night), product=str(ids[i])) for i in selected)
    if sum(item["sky_subtracted_unique"] for item in bands.values()) != np.char.endswith(product, "p").sum():
        raise ValueError("Unexpected filter in sky-subtracted WIRCam coverage")
    return bands, plans


def pull_cutouts(cache, plans, position):
    pending = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for row in plans:
            artifact = row["artifact"]
            url = SODA + "?" + urlencode(dict(ID=artifact, CIRCLE=f"{position[0]} {position[1]} {CIRCLE_DEG}"))
            name = f"cross_detector/wircam/{artifact.split('/')[-1].removesuffix('.fz')}"
            cached = (cache.raw / name).is_file() and any(
                r["url"] == url and r["path"] == f"data/raw/{name}" for r in cache.records
            )
            future = None if cached else pool.submit(transfer, url, True)
            pending.append((row, url, name, future))
        for row, url, name, future in pending:
            response, problem = (None, None) if future is None else future.result()
            if problem is not None:
                row.update(status=problem, receipt=None)
                print(row["product"], problem, flush=True)
                continue
            if response is not None:
                with fits.open(BytesIO(response.content)) as hdus:
                    if not any(h.data is not None and h.data.ndim in (2, 3) for h in hdus):
                        row.update(status="no image in response", receipt=None)
                        continue
            _, source = fetch(cache, url, name, row["version"], "observed_image_cutout", response)
            row.update(status="retrieved", receipt=source)
            print(row["product"], "retrieved", flush=True)


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    where = f"INTERSECTS(s_region,POINT('ICRS',{position[0]},{position[1]}))=1"
    fields = "obs_id,obs_publisher_did,t_min,t_max,em_min,em_max,calib_level"
    cfht = "obs_collection='CFHT' AND instrument_name='WIRCam'"
    low, high = Time(WINDOW, scale="utc").mjd
    queries = {
        "history": f"SELECT TOP 16000 {fields} FROM ivoa.ObsCore WHERE {cfht} AND calib_level=2 "
                   f"AND t_min IS NOT NULL AND {where} ORDER BY t_min,obs_id",
        "recent": f"SELECT TOP 300 {fields} FROM ivoa.ObsCore WHERE {cfht} AND {where} "
                  f"AND t_min<{high} AND (t_min>={low} OR t_max>={low})",
        "stacks": f"SELECT TOP 50 {fields} FROM ivoa.ObsCore WHERE obs_collection='CFHTWIRWOLF' AND {where}",
        "archive_control": f"SELECT TOP 3 obs_id,t_min FROM ivoa.ObsCore WHERE {cfht} "
                           f"AND t_min BETWEEN {low} AND {high} ORDER BY t_min DESC",
    }
    tables, sources = {}, {}
    for label, query in queries.items():
        tables[label], sources[label] = read_tap(cache, label, query)
        print(label, len(tables[label]), flush=True)
    bands, plans = choose_nights(tables["history"])
    for row in plans:
        if re.fullmatch(r"\d+p", row["product"]) is None:
            raise ValueError("Unexpected CFHT calibrated product ID")
        row.update(artifact=f"cadc:CFHT/{row['product']}.fits.fz",
                   version="CFHT WIRCam Iiwi calibrated sky-subtracted exposure")
    stack = "GW001.053.129-27.633.H"
    if not any(str(i).endswith("/" + stack) for i in tables["stacks"]["obs_publisher_did"]):
        raise ValueError("Published WIRWolf H mosaic is missing from the footprint query")
    plans.insert(0, dict(band="H", date=None, product=stack,
                         artifact=f"cadc:CFHTSG/{stack}.fits", version="CADC WIRWolf H stack"))
    pull_cutouts(cache, plans, position)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_icrs_deg=position,
        position_sha256=text_digest(SOURCE), coverage_queries=queries, coverage_receipts=sources,
        calibrated_product_rows=len(tables["history"]),
        distinct_exposures=len(set(tables["history"]["obs_id"])), band_inventory=bands,
        event_window_utc=WINDOW, event_footprint_rows=rows_for_json(tables["recent"]),
        contemporary_archive_control_rows=rows_for_json(tables["archive_control"]),
        stacked_release_rows=rows_for_json(tables["stacks"]), cutout_radius_deg=CIRCLE_DEG,
        selection_max_exposures_per_night=N_PER_NIGHT, selected_products=plans,
    ))


if __name__ == "__main__":
    main()
