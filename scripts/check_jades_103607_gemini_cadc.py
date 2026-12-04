"""Check public Gemini metadata at JADES 103607 through CADC ObsCore."""

import json
from concurrent.futures import ThreadPoolExecutor
from math import cos, radians
from urllib.parse import urlencode
from xml.etree import ElementTree

import requests
from astropy.table import Table
from astropy.time import Time
from download_jades_103607_vlt_nir import STORAGE_MIB
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_gemini_cadc_coverage"
SOURCE = OUT / "module_b_001_native_november_fade.json"
TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
WINDOWS = {
    "isaac_season": ("2002-09-15", "2002-12-27"),
    "jwst_event": ("2026-10-01", "2026-12-01"),
}
COLLECTION = "FROM ivoa.ObsCore WHERE obs_collection='GEMINI'"
FIELDS = (
    "obs_id,instrument_name,dataproduct_type,calib_level,t_min,t_max,"
    "s_ra,s_dec,s_region,obs_publisher_did"
)


def queries(ra, dec):
    point = f"POINT('ICRS',{ra},{dec})"
    half_dec = 10 / 60
    half_ra = half_dec / cos(radians(abs(dec) + half_dec))
    predicates = {
        "position": f"INTERSECTS(s_region,{point})=1",
        "nearby_centers": (
            f"s_ra BETWEEN {ra - half_ra} AND {ra + half_ra} "
            f"AND s_dec BETWEEN {dec - half_dec} AND {dec + half_dec} "
            f"AND CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{ra},{dec},0.166666666667))=1"
        ),
    }
    result = {}
    for label, window in WINDOWS.items():
        low, high = Time(list(window), scale="utc").mjd
        temporal = f"t_min<{high} AND (t_min>={low} OR t_max>={low})"
        for kind, expression in predicates.items():
            result[f"{label}_{kind}"] = (
                f"SELECT TOP 500 {FIELDS} {COLLECTION} AND {temporal} AND {expression}"
            )
    result["archive_control"] = (
        "SELECT TOP 4 obs_id,instrument_name,t_min,t_max "
        f"{COLLECTION} AND t_min>={Time(WINDOWS['jwst_event'][0]).mjd} ORDER BY t_min DESC"
    )
    return result


def retrieve(label, query, cache, pool):
    url = TAP + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=query))
    filename = f"metadata/{TAG}_{label}.vot"
    cached = (cache.raw / filename).is_file() and any(
        row["url"] == url and row["path"] == f"data/raw/{filename}" for row in cache.records
    )
    response = None if cached else pool.submit(requests.get, url, timeout=(12, 65), stream=True)
    return label, query, url, filename, response


def read_result(path, label):
    root = ElementTree.parse(path).getroot()
    status = [
        node.get("value")
        for node in root.findall(".//{*}INFO")
        if node.get("name") == "QUERY_STATUS"
    ]
    if status != ["OK"]:
        raise ValueError(f"Incomplete or unsuccessful CADC query {label}: {status}")
    table = Table.read(path, format="votable", use_names_over_ids=True)
    expected = set(FIELDS.split(","))
    if label == "archive_control":
        expected = {"obs_id", "instrument_name", "t_min", "t_max"}
    if not expected <= set(table.colnames) or len(table) >= 500:
        raise ValueError(f"Unexpected CADC schema or row limit for {label}: {table.colnames}")
    return json.loads(table.to_pandas().to_json(orient="records"))


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    summary = {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        pending = [retrieve(label, q, cache, pool) for label, q in queries(*position).items()]
        for label, query, url, filename, response in pending:
            try:
                path = cache.fetch(
                    url,
                    filename,
                    survey="CADC GEMINI",
                    version="ObsCore public metadata",
                    kind="archive_coverage_query",
                    response=response.result() if response else None,
                )
            except requests.RequestException as error:
                summary[label] = dict(query=query, status=type(error).__name__, records=None)
                print(label, type(error).__name__, flush=True)
                continue
            records = read_result(path, label)
            summary[label] = dict(
                query=query, receipt=receipt(path, url), status="measured metadata", records=records
            )
            print(label, len(records), flush=True)
    control = summary["archive_control"]["records"]
    if not control:
        raise ValueError("CADC did not return any recent Gemini products for the archive control")
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(__file__),
            source_sha256=text_digest(SOURCE),
            position_icrs_deg=position,
            window_start_end_exclusive_utc=WINDOWS,
            archive_control_latest_utc=Time(control[0]["t_min"], format="mjd", scale="utc").isot,
            results=summary,
            scope="CADC public Gemini metadata only. Position uses published footprints. "
            "A center within ten arcminutes does not imply local detector coverage. "
            "The recent archive control establishes ingestion of some Gemini products, "
            "with separate completeness and release timing for each program. No pixel sensitivity was measured.",
        ),
    )


if __name__ == "__main__":
    main()
