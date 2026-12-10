"""Retrieve SUSI2 detector calibration frames and Pan-STARRS reference photometry."""

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode

from astropy.time import Time
from check_jades_103607_susi import DATE, FIELD
from check_jades_103607_susi import TAG as GEOMETRY
from download_jades_103607_sofi import PORTAL, cached_fetch, path_slug, tap_url
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from measure_jades_103607_lco import PS1, PS1_COLS

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_susi_red_1998_calibration"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HLF = "J/ApJS/244/16/catv21"


def inputs(cache):
    day = Time(DATE, scale="utc").mjd
    fields = "dp_id,instrument,filter_path,mjd_obs,exposure,prog_id,dp_tech,dp_type,target"
    criterion = (
        f"instrument='SUSI/1.47' AND dp_cat='CALIB' AND prog_id='60.A-9005(A)' "
        f"AND mjd_obs>={day - 1} AND mjd_obs<{day + 1}"
    )
    query = (
        f"SELECT TOP 300 {fields} FROM dbo.raw WHERE {criterion} AND "
        "(dp_type='BIAS' OR (dp_type='SKYFLAT' AND filter_path='WB655#825')) "
        "ORDER BY mjd_obs,dp_id"
    )
    url = tap_url(query)
    p = cache.fetch(url, f"metadata/{TAG}_eso.csv", survey="ESO", version="public TAP",
                    kind="detector_calibration_metadata")
    with p.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream)
        if table.fieldnames != fields.split(","):
            raise ValueError("Unexpected detector calibration listing")
        rows = list(table)
    if not rows or len(rows) >= 300 or len({row["dp_id"] for row in rows}) != len(rows):
        raise ValueError("Empty, duplicate or truncated detector calibration listing")
    twilight = [r for r in rows if r["dp_type"] == "SKYFLAT" and float(r["mjd_obs"]) < day]
    bias = [r for r in rows if r["dp_type"] == "BIAS"]
    preceding = [r for r in bias if float(r["mjd_obs"]) < day][-5:]
    following = [r for r in bias if float(r["mjd_obs"]) > day + .36][:5]
    if len(twilight) < 3 or min(len(preceding), len(following)) < 3:
        raise ValueError("Too few twilight flats or bracketing bias frames")
    params = {
        "ra": FIELD[0], "dec": FIELD[1], "radius": .09, "nDetections.gte": 3,
        "columns": f"[{','.join((*PS1_COLS, 'iMeanPSFMagErr', 'epochMean'))}]", "pagesize": 5000,
    }
    ps1_url = PS1 + "?" + urlencode(params)
    ps1 = cache.fetch(ps1_url, f"metadata/{TAG}_ps1.csv", survey="STScI MAST / Pan-STARRS1",
                      version="PS1 DR2 mean photometry", kind="reference_star_catalogue")
    geo = json.loads((OUT / f"{GEOMETRY}.json").read_text(encoding="utf-8"))
    ra, dec = geo["position_icrs_deg"]
    hlf_query = {
        "-source": HLF, "-c": f"{ra} {dec}", "-c.rs": 10, "-out.max": 100, "-sort": "_r",
        "-oc.form": "d", "-out.add": "_r,_RAJ2000,_DEJ2000",
        "-out": "Seq,RAGdeg,DEGdeg,F606W,e_F606W,F775W,e_F775W,F814W,e_F814W,Flag,Use1",
    }
    hlf_url = VIZIER + "?" + urlencode(hlf_query)
    hlf = cache.fetch(hlf_url, f"metadata/{TAG}_hlf_gaia.tsv", survey="CDS / HST Hubble Legacy Fields",
                      version="HLF GOODS-S v2.1", kind="optical_scene_catalogue")
    return dict(eso=receipt(p, url), ps1=receipt(ps1, ps1_url), hlf=receipt(hlf, hlf_url)), {
        "flat": twilight, "bias_before": preceding, "bias_after": following,
    }


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    query_receipts, selection = inputs(cache)
    work = [
        (r["dp_id"], PORTAL + r["dp_id"], f"susi1998/{path_slug(r['dp_id'])}.fits",
         "raw_susi_detector_calibration")
        for rows in selection.values() for r in rows
    ]
    with ThreadPoolExecutor(max_workers=5) as pool:
        products = cached_fetch(cache, pool, work)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), query_receipts=query_receipts,
        groups={key: [dict(metadata=r, archive=products[r["dp_id"]]) for r in rows]
                for key, rows in selection.items()},
    ))


if __name__ == "__main__":
    main()
