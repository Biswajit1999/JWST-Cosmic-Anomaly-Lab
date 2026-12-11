"""Inventory and retrieve Harvard DASCH plate cutouts for JADES 103607."""

import csv
import json
from base64 import b64decode
from collections import Counter
from gzip import decompress
from io import BytesIO
from urllib.parse import urlencode

import requests
from astropy.io import fits
from check_jades_103607_susi import GAIA
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

API = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"
TAG = "module_b_001_dasch_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
GAIA_FIELDS = (
    "source_id", "ra", "dec", "ref_epoch", "pmra", "pmdec", "phot_g_mean_mag",
    "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_bp_mean_flux_over_error", "ruwe",
)
MIN_EDGE_CM = 1.5


def exposure_table(cache, position):
    url = API + "queryexps"
    payload = dict(zip(("ra_deg", "dec_deg"), position, strict=True))
    path = cache.fetch(url, f"metadata/{TAG}_exposures.json", survey="Harvard DASCH",
                       version="DR7 queryexps", kind="archive_exposures", json_payload=payload)
    response = json.loads(path.read_text(encoding="utf-8"))
    rows = csv.DictReader(response)
    required = {"series", "platenum", "solnum", "mosdate", "expdate", "edgedist", "exptime",
                "limMagApass", "limMagAtlas", "nSolutionsApass"}
    if not required <= set(rows.fieldnames or ()):
        raise ValueError("Unexpected DASCH exposure catalogue columns")
    exposures = []
    for row in rows:
        exposures.append(dict(
            plate_id=f"{row['series']}{int(row['platenum']):05d}",
            solution=int(row["solnum"]) if row["solnum"] else None,
            mosaic_date=row["mosdate"] or None, exposure_utc=row["expdate"] or None,
            edge_distance_cm=float(row["edgedist"]) if row["edgedist"] else None,
            exposure_minutes=float(row["exptime"]) if row["exptime"] else None,
            local_limit_apass_b=float(row["limMagApass"]) if row["limMagApass"] else None,
            local_limit_atlas=float(row["limMagAtlas"]) if row["limMagAtlas"] else None,
        ))
    return exposures, receipt(path, url)


def select(exposures):
    images = [row for row in exposures if row["solution"] is not None and row["solution"] >= 0
              and row["mosaic_date"]]
    dated = [row for row in images if row["exposure_utc"]]
    eligible = [row for row in dated if (row["edge_distance_cm"] or 0) >= MIN_EDGE_CM
                and (row["exposure_minutes"] or 0) >= 5]
    ordered = sorted(eligible, key=lambda row: (row["exposure_utc"], row["plate_id"], row["solution"]))
    selected = {row["plate_id"]: dict(row, selection="one of the three earliest eligible exposures")
                for row in ordered[:3]}
    for decade in sorted({row["exposure_utc"][:3] for row in eligible}):
        group = [row for row in eligible if row["exposure_utc"].startswith(decade)]
        calibrated = [row for row in group if row["local_limit_apass_b"] is not None]
        if calibrated:
            deepest = max(calibrated, key=lambda row: row["local_limit_apass_b"])
            reason = "deepest APASS-B metadata in decade"
        else:
            deepest = max(group, key=lambda row: row["exposure_minutes"])
            reason = "longest exposure in decade without APASS-B limits"
        selected.setdefault(deepest["plate_id"], dict(deepest, selection=reason))
    atlas = [row for row in eligible if row["local_limit_atlas"] is not None]
    if atlas:
        deepest = max(atlas, key=lambda row: row["local_limit_atlas"])
        selected.setdefault(deepest["plate_id"], dict(deepest, selection="deepest ATLAS metadata overall"))
    decades = Counter(row["exposure_utc"][:3] + "0s" for row in dated)
    ledger = dict(returned_exposures=len(exposures), distinct_plates=len({r["plate_id"] for r in exposures}),
                  with_imaging=len(images), with_dates_and_imaging=len(dated),
                  dated_imaging_by_decade=dict(sorted(decades.items())),
                  dated_imaging_range=[min(r["exposure_utc"] for r in dated),
                                       max(r["exposure_utc"] for r in dated)],
                  calibration_limits_apass_b=sum(r["local_limit_apass_b"] is not None for r in dated),
                  eligible_exposures=len(eligible), minimum_edge_cm=MIN_EDGE_CM, minimum_exposure_minutes=5)
    return sorted(selected.values(), key=lambda row: row["exposure_utc"]), ledger


def gaia_catalogue(cache, position):
    ra, dec = position
    query = (
        f"SELECT TOP 8000 {','.join(GAIA_FIELDS)} FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.28)) "
        "AND phot_g_mean_mag<21 ORDER BY source_id"
    )
    url = GAIA + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    path = cache.fetch(url, f"metadata/{TAG}_gaia.csv", survey="ESA Gaia",
                       version="DR3", kind="astrometric_and_photometric_reference")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        tab = csv.DictReader(handle)
        if set(tab.fieldnames or ()) != set(GAIA_FIELDS) or not 0 < sum(1 for _ in tab) < 8000:
            raise ValueError("Empty, unexpected or truncated Gaia DR3 catalogue")
    return receipt(path, url)


def cutout_bytes(path):
    return decompress(b64decode(json.loads(path.read_text(encoding="utf-8")), validate=True))


def download_cutout(cache, row, position):
    url = API + "cutout"
    plate, solution = row["plate_id"], row["solution"]
    payload = dict(plate_id=plate, solution_number=solution,
                   center_ra_deg=position[0], center_dec_deg=position[1])
    path = cache.fetch(url, f"dasch/{TAG}_{plate}_{solution}.json", survey="Harvard DASCH",
                       version="DR7 cutout", kind="observed_fits_b64_gzip", json_payload=payload)
    with fits.open(BytesIO(cutout_bytes(path))) as hdus:
        if hdus[0].shape != (835, 835) or hdus[0].header.get("CTYPE1") != "RA---TAN":
            raise ValueError("Unexpected DASCH cutout geometry")
    return dict(request=payload, receipt=receipt(path, url))


def main():
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    exposures, exposure_receipt = exposure_table(cache, position)
    rows, ledger = select(exposures)
    print(ledger, flush=True)
    print([(r["plate_id"], r["exposure_utc"][:10], r["local_limit_apass_b"]) for r in rows], flush=True)
    catalogue = gaia_catalogue(cache, position)
    for row in rows:
        try:
            row["cutout"] = download_cutout(cache, row, position)
            row["status"] = "retrieved"
        except (requests.RequestException, OSError, ValueError) as error:
            row.update(status="unmeasured", error=str(error))
        print(row["plate_id"], row["exposure_utc"], row["status"], flush=True)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_icrs_deg=position,
        position_source_sha256=text_digest(SOURCE), exposure_catalogue=exposure_receipt,
        gaia_catalogue=catalogue, coverage=ledger, cutout_attempts=rows,
        scope="The three earliest eligible exposures, one candidate per decade ranked by the "
        "published local APASS-B limit where available, and the deepest ATLAS candidate overall. "
        "A date, plate solution, at least five minutes "
        "exposure and a minimum physical edge margin of 1.5 cm are required. Multiple solutions "
        "of the same plate are not counted twice in the cutout sample. The inventory and archive "
        "limiting magnitudes do not establish a target measurement.",
    ))


if __name__ == "__main__":
    main()
