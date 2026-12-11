"""Retrieve Fermi LAT survey photons, spacecraft records and calibration."""

import json
import re

from astropy.io import fits
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_fermi_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
QUERY = "https://fermi.gsfc.nasa.gov/cgi-bin/ssc/LAT/LATDataQuery.cgi"
CALDB = ("https://raw.githubusercontent.com/fermi-lat/irfs/ca305e8e4b4c4506c4585a3f6605c69da8c7954b/"
         "caldb/CALDB/data/glast/lat/bcf/")
WINDOWS = {
    "oct": ("2026-10-08", "2026-10-12"),
    "nov": ("2026-11-23", "2026-11-27"),
}
RESULT_LINK = re.compile(
    r'https://fermi\.gsfc\.nasa\.gov/cgi-bin/ssc/LAT/QueryResults\.cgi\?id=(L\d+F\d+F\d+)'
)


def query_window(cache, position, name, bounds):
    first, last = bounds
    payload = dict(shapefield="8", coordsystem="J2000",
                   coordfield=f"{position[0]:.10f},{position[1]:.10f}", destination="query",
                   timefield=f"{first} 00:00:00,{last} 00:00:00", timetype="Gregorian",
                   energyfield="1000,100000", photonOrExtendedOrNone="Photon", spacecraft="on")
    prefix = f"module_b_001_fermi_{name}"
    submitted = cache.fetch(
        QUERY, f"metadata/{prefix}_submission.html", survey="NASA Fermi LAT",
        version="FSSC sky and time data query", kind="archive_job_receipt", form_payload=payload,
    )
    match = RESULT_LINK.search(submitted.read_text(encoding="utf-8"))
    if match is None:
        raise ValueError("The FSSC submission did not return a query ID")
    url, query_id = match[0], match[1]
    result = cache.fetch(url, f"metadata/{prefix}_{query_id}_result.html",
                         survey="NASA Fermi LAT", version="FSSC completed query",
                         kind="archive_product_listing")
    listing = result.read_text(encoding="utf-8")
    products = {}
    for suffix, hdu in (("PH00", "EVENTS"), ("SC00", "SC_DATA")):
        filename = f"{query_id}_{suffix}.fits"
        product_url = f"https://fermi.gsfc.nasa.gov/FTP/fermi/data/lat/queries/{filename}"
        if product_url not in listing:
            raise ValueError(f"The FSSC result has not published {suffix}")
        path = cache.fetch(product_url, f"fermi/{filename}", survey="NASA Fermi LAT",
                           version="FSSC query", kind="observed_fermi_fits")
        with fits.open(path) as hdus:
            count = len(hdus[hdu].data)
        products[hdu] = dict(record=receipt(path, product_url), rows=count)
        print(name, hdu, count, flush=True)
    return dict(bounds_utc=list(bounds), query_parameters=payload, submitted=receipt(submitted, QUERY),
                result_page=receipt(result, url), products=products)


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    windows = {name: query_window(cache, position, name, bounds) for name, bounds in WINDOWS.items()}
    calibration = {}
    for role, directory, filename in (
        ("effective_area", "ea", "aeff_P8R3_SOURCE_V3_FB.fits"),
        ("psf", "psf", "psf_P8R3_SOURCE_V3_FB.fits"),
    ):
        url = CALDB + directory + "/" + filename
        path = cache.fetch(url, f"fermi/{filename}", survey="NASA Fermi LAT",
                           version="P8R3_SOURCE_V3", kind="instrument_response_fits")
        calibration[role] = receipt(path, url)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_source_sha256=text_digest(SOURCE), position_icrs_deg=position,
        selections=windows, calibration=calibration,
    ))


if __name__ == "__main__":
    main()
