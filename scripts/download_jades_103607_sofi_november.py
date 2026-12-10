"""Retrieve both November 1998 ESO/SOFI sequences with their sky-donor frames."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode

import astropy.units as u
from astropy.coordinates import SkyCoord
from download_jades_103607_sofi import PORTAL, REFERENCE_IDS, SODA, cached_fetch, path_slug
from download_jades_103607_sofi import TAG as EARLIER_INVENTORY
from download_jwst_cross_detector import OUT, ROOT
from measure_jwst_epoch_candidate import verified_path

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_sofi_november_products"
STORAGE_MIB = 42_000
REFERENCE_OFFSETS_ARCSEC = (-62, 65)
REFERENCE_RADIUS_DEG = 0.053


def main():
    previous = OUT / f"{EARLIER_INVENTORY}.json"
    source = json.loads(previous.read_text(encoding="utf-8"))
    listing = source["query_receipts"]["november1998"]
    with verified_path(listing).open(encoding="utf-8-sig", newline="") as stream:
        frames = list(csv.DictReader(stream))
    expected = sum(day["total_frames"] for day in source["november_1998_inventory"]["per_date"])
    if len(frames) != expected or len({row["dp_id"] for row in frames}) != expected:
        raise ValueError("November 1998 ESO exposure list differs from the pinned inventory")
    ids = sorted((row["dp_id"] for row in frames), key=lambda name: (name[:15] != "ONTT.1998-11-10", name))
    work = [
        (id_, PORTAL + id_, f"sofi_history/{path_slug(id_)}.fits", "raw_sofi_science_image")
        for id_ in ids
    ]
    target = SkyCoord(*source["position_icrs_deg"], unit="deg")
    center = target.spherical_offsets_by(*(offset * u.arcsec for offset in REFERENCE_OFFSETS_ARCSEC))
    # Place the reference grid between the target and the AXAF2 pointing centres.
    # The raw frames overlap very little of a registration template centred on the target.
    reference_work = []
    for band in ("J", "Ks"):
        id_ = REFERENCE_IDS[band]
        query = urlencode(dict(ID=f"ivo://eso.org/ID?{id_}",
                               CIRCLE=f"{center.ra.deg} {center.dec.deg} {REFERENCE_RADIUS_DEG}"))
        reference_work.append((band, SODA + "?" + query,
                               f"sofi_history/{path_slug(id_)}_axaf2_ref.fits",
                               "calibrated_vlt_reference_cutout"))
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    with ThreadPoolExecutor(max_workers=5) as pool:
        references = cached_fetch(cache, pool, reference_work)
        products = cached_fetch(cache, pool, work)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(), script_sha256=text_digest(__file__),
            earlier_inventory_sha256=text_digest(previous), position_icrs_deg=source["position_icrs_deg"],
            eso_listing=listing, reference_center_icrs_deg=[center.ra.deg, center.dec.deg],
            reference={band: dict(id=REFERENCE_IDS[band], **product)
                       for band, product in references.items()},
            raw=[dict(metadata=row, image=products[row["dp_id"]]) for row in frames],
        ),
    )


if __name__ == "__main__":
    main()
