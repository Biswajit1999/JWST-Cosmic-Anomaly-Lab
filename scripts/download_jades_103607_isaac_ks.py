"""Retrieve the 26 December 2002 F13 Ks observations listed by the ESO mosaic."""

import json

from astropy.io import fits
from download_jades_103607_isaac_epochs import fetch
from download_jades_103607_vlt_nir import STORAGE_MIB
from download_jades_103607_vlt_nir import TAG as COADDS
from download_jwst_cross_detector import OUT, ROOT
from measure_jwst_epoch_candidate import verified_path

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_isaac_ks_products"
DATE = "2002-12-26"
REFERENCE = "ADP.2014-12-12T10:41:19.073"


def main():
    source = OUT / f"{COADDS}.json"
    inventory = json.loads(source.read_text(encoding="utf-8"))
    cutout = next(
        row["science"] for row in inventory["products"] if row["metadata"]["dp_id"] == REFERENCE
    )
    header = fits.getheader(verified_path(cutout))
    if (
        header["ARCFILE"] != REFERENCE + ".fits"
        or header["ORIGFILE"] != "GOODS_ISAAC_13_KS_V2.0.fits"
    ):
        raise ValueError("Unexpected F13 Ks mosaic")
    exposures = [
        str(card.value).removesuffix(".fits")
        for card in header.cards
        if card.keyword.startswith("PROV")
        and card.keyword[4:].isdigit()
        and str(card.value).startswith(f"ISAAC.{DATE}T")
    ]
    if len(exposures) != 40 or len(set(exposures)) != 40:
        raise ValueError("Unexpected count of same-night Ks exposures in the mosaic header")
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    reference, *raw = fetch(
        cache,
        [(REFERENCE, "phase3_reference_image")] + [(name, "raw_ks_exposure") for name in exposures],
    )
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(__file__),
            coadd_inventory_sha256=text_digest(source),
            position_icrs_deg=inventory["position_icrs_deg"],
            observation_day_utc=DATE,
            tile=dict(tile="F13", band="Ks", reference=reference, raw=raw),
            scope="Ks exposures on the UTC night with the positive J-band residual. IDs come from the F13 mosaic PROV cards.",
        ),
    )


if __name__ == "__main__":
    main()
