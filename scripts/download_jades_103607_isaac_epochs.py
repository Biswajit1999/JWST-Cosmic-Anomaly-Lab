"""Retrieve the named raw J-band exposures behind the two GOODS/ISAAC tiles."""

import json
from concurrent.futures import ThreadPoolExecutor
from itertools import batched

from astropy.io import fits
from download_jades_103607_muse_eso import path_slug, request_cutout
from download_jades_103607_vlt_nir import STORAGE_MIB
from download_jades_103607_vlt_nir import TAG as COADDS
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from measure_jwst_epoch_candidate import verified_path

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_isaac_epoch_products"
PORTAL = "https://dataportal.eso.org/dataPortal/file/"
TILES = {
    "ADP.2014-12-12T10:41:18.680": ("F13", 90),
    "ADP.2014-12-12T10:41:18.560": ("F19", 135),
}


def fetch(cache, requests):
    records = []
    indexed = {(row["url"], row["path"]) for row in cache.records}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for group in batched(requests, 5):
            pending = []
            for name, kind in group:
                filename = f"isaac_epochs/{path_slug(name)}.fits"
                url = PORTAL + name
                cached = (url, f"data/raw/{filename}") in indexed and (
                    cache.raw / filename
                ).is_file()
                response = None if cached else pool.submit(request_cutout, url)
                pending.append((name, filename, url, kind, response))
            for name, filename, url, kind, pending_response in pending:
                response = pending_response.result() if pending_response is not None else None
                path = cache.fetch(
                    url,
                    filename,
                    survey="VLT/ISAAC",
                    version="ESO archive",
                    kind=kind,
                    response=response,
                )
                records.append(dict(id=name, **receipt(path, url)))
            print(f"{len(records)}/{len(requests)} {records[-1]['id']}", flush=True)
    return records


def main():
    source = OUT / f"{COADDS}.json"
    inventory = json.loads(source.read_text(encoding="utf-8"))
    cutouts = {row["metadata"]["dp_id"]: row["science"] for row in inventory["products"]}
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    results = []
    for id_, (tile, count) in TILES.items():
        header = fits.getheader(verified_path(cutouts[id_]))
        if header["ARCFILE"] != id_ + ".fits":
            raise ValueError(f"Unexpected product for {tile}")
        inputs = [
            str(card.value).removesuffix(".fits")
            for card in header.cards
            if card.keyword.startswith("PROV") and card.keyword[4:].isdigit()
        ]
        if len(set(inputs)) != count or not all(name.startswith("ISAAC.") for name in inputs):
            raise ValueError(f"Unexpected raw exposure list for {tile}")
        full, *raw = fetch(
            cache,
            [(id_, "phase3_reference_image")] + [(name, "raw_j_exposure") for name in inputs],
        )
        results.append(dict(tile=tile, reference=full, raw=raw))
        write_json(
            OUT / f"{TAG}.json",
            dict(
                executed_utc=utcnow(),
                script_sha256=text_digest(__file__),
                coadd_inventory_sha256=text_digest(source),
                position_icrs_deg=inventory["position_icrs_deg"],
                completed_tiles=len(results),
                tiles=results,
                scope="Exposure names come directly from the Phase 3 image PROV cards. "
                "The exposure count is global to each tile. Calibrated local coverage requires reduction.",
            ),
        )


if __name__ == "__main__":
    main()
