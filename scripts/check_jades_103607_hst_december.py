"""Recheck the Hubble observation footprints available on 10 December 2026."""

import json

from astropy.coordinates import SkyCoord
from astropy.time import Time
from check_jades_103607_independent_2026 import SOURCE, START, hst
from download_jwst_cross_detector import OUT

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json

TAG = "module_b_001_hst_20261210_coverage"
END = "2026-12-11"
RADIUS = 8
PREVIOUS = OUT / "module_b_001_independent_2026_coverage.json"


def main():
    coords = json.loads(SOURCE.read_text())["icrs_deg"]
    bounds = Time([START, END], scale="utc").mjd.tolist()
    target = SkyCoord(*coords, unit="deg")
    before = json.loads(PREVIOUS.read_text())
    observations = hst(target, bounds, radius_arcmin=RADIUS)
    old_ids = {row["id"] for row in before["mast_hst"]}
    if not observations or not old_ids.intersection(r["id"] for r in observations):
        raise ValueError("December MAST result did not recover any of the established nearby observations")
    new = [r["id"] for r in observations if r["id"] not in old_ids]
    covers = [r["id"] for r in observations if r["contains"] is True]
    unknown = [r["id"] for r in observations if r["contains"] is None]
    closest = max((r for r in observations if r["signed_edge_margin_arcsec"] is not None),
                  key=lambda row: row["signed_edge_margin_arcsec"], default=None)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_input_sha256=text_digest(SOURCE), baseline_audit_sha256=text_digest(PREVIOUS),
        position_icrs_deg=coords, utc_start_end=[START, END], t_min_bounds_mjd=bounds,
        mast_radius_arcmin=RADIUS, previous_catalogue_rows=len(before["mast_hst"]),
        rows=observations, returned_ids_absent_from_november_query=new,
        contains_position=covers, indeterminate_geometry=unknown, closest_parsed_footprint=closest,
        scope="MAST CAOM product records with observation starts in the date range. The search "
        "includes duplicated visit observations and combined mosaics. Footprint tests refer to "
        "reported geometry. A product that misses the target supplies no flux constraint.",
    ))
    print(f"{len(observations)} HST rows; {len(covers)} covering; {len(unknown)} unknown", flush=True)


if __name__ == "__main__":
    main()
