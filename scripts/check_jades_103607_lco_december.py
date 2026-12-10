"""Check for new public LCO frames at the JWST transient position."""

import json
from urllib.parse import urlencode

from download_jades_103607_lco_eso import LCO, LCO_MAX_ROWS, SOURCE
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_lco_20261211_coverage"
BASELINE = OUT / "module_b_001_lco_eso_inventory.json"
START, END = "2026-10-01", "2026-12-12"


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    query = dict(covers=f"POINT({position[0]:.12f} {position[1]:.12f})", limit=LCO_MAX_ROWS, reduction_level=91,
                 configuration_type="EXPOSE", start=START, end=END)
    url = LCO + "?" + urlencode(query)
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    path = cache.fetch(url, f"metadata/{TAG}.json", survey="Las Cumbres Observatory",
                       version="public Archive API footprint query through December 11 UTC", kind="archive_metadata")
    page = json.loads(path.read_text(encoding="utf-8"))
    rows = page["results"]
    identifiers = {row["id"] for row in rows}
    if page.get("next") or len(rows) >= LCO_MAX_ROWS or len(identifiers) < len(rows):
        raise ValueError("Incomplete or duplicate Las Cumbres archive response")
    baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
    previous_ids = {frame["id"] for frame in baseline["lco_frames"]}
    keys = ("id", "observation_date", "public_date", "site_id", "telescope_id", "exposure_time",
            "primary_optical_element", "reduction_level")
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), baseline_sha256=text_digest(BASELINE),
        position_icrs_deg=position, utc_start_end=[START, END], product=receipt(path, url),
        rows=[{key: row[key] for key in keys} for row in rows],
        archive_reported_count=page["count"], newly_listed_ids=sorted(identifiers - previous_ids),
        scope="The query selects public BANZAI level-91 EXPOSE records from the archive as it existed at query time. "
              "Existing photometry is unchanged. The date window does not guarantee immediate public release.",
    ))


if __name__ == "__main__":
    main()
