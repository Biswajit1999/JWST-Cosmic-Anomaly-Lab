"""Recheck JADES 103607 against the December public Transient Name Server snapshot."""

import json
from concurrent.futures import ThreadPoolExecutor
from email.utils import parsedate_to_datetime
from hashlib import sha256
from io import BytesIO

import requests
from astropy.coordinates import SkyCoord
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from vet_jwst_module_b import read_tns_catalogue, tns_match

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

DATE = "20261210"
TAG = f"module_b_001_tns_{DATE}"
# These entries test whether the snapshot includes the new public GOODS-S reports.
CONTROL = "2025aned"
EARLIER = OUT / "module_b_001_priority_20261126.json"
PRIOR_POSITIONS = OUT / "goods_s_prior_records.json"
URL = "https://www.wis-tns.org/sites/default/files/tns_public_objects/tns_public_objects.csv.zip"
AGENT = 'tns_marker{"tns_id":0,"type":"guest","name":"JWST Cosmic Anomaly Lab"}'
CHUNK_BYTES = 1024**2


def request_range(start, end, etag=None, total=None):
    headers = {"User-Agent": AGENT, "Range": f"bytes={start}-{end}"}
    if etag is not None:
        headers["If-Range"] = etag
    for attempt in range(3):
        try:
            response = requests.get(URL, headers=headers, timeout=(15, 35))
            response.raise_for_status()
            break
        except requests.RequestException:
            if attempt == 2:
                raise
    content_range = response.headers.get("Content-Range", "")
    size = content_range.rsplit("/", 1)[-1]
    if (response.status_code != 206 or not size.isdecimal()
            or content_range != f"bytes {start}-{end}/{size}"
            or len(response.content) != end - start + 1
            or (etag is not None and (response.headers.get("ETag"), int(size)) != (etag, total))):
        raise ValueError("TNS range response does not match the public snapshot")
    return response, int(size)


def ranged_catalogue(cache):
    # The archive supports byte ranges. Publishing each receipt lets the complete ZIP be
    # reconstructed and validated when a continuous transfer is interrupted.
    header, total = request_range(0, 15)
    etag = header.headers["ETag"]
    modified = header.headers["Last-Modified"]
    if parsedate_to_datetime(modified).strftime("%Y%m%d") != DATE or not 0 < total < 30_000_000:
        raise ValueError(f"Unexpected date or size for the active TNS snapshot: {modified}, {total}")
    indexed = {(r["url"], r["path"]): r for r in cache.records}
    key = etag.strip('"').replace("-", "_")
    groups = [(start, min(start + CHUNK_BYTES, total) - 1)
              for start in range(0, total, CHUNK_BYTES)]
    used = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        work = []
        for start, end in groups:
            name = f"cross_detector/tns_{DATE}_{key}_{start}_{end}.part.zip"
            hit = ((URL, "data/raw/" + name) in indexed and (cache.raw / name).is_file())
            work.append((start, end, name,
                         None if hit else pool.submit(request_range, start, end, etag, total)))
        for start, end, name, future in work:
            response = None if future is None else future.result()[0]
            path = cache.fetch(URL, name, survey="Transient Name Server",
                               version=f"Public Objects daily catalogue {DATE}",
                               kind="public_tns_daily_catalogue_byte_range", response=response)
            if path.stat().st_size != end - start + 1:
                raise ValueError("Cached TNS part has the wrong size")
            used.append(dict(receipt(path, URL), first_last_bytes=[start, end]))
    archive = b"".join((ROOT / row["path"]).read_bytes() for row in used)
    snapshot, table = read_tns_catalogue(BytesIO(archive))
    return dict(url=URL, snapshot_label_utc=snapshot, catalogue_rows=len(table),
                provider_etag=etag, provider_last_modified=modified,
                bytes=total, sha256=sha256(archive).hexdigest(), ordered_archive_byte_ranges=used), table


def main():
    earlier = json.loads(EARLIER.read_text(encoding="utf-8"))
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    catalogue = ranged_catalogue(cache)
    meta, table = catalogue
    if meta["snapshot_label_utc"] <= earlier["tns"]["snapshot_label_utc"]:
        raise ValueError("Public TNS snapshot has not advanced past the November check")
    target = SkyCoord(*earlier["position_icrs_deg"], unit="deg")
    registry = tns_match(catalogue, target)
    # The footprint searched here is a field context, separate from the fixed 5-arcsec match rule.
    field = table.loc[
        (abs(table["ra"] - target.ra.deg) < .18)
        & (abs(table["declination"] - target.dec.deg) < .16)
    ].copy()
    separation = target.separation(SkyCoord(field["ra"], field["declination"], unit="deg")).arcsec
    field["separation_arcsec"] = separation
    reports = field.loc[(field["separation_arcsec"] <= 540) & (field["time_received"] >= "2026-11-27")]
    control = table.loc[table["name"] == CONTROL].copy()
    if len(control) != 1:
        raise ValueError("Expected the public December GOODS-S control report")
    reference = json.loads(PRIOR_POSITIONS.read_text(encoding="utf-8"))
    position_map = reference["positions_icrs_deg"]
    control_coords = SkyCoord(control["ra"], control["declination"], unit="deg")
    control["separation_arcsec"] = target.separation(control_coords).arcsec
    control_offsets = {key: float(SkyCoord(*pos, unit="deg").separation(control_coords[0]).arcsec)
                       for key, pos in position_map.items()}
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        previous_query_sha256=text_digest(EARLIER), position_icrs_deg=earlier["position_icrs_deg"],
        prior_positions_sha256=text_digest(PRIOR_POSITIONS),
        tns=registry, recent_report_field_radius_arcsec=540,
        recent_report_field_cut_utc="2026-11-27",
        recent_field_reports=json.loads(reports.sort_values("separation_arcsec").to_json(orient="records")),
        known_december_goods_s_report=json.loads(control.to_json(orient="records")),
        known_report_offsets_from_previously_vetted_positions_arcsec=control_offsets,
        scope="Public registry positions and time received. The search tests whether another report "
        "is already listed. A catalogue match alone cannot verify photometric identity or classification.",
    ))


if __name__ == "__main__":
    main()
