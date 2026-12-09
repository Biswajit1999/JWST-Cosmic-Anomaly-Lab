"""Check the public pre-event ASKAP AS331 source and image tables."""

import io
import json
import struct
from zipfile import ZIP_DEFLATED, ZipFile
from zlib import crc32, decompress

import numpy as np
import pyarrow.parquet as pq
from astropy.coordinates import SkyCoord
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import text_digest

RECORD = "https://zenodo.org/api/records/23224747"
ARCHIVE = "https://zenodo.org/records/23224747/files/pipeline-runs.zip"
PREFIX = "pipeline-runs/casda-as331-filtered"
DIR = "cross_detector/askap/as331"


def byte_range(cache, start, end, total, label):
    name = f"{DIR}/{label}_{start}_{end}.bin"
    existing = cache.raw / name
    cached = existing.is_file() and any(
        r["url"] == ARCHIVE and r["path"] == f"data/raw/{name}" for r in cache.records
    )
    response = None
    if not cached:
        response = cache.session.get(
            ARCHIVE, headers={"Range": f"bytes={start}-{end}"}, timeout=(15, 90), stream=True,
        )
        expected = f"bytes {start}-{end}/{total}"
        if response.status_code != 206 or response.headers.get("Content-Range") != expected:
            response.close()
            raise ValueError(f"Zenodo did not return requested bytes for {label}")
    path = cache.fetch(ARCHIVE, name, survey="ASKAP AS331 / Zenodo",
                       version="10.5281/zenodo.23224747", kind="zip_byte_range", response=response)
    payload = path.read_bytes()
    if len(payload) != end - start + 1:
        raise ValueError(f"Incorrect Zenodo byte range length for {label}")
    return payload, dict(receipt(path, ARCHIVE), byte_range_inclusive=[start, end])


def parquet_member(cache, info, total, tail_start):
    name = info.filename.rsplit("/", 1)[1]
    header_start = info.header_offset + tail_start
    header, header_receipt = byte_range(cache, header_start, header_start + 29, total, name + "_header")
    if header[:4] != b"PK\x03\x04" or info.compress_type != ZIP_DEFLATED:
        raise ValueError(f"Unexpected Zenodo ZIP member header for {name}")
    name_length, extra_length = struct.unpack_from("<HH", header, 26)
    start = header_start + 30 + name_length + extra_length
    packed, member_receipt = byte_range(cache, start, start + info.compress_size - 1, total, name)
    plain = decompress(packed, -15)
    if len(plain) != info.file_size or crc32(plain) != info.CRC:
        raise ValueError(f"Zenodo ZIP member failed CRC verification for {name}")
    return pq.read_table(io.BytesIO(plain)), dict(
        name=info.filename, header=header_receipt, compressed_data=member_receipt,
        archive_crc32=f"{info.CRC:08x}", uncompressed_bytes=len(plain),
    )


def assess(cache, target):
    path = cache.fetch(RECORD, "metadata/module_b_001_as331_initial.json", survey="ASKAP AS331 / Zenodo",
                       version="10.5281/zenodo.23224747", kind="archive_manifest")
    metadata = json.loads(path.read_text(encoding="utf-8"))
    product = next(row for row in metadata["files"] if row["key"] == "pipeline-runs.zip")
    total = int(product["size"])
    tail_start = total - 4096
    tail, tail_receipt = byte_range(cache, tail_start, total - 1, total, "zip_directory")
    with ZipFile(io.BytesIO(tail)) as archive:
        images, images_receipt = parquet_member(cache, archive.getinfo(f"{PREFIX}/images.parquet"),
                                                 total, tail_start)
        sources, sources_receipt = parquet_member(cache, archive.getinfo(f"{PREFIX}/sources.parquet"),
                                                   total, tail_start)
    frames = images.to_pandas()
    field = frames[frames["name"].str.contains(r"\.ECDFS\.", regex=True)].sort_values("datetime")
    if field.empty:
        raise ValueError("Could not identify the initial AS331 ECDFS observations")
    candidates = sources.select(["id", "wavg_ra", "wavg_dec", "n_meas", "n_meas_sel"]).to_pandas(
        ignore_metadata=True
    )
    sky = SkyCoord(candidates.wavg_ra.to_numpy(), candidates.wavg_dec.to_numpy(), unit="deg")
    distance = sky.separation(target).arcsec
    closest = []
    for index in np.argsort(distance)[:5]:
        row = candidates.iloc[index]
        closest.append(dict(
            id=int(row["id"]), position_icrs_deg=[float(row["wavg_ra"]), float(row["wavg_dec"])],
            separation_arcsec=float(distance[index]), total_measurements=int(row["n_meas"]),
            sourcefinder_detections=int(row["n_meas_sel"]),
        ))
    return dict(
        script_sha256=text_digest(__file__),
        archive_record=receipt(path, RECORD), zip_directory=tail_receipt,
        publisher_whole_archive_checksum=product["checksum"],
        members=[images_receipt, sources_receipt],
        ecdfs_images=[
            dict(filename=row.name, start_utc=row.datetime.isoformat(),
                 field_median_image_rms_ujy_per_beam=float(row.rms_median) * 1000,
                 beam_arcsec=[float(row.beam_bmaj) * 3600, float(row.beam_bmin) * 3600])
            for row in field.itertuples()
        ],
        catalogue_rows=len(candidates), closest_sources=closest,
        sources_within_25_arcsec=int(np.count_nonzero(distance <= 25)),
        point_source_limit_ujy=None,
        scope="The initial public pipeline run ends before the NIRCam event. Source matching "
        "uses the published source positions. The image-table RMS is field-wide. "
        "An empty match does not supply a forced measurement at the target.",
    )
