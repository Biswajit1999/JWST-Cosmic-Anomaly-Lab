"""Pin the native exposures behind the two nearest public 3D-HST pointings."""

import json
import re
from concurrent.futures import ThreadPoolExecutor
from typing import NamedTuple

import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from read_jwst_i2d_cutout import end_of_block

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_hst_g141_products"
HLSP = "https://archive.stsci.edu/missions/hlsp/3d-hst/RELEASE_V4.1.5/GOODSS/GOODSS_WFC3_V4.1.5"
CLOUD = "https://stpubdata.s3.amazonaws.com/hst/public"
CAL = "https://ssb.stsci.edu/cdbs/wfc3_aux"
POINTINGS = ("08", "27")
FILTERS = ("F140W", "G141")
HEADER_BYTES = 28800
NATIVE_HEADER_BYTES = 86400
SCENE = OUT / "module_b_001_hst_optical_scene.json"


class Request(NamedTuple):
    label: str
    url: str
    filename: str
    kind: str
    bounds: tuple[int, int] | None = None
    etag: str | None = None


def get(entry):
    headers = {"Accept-Encoding": "identity"}
    if entry.bounds is not None:
        first, last = entry.bounds
        headers["Range"] = f"bytes={first}-{last}"
    if entry.etag:
        headers["If-Match"] = entry.etag
    for attempt in range(3):
        try:
            response = requests.get(entry.url, headers=headers, timeout=(10, 28))
            response.raise_for_status()
            break
        except requests.RequestException:
            if attempt == 2:
                raise
    if entry.bounds is not None and (
        response.status_code != 206
        or not response.headers.get("Content-Range", "").startswith(f"bytes {first}-{last}/")
        or len(response.content) != last-first+1
        or entry.etag is not None and response.headers.get("ETag") != entry.etag
    ):
        raise ValueError(f"Invalid FITS range for {entry.url}")
    return response


def download(cache, entries):
    indexed = {(row["url"], row["path"]): row for row in cache.records}
    products = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        jobs = []
        for entry in entries:
            row = indexed.get((entry.url, f"data/raw/{entry.filename}"))
            cached = row is not None and (cache.raw / entry.filename).is_file()
            future = None if cached else pool.submit(get, entry)
            jobs.append((entry, row, future))
        for entry, row, future in jobs:
            response = None if future is None else future.result()
            if response is None:
                _, _, etag = row["version"].partition(" etag=")
            else:
                etag = response.headers.get("ETag")
            version = f"MAST WFC3 etag={etag}" if etag else "MAST WFC3"
            path = cache.fetch(entry.url, entry.filename, survey="HST WFC3", version=version,
                               kind=entry.kind, response=response)
            if entry.bounds is not None and path.stat().st_size != entry.bounds[1]-entry.bounds[0]+1:
                raise ValueError(f"Cached range has the wrong size: {path}")
            products[entry.label] = dict(receipt(path, entry.url), bytes_inclusive=entry.bounds, etag=etag)
            print(f"{entry.label}: {path.stat().st_size:,} bytes", flush=True)
    return products


def parse_header(raw, at=0, partial=False):
    end = next((i for i in range(at, len(raw), 80) if raw[i:i+8] == b"END     "), None)
    if end is None and not partial:
        raise ValueError(f"Missing FITS END card at byte {at}")
    return fits.Header.fromstring(raw[at:end].decode("ascii")), end_of_block(end+80) if end is not None else None


def mosaic_inventory(cache):
    entries = []
    for field in POINTINGS:
        for band in FILTERS:
            label = f"goodss-{field}-{band}"
            url = f"{HLSP}/goodss-{field}/{label}_drz_sci.fits"
            entries.append(Request(label, url, f"metadata/{label}_drz_sci.header", "3dhst_mosaic_header",
                                   (0, HEADER_BYTES - 1)))
    headers = download(cache, entries)
    for label, product in headers.items():
        raw = (ROOT / product["path"]).read_bytes()
        header, _ = parse_header(raw, partial=True)
        ids = [re.fullmatch(r"([a-z0-9]{9})_flt\.fits\[sci,1\]", header[f"D{i:03d}DATA"]).group(1)
               for i in range(1, 5)]
        if label != header["ROOTNAME"] or header["PROPOSID"] != 12177 or f"D{len(ids)+1:03d}DATA" in header:
            raise ValueError(f"Unexpected 3D-HST exposure membership in {label}")
        product.update(bytes_inclusive=[0, HEADER_BYTES - 1], members=ids,
                       expstart_mjd=header["EXPSTART"], expend_mjd=header["EXPEND"], exposure_s=header["EXPTIME"])
    return headers


def native_request(root, label, start, stop, etag=None):
    validator = etag.strip('"') if etag else "initial"
    url = f"{CLOUD}/{root[:4]}/{root}/{root}_flt.fits"
    return Request(f"{root}:{label}", url, f"hst_g141/{root}_{label}_{validator}_{start}_{stop}.bytes",
                   f"observed_wfc3_{label}", (start, stop-1), etag)


def image_layout(header, offset):
    columns, rows = header["NAXIS1"], header["NAXIS2"]
    if header["XTENSION"] != "IMAGE" or header["NAXIS"] != 2 or (columns, rows) != (1014, 1014):
        raise ValueError("Unexpected WFC3 FLT image layout")
    bytes_per_row = columns * abs(header["BITPIX"]) // 8
    return dict(data_offset=offset, bytes_per_row=bytes_per_row, shape=[rows, columns],
                bitpix=header["BITPIX"], bzero=header.get("BZERO", 0), bscale=header.get("BSCALE", 1))


def read_native_headers(cache, mosaics, target):
    roots = {root: label.rsplit("-", 1)[-1] for label, row in mosaics.items() for root in row["members"]}
    products = download(cache, [native_request(root, "header", 0, NATIVE_HEADER_BYTES) for root in roots])
    rows = {}
    for root, band in roots.items():
        product = products[f"{root}:header"]
        if not product["etag"]:
            raise ValueError(f"Missing upstream object validator for {root}")
        raw = (ROOT / product["path"]).read_bytes()
        primary, extension = parse_header(raw)
        sci, data_offset = parse_header(raw, extension)
        if (primary["ROOTNAME"].lower() != root or primary["PROPOSID"] != 12177
                or primary["FILTER"] != band or sci["EXTNAME"] != "SCI" or sci["BUNIT"] != "ELECTRONS/S"):
            raise ValueError(f"Unexpected native WFC3 FLT metadata: {root}")
        image = image_layout(sci, data_offset)
        sky_xy = [float(p) for p in WCS(sci).celestial.world_to_pixel(target)]
        rows[root] = dict(
            header=product, header_filter=band, exptime_s=primary["EXPTIME"], expstart_mjd=primary["EXPSTART"],
            pa_v3_deg=primary["PA_V3"], wcs_name=sci["WCSNAME"],
            postarg_arcsec=[primary["POSTARG1"], primary["POSTARG2"]], target_header_xy=sky_xy,
            science=image,
        )
    return rows


def grism_stripes(cache, rows):
    # An allowance of 22 native rows covers both reference positions, the trace
    # inclination, the extraction aperture and local trace-flanking controls.
    valid = [root for root, row in rows.items() if row["header_filter"] == "G141"
             and -22 < row["target_header_xy"][1] < row["science"]["shape"][0] + 22]
    bounds = {}
    err_requests = []
    for root in valid:
        row = rows[root]
        y = round(row["target_header_xy"][1])
        bounds[root] = max(0, y-22), min(1014, y+23)
        layout = row["science"]
        err = layout["data_offset"] + end_of_block(1014*layout["bytes_per_row"])
        err_requests.append(native_request(root, "err_header", err, err+8640, row["header"]["etag"]))
    error_headers = download(cache, err_requests)
    dq_requests = []
    for entry in err_requests:
        root = entry.label.split(":")[0]
        product = error_headers[entry.label]
        err, start = parse_header((ROOT / product["path"]).read_bytes())
        if err["EXTNAME"] != "ERR":
            raise ValueError(f"Unexpected ERR extension in {root}")
        error = image_layout(err, start + entry.bounds[0])
        rows[root]["error"] = dict(error, extension_header=product)
        dq = error["data_offset"] + end_of_block(1014*error["bytes_per_row"])
        dq_requests.append(native_request(root, "dq_header", dq, dq+8640, rows[root]["header"]["etag"]))
    dq_headers = download(cache, dq_requests)
    for entry in dq_requests:
        product = dq_headers[entry.label]
        dq, start = parse_header((ROOT / product["path"]).read_bytes())
        if dq["EXTNAME"] != "DQ":
            raise ValueError(f"Unexpected DQ extension in {entry.label}")
        rows[entry.label.split(":")[0]]["dq"] = dict(image_layout(dq, start + entry.bounds[0]),
                                                     extension_header=product)
    entries = []
    for root in valid:
        y0, y1 = bounds[root]
        for plane in ("science", "error", "dq"):
            layout = rows[root][plane]
            ends = layout["data_offset"] + np.asarray([y0, y1]) * layout["bytes_per_row"]
            entries.append(native_request(root, plane, *[int(value) for value in ends], rows[root]["header"]["etag"]))
    stripes = download(cache, entries)
    for root in valid:
        rows[root]["stripe_y0_y1"] = bounds[root]
        rows[root]["stripes"] = {plane: stripes[f"{root}:{plane}"] for plane in ("science", "error", "dq")}


def main():
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    headers = mosaic_inventory(cache)
    target = SkyCoord(*json.loads(SCENE.read_text(encoding="utf-8"))["position_icrs_deg"], unit="deg")
    exposures = read_native_headers(cache, headers, target)
    grism_stripes(cache, exposures)
    calibrations = (
        "G141.F140W.V4.32.conf",
        "WFC3.IR.G141.1st.sens.2.fits.gz",
    )
    pinned = download(cache, [Request(name, f"{CAL}/{name}", f"hst_g141/{name}", "wfc3_grism_reference")
                              for name in calibrations])
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), scene_sha256=text_digest(SCENE),
        mosaics=headers, exposures=exposures, calibrations=pinned,
        scope="Native headers and stripe pixels from FLTs selected by the 3D-HST input-data cards. The grism "
              "stripes cover the candidate vicinity on the detector. They do not encode slit assignment.",
    ))


if __name__ == "__main__":
    main()
