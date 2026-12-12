"""Cache public ZFOURGE FourStar mosaics and the local CDFS catalogue."""

import gzip
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

import requests
from download_jwst_cross_detector import ROOT

from cosmic_anomaly_lab.provenance import DownloadCache

RELEASE = "https://feniks.tamu.edu/data/"
FOLDER = "https://drive.google.com/drive/folders/1rx3SsW0NpWFebEnMC6hdrQ6MZ6NvRs5L"
ARCHIVE = "https://drive.usercontent.google.com/download?"
BAND_PRODUCTS = {
    "Hs": {
        "sci": ("1WKfqKTyQ0pQgBBopg-7Qw2UaN-qT-_hs", 95_376_476),
        "wht": ("1fO7N93RtYpaDCRBUKo_m1MXt2NMpUbAR", 87_031_638),
    },
    "Ks": {
        "sci": ("1dQHxKAy4O8g5GpwbnecHpTTdIzYCOeN0", 88_774_481),
        "wht": ("1ObYNCaYWJMGgfcvJldhR9iJETz0RpgUq", 81_756_907),
    },
}
CHUNK = 8 * 1024**2
CATALOGUE_RADIUS_ARCSEC = 220
CATALOGUE_QUERY = {
    "-source": "J/ApJ/830/51/zf_cdfs",
    "-c": "53.18866983 -27.81253940",
    "-c.rs": str(CATALOGUE_RADIUS_ARCSEC),
    "-out.max": "10000",
    "-out": "Seq,RAJ2000,DEJ2000,Star,Nghb,SE,Use,isoArea,FKsap,FKsall,FHs,e_FHs,w_FHs,FKs,e_FKs,w_FKs",
}
CATALOGUE_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(CATALOGUE_QUERY)


def download_range(url, name, size, start, end):
    expected = f"bytes {start}-{end}/{size}"
    for attempt in range(3):
        try:
            with requests.get(url, headers={"Range": f"bytes={start}-{end}"},
                              timeout=(15, 30), allow_redirects=False) as response:
                response.raise_for_status()
                if (
                    response.status_code != 206
                    or response.headers.get("Content-Range") != expected
                    or f'filename="{name}"' not in response.headers.get("Content-Disposition", "")
                    or len(response.content) != end - start + 1
                ):
                    raise ValueError(f"Unexpected range for {name}: {expected}")
                return response.content
        except requests.RequestException:
            if attempt == 2:
                raise


def assembled_product(url, name, size, folder):
    """Reassemble verified ranges and verify gzip integrity before caching the product."""
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / name
    if path.is_file() and path.stat().st_size == size:
        try:
            verify_gzip(path)
            return path
        except (OSError, EOFError):
            path.unlink()
    partial = path.with_suffix(".part")
    with partial.open("ab") as output:
        start = output.tell()
        if (start % CHUNK and start != size) or start > size:
            raise ValueError(f"Invalid partial download length: {name}, {start}")
        while start < size:
            end = min(start + CHUNK, size) - 1
            output.write(download_range(url, name, size, start, end))
            start = end + 1
            output.flush()
    try:
        verify_gzip(partial)
    except (OSError, EOFError):
        partial.unlink()
        raise
    partial.replace(path)
    print(f"Retrieved {name} ({size:,} bytes)", flush=True)
    return path


def verify_gzip(path):
    with gzip.open(path, "rb") as stream:
        while stream.read(1024**2):
            pass


def product_specifications():
    return [
        (band, role, f"CDFS_{band}_v0.9.4_{role}.fits.gz",
         ARCHIVE + urlencode(dict(id=file_id, export="download", confirm="t")), size)
        for band, products in BAND_PRODUCTS.items()
        for role, (file_id, size) in products.items()
    ]


def fetch_inputs(root=ROOT):
    cache = DownloadCache(root, budget_bytes=46_000 * 1024**2)
    staging = Path(root) / "tmp/zfourge_download"
    specs = product_specifications()
    prefetched = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for band, role, name, url, size in specs:
            local = cache.raw / "zfourge" / name
            if not local.exists():
                prefetched[name] = pool.submit(assembled_product, url, name, size, staging)
        for _, role, name, url, size in specs:
            path = None
            if name in prefetched:
                path = prefetched[name].result()
            if path is None:
                cache.fetch(url, f"zfourge/{name}", survey="ZFOURGE", version="v0.9.4", kind=role)
                continue
            with path.open("rb") as stream:
                # The adapter presents the validated byte-for-byte object to the manifest writer.
                response = requests.Response()
                response.request = requests.Request("GET", url).prepare()
                response.url = url
                response.status_code = 200
                response.headers["Content-Length"] = str(size)
                response.raw = stream
                cache.fetch(url, f"zfourge/{name}", survey="ZFOURGE", version="v0.9.4",
                            kind=role, response=response)
            path.unlink()
    cache.fetch(CATALOGUE_URL, "zfourge/cdfs_local.tsv", survey="VizieR/ZFOURGE",
                version="2017 catalogue update", kind="catalogue")
    return cache.records


if __name__ == "__main__":
    fetch_inputs()
