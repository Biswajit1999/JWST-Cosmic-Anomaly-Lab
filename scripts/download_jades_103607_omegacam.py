"""Retrieve exact-position OmegaCAM science pixels and release quality arrays."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode
from xml.etree import ElementTree

import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from bs4 import BeautifulSoup
from download_jades_103607_hst_g141 import parse_header
from download_jades_103607_muse_eso import DATALINK, SODA, path_slug
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_omegacam_products"
SOURCE = OUT / "module_b_001_native_november_fade.json"
TAP = "https://archive.eso.org/tap_obs/sync"
HDR = "https://archive.eso.org/hdr"
PIXEL_RADIUS_DEG = .007
ALIGNMENT_RADIUS_DEG = .017
ROWS_RADIUS_PIX = 62
HEADER_SIZE = 23040


def batch(cache, jobs):
    indexed = {(row["url"], row["path"]) for row in cache.records}
    results = {}
    with ThreadPoolExecutor(max_workers=6) as executor:
        work = []
        for key, (url, path, bounds) in jobs.items():
            cached = (url, f"data/raw/{path}") in indexed and (cache.raw/path).is_file()
            work.append((key, url, path, bounds, None if cached else executor.submit(fetch, url, bounds)))
        for key, url, path, bounds, pending in work:
            if pending is not None:
                response = pending.result()
                if response.status_code == 204:
                    results[key] = dict(url=url, status="no pixels returned by cutout service", http_status=204)
                    continue
            else:
                response = None
            stored = cache.fetch(url, path, survey="ESO VST OmegaCAM", version="public Phase 3",
                                 kind="observed_cutout_or_archive_metadata", response=response)
            if bounds and stored.stat().st_size != bounds[1]-bounds[0]+1:
                raise ValueError(f"Cached range length disagrees for {key}")
            results[key] = dict(receipt(stored, url), status="downloaded", bytes_inclusive=bounds)
            print(f"{key}: {stored.stat().st_size:,} bytes", flush=True)
    return results


def fetch(url, bounds):
    headers = {"Accept-Encoding": "identity"}
    if bounds:
        headers["Range"] = f"bytes={bounds[0]}-{bounds[1]}"
    for attempt in range(3):
        try:
            response = requests.get(url, headers=headers, timeout=(12, 50))
            response.raise_for_status()
            if url.startswith(HDR + "?") and "CRPIX1" not in response.text:
                raise requests.RequestException("ESO header display did not contain a science WCS")
            if bounds and (
                response.status_code != 206
                or not response.headers.get("Content-Range", "").startswith(f"bytes {bounds[0]}-{bounds[1]}/")
                or len(response.content) != bounds[1]-bounds[0]+1
            ):
                raise ValueError(f"Incorrect byte range at {url}")
            return response
        except requests.RequestException:
            if attempt == 2:
                raise


def cutout_url(dp_id, sky, radius=PIXEL_RADIUS_DEG):
    return f"{SODA}?" + urlencode(dict(ID=f"ivo://eso.org/ID?{dp_id}",
                                      CIRCLE=f"{sky.ra.deg:.12f} {sky.dec.deg:.12f} {radius}"))


def job(url, filename, bounds=None):
    return url, f"cross_detector/omegacam/{filename}", bounds


def archive_inventory(cache, sky):
    fields = ("dp_id,dataproduct_type,dataproduct_subtype,obs_collection,proposal_id,obs_id,t_min,t_max,"
              "t_exptime,em_min,em_max,s_region,access_estsize")
    query = (f"SELECT TOP 150 {fields} FROM ivoa.ObsCore WHERE instrument_name='OMEGACAM' "
             f"AND 1=INTERSECTS(s_region,POINT('ICRS',{sky.ra.deg:.12f},{sky.dec.deg:.12f})) ORDER BY t_min,dp_id")
    url = TAP + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    product = batch(cache, {"inventory": job(url, "obscore.csv")})["inventory"]
    body = (ROOT/product["path"]).read_text(encoding="utf-8-sig")
    reader = csv.DictReader(body.splitlines())
    if not set(fields.split(",")) <= set(reader.fieldnames or []):
        raise ValueError("Missing requested OmegaCAM columns")
    rows = list(reader)
    if not rows or len(rows) == 150 or len(rows) != len({row["dp_id"] for row in rows}):
        raise ValueError("Incomplete or duplicate OmegaCAM metadata")
    return product, rows


def datalink_products(product):
    root = ElementTree.parse(ROOT/product["path"])
    table = root.find(".//{*}TABLE")
    names = [node.attrib["name"] for node in table.findall("{*}FIELD")]
    rows = [dict(zip(names, [v.text for v in row.findall("{*}TD")], strict=True))
            for row in table.findall(".//{*}TR")]
    own, = [row for row in rows if row["semantics"] == "#this"]
    links = [row for row in rows if row["semantics"] == "#auxiliary"]
    auxiliaries = {}
    for row in links:
        filename = row.get("eso_origfile") or ""
        category = row.get("eso_category") or ""
        if category in ("ANCILLARY.WEIGHTMAP", "ANCILLARY.MASK"):
            key = "weight" if category == "ANCILLARY.WEIGHTMAP" else "mask"
            auxiliaries[key] = dict(url=row["access_url"], filename=filename,
                                    size_bytes=int(row["content_length"]), category=category,
                                    id=row["access_url"].rsplit("/", 1)[-1])
    progenitors = [row["access_url"].rsplit("/", 1)[-1] for row in rows if row["semantics"] == "#progenitor"]
    return dict(datalink=product, filename=own.get("eso_origfile"), progenitors=progenitors, auxiliaries=auxiliaries)


def kids_auxiliaries(cache, science, geometry, sky):
    jobs, stripes = {}, {}
    for dp_id, record in geometry.items():
        if not science[dp_id].get("path") or not (record["filename"] or "").startswith("KiDS_DR5.0_"):
            continue
        key = path_slug(dp_id)
        jobs[dp_id] = job(f"{HDR}?DpId={dp_id}", f"{key}_parent_header.html")
        for kind, item in record["auxiliaries"].items():
            jobs[f"{dp_id}:{kind}"] = job(item["url"], f"{path_slug(item['id'])}_header.bytes", (0, HEADER_SIZE-1))
    headers = batch(cache, jobs)
    estimates = []
    for dp_id, record in geometry.items():
        if dp_id not in headers:
            continue
        with fits.open(ROOT/science[dp_id]["path"]) as hdus:
            h = hdus[0].header
            stamp = WCS(h).celestial
            sx, sy = [int(v) for v in np.rint(stamp.world_to_pixel(sky))]
            ys = max(sy-ROWS_RADIUS_PIX, 0), min(sy+ROWS_RADIUS_PIX+1, h["NAXIS2"])
            xs = max(sx-ROWS_RADIUS_PIX, 0), min(sx+ROWS_RADIUS_PIX+1, h["NAXIS1"])
            stamp_x = np.array([xs[0], xs[1]-1, xs[0], xs[1]-1])
            stamp_y = np.array([ys[0], ys[0], ys[1]-1, ys[1]-1])
            corners = stamp.pixel_to_world(stamp_x, stamp_y)
        parent_ref = headers[dp_id]
        soup = BeautifulSoup((ROOT/parent_ref["path"]).read_bytes(), "html.parser")
        blocks = [node.get_text().strip() for node in soup.find_all("pre") if "CRPIX1" in node.get_text()]
        if len(blocks) != 1:
            raise ValueError(f"ESO header viewer did not provide one science header for {dp_id}")
        parent = fits.Header.fromstring(blocks[0], sep="\n")
        if parent["ORIGFILE"] != record["filename"] or not parent["ARCFILE"].startswith(dp_id):
            raise ValueError(f"ESO header identity disagrees with DataLink for {dp_id}")
        parent_wcs = WCS(parent).celestial
        px, py = parent_wcs.world_to_pixel(corners)
        ox, oy = (int(np.rint(v)) for v in (px[0], py[0]))
        expected = [ox+stamp_x-xs[0], oy+stamp_y-ys[0]]
        if np.max(np.abs(np.subtract([px, py], expected))) > .001:
            raise ValueError(f"KiDS cutout and parent pixel systems disagree for {dp_id}")
        record["parent_header"] = parent_ref
        for kind, item in record["auxiliaries"].items():
            meta = headers[f"{dp_id}:{kind}"]
            h, data_start = parse_header((ROOT/meta["path"]).read_bytes())
            shape = h["NAXIS2"], h["NAXIS1"]
            if (shape != (parent["NAXIS2"], parent["NAXIS1"]) or h["PRODCATG"] != item["category"]
                    or h["BITPIX"] not in (-32, 8) or h.get("BSCALE", 1) != 1 or h.get("BZERO", 0) != 0):
                raise ValueError(f"KiDS science and auxiliary arrays disagree for {dp_id}")
            x1, y1 = ox+xs[1]-xs[0], oy+ys[1]-ys[0]
            if not (0 <= ox < x1 <= shape[1] and 0 <= oy < y1 <= shape[0]):
                raise ValueError(f"KiDS crop lies outside the parent array for {dp_id}")
            row_bytes = shape[1] * abs(h["BITPIX"])//8
            chunk_rows = max(1, (2*1024**2)//row_bytes)
            keys = []
            for y in range(oy, y1, chunk_rows):
                key = f"{dp_id}:{kind}:{y}"
                stop = min(y+chunk_rows, y1)
                bounds = data_start+y*row_bytes, data_start+stop*row_bytes-1
                stripes[key] = job(item["url"], f"{path_slug(item['id'])}_rows_{y}_{stop}.bytes", bounds)
                keys.append(key)
            estimates.append((item, meta, h["BITPIX"], shape[1], (ox, x1), (xs, ys), keys))
    pixels = batch(cache, stripes)
    for item, header, bitpix, columns, parent_x, crop_xy, keys in estimates:
        item.update(primary_header=header, bitpix=bitpix, parent_columns=columns, parent_x0_x1=parent_x,
                    science_crop_xy=crop_xy, stripes=[pixels[key] for key in keys])


def main():
    sky = SkyCoord(*json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"], unit="deg")
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    query, inventory = archive_inventory(cache, sky)
    images = [row for row in inventory if row["dataproduct_type"] == "image"]
    jobs = {}
    for row in images:
        dp_id = row["dp_id"]
        label = path_slug(dp_id)
        jobs[f"{dp_id}:links"] = job(DATALINK + "?" + urlencode(dict(ID=dp_id)), f"{label}_datalink.xml")
        jobs[dp_id] = job(cutout_url(dp_id, sky), f"{label}_cutout.fits")
    files = batch(cache, jobs)
    science = {row["dp_id"]: files[row["dp_id"]] for row in images}
    geometry = {row["dp_id"]: datalink_products(files[f"{row['dp_id']}:links"]) for row in images}
    ancillary = {
        f"{dp_id}:{key}": job(cutout_url(value["id"], sky), f"{path_slug(value['id'])}_cutout.fits")
        for dp_id, row in geometry.items() if not (row["filename"] or "").startswith("KiDS_DR5.0_")
        for key, value in row["auxiliaries"].items()
    }
    cutouts = batch(cache, ancillary)
    for name, item in cutouts.items():
        key, kind = name.rsplit(":", 1)
        geometry[key]["auxiliaries"][kind]["cutout"] = item
    kids_auxiliaries(cache, science, geometry, sky)
    references = batch(cache, {
        key: job(cutout_url(key, sky, ALIGNMENT_RADIUS_DEG), f"{path_slug(key)}_alignment_cutout.fits")
        for key, product in sorted(science.items())
        if product.get("path") and fits.getval(ROOT/product["path"], "FILTER").split("_")[0] == "i"
    })
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_source_sha256=text_digest(SOURCE),
        position_icrs_deg=[sky.ra.deg, sky.dec.deg], query=query, archive_rows=inventory,
        science=science, geometry=geometry, alignment_cutouts=references,
        scope="The query includes exact-position public ESO OmegaCAM footprint hits. Local science and "
              "quality arrays must still be checked. KiDS masks and weights use exact FITS row ranges aligned "
              "to the parent science WCS. VST-ATLAS uses the released confidence cutouts.",
    ))


if __name__ == "__main__":
    main()
