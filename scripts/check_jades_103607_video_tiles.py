"""Test the VISTA H-band residual with ESO's native tile products."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time
from check_jades_103607_gemini_cadc import TAP as CADC_TAP
from download_jades_103607_hawki_epochs import TAP as ESO_TAP
from download_jades_103607_muse_eso import DATALINK, path_slug
from download_jades_103607_omegacam import cutout_url, datalink_products, fetch
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_omegacam import APERTURE, CENTER, SCALE, measure
from measure_jades_103607_video_h import (
    CHECK_SEEING,
    PRIMARY_SEEING,
    pixel_image,
    smooth,
    summarize_nights,
    temporal_controls,
)
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_video_h_tiles"
SOURCE = OUT / "module_b_001_video_h_history.json"
INTERVAL = ("2010-11-01", "2015-01-01")
CUTOUT_RADIUS = 0.010
CACHE_DIR = "cross_detector/vista_video_tiles"
RELEASE = "DR5 H-band observing-block tile"
LIMIT = 500
ESO_FIELDS = "dp_id,obs_id,t_min,t_max,em_min,em_max,t_exptime"
CADC_FIELDS = "obs_collection,obs_id,instrument_name,t_min,t_max,dataproduct_type,obs_publisher_did"


def tap_records(cache, endpoint, key, query, fields, survey):
    url = (
        endpoint + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    )
    path = cache.fetch(
        url,
        f"{CACHE_DIR}/{key}.csv",
        survey=survey,
        version="Public ObsCore metadata",
        kind="footprint_metadata",
    )
    with path.open(encoding="utf-8-sig", newline="") as file:
        table = csv.DictReader(file)
        if set(table.fieldnames or ()) != set(fields.split(",")):
            raise ValueError(f"Unexpected TAP schema for {key}")
        rows = list(table)
    if len(rows) >= LIMIT:
        raise ValueError(f"Archive row cap reached in {key}")
    return dict(query=query, archive=receipt(path, url), rows=rows)


def eso_tiles(cache, position):
    start, end = Time(INTERVAL, scale="utc").mjd
    where = (
        "obs_collection='VIDEO' AND instrument_name='VIRCAM' AND dataproduct_type='image' "
        f"AND t_min>={start} AND t_max<{end} AND t_max-t_min<0.12 "
        "AND em_min BETWEEN 1.48E-6 AND 1.53E-6 AND em_max BETWEEN 1.77E-6 AND 1.84E-6 "
        f"AND 1=INTERSECTS(s_region,{position}) "
        "AND (dataproduct_subtype IS NULL OR dataproduct_subtype<>'pawprint')"
    )
    query = f"SELECT TOP {LIMIT} {ESO_FIELDS} FROM ivoa.ObsCore WHERE {where} ORDER BY t_min,dp_id"
    return tap_records(cache, ESO_TAP, "eso_h_tiles", query, ESO_FIELDS, "ESO VISTA VIDEO")


def cadc_coverage(cache, position, date):
    mjd = Time(date, scale="utc").mjd
    windows = {"same_utc_date": (mjd, mjd + 1), "comparison_dates": (mjd - 7, mjd + 8)}
    records = {}
    for key, (start, end) in windows.items():
        query = (
            f"SELECT TOP {LIMIT} {CADC_FIELDS} FROM ivoa.ObsCore WHERE t_min<{end} "
            f"AND (t_min>={start} OR t_max>={start}) "
            f"AND 1=INTERSECTS(s_region,{position}) ORDER BY t_min,obs_publisher_did"
        )
        records[key] = tap_records(
            cache, CADC_TAP, f"cadc_{key}", query, CADC_FIELDS, "CADC ObsCore"
        )
    return records


def fetch_products(cache, jobs):
    cached = {(r["url"], r["path"]) for r in cache.records}
    results = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        pending = {}
        for key, (url, name, kind) in jobs.items():
            relative = f"{CACHE_DIR}/{name}"
            if (url, f"data/raw/{relative}") in cached and (cache.raw / relative).is_file():
                results[key] = dict(status="downloaded", **receipt(cache.raw / relative, url))
            else:
                pending[pool.submit(fetch, url, None)] = key, url, relative, kind
        for task in as_completed(pending):
            key, url, relative, kind = pending[task]
            try:
                response = task.result()
                if response.status_code == 204:
                    response.close()
                    results[key] = dict(status="archive returned no pixels", url=url)
                else:
                    path = cache.fetch(
                        url,
                        relative,
                        survey="ESO VISTA VIDEO",
                        version=RELEASE,
                        kind=kind,
                        response=response,
                    )
                    results[key] = dict(status="downloaded", **receipt(path, url))
            except requests.RequestException as exc:
                results[key] = dict(
                    status="archive request failed", url=url, error=type(exc).__name__
                )
    print(
        f"{sum('path' in row for row in results.values())}/{len(jobs)} {next(iter(jobs.values()))[2]} retrieved",
        flush=True,
    )
    return results


def assemble(cache, target, inventory):
    ids = [row["dp_id"] for row in inventory]
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Expected distinct ESO tile identifiers")
    links = fetch_products(
        cache,
        {
            k: (
                f"{DATALINK}?{urlencode(dict(ID=k))}",
                f"{path_slug(k)}_links.xml",
                "archive_datalink",
            )
            for k in ids
        },
    )
    links = {
        k: datalink_products(row) if "path" in row else dict(datalink=row)
        for k, row in links.items()
    }
    jobs = {}
    for k, row in links.items():
        if not row.get("filename", "").endswith(("_st_tl.fits", "_st_tl.fits.fz")):
            continue
        mask = row.get("auxiliaries", {}).get("weight", {})
        if mask:
            jobs[k, "science"] = (
                cutout_url(k, target, CUTOUT_RADIUS),
                f"{path_slug(k)}_science.fits",
                "science_cutout",
            )
            jobs[k, "confidence"] = (
                cutout_url(mask["id"], target, CUTOUT_RADIUS),
                f"{path_slug(mask['id'])}_confidence.fits",
                "confidence_cutout",
            )
    if not jobs:
        raise ValueError("No ESO tiles with DataLink confidence-map matches")
    pixels = fetch_products(cache, jobs)
    return [
        dict(
            metadata=row,
            product_id=k,
            links=links[k],
            science=pixels.get((k, "science"), {}),
            confidence=pixels.get((k, "confidence")),
        )
        for row, k in zip(inventory, ids, strict=True)
    ]


def tile_photometry(products, target):
    axis = np.arange(-CENTER, CENTER + 1) * SCALE * u.arcsec
    grid = target.spherical_offsets_by(*np.meshgrid(axis, axis))
    observations, images, used = [], {}, set()
    for row in products:
        block = row["metadata"]
        key = row["product_id"]
        headers, image = pixel_image(row, target, grid, metadata_in_primary=False)
        parents = set(row["links"].get("progenitors", ()))
        record = dict(
            product_id=key,
            start_utc=Time(float(block["t_min"]), format="mjd", scale="utc").isot,
            exposure_s=float(block["t_exptime"]),
            pawprint_progenitors=sorted(parents),
            **headers,
        )
        observations.append(record)
        if image is None:
            continue
        if not parents or used.intersection(parents):
            raise ValueError(f"Missing or shared pawprints for ESO tile {key}")
        matching = {}
        for seeing in (PRIMARY_SEEING, CHECK_SEEING):
            frame = smooth(image, record["seeing_arcsec"], seeing)
            phot = measure(frame, seeing)
            if phot is not None:
                matching[seeing] = (frame, phot["local_scatter_njy"] ** -2)
        if len(matching) == 2:
            images[key] = matching
            used.update(parents)
            record["status"] = "used"
        else:
            record["status"] = "target or local controls lack usable pixels"
    return observations, images


def plot_event(panels, date, values):
    fig = Figure(figsize=(10.4, 3.8), layout="constrained")
    axes = fig.subplots(1, 3)
    half = 27
    side = (half + 0.5) * SCALE
    stamps = [
        array[CENTER - half : CENTER + half + 1, CENTER - half : CENTER + half + 1]
        for array in panels
    ]
    limit = np.nanpercentile(np.abs(stamps[:2]), 98.5)
    diff_limit = np.nanpercentile(np.abs(stamps[2]), 98.5)
    for ax, stamp, title in zip(
        axes, stamps, ("ESO H tile", "Other-night H tiles", "Difference"), strict=True
    ):
        diff = title == "Difference"
        ax.imshow(
            stamp,
            origin="lower",
            extent=(-side, side, -side, side),
            cmap="RdBu_r" if diff else "gray",
            vmin=-diff_limit if diff else -limit / 4,
            vmax=diff_limit if diff else limit,
        )
        ax.add_patch(Circle((0, 0), APERTURE, ec="#34d399", fc="none", lw=1.5))
        ax.set(title=title, xlabel="East offset (arcsec)", ylabel="North offset (arcsec)")
    result = values["difference"]
    fig.suptitle(
        f"{date} VISTA VIDEO H at JADES 103607 · "
        f"{result['signed_njy'] / 1000:+.2f} ± {result['local_scatter_njy'] / 1000:.2f} µJy"
    )
    return fig


def main():
    source = json.loads(SOURCE.read_text(encoding="utf-8"))
    date = source["peak_controls"]["strongest_date_utc"]
    target = SkyCoord(*source["position_icrs_deg"], unit="deg")
    point = f"POINT('ICRS',{target.ra.deg:.10f},{target.dec.deg:.10f})"
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    eso = eso_tiles(cache, point)
    cadc = cadc_coverage(cache, point, date)
    products = assemble(cache, target, eso["rows"])
    write_json(
        OUT / f"{TAG}_products.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            eso=eso,
            cadc=cadc,
            products=products,
            position_icrs_deg=source["position_icrs_deg"],
            utc_interval=INTERVAL,
            cutout_radius_deg=CUTOUT_RADIUS,
        ),
    )
    audits, images = tile_photometry(products, target)
    results = {}
    for seeing in (PRIMARY_SEEING, CHECK_SEEING):
        nightly, panels, _ = summarize_nights(audits, images, seeing)
        if date not in panels or len(panels) < 8:
            raise ValueError("Missing the VISTA residual tile or an adequate other-night reference")
        event = next(row for row in nightly if row["date_utc"] == date)
        results[str(seeing)] = dict(
            nightly=nightly, strongest=temporal_controls(nightly), event_night=event
        )
        print(
            seeing,
            len(panels),
            event["difference"]["signed_njy"],
            event["difference"]["local_scatter_njy"],
            flush=True,
        )
        if seeing == PRIMARY_SEEING:
            save_figure(plot_event(panels[date], date, event), FIGURES / TAG)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            pawprint_history_sha256=digest(SOURCE),
            product_receipts_sha256=digest(OUT / f"{TAG}_products.json"),
            date_utc=date,
            tile_audits=audits,
            psf_matched=results,
            scope="Tiles combine pawprints and share the event photons with the pawprint analysis. "
            "Other dates form leave-one-night-out references. Errors use local aperture scatter. "
            "CADC ObsCore footprints establish metadata coverage only.",
        ),
    )


if __name__ == "__main__":
    main()
