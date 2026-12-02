"""Check a public HATS snapshot of Rubin's Prompt Products Database."""

import json
from collections import Counter
from datetime import datetime
from urllib.parse import urlencode, urljoin

import astropy.units as u
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy_healpix import HEALPix
from check_jades_103607_einstein_probe import POSITION, STORAGE_MIB
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.dates import DateFormatter
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from requests import HTTPError
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_rubin_ppdb"
BASE = "https://data.lsdb.io/hats/rubin_ppdb/"
FINK_CUTOUTS = "https://api.lsst.fink-portal.org/api/v1/cutouts"
FINK = OUT / "module_b_001_rubin_2026_alerts.json"
RADII = (5, 120)
EVENT_DATES = ("2026-10-01", "2026-11-30")
END_BUFFER_ARCSEC = 60
FORCED = "diaForcedSource"
DETECTIONS = "diaSource"
COMMON_FIELDS = (
    "ra", "dec", "visit", "detector", "band", "midpointMjdTai", "psfFlux", "psfFluxErr",
    "scienceFlux", "scienceFluxErr", "timeWithdrawnMjdTai",
)
FLUX_FLAGS = (
    "psfFlux_flag", "centroid_flag", "isDipole", "pixelFlags_bad", "pixelFlags_offimage",
    "pixelFlags_nodataCenter", "pixelFlags_saturatedCenter", "pixelFlags_interpolatedCenter",
    "pixelFlags_suspectCenter", "pixelFlags_streakCenter", "pixelFlags_injected",
    "pixelFlags_injected_template", "glint_trail",
)
BAND_COLORS = dict(u="#845498", g="#238764", r="#b84b4b", i="#25648b", z="#b77826", y="#674265")


def pin(cache, url, name):
    stamp = name.endswith(".fits")
    path = cache.fetch(url, f"rubin_ppdb/{name}", survey="Vera C. Rubin Observatory",
                       version="Fink alert archive" if stamp else "LINCC HATS PPDB",
                       kind="observed_alert_stamp" if stamp else "public_catalog")
    return path, receipt(path, url)


def properties(path):
    return dict(
        line.split("=", 1) for line in path.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    )


def shards(cache, point):
    collection_path, collection = pin(cache, urljoin(BASE, "collection.properties"),
                                      "collection.properties")
    meta = properties(collection_path)
    table = urljoin(BASE, meta["hats_primary_table_url"] + "/")
    path, table_receipt = pin(cache, urljoin(table, "hats.properties"), "hats.properties")
    metadata = properties(path)
    path, partition_receipt = pin(cache, urljoin(table, "partition_info.csv"), "partition_info.csv")
    partition_index = pd.read_csv(path)
    if partition_index.duplicated().any():
        raise ValueError("HATS index contains duplicate partitions")
    parts = []
    for order, rows in partition_index.groupby("Norder"):
        h = HEALPix(nside=2**int(order), order="nested", frame="icrs")
        partition_cone = (RADII[1]+END_BUFFER_ARCSEC)*u.arcsec
        for n in sorted(set(rows["Npix"]).intersection(h.cone_search_skycoord(point, partition_cone))):
            relative = f"dataset/Norder={order}/Dir={n//10_000*10_000}/Npix={n}.parquet"
            path, product = pin(cache, urljoin(table, relative), f"order{order}_pixel{n}.parquet")
            parts.append((path, product, int(order), int(n)))
    if not parts:
        raise ValueError("No HATS parent-pixel shard intersects the buffered position")
    return parts, dict(collection=collection, table=table_receipt, partitions=partition_receipt,
                       partition_count=len(partition_index), snapshot=metadata["hats_creation_date"],
                       all_sky_catalog_rows=int(metadata["hats_nrows"]))


def numeric(value):
    return float(value) if value is not None and np.isfinite(value) else None


def curve(row, column, origin):
    nested = row[column]
    if nested is None:
        return []
    id_key = column+"Id"
    fields = [id_key, *COMMON_FIELDS]
    if column == DETECTIONS:
        fields.extend(("snr", "exposureTime", *FLUX_FLAGS))
    photometry = []
    for values in zip(*(nested[key] for key in fields), strict=True):
        pixels = dict(zip(fields, values, strict=True))
        coordinates = SkyCoord(pixels["ra"], pixels["dec"], unit="deg")
        mjd = float(pixels["midpointMjdTai"])
        when = Time(mjd, scale="tai", format="mjd").utc.isot
        net, error = numeric(pixels["psfFlux"]), numeric(pixels["psfFluxErr"])
        flux, flux_err = numeric(pixels["scienceFlux"]), numeric(pixels["scienceFluxErr"])
        photometry.append(dict(
            row_id=str(pixels[id_key]), midpoint_tai_mjd=mjd, utc=when, band=pixels["band"],
            visit=int(pixels["visit"]), detector=int(pixels["detector"]),
            position_icrs_deg=[coordinates.ra.deg, coordinates.dec.deg],
            separation_arcsec=float(origin.separation(coordinates).arcsec),
            difference_njy=net, difference_error_njy=error, science_njy=flux,
            science_error_njy=flux_err,
            time_withdrawn_tai_mjd=numeric(pixels["timeWithdrawnMjdTai"]),
            reported_snr=numeric(pixels.get("snr")),
            exposure_s=numeric(pixels.get("exposureTime")),
            detected_source_flags=[key for key in FLUX_FLAGS if pixels.get(key)],
        ))
    return sorted(photometry, key=lambda item: item["midpoint_tai_mjd"])


def objects(shard_list, point):
    observed, members, shard_stats = [], set(), []
    for path, product, order, pixel in shard_list:
        parquet = pq.ParquetFile(path)
        columns = ["diaObjectId", "ra", "dec", "nDiaSources", "firstDiaSourceMjdTai",
                   "lastDiaSourceMjdTai"]
        summary = parquet.read(columns=columns).to_pandas()
        sky = SkyCoord(summary["ra"], summary["dec"], unit="deg")
        separation = sky.separation(point).arcsec
        indices = np.flatnonzero(separation <= RADII[1]+END_BUFFER_ARCSEC)
        shard_stats.append(dict(product=product, order=order, pixel=pixel, rows=len(summary),
                                buffered_cone_objects=len(indices)))
        if len(indices) == 0:
            continue
        subcolumns = [*columns, DETECTIONS, FORCED]
        records = parquet.read(columns=subcolumns).take(indices).to_pylist()
        for index, row in zip(indices, records, strict=True):
            id_ = str(row["diaObjectId"])
            if id_ in members:
                raise ValueError(f"Duplicate DiaObject in selected primary shards: {id_}")
            members.add(id_)
            detections, forced = [curve(row, column, point) for column in (DETECTIONS, FORCED)]
            if separation[index] > RADII[1] and not any(
                item["separation_arcsec"] <= RADII[1] for item in [*detections, *forced]
            ):
                continue
            observed.append(dict(
                dia_object_id=id_, ra=row["ra"], dec=row["dec"],
                separation_arcsec=float(separation[index]), table_n_detections=row["nDiaSources"],
                detections=detections, forced=forced,
            ))
    return sorted(observed, key=lambda item: item["separation_arcsec"]), shard_stats


def event_window(rows):
    return [
        row for row in rows
        if EVENT_DATES[0] <= row["utc"] < EVENT_DATES[1] and row["time_withdrawn_tai_mjd"] is None
        and row["separation_arcsec"] <= RADII[1]
    ]


def cutout_extent(path, row, point):
    with fits.open(path) as hdus:
        data, header = hdus[0].data, hdus[0].header
        if data.ndim != 2 or header["BUNIT"].strip() != "nJy":
            raise ValueError("Expected a calibrated alert stamp in nJy")
        frame = WCS(header)
        ny, nx = data.shape
        crval = SkyCoord(*frame.wcs.crval, unit="deg")
        centroid = SkyCoord(*row["position_icrs_deg"], unit="deg")
        if centroid.separation(crval).arcsec > 1:
            raise ValueError("Fink stamp reference position does not match its alert")
        corners = np.array([[-.5, -.5], [nx-.5, -.5], [nx-.5, ny-.5], [-.5, ny-.5]])
        offsets = (corners - frame.wcs.crpix + 1) @ frame.pixel_scale_matrix.T
        radius = 3600 * np.linalg.norm(offsets, axis=1).max()
        distance = point.separation(crval).arcsec
        if frame.has_celestial:
            x, y = frame.world_to_pixel(point)
            contains = bool(-.5 <= x <= nx-.5 and -.5 <= y <= ny-.5)
        else:
            # Some Fink cutouts retain the local scale and reference but omit CTYPE.
            # Reject well-separated stamps. A possible in-stamp position needs full WCS.
            contains = False if distance > 1.1*radius else None
        return dict(shape_yx=[ny, nx], celestial_wcs_available=frame.has_celestial,
                    projected_corner_radius_arcsec=float(radius),
                    reference_offset_arcsec=float(distance), contains_target=contains), data.copy()


def inspect_stamps(cache, found, point):
    nearby = sorted(
        (row for item in found for row in event_window(item["detections"])),
        key=lambda row: row["separation_arcsec"],
    )
    coverage, closest = [], {}
    for i, row in enumerate(nearby):
        for kind in (("Science", "Difference") if i == 0 else ("Science",)):
            source_id = row["row_id"]
            args = urlencode({"diaSourceId": source_id, "kind": kind, "output-format": "FITS"})
            url = f"{FINK_CUTOUTS}?{args}"
            record = dict(dia_source_id=source_id, kind=kind, utc=row["utc"])
            try:
                path, product = pin(cache, url, f"{source_id}_{kind}.fits")
            except HTTPError as exc:
                if exc.response.status_code != 404:
                    raise
                coverage.append(dict(**record, status="no Fink stamp", url=url))
                continue
            if path.stat().st_size == 0:
                coverage.append(dict(**record, status="empty Fink stamp response", product=product))
                continue
            result, image = cutout_extent(path, row, point)
            coverage.append(dict(**record, status="checked", product=product, **result))
            if i == 0:
                closest[kind] = image
    if len(closest) == 2:
        draw_nearest_stamp(closest, nearby[0])
    return coverage


def draw_nearest_stamp(images, row):
    fig = Figure(figsize=(7.3, 4.2), layout="constrained")
    for ax, (kind, image) in zip(fig.subplots(1, 2), images.items(), strict=True):
        lo, hi = np.nanpercentile(image, [2, 98])
        if kind == "Difference":
            hi = max(abs(lo), abs(hi))
            lo = -hi
        mesh = ax.imshow(image, origin="lower", cmap="RdBu_r" if kind == "Difference" else "viridis",
                         vmin=lo, vmax=hi, interpolation="nearest")
        ax.set(title=f"{kind} · {row['band']} band", xlabel="Cutout x pixel")
        ax.set_ylabel("Cutout y pixel")
        fig.colorbar(mesh, ax=ax, shrink=.76, label="nJy per pixel")
    fig.suptitle(f"Nearest Rubin alert · {row['utc'][:10]}", fontsize=12)
    fig.supxlabel(f"JWST position is {row['separation_arcsec']:.2f} arcsec from the alert",
                  fontsize=10)
    save_figure(fig, FIGURES / (TAG+"_nearest_alert"))


def draw(point, rows):
    fig = Figure(figsize=(11.2, 5.2), layout="constrained")
    sky, timeline = fig.subplots(1, 2, gridspec_kw={"width_ratios": (1, 1.5)})
    for rad, color, style in [(RADII[0], "#4d5260", "-"), (RADII[1], ".6", "--")]:
        sky.add_patch(Circle((0, 0), rad, edgecolor=color, facecolor="none", ls=style, lw=.9))
    sky.plot(0, 0, "+", color="#232323", markersize=9)
    markers = {"detections": "o", "forced": "s"}
    bands = set()
    objects_with_rows = 0
    for item in rows:
        other = SkyCoord(item["ra"], item["dec"], unit="deg")
        east, north = [a.arcsec for a in point.spherical_offsets_to(other)]
        surveys = {key: event_window(item[key]) for key in markers}
        has_measurements = any(surveys.values())
        if item["separation_arcsec"] <= RADII[1]:
            sky.scatter(east, north, s=19, marker="o", color="#125b70" if has_measurements else ".73")
        objects_with_rows += has_measurements
        for key, subset in surveys.items():
            for phot in subset:
                f, e, band = phot["difference_njy"], phot["difference_error_njy"], phot["band"]
                if f is None or e is None or e <= 0:
                    continue
                bands.add(band)
                epoch = datetime.fromisoformat(phot["utc"])
                timeline.errorbar(epoch, f/1000, yerr=e/1000, color=BAND_COLORS[band], alpha=.65,
                                  marker=markers[key], ms=3.7, capsize=1.5)
    sky.set(xlim=(130, -130), ylim=(-130, 130), aspect="equal",
            xlabel="East offset (arcsec)", ylabel="North offset (arcsec)",
            title="Catalogued difference-image objects")
    sky.grid(alpha=.12)
    sky.legend(handles=[
        Line2D([], [], marker="+", ls="", color="#232323", label="JWST position"),
        Line2D([], [], marker="o", ls="", color="#125b70", label="October–November photometry"),
        Line2D([], [], marker="o", ls="", color=".73", label="Other catalogued objects"),
    ], loc="upper right", fontsize=7, frameon=False)
    timeline.axhline(0, color=".5", lw=.7)
    for day in ("2026-10-09", "2026-10-10", "2026-11-24"):
        timeline.axvline(datetime.fromisoformat(day), color="#5c6064", ls=":", lw=1)
    timeline.set(xlabel="UTC date", ylabel="Difference-image PSF flux (µJy)",
                 title=f"Measurements at {objects_with_rows} neighbouring positions")
    timeline.xaxis.set_major_formatter(DateFormatter("%d %b"))
    timeline.set_xlim(*map(datetime.fromisoformat, EVENT_DATES))
    timeline.legend(handles=[
        *[Line2D([], [], marker="o", ls="", color=BAND_COLORS[b], label=b) for b in sorted(bands)],
        Line2D([], [], marker="o", ls="", color=".35", label="Detection"),
        Line2D([], [], marker="s", ls="", color=".35", label="Forced"),
        Line2D([], [], ls=":", color="#5c6064", label="JWST dates"),
    ], loc="upper left", fontsize=8, frameon=False, ncol=2)
    fig.suptitle("Rubin PPDB observations around JADES 103607", fontsize=14)
    save_figure(fig, FIGURES / TAG)


def summary(found):
    dates = {}
    for label in ("detections", "forced"):
        subset = [row for obj in found for row in event_window(obj[label])]
        dates[label] = dict(
            rows=len(subset), visits=len({row["visit"] for row in subset}),
            days=sorted({row["utc"][:10] for row in subset}),
            counts_by_filter=dict(sorted(Counter(row["band"] for row in subset).items())),
            minimum_offset_arcsec=min((row["separation_arcsec"] for row in subset), default=None),
        )
    return dates


def main():
    origin = json.loads(POSITION.read_text(encoding="utf-8"))["icrs_deg"]
    point = SkyCoord(*origin, unit="deg")
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    selected, meta = shards(cache, point)
    found, shard_stats = objects(selected, point)
    closest = [row for row in found if row["separation_arcsec"] <= RADII[0]]
    stamps = inspect_stamps(cache, found, point)
    draw(point, found)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_sha256=text_digest(POSITION),
        fink_broker_comparison_sha256=text_digest(FINK), position_icrs_deg=origin,
        raw_storage_cap_mib=STORAGE_MIB, search_radii_arcsec=RADII,
        parent_object_extra_search_buffer_arcsec=END_BUFFER_ARCSEC, archive=meta, shards=shard_stats,
        event_window_utc_inclusive_start_exclusive_stop=EVENT_DATES,
        catalogued_objects_in_core=[row["dia_object_id"] for row in closest],
        catalogued_objects_in_context=sum(row["separation_arcsec"] <= RADII[1] for row in found),
        core_detections=[
            row["row_id"] for item in found for row in item["detections"]
            if row["separation_arcsec"] <= RADII[0] and row["time_withdrawn_tai_mjd"] is None
        ],
        core_forced_rows=[
            row["row_id"] for item in found for row in item["forced"]
            if row["separation_arcsec"] <= RADII[0] and row["time_withdrawn_tai_mjd"] is None
        ],
        neighbouring_event_records=summary(found), fink_cutout_coverage=stamps, objects=found,
        limitations=[
            "Published forced measurements use DiaObject positions. Only verified rows matchable "
            "at the search position can measure the transient.",
            "Nearby visits do not establish a footprint, measurement or sensitivity at the target.",
            "The public HATS snapshot may differ from the live TAP database and contains no visit images.",
            "Parent coordinates within 180 arcsec were screened before testing child-row coordinates.",
        ],
    ))


if __name__ == "__main__":
    main()
