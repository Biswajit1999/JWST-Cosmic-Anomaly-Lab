"""Resolve the archival Hubble scene around the JADES 103607 difference source."""

import csv
import json
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from download_jades_103607_susi_calibration import HLF, VIZIER
from download_jwst_cross_detector import API, OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_acs_history import SOURCE
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import summarize
from measure_jwst_brightening_offset import fit_core, match_pair, patch, prepare_pair
from measure_jwst_epoch_candidate import pixel_scale, verified_path
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from vet_jwst_field_b_candidate import FIGURES, vet_mosaic

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_optical_scene"
OFFSET = OUT / "module_b_001_excess_position.json"
SIZE = 8
APERTURE = (.12, .20, .30)
CORE_RADIUS = .16
WCS_FILTERS = ("F606W", "F814W")
ANCHOR_RADIUS = 5
HLF_IDS = (90752, 90713, 90648)
ARCHIVE_LIMIT = 250


def inputs(cache, sky):
    ra, dec = sky.ra.deg, sky.dec.deg
    params = {
        "-source": HLF, "-c": f"{ra} {dec}", "-c.rs": 12, "-out.max": ARCHIVE_LIMIT,
        "-sort": "_r", "-oc.form": "d", "-out.add": "_r,_RAJ2000,_DEJ2000",
        "-out": "Seq,RAGdeg,DEGdeg,F606W,e_F606W,F775W,e_F775W,F814W,e_F814W,Flag,Use1",
    }
    hlf_url = VIZIER + "?" + urlencode(params)
    hst_url = API + "/thumb?" + urlencode(dict(
        ra=ra, dec=dec, size=SIZE, filters="f606w,f814w", all_filters=False, output="fits_weight",
    ))
    products = {}
    for name, url, suffix, version in (
        ("hlf", hlf_url, "tsv", "Hubble Legacy Field GOODS-S catalogue v2.1"),
        ("hst", hst_url, "fits", "DJA archival HST SCI and WHT cutouts"),
    ):
        path = cache.fetch(url, f"cross_detector/{TAG}_{name}.{suffix}", survey="HST GOODS-S",
                           version=version, kind=f"observed_optical_{name}")
        products[name] = receipt(path, url)
    return products


def catalogue(product, target):
    body = verified_path(product).read_text(encoding="utf-8-sig")
    lines = [line for line in body.splitlines() if line.strip() and not line.startswith("#")]
    if f"#Name: {HLF}" not in body or not 3 < len(lines) < ARCHIVE_LIMIT + 3:
        raise ValueError("Unexpected HLF catalogue result")
    filters = ("F606W", "F775W", "F814W")
    columns = (*filters, *(f"e_{b}" for b in filters))
    units = dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))
    if any(units[key] != "0.3631uJy" for key in columns):
        raise ValueError("Unexpected HLF flux units")
    results = []
    for row in csv.DictReader([lines[0], *lines[3:]], delimiter="\t"):
        if not row["RAGdeg"].strip() or not row["DEGdeg"].strip():
            continue
        old = SkyCoord(float(row["_RAJ2000"]), float(row["_DEJ2000"]), unit="deg", frame="fk5")
        xy = [float(row[k]) for k in ("RAGdeg", "DEGdeg")]
        corrected = SkyCoord(*xy, unit="deg")
        flux = {key: float(row[key]) * 363.1 if row[key].strip() else None for key in columns}
        results.append(dict(
            hlf_id=int(row["Seq"]), original_fk5_deg=[old.ra.deg, old.dec.deg],
            original_separation_arcsec=float(target.separation(old).arcsec),
            gaia_corrected_icrs_deg=xy,
            gaia_corrected_separation_arcsec=float(target.separation(corrected).arcsec),
            sextractor_flag=int(row["Flag"]),
            flux_njy={key: flux[key] for key in filters},
            flux_error_njy={key: flux[f"e_{key}"] for key in filters},
        ))
    return sorted(results, key=lambda x: x["gaia_corrected_separation_arcsec"])


def hst_images(product):
    images = {}
    with fits.open(verified_path(product)) as hdus:
        for band in WCS_FILTERS:
            science, weight = [
                next(h for h in hdus if h.name == band and h.header.get("EXTVER") == version)
                for version in ("SCI", "WHT")
            ]
            if science.data.shape != weight.data.shape or science.header.get("INSTRUME") != "ACS":
                raise ValueError("Unexpected HST science and weight products")
            wcs = WCS(science.header).celestial
            other = WCS(weight.header).celestial
            reference_pixels = np.array([20., science.data.shape[1] / 2])
            points = other.world_to_pixel(wcs.pixel_to_world(reference_pixels, reference_pixels))
            if np.max(abs(np.asarray(points) - reference_pixels)) > 1e-5:
                raise ValueError("HST weight map has a mismatched WCS")
            native = np.where(weight.data > 0, science.data, np.nan)
            # The F814W mosaic has no explicit BUNIT/PHOTFNU, so only use its pixel geometry.
            factor = float(science.header["PHOTFNU"]) * 1e9 if band == "F606W" else None
            if band == "F606W" and (science.header.get("BUNIT"), factor) != ("10.0*nanoJansky", 10):
                raise ValueError("Unexpected F606W calibration")
            members = dict(
                hst_exposure_members=[science.header[k] for k in science.header if k.startswith("FLT")],
                header_global_exposure_s=science.header["EXPTIME"],
                pixel_scale_arcsec=pixel_scale(wcs), factor_njy_per_native_pixel_unit=factor,
            )
            images[band] = (native * factor if factor is not None else native, wcs, members)
    return images


def core_fit(image, wcs, sky, radius=CORE_RADIUS):
    x, y = map(float, wcs.world_to_pixel(sky))
    scale = pixel_scale(wcs)
    margin = int(np.ceil(radius / scale)) + 2
    if not (margin <= x < image.shape[1] - margin and margin <= y < image.shape[0] - margin):
        return None
    fit = fit_core(*patch(image, x, y, scale, radius), radius)
    if fit is None:
        return None
    dx, dy = np.asarray(fit["offset_xy_arcsec"]) / scale
    return wcs.pixel_to_world(x+dx, y+dy), fit


def centroid_audit(image, wcs, catalogue_rows, band):
    anchors = []
    radii = []
    for row in catalogue_rows:
        offset = row["gaia_corrected_separation_arcsec"]
        flux = row["flux_njy"][band]
        if not (0.85 < offset < ANCHOR_RADIUS and flux is not None and flux > 25
                and row["sextractor_flag"] == 0):
            continue
        sky = SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
        measured = core_fit(image, wcs, sky, radius=.20)
        if measured is None:
            continue
        pos, _ = measured
        original = SkyCoord(*row["original_fk5_deg"], unit="deg", frame="fk5")
        east, north = sky.spherical_offsets_to(pos)
        anchors.append(dict(
            id=row["hlf_id"], separation_from_legacy_arcsec=float(pos.separation(original).arcsec),
            separation_from_gaia_arcsec=float(pos.separation(sky).arcsec),
            gaia_to_image_offset_east_north_arcsec=[east.arcsec, north.arcsec],
        ))
        radii.append(pos.separation(sky).arcsec)
    if len(anchors) < 5:
        raise ValueError("Insufficient independent field cores for the HST astrometric check")
    offsets = np.asarray([r["gaia_to_image_offset_east_north_arcsec"] for r in anchors])
    common = np.median(offsets, axis=0)
    return dict(
        reference_cores=anchors, median_separation_legacy_arcsec=float(np.median([
            r["separation_from_legacy_arcsec"] for r in anchors
        ])), median_separation_gaia_arcsec=float(np.median(radii)),
        measured_common_offset_east_north_arcsec=common.tolist(),
        residual_radius68_arcsec=float(np.quantile(np.linalg.norm(offsets-common, axis=1), .68)),
    )


def scene_fluxes(image, wcs, target, rows):
    scale = pixel_scale(wcs)
    offsets = np.arange(-6.4, 6.41, .48)
    east, north = np.meshgrid(offsets, offsets)
    radius = np.hypot(east, north)
    sky = target.spherical_offsets_by(east[(radius > 1.3) & (radius < 7)] * u.arcsec,
                                     north[(radius > 1.3) & (radius < 7)] * u.arcsec)
    xy = np.asarray(wcs.world_to_pixel(sky)).T
    sources = SkyCoord([r["gaia_corrected_icrs_deg"] for r in rows], unit="deg")
    source_xy = np.asarray(wcs.world_to_pixel(sources)).T
    distance = cKDTree(source_xy).query(xy)[0] * scale
    blanks = np.asarray([
        aperture(image, x, y, *(np.asarray(APERTURE) / scale))[0]
        for x, y in xy[distance > .34]
    ])
    definitions = [("transient", target)] + [(str(r["hlf_id"]), pos) for r, pos in zip(rows, sources, strict=True)
                                            if r["hlf_id"] in HLF_IDS]
    results = {}
    for key, pos in definitions:
        x, y = wcs.world_to_pixel(pos)
        value, coverage = aperture(image, float(x), float(y), *(np.asarray(APERTURE) / scale))
        results[key] = dict(fraction_of_aperture_covered=coverage, **summarize(value, blanks))
    return results


def jwst_difference(data, target):
    # Use the same quiescent visit and pair registration as the published offset measurement.
    band = "F200W"
    base_visit, high_visit = "jw08060001001", data["bright_visit"]
    records = {
        r["visit"]: r for r in data["mosaic_products"]
        if r["band"] == band and r["visit"] in (base_visit, high_visit)
    }
    sky = [target.ra.deg, target.dec.deg]
    old, new = (vet_mosaic(records[visit], sky)[0]
                for visit in (base_visit, high_visit))
    a, b, wcs, x, y, origin, scale, a_to_b = prepare_pair(old, new, .20)
    quiet, _, diff = match_pair(a, b, a_to_b, scale, 0.)
    fit = fit_core(*patch(diff, x, y, scale, .20), .20)
    if fit is None:
        raise ValueError("Unable to recover the published F200W difference core")
    dx, dy = np.asarray(fit["offset_xy_arcsec"]) / scale
    event = wcs.pixel_to_world(x + dx + origin[0], y + dy + origin[1])
    return quiet, diff, wcs, origin, event, records


def compare_native_frames(image, hst_wcs, jwst, rows, source_ids, hst_peak):
    quiet, _, jwst_wcs, origin, event, _ = jwst
    ox, oy = origin
    local_wcs = jwst_wcs.slice(np.s_[oy:oy+quiet.shape[0], ox:ox+quiet.shape[1]])
    references = []
    for row in rows:
        if row["hlf_id"] not in source_ids:
            continue
        coordinate = SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
        hst_core = core_fit(image, hst_wcs, coordinate, radius=.20)
        jwst_core = core_fit(quiet, local_wcs, coordinate, radius=.20)
        if hst_core is None or jwst_core is None:
            continue
        east, north = hst_core[0].spherical_offsets_to(jwst_core[0])
        references.append(dict(hlf_id=row["hlf_id"], hst_to_jwst_east_north_arcsec=[east.arcsec, north.arcsec]))
    if len(references) < 4:
        return dict(status="too few acceptable optical and near-infrared field matches", references=references)
    values = np.array([r["hst_to_jwst_east_north_arcsec"] for r in references])
    shift = np.median(values, axis=0)
    residuals = np.linalg.norm(values-shift, axis=1)
    projected_core = hst_peak.spherical_offsets_by(*(shift*u.arcsec))
    return dict(
        status="measured", references=references, hst_to_jwst_median_shift_arcsec=shift.tolist(),
        reference_residual_radius68_arcsec=float(np.quantile(residuals, .68)),
        separation_from_f200w_excess_after_field_shift_arcsec=float(projected_core.separation(event).arcsec),
        scope="Field-core comparison includes colour-dependent galaxy morphology in its residuals.",
    )


def display_grid(target, half, scale):
    offsets = np.arange(-half, half + 1) * scale
    east, north = np.meshgrid(offsets, offsets)
    return target.spherical_offsets_by(east * u.arcsec, north * u.arcsec)


def render_stamp(image, wcs, origin, grid):
    x, y = wcs.world_to_pixel(grid)
    return map_coordinates(image, [y-origin[1], x-origin[0]], order=1, prefilter=False, cval=np.nan)


def plot(images, jwst, target, rows, peaks):
    fig = Figure(figsize=(10.2, 6.9), layout="constrained")
    row_axes = fig.subplots(2, 2).ravel()
    quiet, diff, nwcs, origin, event, _ = jwst
    grid = display_grid(target, half=47, scale=.025)
    extent = np.array([-.025*47.5, .025*47.5] * 2)
    plot_rows = [(b, images[b][0], images[b][1], (0, 0)) for b in WCS_FILTERS]
    plot_rows += [("F200W · quiescent", quiet, nwcs, origin), ("F200W · October excess", diff, nwcs, origin)]
    for ax, (band, image, wcs, offset) in zip(row_axes, plot_rows, strict=True):
        observed = render_stamp(image, wcs, offset, grid)
        limit = np.nanpercentile(abs(observed), 99.55)
        difference = band == "F200W · October excess"
        ax.imshow(observed, origin="lower", extent=extent, cmap="RdBu_r" if difference else "magma",
                  vmin=-limit if difference else -.10*limit, vmax=limit)
        for row in rows:
            if row["hlf_id"] not in HLF_IDS[:2]:
                continue
            sky = SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
            e, n = target.spherical_offsets_to(sky)
            ax.add_patch(Circle((e.arcsec, n.arcsec), .075, ec="#63e6ce", fill=False, lw=1.0))
            if band == "F606W":
                ax.annotate(str(row["hlf_id"]), (e.arcsec, n.arcsec),
                            xytext=(7, 6), textcoords="offset points", color="white", fontsize=9)
        e, n = target.spherical_offsets_to(event)
        ax.scatter(e.arcsec, n.arcsec, marker="+", s=64, color="#f399da", linewidths=1.55)
        if band in peaks:
            e, n = target.spherical_offsets_to(peaks[band])
            ax.scatter(e.arcsec, n.arcsec, s=16, fc="none", ec="white")
        ax.set(xlabel="East offset (arcsec)", ylabel="North offset (arcsec)",
               title=f"HST ACS {band}" if band in WCS_FILTERS else f"JWST NIRCam {band}")
    fig.suptitle("Archival optical structure at JADES 103607\n"
                 "Cyan circles mark Gaia-corrected HLF positions · pink cross marks the 2026 excess")
    save_figure(fig, FIGURES / TAG)


def main():
    target = SkyCoord(*json.loads(SOURCE.read_text())["icrs_deg"], unit="deg")
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    products = inputs(cache, target)
    hlf = catalogue(products["hlf"], target)
    images = hst_images(products["hst"])
    jwst = jwst_difference(json.loads(OFFSET.read_text()), target)
    event = jwst[4]
    measurements, peaks = {}, {}
    for band, (image, wcs, model) in images.items():
        measured = core_fit(image, wcs, target, radius=.19)
        if measured is not None:
            pos, _ = measured
            peaks[band] = pos
            model["optical_core_icrs_deg"] = [pos.ra.deg, pos.dec.deg]
            model["separation_from_f200w_excess_arcsec"] = float(pos.separation(event).arcsec)
        model["astrometry"] = centroid_audit(image, wcs, hlf, band)
        if measured is not None:
            source_ids = {r["id"] for r in model["astrometry"]["reference_cores"]}
            model["cross_band_registration"] = compare_native_frames(
                image, wcs, jwst, hlf, source_ids, peaks[band],
            )
        measurements[band] = model
    for row in hlf:
        coord = SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
        row["separation_from_f200w_excess_arcsec"] = float(coord.separation(event).arcsec)
    f606 = images["F606W"]
    measurements["F606W"]["fixed_position_photometry"] = scene_fluxes(f606[0], f606[1], target, hlf)
    plot(images, jwst, target, hlf, peaks)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_source_sha256=text_digest(SOURCE), offset_input_sha256=text_digest(OFFSET),
        position_icrs_deg=[target.ra.deg, target.dec.deg],
        f200w_excess_icrs_deg=[event.ra.deg, event.dec.deg], products=products,
        jwst_mosaics=jwst[-1], catalogue_sources=hlf, hst_measurements=measurements,
        f606w_aperture_and_background_radii_arcsec=APERTURE,
        scope="Resolved, multi-epoch HST scene with Gaia-corrected HLF v2.1 coordinates. "
        "The figure uses the delivered WCS. A separate translation check uses nearby field cores. "
        "Optical and infrared cores can trace different "
        "parts of a galaxy. The image correspondences do not determine the transient's physical "
        "association or classify the event. HST coadd fluxes do not measure the October 2026 event.",
    ))


if __name__ == "__main__":
    main()
