"""Measure VIMOS detector coverage and historical forced optical aperture fluxes."""

import json
import re
from collections import Counter, defaultdict
from itertools import product

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from bs4 import BeautifulSoup
from download_jades_103607_vimos import TAG as INVENTORY
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from measure_jades_103607_isaac_epochs import open_raw, world
from measure_jades_103607_miri_followup import aperture, finite
from measure_jades_103607_vlt_nir import joint, summarize
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_epoch_candidate import pixel_scale, verified_path
from scipy.ndimage import gaussian_filter
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_vimos_history"
RADII = np.array([0.6, 1.72, 2.38])
MIN_CONTROLS = 20
HOST_CONTEXT = OUT / "module_b_001_optical_host.json"
R_MATCH_FWHM_ARCSEC = 1.5
HEADER_CARD = re.compile(
    r"^(?:(?:NAXIS\d*|CRVAL\d|CRPIX\d|CD\d_\d|CDELT\d|CTYPE\d|CUNIT\d|"
    r"EQUINOX|RADECSYS|RADESYS|ARCFILE|OBJECT|INSTRUME|EXPTIME|DATE-OBS)\s*=|"
    r"HIERARCH ESO DET (?:CHIP1 ID|OUT1 (?:NX|NY|PRSCX|PRSCY|OVSCX|OVSCY))\s*=)"
)


def raw_geometry(header, target, id_):
    if header.get("ARCFILE") != id_ + ".fits" or header.get("INSTRUME") != "VIMOS":
        raise ValueError(f"Unexpected raw detector header for {id_}")
    nx, ny = header["NAXIS1"], header["NAXIS2"]
    pre_x, pre_y = [header[f"ESO DET OUT1 PRSC{axis}"] for axis in "XY"]
    active_x, active_y = [header[f"ESO DET OUT1 N{axis}"] for axis in "XY"]
    post_x, post_y = [header[f"ESO DET OUT1 OVSC{axis}"] for axis in "XY"]
    if (pre_x + active_x + post_x, pre_y + active_y + post_y) != (nx, ny):
        raise ValueError(f"Detector scan and science dimensions disagree for {id_}")
    frame = world(header)
    scale = pixel_scale(frame)
    x, y = map(float, frame.world_to_pixel(target))
    left, right = pre_x - 0.5, pre_x + active_x - 0.5
    bottom, top = pre_y - 0.5, pre_y + active_y - 0.5
    edge = min(x - left, right - x, y - bottom, top - y)
    distance = np.hypot(max(left - x, x - right, 0), max(bottom - y, y - top, 0))
    return dict(
        detector=header["ESO DET CHIP1 ID"], date_obs_utc=header["DATE-OBS"],
        exposure_seconds=header["EXPTIME"], target_xy_pixel_zero_index=[x, y],
        pixel_scale_arcsec=scale, target_inside_active_pixels=bool(edge >= 0),
        signed_nearest_axis_edge_arcsec=edge * scale,
        distance_to_active_pixels_arcsec=float(distance * scale),
        raw_shape_yx=[ny, nx], active_bounds_xy=[left, right, bottom, top],
    )


def raw_exposure(row, target):
    metadata = row["metadata"]
    id_ = metadata["dp_id"]
    if "error" in row["header"]:
        return dict(id=id_, status="archive header unavailable"), None
    pre = BeautifulSoup(verified_path(row["header"]).read_bytes(), "html.parser").find("pre")
    if pre is None:
        raise ValueError(f"Archive returned no FITS header for {id_}")
    cards = [c.strip() for c in pre.get_text().splitlines() if HEADER_CARD.match(c.strip())]
    result = raw_geometry(fits.Header.fromstring("\n".join(cards), sep="\n"), target, id_)
    result.update(id=id_, filter=metadata["filter_path"], programme=metadata["prog_id"],
                  status="nominal detector geometry", aperture_photometry=None)
    if row["pixels"] is None or "error" in row["pixels"]:
        return result, None
    with open_raw(verified_path(row["pixels"]), None) as hdus:
        header = hdus[0].header
        if result["detector"] != header["ESO DET CHIP1 ID"] or not np.allclose(
            result["target_xy_pixel_zero_index"],
            raw_geometry(header, target, id_)["target_xy_pixel_zero_index"], rtol=0, atol=1e-6,
        ):
            raise ValueError(f"Published and downloaded FITS geometries disagree for {id_}")
        x, y = result["target_xy_pixel_zero_index"]
        left, right, bottom, top = result["active_bounds_xy"]
        half = 54
        xmin, xmax = max(0, round(x) - half), min(header["NAXIS1"], round(x) + half + 1)
        ymin, ymax = max(0, round(y) - half), min(header["NAXIS2"], round(y) + half + 1)
        yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
        active = (xx > left) & (xx < right) & (yy > bottom) & (yy < top)
        data = hdus[0].data[ymin:ymax, xmin:xmax].astype(float)
        image = np.where(active, data, np.nan)
    result["raw_pixel_image_inspected"] = True
    result["status"] = "raw image verified; no astrometric or flux calibration fitted"
    return result, (image, np.array([x - xmin, y - ymin]), result["pixel_scale_arcsec"])


def calibrated_exposure(row, target, controls, host=None):
    metadata = row["metadata"]
    id_ = metadata["dp_id"]
    result = dict(id=id_, collection=metadata["obs_collection"],
                  archive_mjd_utc=[float(metadata["t_min"]), float(metadata["t_max"])])
    result["first_last_utc"] = Time(result["archive_mjd_utc"], format="mjd", scale="utc").isot.tolist()
    if "error" in row["science"]:
        return dict(result, status="archive cutout unavailable", aperture=None), None
    with fits.open(verified_path(row["science"])) as hdus:
        primary = hdus[0].header
        if primary.get("ARCFILE") != id_ + ".fits":
            raise ValueError(f"Unexpected calibrated image product {id_}")
        result.update(filter=primary["FILTER"].strip(), exposure_seconds=primary["EXPTIME"],
                      flux_calibration=primary.get("FLUXCAL"))
        covered = []
        for hdu in hdus:
            if not hdu.is_image or hdu.header["NAXIS"] != 2:
                continue
            frame = world(hdu.header)
            scale = pixel_scale(frame)
            x, y = map(float, frame.world_to_pixel(target))
            image = np.where(np.isfinite(hdu.data) & (hdu.data != 0), hdu.data, np.nan)
            _, coverage = aperture(image, x, y, *(RADII / scale))
            covered.append((coverage, x, y, frame, scale, image, hdu.header))
        if not covered:
            return dict(result, status="no science cutout plane", aperture=None), None
        fraction, x, y, frame, scale, image, header = max(covered, key=lambda a: a[0])
        system = header.get("PHOTSYS", "").strip().upper()
        zp = header.get("PHOTZP")
        units = header.get("BUNIT", "").strip().upper()
        result.update(detector=header.get("EXTNAME", "PRIMARY"), target_aperture_fraction=fraction,
                      target_xy_pixel_zero_index=[finite(x), finite(y)], pixel_scale_arcsec=scale,
                      magnitude_system=system or None, zero_point_mag=zp, image_unit=units or None,
                      zero_point_uncertainty_mag=header.get("PHOTZPER"),
                      psf_fwhm_arcsec=header.get("PSF_FWHM"))
        stamp = (image, np.array([x, y]), scale)
        if (primary.get("FLUXCAL") != "ABSOLUTE" or system not in {"VEGA", "AB"}
                or units not in {"ADU", "ADU/S"} or zp is None or not np.isfinite(zp)):
            return dict(result, status="photometric zero point unavailable", aperture=None), stamp
        # Report signed billionths of the filter's magnitude-zero reference flux.
        factor = 1e9 * 10 ** (-0.4 * zp)
        grid = np.asarray(frame.world_to_pixel(controls)).T
        result["aperture"] = reference_aperture(image, x, y, grid, scale, factor)
        if result["aperture"] is None:
            return dict(result, status="insufficient finite aperture or controls"), stamp
        fwhm = result["psf_fwhm_arcsec"]
        if (result["collection"] == "VIMOS" and result["filter"] == "R"
                and fwhm is not None and 0 < fwhm < R_MATCH_FWHM_ARCSEC):
            smooth = np.sqrt(R_MATCH_FWHM_ARCSEC**2 - fwhm**2) / (2.35482 * scale)
            good = np.isfinite(image)
            weights = gaussian_filter(good.astype(float), smooth, mode="constant")
            counts = gaussian_filter(np.where(good, image, 0.0), smooth, mode="constant")
            convolved = np.full_like(counts, np.nan)
            np.divide(counts, weights, out=convolved, where=weights >= 0.985)
            result["matched_r_aperture"] = reference_aperture(convolved, x, y, grid, scale, factor)
        if result["collection"] == "GOODS_VIMOS_IMAG" and system == "AB" and host is not None:
            fit_radius = 2.6 / scale
            fwhm = float(header["PSF_FWHM"]) / scale
            anchor = np.array([x, y])
            separation = np.asarray(frame.world_to_pixel(host)) - anchor
            result["target_host_psf_fits_njy"] = {}
            for profile in ("gaussian", "moffat"):
                fit = joint(image, anchor, anchor + separation, fwhm, fit_radius, profile)
                blank = np.array([joint(image, p, p + separation, fwhm, fit_radius, profile)
                                  for p in grid])
                # The reference flux for a magnitude-zero AB source is 3631 Jy.
                conversion = factor * 3631
                result["target_host_psf_fits_njy"][profile] = dict(
                    target=summarize(fit[0] * conversion, blank[:, 0] * conversion),
                    optical_neighbor=summarize(fit[1] * conversion, blank[:, 1] * conversion),
                )
    return dict(result, status="measured"), stamp


def reference_aperture(image, x, y, grid, scale, factor):
    flux, _ = aperture(image, x, y, *(RADII / scale))
    samples = np.asarray([aperture(image, *p, *(RADII / scale))[0] for p in grid]) * factor
    good = np.isfinite(samples)
    if good.sum() < MIN_CONTROLS or not np.isfinite(flux):
        return None
    center = np.median(samples[good])
    sigma = robust_sigma(samples, MIN_CONTROLS)
    value = flux * factor - center
    depth = 5 * sigma
    return dict(
        signed_reference_billionths=float(value), local_scatter_reference_billionths=finite(sigma),
        nominal_5scatter_mag=finite(-2.5 * np.log10(depth / 1e9)) if depth > 0 else None,
        control_center_reference_billionths=float(center),
        control_samples_reference_billionths=[finite(sample) for sample in samples],
        valid_controls=int(good.sum()), signed_over_scatter=finite(value / sigma) if sigma > 0 else None,
    )


def compare_r_night(rows):
    matched = [r for r in rows if r.get("matched_r_aperture") and r["magnitude_system"] == "VEGA"]
    first = [r for r in matched if r["first_last_utc"][0].startswith("2003-11-20")]
    later = [r for r in matched if r["first_last_utc"][0] >= "2004-01-01"]
    if not first or not later:
        return None
    means = []
    for group in (first, later):
        entries = [r["matched_r_aperture"] for r in group]
        target = [m["signed_reference_billionths"] + m["control_center_reference_billionths"]
                  for m in entries]
        controls = np.asarray([m["control_samples_reference_billionths"] for m in entries], float)
        weights = np.array([m["local_scatter_reference_billionths"] for m in entries]) ** -2
        means.append((np.average(target, weights=weights), np.average(controls, weights=weights, axis=0)))
    difference = means[0][1] - means[1][1]
    good = np.isfinite(difference)
    details = dict(
        earlier_block_ids=[r["id"] for r in first], later_block_ids=[r["id"] for r in later],
        common_controls=int(good.sum()), matching_fwhm_arcsec=R_MATCH_FWHM_ARCSEC,
        uses_approximate_gaussian_seeing_matching=True, magnitude_system="VEGA",
    )
    if good.sum() < MIN_CONTROLS:
        return dict(details, signed_difference_reference_billionths=None,
                    error_reference_billionths=None, signed_over_scatter=None)
    value = means[0][0] - means[1][0] - np.median(difference[good])
    sigma = robust_sigma(difference, MIN_CONTROLS)
    return dict(
        details,
        signed_difference_reference_billionths=finite(value), error_reference_billionths=finite(sigma),
        signed_over_scatter=finite(value / sigma) if sigma > 0 else None,
        control_differences_reference_billionths=[finite(x) for x in difference],
    )


def observation_nights(rows):
    groups = defaultdict(list)
    for row in rows:
        if row["collection"] == "VIMOS" and row["status"] == "measured":
            key = row["first_last_utc"][0][:10], row["filter"], row["magnitude_system"]
            groups[key].append(row)
    output = []
    for (date, band, system), group in sorted(groups.items()):
        apertures = [r["aperture"] for r in group]
        samples = np.asarray([a["control_samples_reference_billionths"] for a in apertures],
                             dtype=float)
        good = np.isfinite(samples).all(axis=0)
        record = dict(start_date_utc=date, filter=band, magnitude_system=system,
                      observing_block_ids=[row["id"] for row in group],
                      common_controls=int(good.sum()))
        if good.sum() >= MIN_CONTROLS:
            comparisons = samples[:, good].mean(axis=0)
            scatter = robust_sigma(comparisons, MIN_CONTROLS)
            flux = np.mean([a["signed_reference_billionths"] +
                            a["control_center_reference_billionths"] for a in apertures])
            value = flux - np.median(comparisons)
            record.update(signed_reference_billionths=finite(value),
                          local_scatter_reference_billionths=finite(scatter),
                          signed_over_scatter=finite(value / scatter) if scatter > 0 else None)
        else:
            record.update(signed_reference_billionths=None,
                          local_scatter_reference_billionths=None, signed_over_scatter=None)
        output.append(record)
    return output


def image_axis(axis, stamp, title):
    image, (x, y), scale = stamp
    ny, nx = image.shape
    valid = image[np.isfinite(image)]
    if len(valid) == 0:
        axis.set_axis_off()
        return
    lo, hi = np.percentile(valid, [12, 99.5])
    axis.imshow(
        image, origin="lower", cmap="gray_r", vmin=lo, vmax=hi,
        extent=[(-x - .5) * scale, (nx - x - .5) * scale,
                (-y - .5) * scale, (ny - y - .5) * scale],
    )
    axis.set_facecolor("#dce4eb")
    axis.add_patch(Circle((0, 0), RADII[0], facecolor="none", edgecolor="#d81b60", lw=1.5))
    axis.set(xlim=(-8, 8), ylim=(-8, 8), title=title, xticks=(-6, 0, 6), yticks=(-6, 0, 6))
    axis.tick_params(labelsize=8)


def plot(raw, calibrated):
    raw_panels = [(r, im) for r, im in raw if im is not None]
    deep = [
        max(
            ((r, im) for r, im in calibrated
             if r.get("filter") == band and r["status"] == "measured"),
            key=lambda pair: pair[0]["aperture"]["nominal_5scatter_mag"] or 0,
            default=None,
        )
        for band in ("U", "V", "R", "I")
    ]
    figure = Figure(figsize=(10, 6), layout="constrained")
    axes = figure.subplots(2, 4)
    for ax, (result, stamp) in zip(axes[0], raw_panels, strict=False):
        image_axis(ax, stamp, f"Raw {result['filter']}  {result['date_obs_utc'][11:19]} UTC")
    for ax in axes[0][len(raw_panels):]:
        ax.set_axis_off()
    for ax, item in zip(axes[1], deep, strict=True):
        if item is None:
            ax.set_axis_off()
            continue
        result, stamp = item
        coadd = result["collection"] == "GOODS_VIMOS_IMAG"
        date = result["first_last_utc"][0][:10]
        image_axis(ax, stamp, f"{result['filter']}  {'GOODS coadd' if coadd else date}")
    axes[0][0].set_ylabel("CCD y offset (arcsec)")
    axes[1][0].set_ylabel("CCD y offset (arcsec)")
    figure.supxlabel("CCD x offset (arcsec)")
    figure.suptitle("JADES 103607 transient position in observed VLT/VIMOS data")
    base = FIGURES / TAG
    save_figure(figure, base)
    return [base.with_suffix(extension) for extension in (".png", ".pdf")]


def plot_epochs(rows):
    fig = Figure(figsize=(10, 4.4), layout="constrained")
    ax = fig.subplots()
    palette = {"U": "#6146a9", "B": "#215ba6", "V": "#247c5f", "R": "#b44d00",
               "I": "#a81c66", "z": "#585c67"}
    legend = []
    for band, color in palette.items():
        group = [r for r in rows if r["collection"] == "VIMOS" and r.get("filter") == band
                 and r["status"] == "measured"
                 and r["aperture"]["signed_over_scatter"] is not None]
        if not group:
            continue
        dates = Time([r["archive_mjd_utc"][0] for r in group], format="mjd", scale="utc")
        z = [r["aperture"]["signed_over_scatter"] for r in group]
        ax.errorbar(dates.to_datetime(), z, yerr=1, fmt="o", color=color, ms=4,
                    elinewidth=.7, capsize=2, alpha=.8)
        legend.append(Line2D([], [], color=color, marker="o", linestyle="none", label=band))
    ax.axhline(0, color="#555b65", lw=.8)
    ax.axhline(3, color="#a8b1ba", lw=.8, linestyle="--")
    ax.axhline(-3, color="#a8b1ba", lw=.8, linestyle="--")
    ax.set(xlabel="UTC (start of observing block)",
           ylabel="Signed aperture flux / local scatter",
           title="Historical VLT/VIMOS optical measurements at the JWST position")
    if legend:
        ax.legend(handles=legend, ncols=len(legend), frameon=False, loc="upper right")
    ax.tick_params(axis="x", labelrotation=20)
    base = FIGURES / f"{TAG}_epochs"
    save_figure(fig, base)
    return [base.with_suffix(extension) for extension in (".png", ".pdf")]


def main():
    path = OUT / f"{INVENTORY}.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    target = SkyCoord(*data["position_icrs_deg"], unit="deg")
    # Use the same aperture grid in sky coordinates for all calibrated images.
    offsets = np.array(list(product(np.arange(-18, 19, 4), repeat=2)))
    offsets = offsets[np.hypot(*offsets.T) > 4]
    controls = target.spherical_offsets_by(*(offsets.T * u.arcsec))
    nearby = json.loads(HOST_CONTEXT.read_text(encoding="utf-8"))
    host_row = next(r for r in nearby["catalogues"]["three_d_hst"]["nearby_rows"]
                    if r["ID"] == "21067")
    host = SkyCoord(host_row["RAJ2000"], host_row["DEJ2000"], unit="deg")
    raw = [raw_exposure(r, target) for r in data["raw"]]
    calibrated = [calibrated_exposure(r, target, controls, host) for r in data["calibrated"]]
    calibrated_rows = [r for r, _ in calibrated]
    raw_rows = [r for r, _ in raw]
    outputs = plot(raw, calibrated) + plot_epochs(calibrated_rows)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(), script_sha256=text_digest(__file__),
            inventory_sha256=text_digest(path), position_icrs_deg=data["position_icrs_deg"],
            radii_arcsec=RADII.tolist(), sky_control_offsets_arcsec=offsets.tolist(),
            optical_neighbor=dict(id="GOODS-S 21067", context_sha256=text_digest(HOST_CONTEXT),
                                  separation_arcsec=float(host.separation(target).arcsec),
                                  icrs_deg=[float(host.ra.deg), float(host.dec.deg)]),
            raw_quadrants_nominally_covering_target=sum(
                r.get("target_inside_active_pixels", False) for r in raw_rows
            ),
            calibrated_status_counts=dict(Counter(r["status"] for r in calibrated_rows)),
            raw=raw_rows, calibrated=calibrated_rows,
            figures=[f.relative_to(FIGURES.parent.parent).as_posix() for f in outputs],
            observing_night_apertures=observation_nights(calibrated_rows),
            r_band_2003_vs_later=compare_r_night(calibrated_rows),
            limitations=[
                "Raw headers give nominal pointings. The inspected raw frames have no "
                "independently registered astrometry, flat-field or photometric calibration.",
                "Calibrated aperture errors are spatial control scatter. No aperture correction, "
                "variance or confidence-map masking or trials correction is applied to native measurements.",
                "The R-band comparison uses Gaussian seeing matching and per-block weights from "
                "local scatter. It is exploratory, selected after inspecting the native night scores.",
                "Nightly values average same-band, same-system observing blocks on their "
                "common sky apertures. They retain shared spatial structure and carry no PSF adjustment.",
                "AB and Vega reference fluxes differ. GOODS coadds can reuse exposures from "
                "the observing-block release and constrain an exposure-weighted average.",
                "The two fixed PSFs in the GOODS images are at positions closer than the "
                "seeing FWHM. They are not a resolved or astrometrically matched decomposition.",
            ],
        ),
    )


if __name__ == "__main__":
    main()
