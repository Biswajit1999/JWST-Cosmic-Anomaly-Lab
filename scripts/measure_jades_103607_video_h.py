"""Measure time-resolved H-band variability with released VISTA VIDEO pixels."""

import json
from collections import defaultdict
from contextlib import ExitStack
from datetime import datetime

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from check_jades_103607_vista_video import H_VEGA_TO_AB
from download_jades_103607_video_h import TAG as PRODUCT_TAG
from download_jwst_cross_detector import OUT
from matplotlib.dates import DateFormatter, YearLocator
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_omegacam import (
    APERTURE,
    CENTER,
    CONTROLS,
    RATES_NJY,
    SCALE,
    applicable_hdu,
    measure,
)
from measure_jwst_brightening_offset import convolve
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_video_h_history"
INPUT = OUT / f"{PRODUCT_TAG}.json"
PRIMARY_SEEING = 1.35
CHECK_SEEING = 1.60


def pixel_image(row, target, grid, *, metadata_in_primary=True):
    if not row["science"].get("path") or not (row["confidence"] or {}).get("path"):
        return dict(status="science or released confidence pixels unavailable"), None
    with ExitStack() as stack:
        science, confidence = (stack.enter_context(fits.open(verified_path(row[plane])))
                               for plane in ("science", "confidence"))
        image, wcs = applicable_hdu(science, target)
        if image is None:
            return dict(status="position falls between usable CCDs"), None
        quality, quality_wcs = applicable_hdu(confidence, target)
        if quality is None or quality.name != image.name or quality.data.shape != image.data.shape:
            return dict(status="science and confidence cutouts have different CCD or pixel coverage"), None
        header = image.header
        metadata = science[0].header if metadata_in_primary else header
        mask_metadata = confidence[0].header if metadata_in_primary else quality.header
        if (metadata.get("FILTER"), metadata.get("INSTRUME"), header.get("BUNIT"), header["PHOTSYS"].strip().lower()) != (
            "H", "VIRCAM", "ADU", "vega"
        ):
            raise ValueError(f"Unexpected VISTA filter or photometric system for {row['product_id']}")
        if (metadata.get("ORIGFILE") != row["links"]["filename"]
                or mask_metadata.get("ORIGFILE") != row["links"]["auxiliaries"]["weight"]["filename"]
                or metadata["DATE-OBS"] != mask_metadata["DATE-OBS"]):
            raise ValueError(f"VISTA science and confidence identity differs for {row['product_id']}")
        seeing = float(header["PSF_FWHM"])
        fields = dict(chip=image.name, seeing_arcsec=seeing, ab_zeropoint=float(header["PHOTZP"])+H_VEGA_TO_AB,
                      zeropoint_error_mag=header.get("PHOTZPER"))
        if not .45 <= seeing <= PRIMARY_SEEING:
            return dict(fields, status="outside the adopted seeing interval"), None
        yy, xx = np.indices(image.data.shape)
        qx, qy = quality_wcs.world_to_pixel(wcs.pixel_to_world(xx, yy))
        offset = float(np.nanmax(np.hypot(qx-xx, qy-yy)))
        if offset > 1.5:
            return dict(fields, maximum_confidence_wcs_offset_pix=offset,
                        status="science and confidence transforms disagree"), None
        positive = np.isfinite(quality.data) & (quality.data > 0)
        mapped_quality = map_coordinates(positive.astype(float), (qy, qx), order=0, cval=0., prefilter=False)
        valid = positive & (mapped_quality > 0) & np.isfinite(image.data)
        x, y = wcs.world_to_pixel(grid)
        area = abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2
        factor = 3631e9*10**(-.4*fields["ab_zeropoint"])*SCALE**2/area
        data = map_coordinates(np.where(valid, image.data, np.nan), (y, x), order=1, cval=np.nan, prefilter=False)
        if not np.isfinite(data[CENTER, CENTER]):
            return dict(fields, maximum_confidence_wcs_offset_pix=offset,
                        status="target pixel invalid after confidence masking"), None
        return dict(fields, maximum_confidence_wcs_offset_pix=offset, status="grid resampled"), (data-np.nanmedian(data))*factor


def smooth(image, observed_seeing, final_seeing):
    kernel = np.sqrt(final_seeing**2-observed_seeing**2)/(2.354820045*SCALE)
    return convolve(image, (0., 0.), kernel)


def weighted_stack(images, weights):
    data = np.array(images)
    finite = np.isfinite(data)
    weighted = np.asarray(weights)[:, None, None]
    total = (finite*weighted).sum(axis=0)
    adequate = (total > 0) & (finite.sum(axis=0) >= np.ceil(.6*len(data)))
    return np.divide(np.where(finite, data*weighted, 0.).sum(axis=0), total,
                     out=np.full(data.shape[1:], np.nan), where=adequate)


def summarize_nights(exposures, images, seeing):
    nightly = defaultdict(list)
    for row in exposures:
        key = row["product_id"]
        if key in images:
            nightly[row["start_utc"][:10]].append(key)
    stacks, records = {}, []
    exposure_metadata = {row["product_id"]: row for row in exposures}
    for date, keys in nightly.items():
        records.append(dict(date_utc=date, product_ids=keys,
                            integration_sum_s=sum(exposure_metadata[key]["exposure_s"] for key in keys),
                            status="aperture or controls failed"))
        stack = weighted_stack([images[key][seeing][0] for key in keys], [images[key][seeing][1] for key in keys])
        measurement = measure(stack, seeing)
        if measurement is not None:
            stacks[date] = stack, measurement["local_scatter_njy"]**-2
            records[-1].update(status="measured", aperture=measurement)
    comparisons = {}
    for row in records:
        date = row["date_utc"]
        if date not in stacks or len(stacks) < 3:
            continue
        references = [v for night, v in stacks.items() if night != date]
        reference = weighted_stack(*zip(*references, strict=True))
        difference = stacks[date][0]-reference
        measurement = measure(difference, seeing)
        if measurement is not None:
            row["difference"] = measurement
            comparisons[date] = stacks[date][0], reference, difference
    return records, comparisons, stacks


def summarize_seasons(stacks, seeing):
    seasons = defaultdict(list)
    for date in stacks:
        year, month = map(int, date[:7].split("-"))
        seasons[year if month >= 7 else year-1].append(date)
    results = {}
    for year, dates in seasons.items():
        season_image = weighted_stack(*zip(*(stacks[date] for date in dates), strict=True))
        other_dates = [sample for date, sample in stacks.items() if date not in dates]
        reference = weighted_stack(*zip(*other_dates, strict=True)) if other_dates else None
        results[str(year)] = dict(nights=dates, aperture=measure(season_image, seeing),
                                  difference=measure(season_image-reference, seeing) if reference is not None else None)
    return results


def temporal_controls(nights):
    measured = [row for row in nights if "difference" in row]
    if not measured:
        raise ValueError("No time-resolved VISTA differences could be measured")
    values = defaultdict(list)
    target_scores = {}
    for row in measured:
        d = row["difference"]
        scatter = d["local_scatter_njy"]
        target_scores[row["date_utc"]] = d["signed_njy"]/scatter
        for (x, y), flux in zip(d["control_offsets_arcsec"], d["control_aperture_njy"], strict=True):
            values[(x, y)].append(flux/scatter)
    peaks = [max(abs(x) for x in v) for v in values.values() if len(v) == len(measured)]
    date = max(target_scores, key=lambda date: abs(target_scores[date]))
    return dict(nights=len(measured), strongest_date_utc=date, strongest_signed_score=target_scores[date],
                complete_control_sites=len(peaks), expected_control_sites=len(CONTROLS),
                sites_reaching_target_absolute_score=sum(value >= abs(target_scores[date]) for value in peaks),
                control_sites_maximum_absolute_scores=peaks)


def render(nights, comparisons, controls):
    date = controls["strongest_date_utc"]
    fig = Figure(figsize=(10.8, 6.35), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=(1.1, 1.))
    ax = fig.add_subplot(grid[0, :])
    measured = [r for r in nights if "difference" in r]
    dates = [datetime.fromisoformat(r["date_utc"]) for r in measured]
    ax.errorbar(dates, [r["difference"]["signed_njy"]/1000 for r in measured],
                yerr=[r["difference"]["local_scatter_njy"]/1000 for r in measured],
                fmt=".", lw=.8, capsize=2, color="#116e81")
    ax.axhline(0., color=".5", lw=.8, ls="--")
    ax.axvline(datetime.fromisoformat(date), color="#a62b76", alpha=.8, lw=.8, ls=":")
    ax.xaxis.set_major_locator(YearLocator())
    ax.xaxis.set_major_formatter(DateFormatter("%Y"))
    ax.set(ylabel="Signed H-band aperture difference (µJy)", title="Each night minus all other measured nights")
    edge = (CENTER+.5)*SCALE
    for i, (image, label) in enumerate(zip(comparisons[date], (date, "Other nights", "Difference"), strict=True)):
        ax = fig.add_subplot(grid[1, i])
        lo, hi = np.nanpercentile(image, (4, 98))
        ax.imshow(image, cmap="gray", origin="lower", vmin=lo, vmax=hi, extent=(-edge, edge, -edge, edge))
        ax.add_patch(Circle((0, 0), APERTURE, ec="#dd579a", fill=False, lw=1.4))
        ax.set(title=label, xlim=(-5, 5), ylim=(-5, 5), xlabel="Image offset (arcsec)", xticks=(-4, 0, 4), yticks=(-4, 0, 4))
    fig.suptitle("VISTA VIDEO H-band history at JADES 103607")
    save_figure(fig, FIGURES / TAG)


def main():
    inventory = json.loads(INPUT.read_text(encoding="utf-8"))
    target = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    axis = np.arange(-CENTER, CENTER+1)*SCALE*u.arcsec
    x, y = np.meshgrid(axis, axis)
    grid = target.spherical_offsets_by(x, y)
    images, records, seen_progenitors = {}, [], set()
    for row in inventory["products"]:
        key = row["product_id"]
        details, image = pixel_image(row, target, grid)
        progenitors = set(row["links"]["progenitors"])
        record = dict(product_id=key, start_utc=row["start_utc"], observing_block=row["observing_block"],
                      exposure_s=row["exposure_s"], raw_progenitors=sorted(progenitors), **details)
        records.append(record)
        if image is None:
            continue
        if not progenitors or progenitors & seen_progenitors:
            record.update(status="missing or repeated raw exposures")
            continue
        samples = {}
        for seeing in (PRIMARY_SEEING, CHECK_SEEING):
            smoothed = smooth(image, record["seeing_arcsec"], seeing)
            stats = measure(smoothed, seeing)
            if stats is not None:
                samples[seeing] = smoothed, stats["local_scatter_njy"]**-2
        if len(samples) != 2:
            record.update(status="smoothing leaves insufficient target or control coverage")
            continue
        seen_progenitors.update(progenitors)
        record.update(status="usable", primary_aperture_scatter_njy=samples[PRIMARY_SEEING][1]**-.5)
        images[key] = samples
    nights, comparisons, stacks = summarize_nights(records, images, PRIMARY_SEEING)
    alternate, _, alternate_stacks = summarize_nights(records, images, CHECK_SEEING)
    peak = temporal_controls(nights)
    peak_date = peak["strongest_date_utc"]
    peak_products = next(row["product_ids"] for row in nights if row["date_utc"] == peak_date)
    reference = comparisons[peak_date][1]
    peak_exposure_checks = {
        key: measure(images[key][PRIMARY_SEEING][0]-reference, PRIMARY_SEEING) for key in peak_products
    }
    render(nights, comparisons, peak)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), input_sha256=text_digest(INPUT),
        position_icrs_deg=inventory["position_icrs_deg"], primary_fwhm_arcsec=PRIMARY_SEEING, alternate_fwhm_arcsec=CHECK_SEEING,
        aperture_radius_arcsec=APERTURE, grid_scale_arcsec=SCALE, simulated_total_fluxes_njy=RATES_NJY,
        exposures=records, nightly=nights, alternate_nightly=alternate, peak_controls=peak,
        alternate_peak_controls=temporal_controls(alternate),
        strongest_night_exposures_against_same_reference=peak_exposure_checks,
        seasons_starting_july=summarize_seasons(stacks, PRIMARY_SEEING),
        alternate_seasons_starting_july=summarize_seasons(alternate_stacks, CHECK_SEEING),
        scope="Uses released science and positive confidence pixels on a header-registered sky grid. Gaussian PSF "
              "matching uses each detector header seeing. Nightly coadds and their leave-one-night-out references "
              "use inverse local aperture variance. Difference errors are empirical from nearby apertures. "
              "Artificial source recovery is conditional on assumed profiles and the final images. Complete "
              "control sites use the maximum absolute scatter-normalized residual across the same nights.",
    ))


if __name__ == "__main__":
    main()
