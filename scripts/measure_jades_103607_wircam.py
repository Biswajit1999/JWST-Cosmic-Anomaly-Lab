"""Measure the CFHT WIRCam historical images at the fixed JWST position."""

import json
from collections import defaultdict
from datetime import datetime

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from download_jades_103607_wircam import TAG as PRODUCTS
from download_jwst_cross_detector import OUT
from matplotlib.dates import AutoDateLocator, ConciseDateFormatter
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_omegacam import APERTURE, CENTER, RATES_NJY, SCALE, compare, measure
from measure_jades_103607_video_h import weighted_stack
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_brightening_offset import convolve, fit_core, patch
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.signal import fftconvolve
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_wircam_history"
INPUT = OUT / f"{PRODUCTS}.json"
HALF = 158
AB_FROM_VEGA = dict(J=.958, H=1.399, Ks=1.879)
FILTER_NAMES = {"J": "J", "H": "H", "Ks": "Ks", "K_s": "Ks", "KS": "Ks"}
FIT_RADIUS = 2.2
MIN_ANCHORS = 3
MIN_FILES = 3


def grid_for(target):
    offsets = np.arange(-HALF, HALF+1) * SCALE
    east, north = np.meshgrid(offsets, offsets)
    return SkyCoord(lon=east*u.arcsec, lat=north*u.arcsec, frame=target.skyoffset_frame())


def native_slices(row, target, grid):
    if row["receipt"] is None:
        return [], dict(status=row["status"])
    with fits.open(verified_path(row["receipt"])) as hdus:
        images = []
        for hdu in hdus:
            if hdu.data is None or hdu.data.ndim not in (2, 3):
                continue
            wcs = WCS(hdu.header).celestial
            x0, y0 = wcs.world_to_pixel(target)
            if 0 <= x0 < hdu.data.shape[-1] and 0 <= y0 < hdu.data.shape[-2]:
                images.append((hdu, wcs))
        if len(images) != 1:
            return [], dict(status="target outside a unique science detector")
        hdu, wcs = images[0]
        h = hdu.header
        if FILTER_NAMES[h["FILTER"].strip()] != row["band"]:
            raise ValueError(f"Switch in WIRCam filter for {row['product']}")
        release = row["date"] is None
        if release and (h["FILTER"] != "H" or h["PHOTZP"] != 30.):
            raise ValueError("Unexpected WIRWolf stack calibration")
        if not release and (h["DATE-OBS"][:10] != row["date"] or h["SKYSUBTR"].strip().lower() != "yes"):
            raise ValueError(f"Unexpected WIRCam sky subtraction or observing date for {row['product']}")
        size_ratio = SCALE**2 / (abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2)
        x, y = wcs.world_to_pixel(grid)
        data = hdu.data if hdu.data.ndim == 3 else hdu.data[None, :, :]
        if not release and h.get("CMPLTEXP", len(data)) < len(data):
            return [], dict(status="incomplete exposure cube")
        projected, records = [], []
        for number, plane in enumerate(data, start=1):
            t = 1. if release else float(h["EXPTIME"])
            key = f"FOTC_{number:02}"
            zp = float(h.get(key, np.nan)) if not release else 30.
            if t <= 0 or not 18 < zp < 31:
                continue
            ab = zp if release else zp + AB_FROM_VEGA[row["band"]]
            finite = np.isfinite(plane) & (plane != 0)
            if not release:
                finite &= plane < 65535
            pixels = map_coordinates(np.where(finite, plane, np.nan).astype(float), (y, x),
                                     order=1, cval=np.nan, prefilter=False)
            if not np.isfinite(pixels[HALF, HALF]) or np.isfinite(pixels).mean() < .65:
                continue
            scaled = (pixels - np.nanmedian(pixels)) * size_ratio * (3631e9 * 10**(-.4*ab) / t)
            scatter = robust_sigma(scaled.ravel(), 200)
            if not np.isfinite(scatter) or scatter <= 0:
                continue
            records.append(dict(slice=number, exposure_s=None if release else t, ab_zp=ab,
                                zeropoint_key="PHOTZP" if release else key,
                                local_pixel_scatter_njy=scatter))
            projected.append((scaled, scatter**-2))
        return projected, dict(status="resampled" if projected else "no slice passed WCS and flux checks",
                               detector=hdu.name, pipeline=h.get("IIWIVER"),
                               release_date_span_utc=[h.get("DATE1"), h.get("DATE2")] if release else None,
                               slice_count=len(data), usable_slices=records)


def anchors(stack):
    good = np.where(np.isfinite(stack), stack, -np.inf)
    threshold = robust_sigma(stack.ravel(), 200) * 6
    found = np.argwhere((good == maximum_filter(good, size=17)) & (good > threshold))
    fits_out = []
    for y, x in found:
        if not (15 < x < 2*HALF-15 and 15 < y < 2*HALF-15 and np.hypot(x-HALF, y-HALF) > 20):
            continue
        result = fit_core(*patch(stack, x, y, SCALE, FIT_RADIUS), FIT_RADIUS)
        if result is not None:
            fits_out.append((int(x), int(y), result))
    return sorted(fits_out, key=lambda row: row[2]["amplitude_njy_per_pixel"], reverse=True)[:35]


def align(stack, reference):
    refs = []
    scatter = robust_sigma(stack.ravel(), 200)
    for x, y, template in reference:
        matched = fit_core(*patch(stack, x, y, SCALE, FIT_RADIUS), FIT_RADIUS)
        if matched is None or matched["amplitude_njy_per_pixel"] < 6*scatter:
            continue
        delta = np.subtract(matched["offset_xy_arcsec"], template["offset_xy_arcsec"])
        fwhm = 2.354820045 * matched["core_sigma_arcsec"]
        if np.linalg.norm(delta) <= 1.3 and .43 <= fwhm <= 2.2:
            refs.append((delta, float(fwhm)))
    if len(refs) < MIN_ANCHORS:
        return None, dict(anchors=len(refs))
    delta = np.asarray([x for x, _ in refs])
    use = np.linalg.norm(delta - np.median(delta, axis=0), axis=1) <= .4
    widths = np.asarray([w for _, w in refs])[use]
    if len(widths) < MIN_ANCHORS:
        return None, dict(anchors=int(use.sum()))
    shift = np.median(delta[use], axis=0)
    scatter = float(np.sqrt(np.mean(np.sum((delta[use] - shift)**2, axis=1))))
    return convolve(stack, -shift[::-1]/SCALE, 0.), dict(
        anchors=int(use.sum()), observed_minus_reference_xy_arcsec=shift.tolist(),
        anchor_residual_rms_arcsec=scatter, seeing_arcsec=float(np.median(widths)),
    )


def structure(image):
    signal = np.nan_to_num(image)
    filtered = gaussian_filter(signal, 1.5) - gaussian_filter(signal, 7.5)
    y, x = np.indices(signal.shape)
    radius = np.hypot(x - HALF, y - HALF)
    scale = robust_sigma(filtered.ravel(), 200)
    return np.where((radius > 30) & (radius < 130), np.clip(filtered / scale, -3, 7), 0)


def register_against(stack, reference_image, reference_cores):
    aligned, info = align(stack, reference_cores)
    if aligned is not None:
        return aligned, info
    search = 15
    corr = fftconvolve(structure(reference_image), structure(stack)[::-1, ::-1], mode="same")
    region = corr[HALF-search:HALF+search+1, HALF-search:HALF+search+1]
    shift = np.asarray(np.unravel_index(np.argmax(region), region.shape)) - search
    if np.max(np.abs(shift)) == search:
        return None, info
    shifted, revised = align(convolve(stack, shift, 0.), reference_cores)
    if shifted is not None:
        revised["observed_minus_reference_xy_arcsec"] = (
            np.asarray(revised["observed_minus_reference_xy_arcsec"]) - shift[::-1] * SCALE
        ).tolist()
    return shifted, revised


def own_seeing(image):
    widths = [2.354820045 * item["core_sigma_arcsec"] for _, _, item in anchors(image)]
    return float(np.median(widths)) if len(widths) >= MIN_ANCHORS else None


def inner(image):
    return image[HALF-CENTER:HALF+CENTER+1, HALF-CENTER:HALF+CENTER+1]


def compare_nights(rows, images):
    result, maps = [], []
    info = {r["key"]: r for r in rows}
    for band in AB_FROM_VEGA:
        keys = [key for key in images if info[key]["band"] == band]
        if len(keys) != 2:
            continue
        first, second = sorted(keys)
        early, late = (info[k] for k in (first, second))
        fwhm = max(early["seeing_arcsec"], late["seeing_arcsec"], 1.2)
        pair = {k: inner(images[k]) for k in keys}
        comparison, difference = compare((first, second), info, pair, fwhm,
                                         calibration_images=(images[first], images[second]))
        if not comparison["used_local_alignment"] or len(comparison["relative_flux_gain_samples"]) < MIN_ANCHORS:
            result.append(dict(band=band, dates=[early["date_utc"], late["date_utc"]],
                               status="same-band local registration or gain failed",
                               alignment=comparison))
            continue
        result.append(dict(band=band, dates=[early["date_utc"], late["date_utc"]],
                           status="measured", alignment=comparison))
        maps.append((difference, f"{band} · later minus earlier"))
    return result, maps


def render(release, night_results, observed, differences):
    fig = Figure(figsize=(11, 6.3), layout="constrained")
    image_panels = [(release, "WIRWolf H · 2007", False), *observed,
                    *((pixels, label, True) for pixels, label in differences)]
    layout = fig.add_gridspec(2, len(image_panels), height_ratios=(1.5, 1.0))
    extent = (np.array([-CENTER, CENTER, -CENTER, CENTER]) + [-.5, .5, -.5, .5])*SCALE
    for i, (pixels, title, difference) in enumerate(image_panels):
        ax = fig.add_subplot(layout[0, i])
        clip = np.nanpercentile(pixels, [4, 97])
        ax.imshow(pixels, origin="lower", cmap="RdBu_r" if difference else "gray_r", extent=extent,
                  vmin=-max(abs(clip)) if difference else clip[0],
                  vmax=max(abs(clip)) if difference else clip[1])
        ax.add_patch(Circle((0, 0), APERTURE, fill=False, edgecolor="#663eab", lw=1.5))
        ax.set(xlim=(6, -6), ylim=(-6, 6), xlabel="East offset (arcsec)", title=title)
        if i == 0:
            ax.set_ylabel("North offset (arcsec)")
    t = fig.add_subplot(layout[1, :])
    t.axhline(0, color="0.5", linewidth=.8)
    for band in AB_FROM_VEGA:
        measured = [r for r in night_results if r["band"] == band and r.get("aperture") is not None]
        if not measured:
            continue
        t.errorbar([datetime.fromisoformat(r["date_utc"]) for r in measured],
                   [r["aperture"]["signed_njy"]/1000 for r in measured],
                   yerr=[r["aperture"]["local_scatter_njy"]/1000 for r in measured],
                   fmt="o", capsize=3, label=band)
    locator = AutoDateLocator()
    t.xaxis.set_major_locator(locator)
    t.xaxis.set_major_formatter(ConciseDateFormatter(locator))
    t.set(ylabel="Signed aperture flux (µJy)", xlabel="WIRCam observing date (UTC)")
    t.legend(ncols=3)
    fig.suptitle("Historical CFHT WIRCam observations at JADES 103607")
    return save_figure(fig, FIGURES / TAG)


def main():
    source = json.loads(INPUT.read_text(encoding="utf-8"))
    target = SkyCoord(*source["position_icrs_deg"], unit="deg")
    grid = grid_for(target)
    stacks = defaultdict(list)
    products, release = [], None
    for row in source["selected_products"]:
        pixels, status = native_slices(row, target, grid)
        products.append(dict(product=row["product"], band=row["band"], date_utc=row["date"], **status))
        if not pixels:
            continue
        if row["date"] is None:
            release = weighted_stack(*zip(*pixels, strict=True))
        else:
            stacks[row["band"], row["date"]].append((row["product"], pixels))
    if release is None:
        raise ValueError("No calibrated WIRWolf H pixels at the transient")
    reference = anchors(release)
    if len(reference) < MIN_ANCHORS:
        raise ValueError("Too few local WIRWolf reference cores")
    release_seeing = float(2.354820045 * np.median([r["core_sigma_arcsec"] for _, _, r in reference]))
    release_photometry = measure(inner(release), release_seeing)
    if release_photometry is None:
        raise ValueError("No valid aperture measurement in the WIRWolf stack")
    nights, observed, maps = [], [], {}
    for (band, date), files in sorted(stacks.items()):
        key = f"{band}_{date}"
        night = dict(key=key, band=band, date_utc=date, start_utc=date,
                     product_ids=[name for name, _ in files], aperture=None)
        nights.append(night)
        if len(files) < MIN_FILES:
            night["status"] = "fewer than three usable observation files"
            continue
        pixels = [p for _, group in files for p in group]
        image = weighted_stack(*zip(*pixels, strict=True))
        shifted, info = register_against(image, release, reference)
        night.update(info, slices=len(pixels))
        observed.append((inner(image if shifted is None else shifted), f"{band} · {date}", False))
        if shifted is None:
            seeing = own_seeing(image)
            night.update(status="header WCS only", seeing_arcsec=seeing,
                         aperture=measure(inner(image), max(1.5, seeing)) if seeing is not None else None)
            print(key, night["status"], info["anchors"], flush=True)
            continue
        aperture = measure(inner(shifted), info["seeing_arcsec"])
        night.update(status="measured" if aperture else "aperture or controls failed", aperture=aperture)
        if aperture is not None:
            maps[key] = shifted
        print(key, night["status"], info["anchors"], flush=True)
    comparisons, differences = compare_nights(nights, maps)
    render(inner(release), nights, observed, differences)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), products_sha256=text_digest(INPUT),
        position_icrs_deg=source["position_icrs_deg"], aperture_arcsec=APERTURE, grid_scale_arcsec=SCALE,
        point_source_injection_njy=RATES_NJY, products=products, nights=nights, same_band=comparisons,
        wirwolf_h=dict(reference_cores=len(reference), seeing_arcsec=release_seeing,
                       aperture=release_photometry, archive_stack=source["stacked_release_rows"]),
    ))


if __name__ == "__main__":
    main()
