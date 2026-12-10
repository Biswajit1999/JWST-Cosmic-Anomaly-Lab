"""Measure OmegaCAM epoch fluxes and same-survey i-band differences."""

import json
from collections import defaultdict

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_omegacam import TAG as PRODUCT_TAG
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_brightening_offset import convolve, fit_core, patch
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates, maximum_filter
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_omegacam_history"
INPUT = OUT / f"{PRODUCT_TAG}.json"
SCALE = .2
CENTER = 57
APERTURE = 1.0
RING = (1.65, 2.45)
RATES_NJY = (0, 125, 250, 500, 750, 1000, 1500, 2200, 3000, 4500, 6000, 8500, 12000, 18000)
ATLAS_AB_FROM_VEGA = dict(u=.894, g=-.100, r=.159, i=.356, z=.517)


def offset_pixels():
    span = int(np.ceil(RING[1]/SCALE))
    dx, dy = np.meshgrid(np.arange(-span, span+1), np.arange(-span, span+1))
    r = np.hypot(dx, dy)*SCALE
    use = (r <= APERTURE) | ((r >= RING[0]) & (r <= RING[1]))
    return dx[use], dy[use], r[use] <= APERTURE


DX, DY, CORE = offset_pixels()
CONTROLS = [(x, y) for y in range(17, 98, 10) for x in range(17, 98, 10)
            if np.hypot(x-CENTER, y-CENTER)*SCALE >= 4]


def auxiliary_map(item):
    x0, x1 = item["parent_x0_x1"]
    datatype = ">f4" if item["bitpix"] == -32 else "u1"
    values = []
    for record in item["stripes"]:
        plane = np.fromfile(verified_path(record), dtype=datatype).reshape(-1, item["parent_columns"])
        values.append(np.array(plane[:, x0:x1]))
    return np.concatenate(values, axis=0)


def applicable_hdu(hdus, target):
    use = []
    for h in hdus:
        if h.data is None or h.data.ndim != 2:
            continue
        wcs = WCS(h.header).celestial
        if not wcs.is_celestial:
            continue
        x, y = wcs.world_to_pixel(target)
        if 0 <= x < h.data.shape[1] and 0 <= y < h.data.shape[0]:
            use.append((h, wcs))
    if len(use) > 1:
        raise ValueError("Multiple cutout CCDs contain the fixed position")
    return use[0] if use else (None, None)


def alignment_image(product, target, grid, row):
    if not product.get("path"):
        return None
    with fits.open(verified_path(product)) as hdus:
        h, wcs = applicable_hdu(hdus, target)
        if h is None:
            return None
        x, y = wcs.world_to_pixel(grid)
        data = map_coordinates(np.asarray(h.data, dtype=float), (y, x), order=1, cval=np.nan, prefilter=False)
        gain = 3631e9 * 10**(-.4*row["ab_zeropoint"]) * (SCALE/row["pixel_scale_arcsec"])**2
        return (data-np.nanmedian(data))*gain


def read_image(record, product, links, target, grid):
    with fits.open(verified_path(product)) as hdus:
        primary = hdus[0].header
        sci, wcs = applicable_hdu(hdus, target)
        if sci is None:
            return dict(status="coordinate outside returned image"), None
        header = sci.header
        if primary["INSTRUME"] != "OMEGACAM":
            raise ValueError("Unexpected instrument in ESO cutout")
        band = primary["FILTER"].split("_")[0]
        system = header["PHOTSYS"].lower()
        zp = float(header["PHOTZP"])
        seeing = float(header["PSF_FWHM"])
        quality = links["auxiliaries"]
        quality_offset = None
        if record["obs_collection"] == "KIDS":
            if system != "ab" or zp != 0 or "stripes" not in quality["weight"] or "stripes" not in quality["mask"]:
                raise ValueError("KiDS result has unexpected calibration or missing release mask and weight")
            gamma = float(header["DMAG"])
            (x0, x1), (y0, y1) = quality["weight"]["science_crop_xy"]
            data = sci.data[y0:y1, x0:x1]
            wcs = wcs.slice((slice(y0, y1), slice(x0, x1)))
            weight, mask = (auxiliary_map(quality[name]) for name in ("weight", "mask"))
            if weight.shape != data.shape or mask.shape != data.shape:
                raise ValueError("KiDS science and quality crop sizes disagree")
            valid = (weight > 0) & np.isfinite(weight) & (mask == 0)
            mode = "KiDS release weight greater than zero and mask clear"
        else:
            gamma = ATLAS_AB_FROM_VEGA[band] if system == "vega" else 0.
            if system not in ("ab", "vega"):
                raise ValueError("Unexpected photometric system in ATLAS image")
            data = sci.data
            weight = quality.get("weight", {}).get("cutout", {})
            if "path" not in weight:
                return dict(status="no co-spatial release confidence cutout"), None
            with fits.open(verified_path(weight)) as quality_hdus:
                confidence, qual_wcs = applicable_hdu(quality_hdus, target)
                if confidence is None or confidence.data.shape != data.shape or confidence.name != sci.name:
                    raise ValueError("ATLAS confidence cutout disagrees with science CCD")
                checks = wcs.pixel_to_world([0, data.shape[1]-1], [0, data.shape[0]-1])
                qx, qy = qual_wcs.world_to_pixel(checks)
                quality_offset = float(np.max(np.hypot(qx-[0, data.shape[1]-1], qy-[0, data.shape[0]-1])))
                if quality_offset > 1.5:
                    raise ValueError("ATLAS confidence WCS deviates by more than 1.5 pixels")
                iy, ix = np.indices(data.shape)
                qx, qy = qual_wcs.world_to_pixel(wcs.pixel_to_world(ix, iy))
                good = np.isfinite(confidence.data) & (confidence.data > 0)
                mapped = map_coordinates(good.astype(float), (qy, qx), order=0, cval=0., prefilter=False)
                valid = good & (mapped > 0)
            mode = "ATLAS positive confidence on native and WCS-matched indices"
        x, y = wcs.world_to_pixel(grid)
        px, py = map(int, np.rint(wcs.world_to_pixel(target)))
        centre_valid = bool(valid[py, px]) if 0 <= px < data.shape[1] and 0 <= py < data.shape[0] else False
        if not centre_valid:
            return dict(status="target pixel has invalid confidence or mask", band=band, quality_rule=mode), None
        area = abs(float(np.linalg.det(wcs.pixel_scale_matrix)))*3600**2
        factor = 3631e9*10**(-.4*(zp+gamma))
        finite = np.where(valid & np.isfinite(data), data, np.nan)
        resampled = map_coordinates(finite, (y, x), order=1, cval=np.nan, prefilter=False)
        if not np.isfinite(resampled[CENTER, CENTER]):
            return dict(status="target masked on common grid", band=band, quality_rule=mode), None
        out = (resampled-np.nanmedian(resampled))*factor*SCALE**2/area
        metadata = dict(band=band, status="usable", seeing_arcsec=seeing, ab_zeropoint=zp+gamma,
                        zeropoint_correction_mag=gamma, header_photometric_system=system,
                        quality_rule=mode, confidence_corner_offset_pix=quality_offset,
                        hdu=sci.name, pixel_scale_arcsec=np.sqrt(area),
                        valid_grid_fraction=float(np.mean(np.isfinite(out))))
    return metadata, out


def flux(pixels):
    core, ring = pixels[..., CORE], pixels[..., ~CORE]
    good = np.isfinite(core).all(axis=-1) & (np.isfinite(ring).sum(axis=-1) >= .8*ring.shape[-1])
    result = np.full(good.shape, np.nan)
    result[good] = core[good].sum(axis=-1)-CORE.sum()*np.nanmedian(ring[good], axis=-1)
    return result


def measure(image, seeing):
    target = float(flux(image[CENTER+DY, CENTER+DX]))
    x, y = np.asarray(CONTROLS).T
    pixels = image[y[:, None]+DY, x[:, None]+DX]
    raw = flux(pixels)
    ok = np.isfinite(raw)
    if not np.isfinite(target) or ok.sum() < 20:
        return None
    raw = raw[ok]
    center, scatter = float(np.median(raw)), float(robust_sigma(raw, 20))
    if scatter <= 0:
        return None
    profiles = {}
    r2 = (DX**2 + DY**2)*SCALE**2
    full = (np.arange(-CENTER, CENTER+1)[:, None]**2 +
            np.arange(-CENTER, CENTER+1)[None, :]**2)*SCALE**2
    for name, template, norm in (
        ("Gaussian", np.exp(-.5*r2/(seeing/2.354820045)**2), np.exp(-.5*full/(seeing/2.354820045)**2).sum()),
        ("Moffat beta=3", (1+r2/((seeing/2)**2/(2**(1/3)-1)))**-3,
         ((1+full/((seeing/2)**2/(2**(1/3)-1)))**-3).sum()),
    ):
        synthetic = np.asarray(RATES_NJY)[:, None, None]*template/norm
        hits = (flux(pixels[None, ok]+synthetic)-center >= 5*scatter).sum(axis=1)
        profiles[name] = dict(
            recovered=hits.tolist(), trials=int(ok.sum()),
            first_90pct_njy=next((rate for rate, h in zip(RATES_NJY, hits, strict=True) if h >= .9*ok.sum()), None),
        )
    return dict(signed_njy=target-center, controls=int(ok.sum()), local_scatter_njy=scatter,
                five_scatter_aperture_njy=5*scatter, recovery=profiles,
                control_offsets_arcsec=((np.asarray(CONTROLS)[ok]-CENTER)*SCALE).tolist(),
                control_aperture_njy=(raw-center).tolist())


def pair_alignment(early, late):
    a = np.where(np.isfinite(early), early, -np.inf)
    peaks = np.argwhere((a == maximum_filter(a, size=13)) & (a > 12*robust_sigma(early.ravel(), 20)))
    cy, cx = (np.asarray(early.shape)-1)/2
    refs = []
    for y, x in peaks:
        if np.hypot(x-cx, y-cy) <= 20 or not 8 <= x < early.shape[1]-8 or not 8 <= y < early.shape[0]-8:
            continue
        one, two = (fit_core(*patch(image, x, y, SCALE, 1.15), 1.15) for image in (early, late))
        if one is None or two is None:
            continue
        displacement = np.subtract(two["offset_xy_arcsec"], one["offset_xy_arcsec"])
        if np.linalg.norm(displacement) > .35:
            continue
        refs.append(dict(grid_xy=[int(x), int(y)], late_minus_early_xy_arcsec=displacement.tolist(),
                         fitted_fwhm_arcsec=[2.354820045*v["core_sigma_arcsec"] for v in (one, two)]))
    return refs


def compare(keys, results, images, final_fwhm, calibration_images=None):
    a, b = keys
    early, late = images[a], images[b]
    refs_before = (early, late) if calibration_images is None else calibration_images
    refs = pair_alignment(*refs_before)
    suffices = len(refs) >= 4
    displacement = np.median([r["late_minus_early_xy_arcsec"] for r in refs], axis=0) if suffices else np.zeros(2)
    seeing = [results[key]["seeing_arcsec"] for key in keys]
    if final_fwhm < max(seeing):
        raise ValueError("Recorded seeing exceeds the matched PSF")
    shift_yx = ((0., 0.), -displacement[::-1]/SCALE)
    sigma = np.sqrt(final_fwhm**2-np.asarray(seeing)**2)/(2.354820045*SCALE)
    old, new = (convolve(image, shift, width)
                for image, shift, width in zip((early, late), shift_yx, sigma, strict=True))
    references = (old, new) if calibration_images is None else [
        convolve(image, shift, width) for image, shift, width in zip(refs_before, shift_yx, sigma, strict=True)
    ]
    gain_samples = []
    for ref in refs:
        x, y = ref["grid_xy"]
        if not 14 <= x < references[0].shape[1]-14 or not 14 <= y < references[0].shape[0]-14:
            continue
        f1, f2 = (float(flux(image[y+DY, x+DX])) for image in references)
        if f1 > 0 and f2 > 0 and .5 < f2/f1 < 2:
            gain_samples.append(f2/f1)
    gain = float(np.median(gain_samples)) if len(gain_samples) >= 4 else 1.0
    difference = new-gain*old
    errors = np.asarray([v["late_minus_early_xy_arcsec"] for v in refs])-displacement if refs else np.empty((0, 2))
    return dict(input_ids=keys, early_utc=results[a]["start_utc"], late_utc=results[b]["start_utc"],
                measured_fwhm_arcsec=seeing, matching_fwhm_arcsec=final_fwhm,
                used_local_alignment=suffices, late_minus_early_shift_xy_arcsec=displacement.tolist(),
                registration_residual_radius68_arcsec=float(np.quantile(np.linalg.norm(errors, axis=1), .68))
                if len(errors) else None,
                reference_grid_size_pix=list(refs_before[0].shape),
                local_alignment_references=refs, relative_flux_gain_new_over_old=gain,
                relative_flux_gain_samples=gain_samples,
                difference=measure(difference, final_fwhm), header_scale_only=measure(new-old, final_fwhm)), difference


def render(results, images, comparisons, differences):
    i_keys = [key for key, row in results.items() if row.get("band") == "i" and row.get("photometry")]
    if not i_keys:
        return
    panel_count = len(i_keys) + len(differences)
    fig = Figure(figsize=(12, 6.4), layout="constrained")
    grid = fig.add_gridspec(2, panel_count, height_ratios=(1., 1.))
    cutouts = [(images[key], results[key]["start_utc"][:10], results[key]["collection"]) for key in i_keys]
    cutouts.extend((image, name, "i difference") for name, image in differences.items())
    extent = np.array([-CENTER-.5, CENTER+.5, -CENTER-.5, CENTER+.5])*SCALE
    for i, (image, date, subtitle) in enumerate(cutouts):
        ax = fig.add_subplot(grid[0, i])
        low, high = np.nanpercentile(image[40:75,40:75], [6, 98])
        ax.imshow(image, origin="lower", cmap="gray_r", extent=extent, vmin=low, vmax=high)
        ax.add_patch(Circle((0, 0), APERTURE, fill=False, lw=1.2, edgecolor="#a72570"))
        ax.set(xlim=(-3.5, 3.5), ylim=(-3.5, 3.5), xticks=(-3, 0, 3), yticks=(-3, 0, 3),
               title=f"{date}\n{subtitle}", xlabel="arcsec")
        if i:
            ax.set_yticklabels([])
    ax = fig.add_subplot(grid[1, :])
    measurements = [row for row in results.values() if row.get("photometry")]
    entries = [(row["start_utc"][:10]+" "+row["band"], row["photometry"], row["collection"]) for row in measurements]
    entries.extend((name+" i Δ", group["difference"], "matched difference")
                   for name, group in comparisons.items() if group["difference"])
    for group, color in (("KIDS", "#006d81"), ("VST-ATLAS", "#72448b"), ("matched difference", "#b63755")):
        selected = [(i, p) for i, (_, p, label) in enumerate(entries) if label == group]
        if selected:
            ax.errorbar([i for i, _ in selected], [p["signed_njy"]/1000 for _, p in selected],
                        yerr=[p["local_scatter_njy"]/1000 for _, p in selected], fmt="o", capsize=3,
                        color=color, label=group)
    ax.axhline(0, color=".5", lw=1, ls="--")
    ax.set(xticks=range(len(entries)), xticklabels=[label for label, _, _ in entries],
           ylabel="Signed aperture flux or difference (µJy)")
    ax.tick_params(axis="x", labelrotation=28, labelsize=8)
    ax.legend(loc="lower right")
    fig.suptitle("Archival OmegaCAM imaging at the JADES 103607 position")
    save_figure(fig, FIGURES / TAG)


def main():
    raw = json.loads(INPUT.read_text(encoding="utf-8"))
    target = SkyCoord(*raw["position_icrs_deg"], unit="deg")
    line = (np.arange(2*CENTER+1)-CENTER)*SCALE
    xx, yy = np.meshgrid(line, line)
    grid = target.spherical_offsets_by(xx*u.arcsec, yy*u.arcsec)
    results, images, i_band_groups = {}, {}, defaultdict(list)
    for record in raw["archive_rows"]:
        key = record["dp_id"]
        if key not in raw["science"]:
            continue
        product = raw["science"][key]
        geometry = raw["geometry"][key]
        basics = dict(collection=record["obs_collection"], observing_block=record["obs_id"],
                      raw_progenitors=geometry["progenitors"],
                      start_utc=Time(float(record["t_min"]), format="mjd").isot,
                      exposure_s=float(record["t_exptime"]))
        if "path" not in product:
            results[key] = dict(**basics, status=product["status"])
            continue
        measurement, image = read_image(record, product, geometry, target, grid)
        row = dict(**basics, **measurement)
        if image is not None:
            row["photometry"] = measure(image, row["seeing_arcsec"])
            images[key] = image
            if row["band"] == "i" and row["photometry"]:
                i_band_groups[row["collection"]].append(key)
        results[key] = row
    comparisons, differences = {}, {}
    wide_axis = np.arange(-210, 211)*SCALE
    wx, wy = np.meshgrid(wide_axis, wide_axis)
    wide_grid = target.spherical_offsets_by(wx*u.arcsec, wy*u.arcsec)
    for label, keys in i_band_groups.items():
        if len(keys) != 2:
            continue
        if not all(results[key]["raw_progenitors"] for key in keys):
            continue
        a, b = (set(results[key]["raw_progenitors"]) for key in keys)
        if a & b:
            raise ValueError(f"Shared exposures in nominally distinct {label} i epochs")
        refs = [alignment_image(raw["alignment_cutouts"].get(key, {}), target, wide_grid, results[key]) for key in keys]
        refs = refs if all(v is not None for v in refs) else None
        comparisons[label], differences[label] = compare(keys, results, images, 1.1, refs)
        alternate, _ = compare(keys, results, images, 1.35, refs)
        comparisons[label]["broader_psf_difference"] = alternate["difference"]
    render(results, images, comparisons, differences)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), input_sha256=text_digest(INPUT),
        position_icrs_deg=raw["position_icrs_deg"], rows=results, i_band_comparisons=comparisons,
        grid_pixel_scale_arcsec=SCALE, aperture_and_annulus_arcsec=[APERTURE, *RING], simulated_total_fluxes_njy=RATES_NJY,
        scope="Forced aperture photometry uses public calibrated, masked science pixels. Uncertainties are "
              "empirical spatial scatter and omit absolute zeropoint uncertainty. Difference tests use "
              "disjoint progenitors of the same survey and filter, a common PSF, and local source alignment "
              "where available. The wider comparison-star cutouts use finite science pixels. Artificial "
              "point sources are injected into the final image without added shot noise.",
    ))


if __name__ == "__main__":
    main()
