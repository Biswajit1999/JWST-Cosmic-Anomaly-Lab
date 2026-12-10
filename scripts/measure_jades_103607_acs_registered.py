"""Re-register the early GOODS ACS F850LP images to the resolved Hubble field."""

import json

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from audit_jades_103607_hst_scene import TAG as SCENE
from audit_jades_103607_hst_scene import hst_images
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_acs_history import SCALE, STEM, TILES, stamp
from measure_jades_103607_isaac_ks import recovered_apertures
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import summarize
from measure_jwst_brightening_offset import convolve, fit_core, patch
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.signal import fftconvolve
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_acs_f850lp_registered"
RADII = np.array([.20, .40, .65])
PIXEL = np.arange(-120, 121)
HALF = len(PIXEL) // 2
SEARCH = 10
FLUXES = (0, 5, 10, 15, 20, 30, 40, 60, 80, 120, 180, 250)
FWHMS = (.09, .13)


def feature(image, valid):
    a = np.nan_to_num(image, nan=0.)
    detail = gaussian_filter(a, .9) - gaussian_filter(a, 3.3)
    sample = detail[valid]
    spread = 1.4826 * np.median(abs(sample - np.median(sample)))
    if not spread > 0:
        raise ValueError("Unusable background for HST image registration")
    return np.where(valid, np.clip(detail / spread, -8, 8), 0.)


def displacement(reference, moving, window):
    valid = window & np.isfinite(reference) & np.isfinite(moving)
    a, b = (feature(image, valid) for image in (reference, moving))
    z = fftconvolve(a, b[::-1, ::-1], mode="same")
    patch = z[HALF-SEARCH:HALF+SEARCH+1, HALF-SEARCH:HALF+SEARCH+1]
    best = np.array(np.unravel_index(np.argmax(patch), patch.shape))
    if (best.min() == 0 or best.max() == 2 * SEARCH):
        raise ValueError("HST astrometric translation is at the search boundary")
    peak = patch[tuple(best)]
    refined = []
    for axis in np.eye(2, dtype=int):
        left, right = patch[tuple(best-axis)], patch[tuple(best+axis)]
        refined.append(np.clip(.5 * (left - right) / min(left + right - 2 * peak, -1e-9), -.5, .5))
    return best + np.asarray(refined) - SEARCH


def register(reference, moving, east, north, anchors):
    radius = np.hypot(east, north)
    safe = (radius > 1.15) & (radius < 5.6)
    coarse = displacement(reference, moving, safe)
    aligned = convolve(moving, coarse, 0.)
    samples = []
    for source, xy in anchors.items():
        first, second = [fit_core(*patch(i, *xy, SCALE, .22), .22) for i in (reference, aligned)]
        if first is not None and second is not None:
            residual = np.subtract(first["offset_xy_arcsec"], second["offset_xy_arcsec"])
            if np.linalg.norm(residual) < .15:
                samples.append((source, residual))
    if len(samples) < 3:
        raise ValueError(f"Only {len(samples)} reference cores verified the GOODS shift")
    residuals = np.asarray([offset for _, offset in samples])
    median = np.median(residuals, axis=0)
    good = np.linalg.norm(residuals-median, axis=1) < .09
    if good.sum() < 3:
        raise ValueError("Independently fitted reference cores disagree on the GOODS shift")
    checked = residuals[good]
    fine = np.median(checked, axis=0)
    delta = coarse + fine[::-1]/SCALE
    return dict(
        shift_east_north_arcsec=(delta[::-1]*SCALE).tolist(),
        initial_shift_east_north_arcsec=(coarse[::-1]*SCALE).tolist(),
        validation_cores=[
            dict(hlf_id=source, fine_shift_east_north_arcsec=residual.tolist(), used=bool(keep))
            for (source, residual), keep in zip(samples, good, strict=True)
        ],
        validated_core_offset_rms_arcsec=float(np.sqrt(np.mean(np.sum((checked-fine)**2, axis=1)))),
    ), delta


def flux_at(image, xy):
    return aperture(image, *xy, *(RADII / SCALE))[0]


def recovery(diff, blanks, result):
    outputs = {}
    sigma = result["error_njy"]
    threshold = result["center_njy"] + 5 * sigma
    for fwhm in FWHMS:
        seeing_pixel = fwhm / SCALE
        recovered = np.array([
            recovered_apertures(diff, xy, seeing_pixel, "gaussian", RADII / SCALE, FLUXES)
            for xy in blanks
        ])
        measured = np.isfinite(recovered[:, 0])
        flags = (recovered[measured] >= threshold).sum(axis=0)
        outputs[str(fwhm)] = [
            dict(flux_njy=flux, recovered=int(hits), trials=int(measured.sum()))
            for flux, hits in zip(FLUXES, flags, strict=True)
        ]
    return outputs


def run_measurements(images, positions, controls):
    states = []
    for i, image in enumerate(images):
        other = np.delete(images, i, axis=0)
        baseline = np.ma.median(np.ma.masked_invalid(other), axis=0).filled(np.nan)
        residual = image - baseline
        diff_controls = np.array([flux_at(residual, xy) for xy in controls])
        sky_controls = np.array([flux_at(image, xy) for xy in controls])
        samples = {
            key: dict(absolute=summarize(flux_at(image, xy), sky_controls),
                      difference=summarize(flux_at(residual, xy), diff_controls))
            for key, xy in positions.items()
        }
        if samples["transient"]["difference"]["signed_njy"] is None:
            raise ValueError("HST F850LP stack does not support forced transient photometry")
        trials = recovery(residual, controls, samples["transient"]["difference"])
        states.append(dict(positions=samples, transient_image_level_injections=trials))
    return states


def plot(rows, images, positions):
    fig = Figure(figsize=(10.4, 5), layout="constrained")
    g = fig.add_gridspec(2, len(rows), height_ratios=(1.5, 1))
    ax = fig.add_subplot(g[0, :])
    for key, color, shift in (("transient", "#5a487a", -.055), ("90713", "#258278", .055)):
        r = [row["measurement"]["positions"][key]["difference"] for row in rows]
        ax.errorbar(np.arange(len(rows))+shift, [p["signed_njy"] for p in r],
                    yerr=[p["error_njy"] for p in r], ls="none", fmt="o", ms=4, capsize=3,
                    color=color, label="JWST position" if key == "transient" else "HLF 90713")
    ax.axhline(0, ls="--", color=".5", lw=.8)
    ax.set(xticks=range(len(rows)), xticklabels=[r["first_input_date"] for r in rows],
           ylabel="F850LP change (nJy)")
    ax.legend(frameon=False, ncols=2)
    cut = 22
    section = np.s_[HALF-cut:HALF+cut+1, HALF-cut:HALF+cut+1]
    extent = np.array([-(cut+.5), cut+.5] * 2) * SCALE
    high = np.nanpercentile(images[:, section[0], section[1]], 99.4)
    for i in range(len(rows)):
        a = fig.add_subplot(g[1, i])
        a.imshow(images[i][section], origin="lower", cmap="magma", extent=extent,
                 vmin=-.14*high, vmax=high)
        a.add_patch(Circle((0., 0.), .2, fc="none", ec="#f399da", lw=1.))
        a.scatter(*((positions["90713"]-HALF)*SCALE), marker="x", s=27, color="#63e6ce")
        a.set(xticks=[], yticks=[], title=f"Epoch {i+1}", xlabel="2.25 arcsec across")
    fig.suptitle("Registered Hubble F850LP images and historical variability near JADES 103607")
    save_figure(fig, FIGURES / TAG)


def main():
    scene_path, legacy_path = OUT / f"{SCENE}.json", OUT / f"{STEM}.json"
    scene, legacy = [json.loads(p.read_text(encoding="utf-8")) for p in (scene_path, legacy_path)]
    target = SkyCoord(*scene["position_icrs_deg"], unit="deg")
    if target.separation(SkyCoord(*legacy["position_icrs_deg"], unit="deg")).arcsec > .001:
        raise ValueError("The GOODS and DJA input positions disagree")
    east, north = np.meshgrid(PIXEL*SCALE, PIXEL*SCALE)
    grid = target.spherical_offsets_by(east*u.arcsec, north*u.arcsec)
    red, wcs, _ = hst_images(scene["products"]["hst"])["F814W"]
    x, y = wcs.world_to_pixel(grid)
    reference = map_coordinates(red, [y, x], order=1, prefilter=False, cval=np.nan)
    positions, anchors = dict(transient=np.full(2, HALF)), {}
    for row in scene["catalogue_sources"]:
        source = SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
        dx, dy = target.spherical_offsets_to(source)
        xy = np.array([dx.arcsec, dy.arcsec]) / SCALE + HALF
        key = row["hlf_id"]
        if key in (90752, 90713):
            positions[str(key)] = xy
        if (1.1 < row["gaia_corrected_separation_arcsec"] < 5.45
                and (row["flux_njy"]["F814W"] or 0) >= 28 and row["sextractor_flag"] == 0):
            anchors[key] = xy
    controls = np.asarray([(x, y) for x in range(19, 224, 14) for y in range(19, 224, 14)
                           if np.hypot(x-HALF, y-HALF) > 26])
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    images, rows = [], []
    for epoch in legacy["epochs"]:
        i, tile = epoch["epoch"], epoch["selected"]["tile"]
        if tile not in TILES[i]:
            raise ValueError("Unexpected GOODS pointing")
        record, observed = stamp(cache, i, tile, grid)
        if observed is None:
            raise ValueError("An earlier measured GOODS tile no longer covers the target")
        fit, delta = register(reference, observed, east, north, anchors)
        registered = convolve(observed, delta, 0.)
        images.append(registered)
        rows.append(dict(epoch=i, **record, registration=fit))
        print(i, record["first_input_date"], fit["shift_east_north_arcsec"], flush=True)
    registered = np.asarray(images)
    measured = run_measurements(registered, positions, controls)
    for row, signals in zip(rows, measured, strict=True):
        row["measurement"] = signals
    plot(rows, registered, positions)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        hst_scene_sha256=text_digest(scene_path), original_goods_analysis_sha256=text_digest(legacy_path),
        position_icrs_deg=scene["position_icrs_deg"], position_xy_in_grid={k:v.tolist() for k,v in positions.items()},
        grid_scale_arcsec=SCALE, aperture_and_background_radii_arcsec=RADII.tolist(),
        control_centers_in_grid=controls.tolist(), epochs=rows,
        scope="Five preliminary GOODS-S F850LP products re-registered to the F814W optical scene "
        "using the surrounding field. Comparisons use leave-one-epoch-out medians, aperture background "
        "subtraction and the measured spatial control scatter. Temporal PSF differences are uncorrected. "
        "Injected Gaussian point sources measure coadd sensitivity and sample neither PSF uncertainty "
        "outside the tested profiles nor flares in unsampled intervals.",
    ))


if __name__ == "__main__":
    main()
