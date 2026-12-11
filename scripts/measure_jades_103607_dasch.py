"""Measure Harvard plate pixels and calibrate sensitivity with local stars."""

import json
from io import BytesIO
from math import ceil

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from check_jades_103607_susi import sky_positions
from download_jades_103607_dasch import TAG as INPUT
from download_jades_103607_dasch import cutout_bytes
from download_jwst_cross_detector import OUT
from matplotlib.dates import YearLocator
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_dss import recovery
from measure_jades_103607_lco import mad
from measure_jades_103607_miri_followup import aperture
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_dasch"
RADII = np.array([7.2, 12, 18])
OUTER_SKY_RADII = np.array([7.2, 18, 24])
MIN_EDGE_ARCSEC = 24
MIN_MATCHES = 5
REGISTRATION_RADIUS_ARCSEC = 22
RECOVERY_EDGES = np.arange(10, 22, 1)
CONTROL_OFFSETS = np.array([(x, y) for x in range(-216, 217, 36) for y in range(-216, 217, 36)
                            if 36 <= np.hypot(x, y) <= 216])


def positions(catalogue, observation):
    # Suppress ERFA's pre-UTC warning for the dates by using the
    # calendar date in TT for the proper-motion baseline.
    years = Time(observation[:10], scale="tt").jyear - catalogue.ref_epoch.to_numpy()
    motion = [catalogue[key].fillna(0).to_numpy() * years * u.mas for key in ("pmra", "pmdec")]
    modern = SkyCoord(catalogue.ra, catalogue.dec, unit="deg")
    return modern.spherical_offsets_by(*motion)


def image_features(image, pixel_scale):
    filled = np.where(np.isfinite(image), image, np.nanmedian(image))
    feature = gaussian_filter(filled, 1.35) - gaussian_filter(filled, 5)
    scatter = mad(feature[::3, ::3])
    edge = ceil(MIN_EDGE_ARCSEC / pixel_scale)
    interior = np.zeros(image.shape, dtype=bool)
    interior[edge:-edge, edge:-edge] = np.isfinite(image[edge:-edge, edge:-edge])
    for sign in (1, -1):
        field = sign * feature
        peak = (field == maximum_filter(field, size=9)) & interior & (field > 4*scatter)
        y, x = np.nonzero(peak)
        keep = np.argsort(field[y, x])[-180:]
        yield sign, np.column_stack((x[keep], y[keep]))


def fit_shift(peaks, refs, pixel_scale):
    if len(peaks) < MIN_MATCHES or len(refs) < MIN_MATCHES:
        return None
    differences = (peaks[:, None] - refs[None, :]).reshape(-1, 2)
    pool = differences[np.linalg.norm(differences, axis=1) * pixel_scale <= REGISTRATION_RADIUS_ARCSEC]
    if not len(pool):
        return None
    seed_radius = 3.2 / pixel_scale
    votes = cKDTree(pool).query_ball_point(pool, seed_radius, return_length=True)
    shift = pool[np.argmax(votes)]
    tree = cKDTree(peaks)
    for radius in (4., 3.):
        distances, indices = tree.query(refs + shift)
        # Retain just the closest match to each observed peak.
        closest = np.argsort(distances)
        unique = np.unique(indices[closest], return_index=True)[1]
        use = closest[unique]
        use = use[distances[use] * pixel_scale < radius]
        if len(use) < MIN_MATCHES:
            return None
        offsets = peaks[indices[use]] - refs[use]
        shift = np.median(offsets, axis=0)
    residuals = np.linalg.norm(offsets - shift, axis=1) * pixel_scale
    return len(use), float(np.median(residuals)), shift


def registration(image, xy, reference, pixel_scale):
    candidates = []
    for sign, peaks in image_features(image, pixel_scale):
        fit = fit_shift(peaks, xy[reference], pixel_scale)
        if fit is not None:
            count, scatter, shift = fit
            candidates.append(dict(sign=sign, matched_stars=count, median_residual_arcsec=scatter,
                                   shift_pixels=shift.tolist()))
    if not candidates:
        raise ValueError("Insufficient Gaia matches to verify the plate astrometry")
    candidates.sort(key=lambda f: (-f["matched_stars"], f["median_residual_arcsec"]))
    best = candidates[0]
    if best["median_residual_arcsec"] > 2.2:
        raise ValueError("Excessive local astrometric scatter")
    if len(candidates) == 2 and candidates[1]["matched_stars"] >= best["matched_stars"] - 1:
        raise ValueError("The image contrast sign could not be recovered reliably")
    return best


def aperture_contrast(image, center, control_xy, radii):
    controls = np.array([aperture(image, x, y, *radii)[0] for x, y in control_xy])
    controls = controls[np.isfinite(controls)]
    if len(controls) < 40 or (scatter := mad(controls)) <= 0:
        raise ValueError("Too few finite local aperture controls")
    base = float(np.median(controls))
    value, fraction = aperture(image, *center, *radii)
    if not np.isfinite(value):
        raise ValueError("The target aperture or sky annulus is not supported")
    return dict(signed_target_scan_sum=value-base, local_scatter_scan_sum=scatter,
                target_scatter_units=(value-base)/scatter, control_scan_sums=controls.tolist(),
                target_aperture_valid_fraction=fraction, median_control_scan_sum=base)


def measure(frame, target, catalogue, row):
    image = np.asarray(frame.data, dtype=float)
    if np.isfinite(image).mean() < .5:
        raise ValueError("Less than half of the target cutout has valid pixels")
    wcs = WCS(frame.header).celestial
    scale = float(np.sqrt(np.prod(u.Quantity(wcs.proj_plane_pixel_scales()).to_value(u.arcsec))))
    if not 1.40 <= scale <= 1.48:
        raise ValueError("Unexpected resampled DASCH cutout scale")
    coords = positions(catalogue, row["exposure_utc"])
    offsets = sky_positions(target, coords)
    xy = np.asarray(wcs.world_to_pixel(coords)).T
    mag = catalogue.phot_g_mean_mag.to_numpy()
    has_motion = catalogue[["pmra", "pmdec"]].notna().all(axis=1).to_numpy()
    reference = (mag < 18.) & has_motion & (np.abs(offsets).max(axis=1) < 505)
    solution = registration(image, xy, reference, scale)
    image *= solution["sign"]
    shift = np.array(solution["shift_pixels"])
    center = np.asarray(wcs.world_to_pixel(target)) + shift
    radii = RADII / scale
    blank = cKDTree(offsets[mag < 18.5]).query(CONTROL_OFFSETS)[0] > MIN_EDGE_ARCSEC
    control_sky = target.spherical_offsets_by(*(CONTROL_OFFSETS[blank].T * u.arcsec))
    control_xy = np.asarray(wcs.world_to_pixel(control_sky)).T + shift
    measured = aperture_contrast(image, center, control_xy, radii)
    try:
        outer_sky = aperture_contrast(image, center, control_xy, OUTER_SKY_RADII / scale)
    except ValueError:
        outer_sky = None
    neighbors = cKDTree(offsets)
    isolation = neighbors.query(offsets, k=2)[0][:, 1] > 13
    colour = catalogue.phot_bp_mean_mag - catalogue.phot_rp_mean_mag
    comparison = (
        isolation & (np.abs(offsets).max(axis=1) < 505) & has_motion
        & colour.between(.2, 1.4).to_numpy() & catalogue.ruwe.between(.5, 1.4).to_numpy()
        & (catalogue.phot_bp_mean_flux_over_error.to_numpy() >= 5)
    )
    stars = catalogue.loc[comparison]
    values = np.array([aperture(image, x, y, *radii)[0] for x, y in xy[comparison] + shift])
    good = np.isfinite(values)
    scores = (values - measured["median_control_scan_sum"]) / measured["local_scatter_scan_sum"]
    mags = stars.phot_bp_mean_mag.to_numpy()
    trials = [dict(gaia_source_id=s, bp_mag=float(m), contrast_scatter_units=float(n))
              for s, m, n in zip(stars.source_id[good], mags[good], scores[good], strict=True)]
    return dict(
        plate_id=row["plate_id"], session_date=row["exposure_utc"][:10], registration=solution,
        target_xy=center.tolist(), pixel_scale_arcsec=scale, **measured,
        outer_annulus_check=outer_sky,
        nominal_five_scatter_scan_sum=5*measured["local_scatter_scan_sum"], star_trials=trials,
        stellar_recovery=recovery(mags, scores, good, RECOVERY_EDGES),
        stellar_recoveries=int(np.count_nonzero(scores[good] >= 5)),
    ), image


def plot(rows, images):
    columns = 3
    plate_rows = ceil(len(rows) / columns)
    fig = Figure(figsize=(11, 2.65*plate_rows + 2.6), layout="constrained")
    grid = fig.add_gridspec(plate_rows+1, columns, height_ratios=[1]*plate_rows + [.95])
    for i, (row, image) in enumerate(zip(rows, images, strict=True)):
        ax = fig.add_subplot(grid[i//columns, i%columns])
        x, y = row["target_xy"]
        ix, iy = round(x), round(y)
        half = round(72 / row["pixel_scale_arcsec"])
        stamp = image[iy-half:iy+half+1, ix-half:ix+half+1]
        low, high = np.nanpercentile(stamp, (.5, 99.5))
        ax.imshow(stamp, origin="lower", cmap="gray", vmin=low, vmax=high, interpolation="nearest")
        ax.add_patch(Circle((half+x-ix, half+y-iy), RADII[0]/row["pixel_scale_arcsec"],
                            fill=False, color="#00cad5"))
        ax.set(title=f"{row['session_date']} · {row['plate_id']}", xticks=[], yticks=[])
        ax.set_xlabel(f"{row['target_scatter_units']:+.2f} × local scatter")
    ax = fig.add_subplot(grid[-1, :])
    date = [pd.Timestamp(row["session_date"]) for row in rows]
    sig = [row["target_scatter_units"] for row in rows]
    ax.errorbar(date, sig, yerr=1, fmt="o", color="#23647a", capsize=3)
    ax.axhline(0, color="gray", linewidth=.8)
    ax.axhline(5, color="#ad5233", linestyle="--", linewidth=.9, label="Five-scatter detection threshold")
    ax.set(ylim=(min(-3, min(sig)-1.25), max(6, max(sig)+1.25)),
           ylabel="Signed signal / local scatter", xlabel="Plate date")
    ax.xaxis.set_major_locator(YearLocator(10))
    ax.legend(loc="upper right", fontsize=9)
    fig.suptitle("JADES 103607 · Observed Harvard DASCH plates")
    save_figure(fig, FIGURES / TAG)


def main():
    path = OUT / f"{INPUT}.json"
    inputs = json.loads(path.read_text(encoding="utf-8"))
    catalogue = pd.read_csv(verified_path(inputs["gaia_catalogue"]), dtype={"source_id": str})
    target = SkyCoord(*inputs["position_icrs_deg"], unit="deg")
    results, measured, images = [], [], []
    for row in inputs["cutout_attempts"]:
        if row["status"] != "retrieved":
            results.append(row)
            continue
        result = dict(row)
        try:
            with fits.open(BytesIO(cutout_bytes(verified_path(row["cutout"]["receipt"])))) as hdus:
                signal, image = measure(hdus[0], target, catalogue, row)
        except ValueError as error:
            result.update(status="unmeasured", error=str(error))
        else:
            result.update(status="measured", **signal)
            measured.append(signal)
            images.append(image)
        results.append(result)
        print(result["plate_id"], result["status"], result.get("target_scatter_units", result.get("error")), flush=True)
    if measured:
        plot(measured, images)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), inputs_sha256=text_digest(path),
        position_icrs_deg=inputs["position_icrs_deg"], results=results, aperture_arcsec=RADII[0],
        annulus_arcsec=RADII[1:].tolist(), outer_annulus_arcsec=OUTER_SKY_RADII[1:].tolist(),
        scope="The measured panel is a decade-stratified archive "
        "sample. Local Gaia registration uses positions propagated to each exposure date. Scan "
        "contrast has nonlinear photographic response. Gaia BP recovery describes real comparison "
        "stars of selected colours, while local catalogue limits use APASS B and ATLAS calibrations. "
        "Neither gives a direct conversion to the JWST infrared bands. The local spatial scatter "
        "sets the per-exposure uncertainty in scan units.",
    ))


if __name__ == "__main__":
    main()
