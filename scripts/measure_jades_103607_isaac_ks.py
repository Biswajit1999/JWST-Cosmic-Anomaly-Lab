"""Compare the separate J and Ks observing sequences on 26 December 2002."""

import argparse
import json
import shutil
from functools import partial

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time, TimeDelta
from download_jades_103607_isaac_ks import DATE
from download_jades_103607_isaac_ks import TAG as INVENTORY
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from matplotlib.ticker import FuncFormatter, MaxNLocator
from measure_jades_103607_isaac_epochs import (
    NEIGHBOR_CONTEXT,
    reduce_tile,
    sample,
    sky_frames,
    world,
)
from measure_jades_103607_isaac_epochs import TAG as J_RESULT
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import APERTURE_ARCSEC, psf_integral
from measure_jwst_epoch_candidate import verified_path
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_isaac_ks_same_night"
FLUXES_NJY = (0, 40, 250, 500, 750, 1000, 1500, 2000, 3000, 5000, 7500, 10000)
SKY_SETTINGS = dict(
    standard=dict(donor_count=12, min_offset=22),
    wider_dithers=dict(donor_count=18, min_offset=36),
)


def recovered_apertures(image, point, seeing_pixels, profile, radii, fluxes):
    x, y = point
    half = int(np.ceil(radii[2])) + 2
    x0, y0 = round(x) - half, round(y) - half
    stamp = image[y0 : y0 + 2 * half + 1, x0 : x0 + 2 * half + 1]
    if stamp.shape != (2 * half + 1, 2 * half + 1):
        raise ValueError("Injection site has insufficient array coverage")
    jy, ix = np.indices(stamp.shape)
    center = (x - x0, y - y0)
    psf = psf_integral(ix.ravel(), jy.ravel(), center, seeing_pixels, profile).reshape(stamp.shape)
    return np.asarray([aperture(stamp + flux * psf, *center, *radii)[0] for flux in fluxes])


def recovery(image, target_xy, control_xy, measurement, scale, *, fluxes=FLUXES_NJY):
    baseline = measurement["aperture"]
    seeing = measurement["effective_fwhm_arcsec"]
    if baseline.get("signed_njy") is None or seeing is None or baseline["error_njy"] <= 0:
        return None
    controls = np.asarray(baseline["control_points_njy"], dtype=float)
    valid = np.isfinite(controls)
    positions = np.vstack([target_xy, control_xy[valid]])
    threshold = baseline["center_njy"] + 5 * baseline["error_njy"]
    radii = np.asarray(APERTURE_ARCSEC) / scale
    results = {}
    for profile in ("gaussian", "moffat"):
        simulated = np.asarray(
            [
                recovered_apertures(image, point, seeing / scale, profile, radii, fluxes)
                for point in positions
            ]
        )
        if not np.allclose(
            simulated[:, 0], [baseline["original_njy"], *controls[valid]], atol=1e-4
        ):
            raise ValueError("Zero-flux injections did not reproduce the fixed-aperture photometry")
        detections = simulated >= threshold
        results[profile] = [
            dict(
                injected_total_njy=flux,
                control_recovered=int(detections[1:, i].sum()),
                control_trials=int(valid.sum()),
                target_recovered=bool(detections[0, i]),
                target_aperture_increment_njy=float(simulated[0, i] - simulated[0, 0]),
            )
            for i, flux in enumerate(fluxes)
        ]
    return dict(
        threshold_njy_above_control_median=5 * baseline["error_njy"],
        assumed_fwhm_arcsec=seeing,
        tested_control_indices=np.flatnonzero(valid).tolist(),
        models=results,
    )


def timing(frames, *, covering=True):
    selected = [
        row
        for row in frames
        if not covering
        or (row["status"] == "registered" and row["target_aperture_fraction"] >= 0.95)
    ]
    selected.sort(key=lambda row: row["mjd"])
    windows = []
    for row in selected:
        start = Time(row["mjd"], format="mjd", scale="utc")
        end = start + TimeDelta(row["time_s"], format="sec")
        windows.append(
            dict(
                id=row["id"],
                start_utc=start.isot,
                nominal_end_utc=end.isot,
                integration_s=row["time_s"],
            )
        )
    return windows


def elapsed(start, stop):
    return float((Time(stop, scale="utc") - Time(start, scale="utc")).to_value(u.s))


def plot(panel, windows, all_windows, trials):
    result, image, hits, target, neighbor, scale = panel
    x, y = target
    half = int(4.5 / scale)
    x0, x1 = max(0, round(x) - half), min(image.shape[1], round(x) + half + 1)
    y0, y1 = max(0, round(y) - half), min(image.shape[0], round(y) + half + 1)
    extent = (np.array([x0 - x, x1 - x, y0 - y, y1 - y]) - 0.5) * scale
    section = np.s_[y0:y1, x0:x1]
    fig = Figure(figsize=(10, 7.2), layout="constrained")
    ax = fig.subplots(2, 2)
    disk = image[section]
    finite_disk = disk[np.isfinite(disk)]
    if finite_disk.size:
        ax[0, 0].imshow(
            disk,
            extent=extent,
            origin="lower",
            cmap="gray_r",
            clim=np.percentile(finite_disk, [12, 96]),
        )
    scatter = result["aperture"].get("error_njy")
    title = "Observed Kₛ coadd"
    if scatter is not None and result["aperture"].get("signed_njy") is not None:
        title += f"  {result['aperture']['signed_njy']:+.0f} ± {scatter:.0f} nJy"
    ax[0, 0].set_title(title)
    depth = ax[0, 1].imshow(hits[section], extent=extent, origin="lower", cmap="viridis", vmin=0)
    ax[0, 1].set_title("Usable frames per pixel")
    fig.colorbar(depth, ax=ax[0, 1], ticks=MaxNLocator(nbins=4, integer=True), shrink=0.8)
    for a in ax[0]:
        a.set(
            xlim=(-4.5, 4.5),
            ylim=(-4.5, 4.5),
            xlabel="X offset (arcsec)",
            ylabel="Y offset (arcsec)",
        )
        a.set_facecolor("#e9eded")
        a.add_patch(Circle((0, 0), 0.6, facecolor="none", edgecolor="#b82c60", lw=1.2))
        a.plot(*((neighbor - target) * scale), "x", color="#17ab9f", ms=5)
    midnight = DATE + "T00:00:00"
    for i, (band, color) in enumerate((("J", "#935337"), ("Ks", "#20778b"))):
        for rows, shade in ((all_windows[band], "#d6dcdf"), (windows[band], color)):
            interval = [
                (elapsed(midnight, row["start_utc"]) / 60, row["integration_s"] / 60)
                for row in rows
            ]
            ax[1, 0].broken_barh(interval, (i - 0.2, 0.4), color=shade)
    ax[1, 0].set_yticks([0, 1], ["J", "Kₛ"])
    ax[1, 0].set(
        xlabel="UTC time · color marks ≥95% aperture coverage",
        title="Observing sequences",
        ylim=(-0.6, 1.6),
    )
    ax[1, 0].xaxis.set_major_formatter(
        FuncFormatter(lambda m, _: f"{int(m) // 60:02d}:{int(m) % 60:02d}")
    )
    ax[1, 0].grid(axis="x", alpha=0.2)
    if trials:
        for kind, values in trials["models"].items():
            ax[1, 1].plot(
                [v["injected_total_njy"] / 1000 for v in values],
                [v["control_recovered"] / v["control_trials"] for v in values],
                marker="o",
                ms=3,
                label=kind.capitalize(),
            )
        ax[1, 1].axhline(0.9, color=".55", lw=0.7, ls=":")
        ax[1, 1].legend(frameon=False, loc="lower right")
        ax[1, 1].set(
            xlabel="Injected total flux (µJy)",
            ylim=(-0.04, 1.04),
            ylabel="Fraction above five times local scatter",
            title="Simulated point-source recovery",
        )
    else:
        ax[1, 1].axis("off")
        ax[1, 1].text(
            0.5,
            0.5,
            "Target coverage is insufficient for a recovery test",
            ha="center",
            va="center",
            transform=ax[1, 1].transAxes,
        )
    fig.suptitle(f"JADES 103607 position · VLT/ISAAC on {DATE}", fontsize=14)
    save_figure(fig, FIGURES / TAG)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--gzip", default=shutil.which("gzip"), help="gzip executable for Unix compress inputs"
    )
    args = parser.parse_args()
    path = OUT / f"{INVENTORY}.json"
    j_path = OUT / f"{J_RESULT}.json"
    inventory = json.loads(path.read_text(encoding="utf-8"))
    j_result = json.loads(j_path.read_text(encoding="utf-8"))
    context = json.loads(NEIGHBOR_CONTEXT.read_text(encoding="utf-8"))
    if (
        inventory["observation_day_utc"] != DATE
        or len(inventory["tile"]["raw"]) != 40
        or j_result["position_icrs_deg"] != inventory["position_icrs_deg"]
        or j_result["neighbor_icrs_deg"] != context["neighbor_icrs_deg"]
    ):
        raise ValueError("The two archive sequences do not match the planned date and positions")
    target = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    neighbor = SkyCoord(*context["neighbor_icrs_deg"], unit="deg")
    j_offsets = np.asarray(j_result["control_offsets_arcsec"])
    j_controls = target.spherical_offsets_by(j_offsets[:, 0] * u.arcsec, j_offsets[:, 1] * u.arcsec)
    # The target is near a detector edge. Extend the same grid to obtain 20 comparable sites.
    grid = np.arange(-42.4, 42.5, 2.4)
    dx, dy = np.meshgrid(grid, grid)
    radius = np.hypot(dx, dy)
    use = (radius >= 4.5) & (radius <= 38)
    offsets = np.column_stack((dx[use], dy[use]))
    controls = target.spherical_offsets_by(offsets[:, 0] * u.arcsec, offsets[:, 1] * u.arcsec)
    ref = world(fits.getheader(verified_path(inventory["tile"]["reference"])))
    control_xy = np.asarray(ref.world_to_pixel(controls)).T
    narrow_xy = np.asarray(ref.world_to_pixel(j_controls)).T
    results = {}
    for name, setting in SKY_SETTINGS.items():
        result, panels = reduce_tile(
            inventory["tile"],
            target,
            neighbor,
            controls,
            args.gzip,
            sky_reducer=partial(sky_frames, **setting),
        )
        results[name] = result
        if len(panels) != 1:
            raise ValueError("Expected one registered nightly coadd from the Ks sequence")
        measurement, image, hits, target_xy, neighbor_xy, scale = panels[0]
        _, narrow_aperture, narrow_profiles = sample(
            image,
            hits,
            target_xy,
            neighbor_xy,
            narrow_xy,
            scale,
            measurement["effective_fwhm_arcsec"],
        )
        result["original_26_arcsec_control_grid"] = dict(
            aperture=narrow_aperture, profiles=narrow_profiles
        )
        if name == "standard":
            panel = panels[0]
            trials = recovery(image, target_xy, control_xy, measurement, scale)
    j_tile = next(tile for tile in j_result["tiles"] if tile["tile"] == "F13")
    j_frames = [row for row in j_tile["raw_frames"] if row["utc"].startswith(DATE)]
    k_frames = results["standard"]["raw_frames"]
    if set(row["id"] for row in k_frames) & set(row["id"] for row in j_frames):
        raise ValueError("The J and Ks exposure lists overlap")
    windows = dict(J=timing(j_frames), Ks=timing(k_frames))
    all_windows = dict(J=timing(j_frames, covering=False), Ks=timing(k_frames, covering=False))
    gap = None
    if windows["J"] and windows["Ks"]:
        gap = elapsed(windows["J"][-1]["nominal_end_utc"], windows["Ks"][0]["start_utc"])
    plot(panel, windows, all_windows, trials)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(__file__),
            products_sha256=text_digest(path),
            j_result_sha256=text_digest(j_path),
            neighbor_context_sha256=text_digest(NEIGHBOR_CONTEXT),
            position_icrs_deg=inventory["position_icrs_deg"],
            observation_day_utc=DATE,
            sky_estimation_settings=SKY_SETTINGS,
            ks_control_offsets_arcsec=offsets.tolist(),
            ks_reductions=results,
            full_sequence_timing_by_band=all_windows,
            local_timing_by_band=windows,
            gap_from_last_covering_j_nominal_end_to_first_covering_ks_start_s=gap,
            standard_coadd_injection_recovery=trials,
            scope="Separate ISAAC frames in two filters. Timing uses UTC starts and DIT × NDIT for nominal integration intervals. "
            "Both Ks reductions use the same raw images, different temporal sky donors and the same Phase 3 field flux scale. "
            "Flux scaling uses distinct compact field sources at least 4.2 arcseconds apart. "
            "The main error estimate uses controls within 38 arcseconds with the same coverage criterion as the "
            "original 26-arcsecond grid. The original grid results are retained as a check. "
            "No separate dark or flat was applied. Point-source tests inject into the final observed coadd "
            "and quantify image-level recovery only. Their flux grid does not constrain color evolution or unobserved times.",
        ),
    )


if __name__ == "__main__":
    main()
