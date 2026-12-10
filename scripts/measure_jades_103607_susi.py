"""Measure the calibrated 22 October 1998 NTT/SUSI2 WB #825 images."""

import argparse
import csv
import json
import warnings

import numpy as np
from astropy.coordinates import SkyCoord
from check_jades_103607_susi import DATE, SCALE, sky_positions
from check_jades_103607_susi import TAG as GEOMETRY
from download_jades_103607_susi_calibration import HLF
from download_jades_103607_susi_calibration import TAG as CALIBRATION
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_isaac_epochs import (
    NEIGHBOR_CONTEXT,
    RADII,
    coadd_epoch,
    growth_fwhm,
    open_raw,
)
from measure_jades_103607_isaac_ks import recovery
from measure_jades_103607_lco import mad
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import summarize
from measure_jwst_epoch_candidate import verified_path
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import affine_transform, gaussian_filter
from scipy.spatial import cKDTree
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_susi_red_1998_flux"
GRID_SCALE = .20
SIZE = 461
GRID_MID = (SIZE - 1) / 2
COLOR_PIVOT = .3
# ESO documents the vignetted lowest 500 unbinned rows in this camera era.
VIGNETTED_ROWS = 250
FLUX_GRID = (0, 40, 125, 175, 250, 300, 350, 400, 450, 500, 600, 750, 1000, 1500, 2000, 3000)
FIRST, LAST = 1097, 2121


def read_chip(row, gzip, types):
    with open_raw(verified_path(row["archive"]), gzip) as f:
        h = f[0].header
        data = f[0].data
        if ((h["ARCFILE"], h["INSTRUME"], h["ESO DET WIN1 BINX"], h["ESO DET WIN1 BINY"],
             h["ESO DET READ SPEED"], h["ESO DET READ MODE"])
                != (row["metadata"]["dp_id"] + ".fits", "SUSI/1.47", 2, 2, "normal", "normal")
                or data.shape != (2048, 2144)):
            raise ValueError(f"Unexpected full-frame SUSI2 readout for {h['ARCFILE']}")
        if types != "bias" and h["ESO INS FILT1 NAME"] != "WB655#825":
            raise ValueError(f"Unexpected SUSI2 filter for {h['ARCFILE']}")
        chip = data[:, FIRST:LAST].astype(np.float32)
        saturated = chip >= 45000
        # Avoid the columns directly following the active CCD and the last overscan columns.
        overscan = np.median(data[:, LAST + 3:LAST + 19], axis=1)
        chip -= overscan[:, None]
        return chip, saturated, float(h["EXPTIME"])


def masters(inventory, gzip):
    groups = inventory["groups"]
    bias_batches = {
        key: np.median([read_chip(r, gzip, "bias")[0] for r in groups[key]], axis=0)
        for key in ("bias_before", "bias_after")
    }
    bias = (bias_batches["bias_before"] + bias_batches["bias_after"]) / 2
    flats = []
    levels = []
    for row in groups["flat"]:
        raw, bad, _ = read_chip(row, gzip, "flat")
        frame = raw - bias
        mode = np.median(frame[300:1748, 200:824])
        if not 5000 < mode < 35000:
            raise ValueError("Unexpected twilight signal level")
        frame[bad] = np.nan
        flats.append(frame / mode)
        levels.append(float(mode))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        flat = np.nanmedian(flats, axis=0)
    flat[(flat < .55) | (flat > 1.45) | (abs(bias) > 15)] = np.nan
    difference = bias_batches["bias_after"] - bias_batches["bias_before"]
    return bias, flat, dict(
        flat_median_adu_by_frame=levels, masked_flat_pixels=int(np.count_nonzero(~np.isfinite(flat))),
        median_bottom_250_flat=float(np.nanmedian(flat[:VIGNETTED_ROWS])),
        median_inner_flat=float(np.nanmedian(flat[VIGNETTED_ROWS:])),
        before_after_master_bias_difference_mad_adu=mad(difference.ravel()),
    )


def refs(inventory, center):
    with verified_path(inventory["query_receipts"]["ps1"]).open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not 0 < len(rows) < 5000:
        raise ValueError("Missing or truncated PS1 catalogue")
    all_coords = SkyCoord([float(row["raMean"]) for row in rows],
                          [float(row["decMean"]) for row in rows], unit="deg")
    all_xy = sky_positions(center, all_coords)
    _, nearest = cKDTree(all_xy).query(all_xy, k=2)
    isolated = np.linalg.norm(all_xy - all_xy[nearest[:, 1]], axis=1) > 3.2
    stars = []
    for row, sky, unblended in zip(rows, all_xy, isolated, strict=True):
        if not unblended:
            continue
        r, i, er, ei, k = [float(row[name]) for name in
                           ("rMeanPSFMag", "iMeanPSFMag", "rMeanPSFMagErr", "iMeanPSFMagErr", "rMeanKronMag")]
        if 15 <= r <= 21.2 and 0 < er < .08 and 0 < ei < .08 and -.2 < r-i < 1.8 and abs(r-k) < .20:
            stars.append(dict(id=row["objID"], r=r, ri=r-i, sky=sky))
    return stars, all_xy


def hlf_scene(inventory, target):
    product = inventory["query_receipts"]["hlf"]
    body = verified_path(product).read_text(encoding="utf-8-sig")
    lines = [line for line in body.splitlines() if line.strip() and not line.startswith("#")]
    if f"#Name: {HLF}" not in body or len(lines) <= 3 or len(lines) >= 103:
        raise ValueError("Unexpected HLF GOODS-S catalogue response")
    keys = ("F606W", "F775W", "F814W")
    units = dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))
    if any(units[k] != "0.3631uJy" for k in (*keys, *(f"e_{k}" for k in keys))):
        raise ValueError("Unexpected HLF flux units")
    components = []
    for row in csv.DictReader([lines[0], *lines[3:]], delimiter="\t"):
        if not row["RAGdeg"].strip() or not row["DEGdeg"].strip():
            continue
        original = [float(row["_RAJ2000"]), float(row["_DEJ2000"])]
        coord = SkyCoord(float(row["RAGdeg"]), float(row["DEGdeg"]), unit="deg")
        flux = {key: float(row[key]) * 363.1 if row[key].strip() else None
                for key in (*keys, *(f"e_{k}" for k in keys))}
        components.append(dict(
            hlf_id=int(row["Seq"]), position_icrs_deg=[coord.ra.deg, coord.dec.deg],
            original_hlf_fk5_deg=original,
            separation_arcsec=float(coord.separation(target).arcsec), sextractor_flag=int(row["Flag"]),
            fluxes={band: {"flux_njy": flux[band], "error_njy": flux[f"e_{band}"]} for band in keys},
        ))
    return dict(
        catalogue=product, search_radius_arcsec=10,
        sources=sorted(components, key=lambda row: row["separation_arcsec"]),
        scope="Published HST total fluxes and distinct Gaia-corrected centroids. The catalogue combines HST epochs "
        "and its filter responses and photometric apertures differ from the 1998 SUSI2 measurements.",
    )


def remove_background(image, width):
    shape = image.shape
    y_edges = np.arange(0, shape[0] + 1, width)
    x_edges = np.arange(0, shape[1] + 1, width)
    level = np.array([
        [np.nanmedian(image[y:y+width, x:x+width]) for x in x_edges[:-1]]
        for y in y_edges[:-1]
    ])
    axes = ((y_edges[:-1] + y_edges[1:] - 1) / 2, (x_edges[:-1] + x_edges[1:] - 1) / 2)
    surface = RegularGridInterpolator(axes, level, bounds_error=False, fill_value=None)
    grid = np.ogrid[:shape[0], :shape[1]]
    return image - surface(tuple(grid)).astype(np.float32)


def identify_references(image, exposure, chip, stars, sky_ref):
    matrix = np.asarray(chip["pix_xy_to_sky_offset_matrix_arcsec"])
    shift = np.asarray(chip["sky_offset_zero_xy_arcsec"])
    xy = np.linalg.solve(matrix, (sky_ref - shift).T).T
    measurements = []
    for star, (x, y) in zip(stars, xy, strict=True):
        if not (30 < x < 994 and 24 < y < 2024):
            continue
        # Centroid agreement rejects catalogue blends and bad pointings before flux-scale fitting.
        ix, iy = round(x), round(y)
        box = image[iy-6:iy+7, ix-6:ix+7]
        if not np.isfinite(box).all():
            continue
        filtered = gaussian_filter(box, 1.3)
        peak_y, peak_x = np.unravel_index(np.argmax(filtered), filtered.shape)
        if np.hypot(ix + peak_x - 6 - x, iy + peak_y - 6 - y) * SCALE > .49:
            continue
        count, fraction = aperture(image, x, y, *(np.array([1.50, 2.4, 3.0]) / SCALE))
        if fraction < .995 or not np.isfinite(count) or count <= 0:
            continue
        width = growth_fwhm(image, x, y, SCALE)
        if not .55 <= width <= 1.7:
            continue
        measurements.append(dict(objid=star["id"], color_r_minus_i=star["ri"], chip_y=float(y),
                                 zeropoint=star["r"] + 2.5 * np.log10(count / exposure),
                                 effective_fwhm_arcsec=float(width)))
    return measurements


def solve_scales(frames):
    # Fit a common color term and one transparency zeropoint per exposure. Initially hold out
    # the bottom strip, where twilight spectra may correct vignetting differently from starlight.
    active = [r for r in frames if sum(x["chip_y"] >= VIGNETTED_ROWS for x in r["stars"]) >= 3]
    if len(active) < 6:
        raise ValueError("Too few exposures with reference stars outside the vignetted region")
    rows = [dict(row, index=i) for i, f in enumerate(active) for row in f["stars"]]
    tags = np.array([r["index"] for r in rows])
    design = np.column_stack((np.eye(len(active))[tags], [r["color_r_minus_i"] - COLOR_PIVOT for r in rows]))
    zero = np.asarray([r["zeropoint"] for r in rows])
    inner = np.array([r["chip_y"] >= VIGNETTED_ROWS for r in rows])
    use = inner.copy()
    for _ in range(3):
        beta, _, rank, _ = np.linalg.lstsq(design[use], zero[use], rcond=None)
        if rank != design.shape[1]:
            raise ValueError("Underdetermined photometric calibration")
        delta = zero - design @ beta
        use = inner & (abs(delta) <= max(.08, 3.5 * mad(delta[use])))
    beta, _, rank, _ = np.linalg.lstsq(design[use], zero[use], rcond=None)
    if rank != design.shape[1] or np.min(np.bincount(tags[use], minlength=len(active))) < 3:
        raise ValueError("Too few clipped reference stars")
    delta = zero - design @ beta
    # Repeated star visits share catalogue errors. Assess local agreement across distinct stars.
    for i, row in enumerate(rows):
        row.update(used_in_fit=bool(use[i]), residual_magnitude=float(delta[i]))
    held_out = {}
    for row in rows:
        if row["chip_y"] < VIGNETTED_ROWS:
            held_out.setdefault(row["objid"], []).append(row["residual_magnitude"])
    local = {key: float(np.median(v)) for key, v in held_out.items()}
    local_values = np.asarray(list(local.values()))
    if len(local) < 2 or abs(np.median(local_values)) > .30 or mad(local_values) > .20:
        raise ValueError(f"Vignetted strip has unqualified flux scale, residuals {local}")
    local_floor = float(max(abs(np.median(local_values)), mad(local_values), mad(delta[use])))
    for i, frame in enumerate(active):
        frame["calibration"] = dict(
            aperture_ab_zeropoint_at_pivot=float(beta[i]),
            effective_fwhm_arcsec=float(np.median([r["effective_fwhm_arcsec"] for r in rows
                                                 if r["index"] == i and r["used_in_fit"]])),
        )
    return active, dict(
        color_pivot_r_minus_i=COLOR_PIVOT, color_coefficient=float(beta[-1]), references=rows,
        used_stars=len({r["objid"] for r in rows if r["used_in_fit"]}),
        inner_fit_scatter_mag=mad(delta[use]), local_star_residuals_mag=local,
        systematic_scale_floor_mag=local_floor,
    )


def positions(target, neighbor, center, known_xy):
    grid = np.arange(-42, 42.1, 3.6)
    x, y = np.meshgrid(grid, grid)
    distance = np.hypot(x, y)
    offsets = np.column_stack((x.ravel(), y.ravel()))
    valid = (distance.ravel() <= 42) & (distance.ravel() >= 7)
    target_sky = sky_positions(center, target)
    d, _ = cKDTree(known_xy).query(offsets + target_sky)
    controls = offsets[valid & (d > 2.3)] / GRID_SCALE + GRID_MID
    relative = sky_positions(center, neighbor) - target_sky
    return np.full(2, GRID_MID), relative / GRID_SCALE + GRID_MID, controls


def stack_frames(frames, target_sky, phot_positions, width):
    entries = []
    for frame in frames:
        calibrated = remove_background(frame["image"], width)
        chip = frame["chip"]
        inverse = np.linalg.inv(np.asarray(chip["pix_xy_to_sky_offset_matrix_arcsec"]))
        offset = inverse @ (target_sky - np.asarray(chip["sky_offset_zero_xy_arcsec"])
                            - GRID_SCALE * GRID_MID)
        image = affine_transform(calibrated, GRID_SCALE * inverse[::-1, ::-1], offset[::-1],
                                 output_shape=(SIZE, SIZE), order=1, cval=np.nan, prefilter=False)
        factor = 3631e9 * 10**(-.4 * frame["calibration"]["aperture_ab_zeropoint_at_pivot"])
        factor *= GRID_SCALE**2 * abs(np.linalg.det(inverse)) / frame["time_s"]
        _, fraction = aperture(image, *phot_positions[0], *(RADII / GRID_SCALE))
        entries.append((dict(frame["coadd_record"], target_aperture_fraction=fraction), image * factor))
    groups = {"all": entries}
    if width == 64:
        starts = np.asarray([r["mjd"] for r, _ in entries])
        boundary = int(np.argmax(np.diff(starts))) + 1
        if 3 <= boundary <= len(entries) - 3:
            groups.update(first=entries[:boundary], second=entries[boundary:])
    outputs = {}
    fig_input = None
    for name, members in groups.items():
        result, image, hits = coadd_epoch(DATE, members, phot_positions, GRID_SCALE)
        result["image_level_injection_recovery"] = (
            recovery(image, phot_positions[0], phot_positions[2], result, GRID_SCALE, fluxes=FLUX_GRID)
            if result["status"] == "measured" else None
        )
        outputs[name] = result
        if name == "all":
            fig_input = result, image, hits
    if all(outputs.get(name, {}).get("status") == "measured" for name in ("first", "second")):
        first, second = (outputs[name]["aperture"] for name in ("first", "second"))
        delta_controls = (np.asarray(second["control_points_njy"], dtype=float)
                          - np.asarray(first["control_points_njy"], dtype=float))
        outputs["second_minus_first"] = summarize(
            second["original_njy"] - first["original_njy"], delta_controls,
        )
    return outputs, fig_input


def figure(result, image, hits, positions_xy):
    if result["status"] != "measured":
        return
    fig = Figure(figsize=(10.7, 3.4), layout="constrained")
    axes = fig.subplots(1, 3)
    center = int(GRID_MID)
    cut = np.s_[center-45:center+46, center-45:center+46]
    ext = GRID_SCALE * np.array([-45.5,45.5,-45.5,45.5])
    a = image[cut]
    axes[0].imshow(a, origin="lower", extent=ext, cmap="gray_r", clim=np.nanpercentile(a, [7, 98]))
    count = axes[1].imshow(hits[cut], origin="lower", extent=ext, cmap="viridis", vmin=0)
    fig.colorbar(count, ax=axes[1], shrink=.73)
    flux = result["aperture"]
    axes[0].set_title(f"Observed WB #825\n{flux['signed_njy']/1000:+.2f} ± {flux['error_njy']/1000:.2f} µJy")
    axes[1].set_title("Contributing exposures")
    for ax in axes[:2]:
        ax.add_patch(Circle((0, 0), .6, fill=False, ec="#b52262", lw=1.15))
        ax.plot(*((positions_xy[1] - positions_xy[0]) * GRID_SCALE), "x", color="#19a89a", ms=5)
        ax.set(xlabel="East offset (arcsec)", ylabel="North offset (arcsec)")
    rec = result.get("image_level_injection_recovery")
    if rec:
        for name, profile in rec["models"].items():
            axes[2].plot([row["injected_total_njy"]/1000 for row in profile],
                         [row["control_recovered"]/row["control_trials"] for row in profile],
                         "o-", ms=3, label=name.capitalize())
        axes[2].axhline(.9, color=".55", linestyle="--", lw=.7)
        axes[2].legend(loc="lower right", frameon=False)
    axes[2].set(xlabel="Injected source (µJy)", ylabel="Recovered fraction",
                title="Simulated sensitivity", xscale="symlog", ylim=(-.05, 1.05))
    fig.suptitle("JADES 103607 position in calibrated 22 October 1998 NTT/SUSI2 images")
    save_figure(fig, FIGURES / TAG)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gzip", required=True)
    args = parser.parse_args()
    gpath, cpath = (OUT / f"{tag}.json" for tag in (GEOMETRY, CALIBRATION))
    geom, inventory, context = [json.loads(p.read_text(encoding="utf-8"))
                                for p in (gpath, cpath, NEIGHBOR_CONTEXT)]
    target = SkyCoord(*geom["position_icrs_deg"], unit="deg")
    center = SkyCoord(*geom["tangent_center_icrs_deg"], unit="deg")
    neighbor = SkyCoord(*context["neighbor_icrs_deg"], unit="deg")
    bias, flat, diagnostic = masters(inventory, args.gzip)
    stars, known = refs(inventory, center)
    star_xy = np.array([star["sky"] for star in stars])
    frames = []
    for row in geom["frames"]:
        chip = next((c for c in row["chips"] if c["chip"] == 2 and c["status"] == "inside active silicon"), None)
        if chip is None:
            continue
        raw, saturated, seconds = read_chip(row, args.gzip, "science")
        image = (raw - bias) / flat
        image[saturated] = np.nan
        frames.append(dict(id=row["metadata"]["dp_id"], time_s=seconds, image=image, metadata=row["metadata"],
                           chip=chip, stars=identify_references(image, seconds, chip, stars, star_xy)))
    accepted, photometric = solve_scales(frames)
    for frame in accepted:
        t = float(frame["metadata"]["mjd_obs"])
        frame["coadd_record"] = dict(
            id=frame["id"], mjd=t, utc=frame["id"][5:], time_s=frame["time_s"],
            calibration=frame["calibration"],
        )
    phot_positions = positions(target, neighbor, center, known)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        results = {}
        for width in (64, 128):
            outputs, plot_input = stack_frames(accepted, sky_positions(center, target), phot_positions, width)
            results[str(width)] = outputs
            if width == 64:
                figure(*plot_input, phot_positions)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        inputs={p.name:text_digest(p) for p in (gpath, cpath, NEIGHBOR_CONTEXT)},
        position_icrs_deg=geom["position_icrs_deg"], control_grid_xy=phot_positions[2].tolist(),
        grid_scale_arcsec=GRID_SCALE, detector_calibration=diagnostic, photometric_calibration=photometric,
        frame_summary=[dict(id=f["id"], stars=len(f["stars"]), calibration=f.get("calibration"))
                       for f in frames],
        sky_block_width_pixels=64, results_by_sky_block_width=results,
        historical_hlf_scene=hlf_scene(inventory, target),
        scope="WB #825 photometry uses a Pan-STARRS r-equivalent zero point at the adopted stellar color. "
        "Injection trials test average coadd signals and use the inferred seeing. The per-night stack "
        "leaves short flares unconstrained. Twilight flats and local PS1 residuals qualify the flux scale "
        "in the vignetted region. No dedicated dark or fringe subtraction was applied. "
        "The within-night difference shares the calibration inputs and omits PSF matching.",
    ))


if __name__ == "__main__":
    main()
