"""Measure calibrated historical FourStar Hs and Ks light at the JWST position."""

import json
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from download_jades_103607_zfourge import FOLDER, RELEASE, fetch_inputs, product_specifications
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.colors import AsinhNorm
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_isaac_ks import recovered_apertures
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import psf_integral, summarize
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_epoch_candidate import pixel_scale
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_zfourge_history"
CONTEXT = OUT / "module_b_001_muse_cube.json"
CATALOG_UNIT_NJY = 363.1
MEASUREMENT_RADII = (0.45, 0.96, 1.40)
CHECK_RADII = (0.60, 0.96, 1.40)
REFERENCE_RADII = (1.20, 1.85, 2.40)
INJECTION_NJY = (0, 35.9, 100, 200, 300, 400, 500, 700, 900, 1200, 1600, 2400, 3200)


def catalogue(path, target):
    data = pd.read_csv(path, sep="\t", comment="#").iloc[2:].apply(pd.to_numeric, errors="coerce")
    data = data.dropna(subset=["Seq", "RAJ2000", "DEJ2000"]).reset_index(drop=True)
    coords = SkyCoord(
        data.RAJ2000.to_numpy() * u.deg, data.DEJ2000.to_numpy() * u.deg, frame="fk5"
    ).icrs
    data["offset_arcsec"] = target.separation(coords).arcsec
    if len(data) < 100 or data.offset_arcsec.min() > 1:
        raise ValueError("The local catalogue query returned inadequate target coverage")
    return data, coords


def load_pixels(science, weight, target):
    with fits.open(science, memmap=False) as hdus:
        header = hdus[0].header
        world = WCS(header).celestial
        scale = pixel_scale(world)
        x, y = world.world_to_pixel(target)
        half = int(np.ceil(225 / scale))
        shape = hdus[0].shape
        x0, x1 = max(0, round(float(x)) - half), min(shape[1], round(float(x)) + half + 1)
        y0, y1 = max(0, round(float(y)) - half), min(shape[0], round(float(y)) + half + 1)
        view = np.s_[y0:y1, x0:x1]
        crop_wcs = world.slice(view)
        image = hdus[0].data[view].astype(np.float32, copy=True)
    with fits.open(weight, memmap=False) as hdus:
        if hdus[0].shape != shape:
            raise ValueError("FourStar science and weight array geometry differs")
        weight_wcs = WCS(hdus[0].header)
        grid_check = None
        if weight_wcs.has_celestial:
            xx = np.array([x0, x1 - 1, x0, x1 - 1, float(x)])
            yy = np.array([y0, y0, y1 - 1, y1 - 1, float(y)])
            grid_check = float(
                world.pixel_to_world(xx, yy).separation(
                    weight_wcs.celestial.pixel_to_world(xx, yy)
                ).arcsec.max()
            )
            if grid_check > 0.02:
                raise ValueError(f"FourStar science and weight WCS differ by {grid_check:.3f} arcsec")
        weights = hdus[0].data[view].astype(np.float32, copy=True)
    image[~np.isfinite(weights) | (weights <= 0)] = np.nan
    return image, weights, crop_wcs, scale, header, grid_check


def product_metadata(header, grid_check, scale):
    fields = ("FILTER", "SEEING", "EPOCH", "DATE", "NCOMBINE", "TEXPTIME", "BUNIT", "WCSREF")
    return dict(
        fits={name: header.get(name) for name in fields},
        pixel_scale_arcsec=scale,
        weight_grid_max_offset_arcsec=grid_check,
        weight_alignment="matching celestial WCS" if grid_check is not None else "paired pixel grid",
    )


def samples(image, positions, radii):
    return np.array([aperture(image, x, y, *radii)[0] for x, y in positions])


def reference_scale(image, wcs, scale, data, coords, band):
    flux = data["F" + band]
    error = data["e_F" + band]
    isolated = coords.match_to_catalog_sky(coords, nthneighbor=2)[1].arcsec >= 2.6
    use = (
        (data.Star == 1) & (data.Nghb == 0) & (data.SE == 0) & isolated
        & (data["w_F" + band] > 0.5) & (error > 0) & (flux / error >= 18)
        & (flux < 250)
    )
    selection = data.loc[use]
    positions = np.column_stack(wcs.world_to_pixel(coords[use.to_numpy()]))
    raw = samples(image, positions, np.asarray(REFERENCE_RADII) / scale)
    factors = flux[use].to_numpy() * CATALOG_UNIT_NJY / raw
    valid = (raw > 0) & np.isfinite(factors)
    factor = np.median(factors[valid])
    scatter = robust_sigma(factors[valid], 7)
    if not np.isfinite(scatter) or scatter / factor > 0.20:
        raise ValueError(f"{band} reference-star calibration is poorly constrained")
    return dict(
        njy_per_image_unit=float(factor),
        fractional_reference_scatter=float(scatter / factor),
        aperture_arcsec=list(REFERENCE_RADII),
        stars=[
            dict(zfourge_id=int(index), aperture_units=float(count), njy_per_unit=float(ratio))
            for index, count, ratio in zip(selection.Seq[valid], raw[valid], factors[valid])
        ],
    )


def control_positions(target, world, coords, weights, position):
    grid = np.arange(-20, 20.01, 1.6)
    east, north = np.meshgrid(grid, grid)
    keep = np.hypot(east, north) >= 3
    skies = target.spherical_offsets_by(east[keep] * u.arcsec, north[keep] * u.arcsec)
    keep = skies.match_to_catalog_sky(coords)[1].arcsec > 1.25
    xy = np.column_stack(world.world_to_pixel(skies[keep]))
    ix, iy = np.rint(xy).astype(int).T
    x, y = np.rint(position).astype(int)
    relative = weights[iy, ix] / weights[y, x]
    return xy[(relative > 0.80) & (relative < 1.20)]


def inject(image, positions, scale, header, statistic, radii):
    seeing = float(header["SEEING"])
    if not 0.2 <= seeing <= 1.5:
        raise ValueError("Unexpected FourStar survey seeing")
    threshold = statistic["center_njy"] + 5 * statistic["error_njy"]
    outputs = {}
    for profile in ("gaussian", "moffat"):
        injected = np.array([
            recovered_apertures(image, pos, seeing / scale, profile, radii, INJECTION_NJY)
            for pos in positions
        ])
        hit = injected >= threshold
        outputs[profile] = [
            dict(total_njy=flux, control_hits=int(hit[1:, i].sum()), control_trials=len(hit) - 1,
                 target_hit=bool(hit[0, i]))
            for i, flux in enumerate(INJECTION_NJY)
        ]
    return outputs


def pair_fit(image, origin, offset, scale, seeing, profile):
    x0, y0 = origin
    half = int(np.ceil(1.05 / scale))
    ix, iy = np.rint(origin).astype(int)
    y, x = np.mgrid[iy-half:iy+half+1, ix-half:ix+half+1]
    inside = np.hypot(x-x0, y-y0) * scale <= 1.05
    valid = inside & np.isfinite(image[y, x])
    if valid.sum() < 0.95 * inside.sum():
        return np.full(2, np.nan)
    x, y = x[valid], y[valid]
    first, second = (psf_integral(x, y, p, seeing / scale, profile)
                     for p in (origin, origin + offset))
    matrix = np.column_stack((first, second, np.ones(len(x)), (x-x0)*scale, (y-y0)*scale))
    coef, _, rank, _ = np.linalg.lstsq(matrix, image[y, x], rcond=None)
    return coef[:2] if rank == matrix.shape[1] else np.full(2, np.nan)


def deblend(image, positions, controls, scale, seeing):
    offset = positions[2] - positions[0]
    fits_by_model = {}
    for profile in ("gaussian", "moffat"):
        at_target = pair_fit(image, positions[0], offset, scale, seeing, profile)
        at_controls = np.array([
            pair_fit(image, xy, offset, scale, seeing, profile) for xy in controls
        ])
        row = {}
        for i, name in enumerate(("jwst", "zfourge_catalogue")):
            summary = summarize(at_target[i], at_controls[:, i])
            row[name] = {k: summary[k] for k in ("signed_njy", "error_njy", "controls")}
        fits_by_model[profile] = row
    return fits_by_model


def measure(band, archive, target, neighbour, data, coords):
    paths = [ROOT / archive[role]["path"] for role in ("sci", "wht")]
    image, weights, world, scale, hdr, grid_check = load_pixels(*paths, target)
    if hdr["FILTER"] != band:
        raise ValueError(f"FourStar science filter mismatch for {band}")
    calibration = reference_scale(image, world, scale, data, coords, band)
    image *= calibration["njy_per_image_unit"]
    nearest = int(data.offset_arcsec.idxmin())
    points = [np.asarray(world.world_to_pixel(sky)) for sky in (target, neighbour, coords[nearest])]
    controls = control_positions(target, world, coords, weights, points[0])
    radii = np.asarray(MEASUREMENT_RADII) / scale
    blanks = samples(image, controls, radii)
    controls = controls[np.isfinite(blanks)]
    names = ("jwst", "nearby_jades_galaxy", "zfourge_catalogue")
    measurements = {name: summarize(value, blanks)
                    for name, value in zip(names, samples(image, points, radii))}
    check_radii = np.asarray(CHECK_RADII) / scale
    aperture_check = summarize(samples(image, points[:1], check_radii)[0],
                               samples(image, controls, check_radii))
    if measurements["jwst"]["error_njy"] is None or measurements["jwst"]["error_njy"] <= 0:
        raise ValueError(f"{band} has inadequate blank-aperture coverage")
    trials = controls[np.linspace(0, len(controls) - 1, 48, dtype=int)]
    injections = inject(image, np.vstack([points[0], trials]), scale, hdr, measurements["jwst"], radii)
    offset_controls = controls + (points[2] - points[0])
    offset_sky = world.pixel_to_world(*offset_controls.T)
    deblend_controls = controls[offset_sky.match_to_catalog_sky(coords)[1].arcsec > 1.25]
    deblend_fits = deblend(image, points, deblend_controls, scale, float(hdr["SEEING"]))
    row = data.iloc[nearest]
    result = dict(
        band=band, archive=archive, mosaic=product_metadata(hdr, grid_check, scale),
        calibration=calibration, aperture_arcsec=list(MEASUREMENT_RADII), apertures=measurements,
        enlarged_target_aperture=dict(radii_arcsec=list(CHECK_RADII), statistic=aperture_check),
        forced_two_psf_fits=deblend_fits,
        nearest_catalogue=dict(
            id=int(row.Seq), offset_arcsec=float(row.offset_arcsec),
            total_njy=float(row["F" + band] * CATALOG_UNIT_NJY),
            error_njy=float(row["e_F" + band] * CATALOG_UNIT_NJY),
        ),
        injection=injections,
    )
    for summary in measurements.values():
        summary.pop("control_points_njy")
    return result, (image, points, scale)


def plot(results, frames):
    figure = Figure(figsize=(12.8, 6.1), layout="constrained")
    axes = figure.subplots(2, 3, gridspec_kw={"width_ratios": [1, 1.04, 1.27]})
    colors = ("#2dd4bf", "#fbbf24", "#f472b6")
    labels = ("JWST excess", "JADES 103483", "ZFOURGE CDFS 14409")
    for line, (result, (image, points, scale)) in enumerate(zip(results, frames)):
        ax, photometry, recovery = axes[line]
        x, y = points[0]
        half = int(4.0 / scale)
        ix, iy = round(x), round(y)
        stamp = image[iy-half:iy+half+1, ix-half:ix+half+1]
        extent = np.array([ix-half-x-.5, ix+half-x+.5, iy-half-y-.5, iy+half-y+.5]) * scale
        lo, hi = np.nanpercentile(stamp, [6, 99.3])
        ax.imshow(stamp, origin="lower", extent=extent, cmap="gray", interpolation="nearest",
                  norm=AsinhNorm(linear_width=(hi-lo)/12, vmin=lo, vmax=hi))
        for point, color, label in zip(points, colors, labels):
            dx, dy = (point - points[0]) * scale
            ax.add_patch(Circle((dx, dy), MEASUREMENT_RADII[0], fill=False, color=color, lw=1.35,
                                label=label))
        ax.set(title=f"Observed FourStar {result['band']}", xlabel="Pixel x offset (arcsec)",
               ylabel="Pixel y offset (arcsec)")
        if line == 0:
            ax.legend(loc="lower left", fontsize=7, framealpha=.88)
        photometry.axvline(0, lw=.85, color="#94a3b8")
        for yloc, (measurement, color) in enumerate(zip(result["apertures"].values(), colors)):
            photometry.errorbar(measurement["signed_njy"], yloc, xerr=measurement["error_njy"],
                                fmt="o", capsize=3, color=color, markeredgecolor="#334155")
        photometry.set(yticks=[0, 1, 2], yticklabels=["JWST", "103483", "14409"],
                       ylim=(2.65, -.65), xlim=(-150, 350), xlabel="Aperture flux (nJy)",
                       title="Fixed 0.45″ apertures")
        for model, rows in result["injection"].items():
            recovery.plot([r["total_njy"] for r in rows],
                          [r["control_hits"]/r["control_trials"] for r in rows],
                          ".-", label=model.capitalize())
        recovery.axvline(35.9, lw=1, ls=":", color="#475569", label="JWST F200W amplitude")
        recovery.axhline(.9, lw=1, ls="--", color="#94a3b8")
        recovery.set(
            title="Injected point-source recovery", ylabel="Recovery fraction",
            xlim=(0, 1600), ylim=(-.04, 1.05),
        )
        if line == 0:
            recovery.legend(loc="lower right", fontsize=7)
        if line == 1:
            recovery.set_xlabel("Injected point-source flux (nJy)")
    figure.suptitle("Historical FourStar mosaics at JADES 103607 · Biswajit Jana")
    return figure


def main():
    records = {Path(r["path"]).name: r for r in fetch_inputs() if "/zfourge/" in r["path"]}
    context = json.loads(CONTEXT.read_text(encoding="utf-8"))
    target, neighbour = [SkyCoord(*context[key], unit="deg")
                         for key in ("target_icrs_deg", "neighbor_icrs_deg")]
    reference = records["cdfs_local.tsv"]
    data, coords = catalogue(ROOT / reference["path"], target)
    bands = {}
    for band, role, name, _, _ in product_specifications():
        bands.setdefault(band, {})[role] = records[name]
    results, frames = zip(*(measure(band, archive, target, neighbour, data, coords)
                            for band, archive in bands.items()))
    path = FIGURES / f"{TAG}.png"
    save_figure(plot(results, frames), path)
    result = dict(
        executed_utc=utcnow(),
        scripts_sha256={p.name: text_digest(p) for p in (
            Path(__file__), ROOT / "scripts/download_jades_103607_zfourge.py",
        )},
        context_sha256=digest(CONTEXT),
        release=RELEASE, archive_folder=FOLDER, catalogue=reference,
        catalogue_rows=len(data), target_icrs_deg=context["target_icrs_deg"],
        neighbour_icrs_deg=context["neighbor_icrs_deg"],
        interpretation_limits=[
            "Historical stacks combine many exposures. EPOCH is the FITS reference epoch.",
            "Local aperture scatter describes same-mosaic measurements. Calibration scatter is separate.",
            "Native FourStar bands, epochs and aperture response differ from JWST F200W.",
        ],
        bands=results, figure=dict(path=path.relative_to(ROOT).as_posix(), sha256=digest(path)),
    )
    write_json(OUT / f"{TAG}.json", result)
    print(json.dumps([dict(band=r["band"], target={k: v for k, v in r["apertures"]["jwst"].items()
                                                  if k != "control_points_njy"})
                      for r in results], indent=2))


if __name__ == "__main__":
    main()
