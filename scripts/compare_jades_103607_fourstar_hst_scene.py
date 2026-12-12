"""Test HST F160W galaxy morphology against the historical FourStar Hs scene."""

import json
from io import BytesIO
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_hst_history import GRID, SCALE, aperture, positions
from measure_jades_103607_vlt_nir import psf_integral, summarize
from measure_jades_103607_zfourge import catalogue, control_positions, load_pixels
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import gaussian_filter, map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_fourstar_hst_scene"
FOURSTAR = OUT / "module_b_001_zfourge_history.json"
HUBBLE = OUT / "module_b_001_hst_f160w_history.json"
HST_PSF_FWHM = 0.18
CENTER = len(GRID) // 2


def read_candels(rows, target):
    east, north = np.meshgrid(GRID * SCALE, GRID * SCALE)
    sky = target.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    frames = []
    for row in rows:
        arrays = {}
        for role in ("drz", "wht"):
            receipts = [r for r in row["ranges"] if r["url"].endswith(f"_{role}.fits")]
            raw = verified_path(next(r for r in receipts if r["first_byte"] == 0))
            with BytesIO(raw.read_bytes()) as reader:
                header = fits.Header.fromfile(reader)
                data_start = reader.tell()
            stripe = max(receipts, key=lambda r: r["last_byte"] - r["first_byte"])
            width = header["NAXIS1"]
            y0, remainder = divmod(stripe["first_byte"] - data_start, 4 * width)
            nrows, tail = divmod(stripe["last_byte"] - stripe["first_byte"] + 1, 4 * width)
            if remainder or tail or y0 < 0 or header["BITPIX"] != -32:
                raise ValueError("Unexpected CANDELS cached FITS stripe")
            pixels = np.memmap(verified_path(stripe), dtype=">f4", mode="r", shape=(nrows, width))
            x, y = positions(header, sky)
            arrays[role] = map_coordinates(pixels, [y-y0, x], order=1, prefilter=False)
        frame = np.where(arrays["wht"] > 0, arrays["drz"], np.nan)
        frame *= row["calibration_njy_per_electron_second"]
        if not np.isclose(aperture(frame, CENTER, CENTER), row["raw_aperture_njy"], atol=0.01):
            raise ValueError(f"Cached CANDELS stripe failed the original photometry check: {row['epoch']}")
        annulus = (np.hypot(east, north) > 2.8) & (np.hypot(east, north) < 3.8)
        frames.append(frame - np.nanmedian(frame[annulus]))
    return np.array(frames), np.hypot(east, north)


def hst_projection(template, east, north, fwhm, shift):
    smooth_sigma = np.sqrt(fwhm**2 - HST_PSF_FWHM**2) / (2.35482 * SCALE)
    smooth = gaussian_filter(template, smooth_sigma)
    dx, dy = shift
    return map_coordinates(smooth, [CENTER + (north-dy)/SCALE, CENTER + (east-dx)/SCALE],
                           order=1, prefilter=False)


def astrometric_check(scene, image, east, north, seeing):
    """Fit translation from the off-target HST scene with scale and sky free."""
    radius = np.hypot(east, north)
    use = (radius >= 1.85) & (radius <= 3.45) & np.isfinite(image)
    signal = image[use]
    plane = np.column_stack((np.ones(use.sum()), east[use], north[use]))
    positions = np.arange(-0.30, 0.301, 0.05)
    trials = []
    for dx in positions:
        for dy in positions:
            projected = hst_projection(scene, east[use], north[use], seeing, (dx, dy))
            design = np.column_stack((projected, plane))
            coefficients = np.linalg.lstsq(design, signal, rcond=None)[0]
            residual = signal - design @ coefficients
            # Hs and F160W have different source colours. Reduce leverage of large residuals.
            width = 1.4826 * np.median(abs(residual - np.median(residual)))
            score = np.mean(np.minimum(residual**2, (3*width)**2))
            if coefficients[0] > 0:
                trials.append((float(score), float(dx), float(dy)))
    if not trials:
        raise ValueError("Off-target HST and FourStar registration yielded no positive scale")
    best, dx, dy = min(trials)
    return dict(east_arcsec=dx, north_arcsec=dy, objective_njy2=best, pixels=int(use.sum()),
                at_grid_edge=max(abs(dx),abs(dy)) >= .299)


def alternative_fit(image, ground_xy, design, targets, x, y):
    baseline = ground_xy - np.rint(ground_xy)
    ix, iy = np.rint(ground_xy).astype(int)
    values = image[y, x]
    use = np.all(np.isfinite(design), axis=1) & np.isfinite(values)
    design = design[use]
    values = values[use]
    if len(values) < 50 or np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError("The target fit has incomplete coverage or a singular template")
    xe, ye = x[use]-ix, y[use]-iy
    nearest = np.rint(targets - baseline).astype(int)
    controls = np.array([image[cy+ye, cx+xe] for cx, cy in nearest])
    controls = controls[np.isfinite(controls).all(axis=1)]
    basis = np.linalg.pinv(design)
    observed = basis @ values
    point_summary = summarize(observed[-1], controls @ basis[-1])
    host_only = design[:, :-1] @ np.linalg.lstsq(design[:, :-1], values, rcond=None)[0]
    with_point = design @ observed
    # The excess amplitude is sensitive to how much of the PSF is parallel to the host.
    parallel = np.linalg.lstsq(design[:, :-1], design[:, -1], rcond=None)[0]
    independent = design[:, -1] - design[:, :-1] @ parallel
    return (
        dict(
            host_scale=float(observed[0]), additional_point_njy=point_summary["signed_njy"],
            additional_point_error_njy=point_summary["error_njy"], controls=point_summary["controls"],
            orthogonal_psf_fraction=float(np.linalg.norm(independent) / np.linalg.norm(design[:, -1])),
            residual_rms_host_only_njy_per_pixel=float(np.sqrt(np.mean((values-host_only)**2))),
            residual_rms_host_and_point_njy_per_pixel=float(np.sqrt(np.mean((values-with_point)**2))),
        ),
        host_only, values-host_only, use,
    )


def plot(scene, ground, extent, results, host, residual):
    figure = Figure(figsize=(11.9, 6.6), layout="constrained")
    axes = figure.subplots(2, 3)
    radius = int(1.8 / SCALE)
    pixel = (radius+.5) * SCALE
    core = scene[CENTER-radius:CENTER+radius+1, CENTER-radius:CENTER+radius+1]
    cap = np.nanpercentile(abs(core), 99.7)
    axes[0,0].imshow(core[:, ::-1], origin="lower", extent=[pixel,-pixel,-pixel,pixel], cmap="magma",
                     vmin=-cap/4, vmax=cap)
    axes[0,0].set_title("Observed HST F160W stack")
    hs_cap = np.nanpercentile(abs(ground), 99.0)
    for ax, image, title in zip((axes[0,1],axes[1,0],axes[1,1]), (ground,host,residual),
                               ("Observed FourStar Hs", "Fitted HST morphology", "Hs − fitted scene")):
        ax.imshow(image, origin="lower", extent=extent, cmap="RdBu_r", vmin=-hs_cap, vmax=hs_cap)
        ax.set_title(title)
    for ax in axes[:,:2].flat:
        ax.add_patch(Circle((0,0), 0.18, fill=False, lw=1.2, color="#10b981"))
        ax.set(xlabel="East offset (arcsec)", ylabel="North offset (arcsec)")
        ax.set(xlim=(1.8,-1.8), ylim=(-1.8,1.8))
    for n, name in enumerate(("full", "split")):
        ax = axes[n,2]
        use = [r for r in results if (r["stack"] == "all") == (name == "full")]
        for i, row in enumerate(use):
            ax.errorbar(row["additional_point_njy"], i, xerr=row["additional_point_error_njy"],
                        fmt="o", ms=4, color="#0369a1", capsize=3)
        ax.axvline(0, color="#94a3b8", lw=.9)
        ax.set(yticks=range(len(use)), yticklabels=[r["label"] for r in use],
               xlabel="Extra point-source flux (nJy)", title="All epochs" if n == 0 else "Split epochs")
    figure.suptitle("JADES 103607 · HST morphology test on the historical FourStar Hs image")
    return figure


def main():
    hst = json.loads(HUBBLE.read_text(encoding="utf-8"))
    ground = json.loads(FOURSTAR.read_text(encoding="utf-8"))
    target = SkyCoord(*ground["target_icrs_deg"], unit="deg")
    covering = [row for row in hst["coverage"] if row["center_weight"] > 0]
    frames, h_radius = read_candels(covering, target)
    scenes = {key: np.nanmean(frames[idx], axis=0)
              for key, idx in (("all", slice(None)), ("A", slice(0,None,2)), ("B", slice(1,None,2)))}
    if any(not np.all(np.isfinite(scene[h_radius < 3.9])) for scene in scenes.values()):
        raise ValueError("Incomplete HST scene coverage")
    scenes = {k: np.nan_to_num(v) for k, v in scenes.items()}
    hs = next(b for b in ground["bands"] if b["band"] == "Hs")
    image, weights, world, scale, header, _ = load_pixels(
        *(verified_path(hs["archive"][role]) for role in ("sci","wht")), target
    )
    image *= hs["calibration"]["njy_per_image_unit"]
    seeing = float(header["SEEING"])
    origin = np.asarray(world.world_to_pixel(target))
    ix, iy = np.rint(origin).astype(int)
    half = int(np.ceil(3.6/scale))
    yy, xx = np.mgrid[iy-half:iy+half+1, ix-half:ix+half+1]
    e, n = target.spherical_offsets_to(world.pixel_to_world(xx, yy))
    east, north = e.arcsec, n.arcsec
    dx, dy = east[half, half], north[half, half]
    ext = [dx+(half+.5)*scale, dx-(half+.5)*scale,
           dy-(half+.5)*scale, dy+(half+.5)*scale]
    ground_stamp = image[yy,xx]
    registration = astrometric_check(scenes["all"], ground_stamp, east, north, seeing)
    shift = (registration["east_arcsec"], registration["north_arcsec"])
    _, coordinates = catalogue(verified_path(ground["catalogue"]), target)
    controls = control_positions(target, world, coordinates, weights, origin)
    rows, models = [], None
    cases = [
        ("all", seeing, shift, 1.15, "Local alignment"),
        ("all", seeing, (0,0), 1.15, "Header alignment"),
        ("all", seeing-0.06, shift, 1.15, "Narrower PSF"),
        ("all", seeing+0.06, shift, 1.15, "Broader PSF"),
        ("all", seeing, shift, .93, "Smaller fit region"),
        ("A", seeing, shift, 1.15, "Split A"),
        ("B", seeing, shift, 1.15, "Split B"),
    ]
    for index, (name, width, alignment, radius, label) in enumerate(cases):
        select = np.hypot(east,north) <= radius
        x, y = xx[select], yy[select]
        # Taper the target template to avoid projecting the rest of the field into its scale.
        window = np.clip((1.10-h_radius)/.30, 0, 1)
        template = hst_projection(scenes[name]*window, east[select], north[select], width, alignment)
        template *= (scale / SCALE)**2
        point = psf_integral(x, y, origin, width/scale, "gaussian")
        design = np.column_stack((template, np.ones(len(x)), east[select], north[select], point))
        row, baseline, residual, use = alternative_fit(image, origin, design, controls, x, y)
        rows.append(dict(label=label, stack=name, fwhm_arcsec=width, shift_arcsec=list(alignment),
                         radius_arcsec=radius, **row))
        if index == 0:
            fitted = np.full(ground_stamp.shape, np.nan)
            leftover = fitted.copy()
            fitted[y[use]-yy.min(), x[use]-xx.min()] = baseline
            leftover[y[use]-yy.min(), x[use]-xx.min()] = residual
            models = fitted, leftover
    figure_path = FIGURES / f"{TAG}.png"
    save_figure(plot(scenes["all"], ground_stamp, ext, rows, *models), figure_path)
    result = dict(
        executed_utc=utcnow(), script_sha256=text_digest(Path(__file__)),
        target_icrs_deg=ground["target_icrs_deg"],
        input_receipts={p.name: digest(p) for p in (FOURSTAR,HUBBLE)},
        hst_epochs=[r["epoch"] for r in covering], hst_psf_assumed_fwhm_arcsec=HST_PSF_FWHM,
        registration=registration, fixed_morphology_tests=rows,
        limits="HST F160W is a model for the shape of Hs light, with independent normalization. "
               "This is a static scene comparison across passbands and overlapping historical periods.",
        figure=dict(path=figure_path.relative_to(ROOT).as_posix(), sha256=digest(figure_path)),
    )
    write_json(OUT / f"{TAG}.json", result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
