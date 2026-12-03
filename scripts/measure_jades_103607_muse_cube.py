"""Extract the historical MUSE-Wide spectrum at the exact JWST position."""

import json
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from audit_jades_103607_optical_host import LINES, MUSE, REDSHIFT_GRID, air, line_fit
from bs4 import BeautifulSoup
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from scipy.special import ndtr
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.spectroscopy import pixel_edges
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_muse_cube"
FIELD = "candels-cdfs-26"
SOURCE = OUT / "module_b_001_native_november_fade.json"
CONTEXT = OUT / "module_b_001_followup_20261126.json"
OPTICAL = OUT / "module_b_001_optical_host.json"
SIZE = (8, 10)
FIT_RADIUS_ARCSEC = 3.
MIN_PROFILE_FRACTION = .82
MIN_SPAXEL_EXPOSURES = 3
WIDTHS = (1.25, 2.10)
PHOTOMETRIC_Z = (2.2459, 2.263, 2.47, 2.4858)
# The highest formal single-complex response in the first 2017 ESO scan.
FOLLOW_UP_TRIAL_Z = 2.244
CONTROL_OFFSETS_ARCSEC = (
    (-5, -4), (0, -5), (5, -4), (-5, 0), (5, 0), (-5, 4), (0, 5), (5, 4),
    (-2.8, -6.5), (2.8, -6.5), (-2.8, 6.5), (2.8, 6.5),
)
NEIGHBOR_LINES = {"Ly alpha": (1215.6701,), "N V": (1238.821, 1242.804)}
OXYGEN_A_BAND_A = (7590, 7710)
OI_SKY_A = 5577.34
OI_MASK_RADIUS_A = 3.
FLUX_SCALE = 1e-20
STORAGE_MIB = 38_000


def load_products(cache, point):
    url = MUSE + "/cutout/api/datacubes/?" + urlencode(dict(
        RA=point.ra.deg, DEC=point.dec.deg, A=SIZE[0], B=SIZE[1], L0=4750, L1=9350,
    ))
    path = cache.fetch(
        url, "musewide/jades103607_dr1_candels_cdfs26_cube.fits",
        survey="MUSE-Wide", version="DR1 AIP cutout", kind="public_integral_field_cube_cutout",
    )
    quality_url = f"{MUSE}/dr1/{FIELD}/quality_control/"
    quality = cache.fetch(
        quality_url, f"musewide/{FIELD}_quality_control.html",
        survey="MUSE-Wide", version="DR1", kind="published_psf_and_observing_log",
    )
    page = BeautifulSoup(quality.read_bytes(), "html.parser")
    tables = [[list(tr.stripped_strings) for tr in t.find_all("tr")] for t in page.find_all("table")]
    options = [dict(rows) for rows in tables if rows and all(len(row) == 2 for row in rows)]
    (psf,) = [row for row in options if {"p0", "p1"} <= row.keys()]
    return path, psf, dict(cube=receipt(path, url), quality_control=receipt(quality, quality_url))


def profile(x, y, x0, y0, sigma):
    """Pixel-integrated circular Gaussian with unit total flux."""
    size = sigma[:, None]
    px = ndtr((x+.5-x0)/size)-ndtr((x-.5-x0)/size)
    py = ndtr((y+.5-y0)/size)-ndtr((y-.5-y0)/size)
    return px*py


def extract(data, variance, count, centres, sigmas, radius, minimum_exposures=MIN_SPAXEL_EXPOSURES):
    """Fit signed component amplitudes and a tilted background in each observed plane."""
    yy, xx = np.indices(data.shape[1:])
    x0, y0 = centres[0]
    fit = np.hypot(xx-x0, yy-y0) <= radius
    x, y = xx[fit], yy[fit]
    planes = data[:, fit]
    errors = variance[:, fit]
    good = np.isfinite(planes) & np.isfinite(errors) & (errors > 0)
    if count is not None:
        good &= count[:, fit] >= minimum_exposures
    w = np.divide(1., errors, out=np.zeros_like(errors), where=good)
    psf = [profile(x, y, cx, cy, sigmas) for cx, cy in centres]
    support = np.stack([(p*good).sum(axis=1) for p in psf], axis=1)
    ok = (support >= MIN_PROFILE_FRACTION).all(axis=1) & (good.sum(axis=1) >= 30)
    constant = np.broadcast_to(np.ones(len(x)), planes.shape)
    xgrad = np.broadcast_to((x-x0)/radius, planes.shape)
    ygrad = np.broadcast_to((y-y0)/radius, planes.shape)
    design = np.stack([*psf, constant, xgrad, ygrad], axis=2)[ok]
    weighted = design*w[ok, :, None]
    values = np.where(good[ok], planes[ok], 0.)
    normal = weighted.swapaxes(1, 2) @ design
    rhs = (weighted.swapaxes(1, 2) @ values[:, :, None])[:, :, 0]
    inverse = np.linalg.inv(normal)
    amplitudes = (inverse @ rhs[..., None])[:, :len(centres), 0]
    std = np.sqrt(inverse.diagonal(axis1=1, axis2=2)[:, :len(centres)])
    flux = np.full((len(planes), len(centres)), np.nan)
    error = np.full_like(flux, np.nan)
    flux[ok], error[ok] = amplitudes, std
    correlation = np.full(len(planes), np.nan)
    if len(centres) == 2:
        correlation[ok] = inverse[:, 0, 1]/(std[:, 0]*std[:, 1])
    return flux.T, error.T, support, correlation


def fit_lines(wave, edges, flux, error, z, lines=LINES, width=WIDTHS[0]):
    return {name: line_fit(wave, edges, flux, error, wavelengths, z, width)
            for name, wavelengths in lines.items()}


def screen(wave, edges, spectrum):
    rows = []
    for z in REDSHIFT_GRID:
        fits = fit_lines(wave, edges, *spectrum, z)
        ranked = sorted(
            ((name, value["signed_snr"]) for name, value in fits.items() if value is not None),
            key=lambda entry: -entry[1],
        )
        rows.append(dict(z=float(z), first=ranked[0] if ranked else None,
                         second=ranked[1] if len(ranked) >= 2 else None))
    return dict(rows=rows, hits=[r for r in rows if r["second"] and r["first"][1] >= 5 and r["second"][1] >= 3.5])


def summarize_line(wave, edges, spectrum, controls, rest, z, width):
    fitted = line_fit(wave, edges, *spectrum, rest, z, width)
    if fitted is None:
        return None
    control_fits = [line_fit(wave, edges, *spec, rest, z, width) for spec in controls]
    control_z = np.array([f["signed_snr"] for f in control_fits if f is not None])
    if len(control_z) >= 6:
        multiplier = max(1., float(1.4826*np.median(abs(control_z-np.median(control_z)))))
    else:
        multiplier = None
    err = fitted["error_native_integral"]
    flux = fitted["flux_native_integral"]
    sigma = err*multiplier if multiplier is not None else None
    components = air(np.array(rest)*(1+z))
    return dict(
        components_air_a=components.tolist(), signed_flux_1e20=flux, formal_sigma_1e20=err,
        adopted_sigma_1e20=sigma, signed_score=flux/sigma if sigma is not None else None,
        nominal_depth_5sigma_1e20=5*sigma if sigma is not None else None,
        nominal_upper_5sigma_1e20=max(0., flux)+5*sigma if sigma is not None else None,
        off_position_scores=control_z.tolist(),
        inside_oxygen_a_band=bool(np.any((components >= OXYGEN_A_BAND_A[0]) & (components <= OXYGEN_A_BAND_A[1]))),
    )


def line_map(wave, data, center):
    src = abs(wave-center) <= 4.
    bg = (abs(wave-center) >= 16.) & (abs(wave-center) <= 23.)
    # Keep a wavelength-local view of observed pixels, after subtracting the sideband mean.
    return np.mean(data[src], axis=0)-np.mean(data[bg], axis=0)


def ciii_without_airglow(wave, edges, spectrum, controls, redshift):
    keep = abs(wave-OI_SKY_A) > OI_MASK_RADIUS_A

    def mask(spec):
        flux, error = spec
        return np.where(keep, flux, np.nan), error

    return summarize_line(wave, edges, mask(spectrum), [mask(c) for c in controls],
                          LINES["C III]"], redshift, WIDTHS[0])


def render(sky, positions, scale, white, data, wave, spectra, screens, prior):
    fig = Figure(figsize=(10.6, 7.5), layout="constrained")
    ax_image, ax_line, ax_spec, ax_grid = fig.subplots(2, 2).flat
    tx, ty = positions[0]
    ny, nx = white.shape
    extent = (np.array([-.5, nx-.5, -.5, ny-.5])-np.array([tx, tx, ty, ty]))*scale
    centre = float(air(np.mean(LINES["C III]"])*(1+prior)))
    lo, hi = np.nanpercentile(white, [14, 95])
    ax_image.imshow(white, extent=extent, origin="lower", cmap="gray_r", vmin=lo, vmax=hi)
    cut = line_map(wave, data, centre)
    vmax = np.nanpercentile(abs(cut), 92)
    im = ax_line.imshow(cut, extent=extent, origin="lower", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    fig.colorbar(im, ax=ax_line, label="Residual flux density per spaxel", shrink=.75)
    for ax in (ax_image, ax_line):
        ax.plot(0, 0, "+", color="#ac284f", ms=7)
        ax.plot(*((np.array(positions[1])-positions[0])*scale), "x", color="#087c6d", ms=6)
        ax.set(xlim=(-5, 5), ylim=(-5, 5), xlabel="Cube x offset (arcsec)", ylabel="Cube y offset (arcsec)")
    ax_image.set_title("Observed 2015 white-light image")
    ax_line.set_title(f"Observed residual near {centre:.1f} Å")
    use = abs(wave-centre) <= 25
    for j, name in enumerate(("target_joint", "neighbor_joint")):
        flux, error = spectra[name]
        ax_spec.errorbar(wave[use], (flux/error)[use], yerr=np.ones(use.sum()), fmt=["o", "s"][j],
                         ms=2.4, lw=.55, color=["#ac284f", "#087c6d"][j], alpha=.65,
                         label=["JWST position", "JADES 103483"][j])
    ax_spec.axhline(0, lw=.6, color=".5")
    ax_spec.axvline(OI_SKY_A, color="#7c7760", ls=":", lw=.85, label="[O I] airglow")
    for wavelength in air(np.asarray(LINES["C III]"])*(1+prior)):
        ax_spec.axvline(wavelength, color="#a72248", alpha=.55, lw=.7)
    ax_spec.set(title=f"Prior C III] candidate at z = {prior:.3f}", xlabel="Air wavelength (Å)",
                ylabel="Flux density / formal error")
    ax_spec.legend(frameon=False, fontsize=7, loc="lower right")
    rows = screens["target_joint"]["rows"]
    for key, color, label in (("first", "#236e88", "Strongest"), ("second", "#a45e40", "Second strongest")):
        ax_grid.plot([r["z"] for r in rows], [r[key][1] if r[key] else np.nan for r in rows],
                     color=color, lw=.75, label=label)
    ax_grid.axhline(5., color=".5", ls=":", lw=.65)
    ax_grid.axhline(3.5, color=".5", ls=":", lw=.65)
    ax_grid.set(xlabel="Trial redshift", ylabel="Formal line S/N", title="Exact-position line search with neighbour fit")
    ax_grid.legend(frameon=False, fontsize=8)
    fig.suptitle(f"VLT/MUSE archival spectrum near JADES 103607 · {sky.ra.deg:.5f}°, {sky.dec.deg:.5f}°", fontsize=12)
    save_figure(fig, FIGURES / TAG)


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    point = SkyCoord(*position, unit="deg")
    matches = json.loads(CONTEXT.read_text(encoding="utf-8"))["spectroscopic_catalogues"]
    nearby = matches["DAWN NIRSpec"]["closest"]
    (neighbor_match,) = [r for r in nearby if r["srcid"] == 103483 and r["grating"] == "G235M_F170LP"]
    neighbor = SkyCoord(neighbor_match["ra"], neighbor_match["dec"], unit="deg")
    optical = json.loads(OPTICAL.read_text(encoding="utf-8"))
    cat = optical["catalogues"]["muse_photometric"]["nearby_rows"][0]
    legacy = SkyCoord(cat["RAJ2000"], cat["DEJ2000"], unit="deg")
    prior = max(optical["screen_rows"], key=lambda r: r["max_snr"] or -np.inf)["z"]
    cache = DownloadCache(ROOT, STORAGE_MIB*1024**2)
    path, psf, products = load_products(cache, point)
    with fits.open(path) as h:
        hdr, science = h[0].header, h["DATA_DCBGC"]
        spec = science.header
        if hdr["OBJECT"] != FIELD or spec["CTYPE3"] != "AWAV" or spec["BUNIT"] != "10**(-20)*erg/s/cm**2/Angstrom":
            raise ValueError("Unexpected MUSE cube identity, wavelength convention or unit")
        if h["EFF_STAT"].header["BUNIT"] != "(10**(-20)*erg/s/cm**2/Angstrom)**2":
            raise ValueError("Unexpected MUSE effective variance units")
        wave = spec["CRVAL3"] + (np.arange(spec["NAXIS3"])+1-spec["CRPIX3"])*spec["CD3_3"]
        edges = pixel_edges(wave)
        frame = WCS(spec).celestial
        scale = float(np.mean(proj_plane_pixel_scales(frame))*3600.)
        positions = [list(map(float, frame.world_to_pixel(q))) for q in (point, neighbor, legacy)]
        dx, dy = np.asarray(CONTROL_OFFSETS_ARCSEC).T
        sky_controls = point.spherical_offsets_by(dx*u.arcsec, dy*u.arcsec)
        xy_controls = np.array(frame.world_to_pixel(sky_controls)).T
        widths = (float(psf["p0"]) + float(psf["p1"])*(wave-7050.))/scale/2.354820045
        cube = (science.data, h["EFF_STAT"].data, h["EXP"].data)
        radius = FIT_RADIUS_ARCSEC/scale
        single, e_single, _, _ = extract(*cube, positions[:1], widths, radius)
        flux, err, support, corr = extract(*cube, positions[:2], widths, radius)
        if not np.isfinite(corr).any():
            raise ValueError("The two-position extraction has no supported spectral planes")
        hst, e_hst, _, _ = extract(*cube, positions[2:], widths, radius)
        spectra = dict(target_single=(single[0], e_single[0]), target_joint=(flux[0], err[0]),
                       neighbor_joint=(flux[1], err[1]), catalog_position=(hst[0], e_hst[0]))
        controls = {key: [] for key in spectra}
        separation = np.asarray(positions[1])-positions[0]
        for pos in xy_controls:
            f, e, _, _ = extract(*cube, [pos, pos+separation], widths, radius)
            f1, e1, _, _ = extract(*cube, [pos], widths, radius)
            for key, fs, es in (("target_joint", f[0], e[0]), ("neighbor_joint", f[1], e[1]),
                                ("target_single", f1[0], e1[0]), ("catalog_position", f1[0], e1[0])):
                controls[key].append((fs, es))
        screens = {name: screen(wave, edges, spectra[name]) for name in ("target_single", "target_joint", "catalog_position")}
        fixed = {}
        for name, z, lines in (
            *((f"target_at_{z}", z, LINES) for z in (*PHOTOMETRIC_Z, FOLLOW_UP_TRIAL_Z, prior)),
            ("neighbor_nirspec", float(neighbor_match["z"]), NEIGHBOR_LINES),
        ):
            keys = ("neighbor_joint", "target_joint") if name == "neighbor_nirspec" else spectra
            fixed[name] = dict(z=z, fits={
                key: {
                    line: [summarize_line(wave, edges, spectra[key], controls[key], rest, z, width)
                           for width in WIDTHS]
                    for line, rest in lines.items()
                }
                for key in keys
            })
        mask_check = {
            key: ciii_without_airglow(wave,edges,spectra[key],controls[key],prior)
            for key in spectra
        }
        render(point, positions, scale, h["white"].data, cube[0], wave, spectra, screens, prior)
        tx, ty = map(round, positions[0])
        finite_ = np.isfinite(corr)
        survey = dict(
            first_exposure_utc=hdr["DATE-OBS"], instrument=hdr["INSTRUME"], field=FIELD,
            first_raw_exposure_id=hdr["ARCFILE"].removesuffix(".fits"),
            individual_exposure_seconds=hdr["EXPTIME"], cube_shape=list(science.shape),
            wavelength_air_range_a=[float(wave[0]), float(wave[-1])], wavelength_step_a=float(spec["CD3_3"]),
            scale_arcsec=scale, target_exposure_count_distribution={
                int(v): int(n) for v,n in zip(*np.unique(cube[2][:,ty,tx], return_counts=True), strict=True)
            },
            psf_gaussian_coefficients=psf,
        )
    print("formal screen hits", {name: len(d["hits"]) for name, d in screens.items()}, flush=True)
    print("joint fit amplitudes median correlation", float(np.nanmedian(corr)), flush=True)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        input_sha256={p.name:text_digest(p) for p in (SOURCE, CONTEXT, OPTICAL)}, archive=products,
        survey=survey, target_icrs_deg=position, neighbor_icrs_deg=[neighbor.ra.deg,neighbor.dec.deg],
        legacy_extraction_icrs_deg=[legacy.ra.deg,legacy.dec.deg], position_xy_pixels=positions,
        neighbor_separation_arcsec=float(point.separation(neighbor).arcsec),
        legacy_separation_arcsec=float(point.separation(legacy).arcsec),
        control_offsets_arcsec=CONTROL_OFFSETS_ARCSEC, fit_radius_arcsec=FIT_RADIUS_ARCSEC,
        minimum_exposures_per_spaxel=MIN_SPAXEL_EXPOSURES,
        flux_unit_erg_cm2_s=FLUX_SCALE, line_sigma_a=WIDTHS, wavelength_fit_minimum_effective_flux_fraction=MIN_PROFILE_FRACTION,
        joint_model=dict(fitted_wavelengths=int(finite_.sum()), median_amplitude_correlation=float(np.nanmedian(corr)),
                         median_formal_error_multiplier=float(np.nanmedian(err[0]/e_single[0])),
                         minimum_retained_profile_fraction=float(np.min(support[finite_]))),
        prior_tdose_candidate_z=prior, data_selected_2017_trial_z=FOLLOW_UP_TRIAL_Z,
        ciii_airglow_mask_radius_angstrom=OI_MASK_RADIUS_A, ciii_airglow_masked_fits=mask_check,
        fixed_lines=fixed, redshift_screen=screens,
        scope="Historical optical point-source-equivalent line constraints. All layers use the released "
        "four-exposure cube and Gaussian spatial model. Local control scatter can inflate formal line "
        "errors. The narrow-line screen has no global false-alarm calibration or a correction for telluric "
        "absorption. A host peak offset by less than the MUSE PSF remains spatially unresolved.",
    ))


if __name__ == "__main__":
    main()
