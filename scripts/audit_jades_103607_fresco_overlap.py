"""Trace catalogued GOODS-S sources through the observed FRESCO Pa beta window."""

import json
from collections import defaultdict
from contextlib import ExitStack
from io import StringIO
from urllib.parse import urlencode

import asdf
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from download_jwst_cross_detector import API, OUT, ROOT
from matplotlib.figure import Figure
from measure_jades_103607_grism_host_lines import line_cutout
from measure_jades_103607_grism_recovery import (
    GEOMETRY,
    OBSERVATIONS,
    detector,
    equivalent_rate_conversion,
    gaussian_pixels,
    response_model,
)
from measure_jwst_epoch_candidate import verified_path
from measure_jwst_transient_grism_geometry import dispersed_trace, imaging_transform
from scipy.optimize import least_squares
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

STEM = "module_b_001_fresco_overlap"
CATALOGUE = "V/159/gskron"
RADIUS = 70
CONE_FILENAME = "metadata/jades103607_gskron_70arcsec.tsv"
DISPERSION_CONTROLS = (-24, -18, -12, -6, 6, 12, 18, 24)


def read_catalogue(cache, sky):
    columns = "NIRCamID,RA_ICRS,DE_ICRS,F444Wkron,e_F444Wkron,F444Wseg"
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(dict([
        ("-source", CATALOGUE), ("-c", f"{sky[0]:.9f} {sky[1]:.9f}"), ("-c.rs", RADIUS),
        ("-out", columns), ("-out.max", 5000),
    ]))
    path = cache.fetch(url, CONE_FILENAME, survey="JADES / VizieR", version="JADES DR2 v2.0",
                       kind="published_photometric_catalogue")
    data = path.read_text(encoding="utf-8")
    if f"#Name: {CATALOGUE}" not in data or "#Truncated" in data:
        raise ValueError("Unexpected JADES catalogue query response")
    table = pd.read_csv(StringIO(data), comment="#", sep="\t").apply(pd.to_numeric, errors="coerce")
    table = table.dropna(subset=["RA_ICRS", "DE_ICRS"])
    coords = SkyCoord(table.RA_ICRS.to_numpy(), table.DE_ICRS.to_numpy(), unit="deg")
    if not len(coords) or np.max(coords.separation(SkyCoord(*sky, unit="deg")).arcsec) > RADIUS + .05:
        raise ValueError("JADES rows do not match the intended search cone")
    return table, coords, dict(url=url, path=path.relative_to(ROOT).as_posix(), sha256=digest(path), rows=len(table))


def band_profile(stamp, x, y):
    xx = np.arange(stamp.shape[1]) + round(x) - 13 - x
    yy = np.arange(stamp.shape[0]) + round(y) - 10 - y
    group_profiles = []
    for mask in (xx <= -6, xx >= 6):
        values = np.nanmedian(stamp[:, mask], axis=1) * 1000
        good = np.isfinite(values) & (abs(yy) <= 6.5)

        def model(coefficients):
            amplitude, centre, sigma, base, slope = coefficients
            return amplitude * gaussian_pixels(yy, centre, sigma) + base + slope * yy

        result = least_squares(lambda p: (model(p) - values)[good], [120, 2.5, 1.1, 0, 0],
                               bounds=([0, .5, .5, -np.inf, -np.inf], [np.inf, 5.5, 3, np.inf, np.inf]),
                               loss="soft_l1", f_scale=8)
        if not result.success or good.sum() < 8:
            raise ValueError("Observed ridge fit failed")
        group_profiles.append(dict(centre_offset_pix=float(result.x[1]), sigma_pix=float(result.x[2]),
                                   integrated_mdn_s_per_col=float(result.x[0]), yy_pix=yy.tolist(),
                                   profile_mdn_s=[float(v) if np.isfinite(v) else None for v in values],
                                   fit_mdn_s=model(result.x).tolist()))
    return dict(lower_detector_x=group_profiles[0], higher_detector_x=group_profiles[1])


def trace_sources(geometry, frame, table, coords, target_xy, model):
    tx, ty = target_xy
    sci = fits.Header.fromfile(verified_path(frame["rate_model_headers"][1]))
    _, area, wave_ref, response = model
    candidates = []
    with ExitStack() as stack:
        references = {key: stack.enter_context(asdf.open(verified_path(geometry["calibrations"][name])))
                      for key, name in frame["calibration_names"].items()}
        (offset,) = [r for r in references["R_FILOFF"]["filters"] if (r["filter"], r["pupil"]) == ("F444W", "GRISMR")]
        transform = imaging_transform(sci, references["R_DISTOR"]["model"], offset)
        x0, y0 = transform.inverse(coords.ra.deg, coords.dec.deg)
        select = np.flatnonzero(np.isfinite(x0 + y0) & (abs(y0 - ty) < 35))
        for i in select:
            x, y, wave = dispersed_trace(references["R_SPCWCS"], 1, x0[i], y0[i], sci["VELOSYS"])
            if x[0] > x[-1]:
                x, y, wave = x[::-1], y[::-1], wave[::-1]
            if not x[0] <= tx <= x[-1]:
                continue
            dy = float(np.interp(tx, x, y) - ty)
            wl = float(np.interp(tx, x, wave))
            factor = np.interp(wl, wave_ref, response, left=np.nan, right=np.nan)
            if abs(dy) > 8 or not np.isfinite(factor) or factor <= 0:
                continue
            width_aa = abs(np.diff(np.interp([tx - .5, tx + .5], x, wave))[0]) * 1e4
            source = table.iloc[i]
            f = source.F444Wkron
            continuum = f * 1e-9 * width_aa / (1e6 * area * factor) * 1000 if np.isfinite(f) else None
            candidates.append(dict(catalogue_row=int(i), icrs_deg=[coords[i].ra.deg, coords[i].dec.deg],
                                   f444w_kron_njy=float(f) if np.isfinite(f) else None, cross_offset_pix=dy,
                                   crossing_wavelength_um=wl, flat_fnu_mdn_s_per_col=continuum))
    return candidates


def summarise(rows):
    crossers = defaultdict(list)
    for row in rows:
        ridge = np.mean([r["centre_offset_pix"] for r in row["observed_ridge"].values()])
        for source in row["projected_sources"]:
            crossers[source["catalogue_row"]].append(dict(
                file=row["file"], ridge_distance_pix=source["cross_offset_pix"] - ridge, **source,
            ))
    out = []
    for source, entries in crossers.items():
        delta = np.array([r["ridge_distance_pix"] for r in entries])
        rates = [e["flat_fnu_mdn_s_per_col"] for e in entries if e["flat_fnu_mdn_s_per_col"] is not None]
        out.append(dict(catalogue_row=source, coordinate_icrs_deg=entries[0]["icrs_deg"],
                        f444w_kron_njy=entries[0]["f444w_kron_njy"], crossing_frames=len(entries),
                        within_one_pixel_frames=int(np.sum(abs(delta) <= 1)),
                        median_offset_from_ridge_pix=float(np.median(delta)),
                        median_abs_offset_from_ridge_pix=float(np.median(abs(delta))),
                        median_flat_fnu_mdn_s_per_col=float(np.median(rates)) if rates else None,
                        exposures=entries))
    return sorted(out, key=lambda r: (-r["within_one_pixel_frames"], r["median_abs_offset_from_ridge_pix"]))


def identify_source(cache, position):
    ra, dec = position
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode({
        "-source": "V/159/gssample", "-c": f"{ra:.9f} {dec:.9f}", "-c.rs": 3,
        "-out": "NIRCamID,RA_ICRS,DE_ICRS,zphot,rhF444W", "-out.max": 100,
    })
    path = cache.fetch(url, f"metadata/{STEM}_identity.tsv", survey="JADES / VizieR",
                       version="JADES DR2 v2.0", kind="published_photometric_catalogue")
    txt = path.read_text(encoding="utf-8")
    if "#Name: V/159/gssample" not in txt or "#Truncated" in txt:
        raise ValueError("Unexpected source identity response")
    table = pd.read_csv(StringIO(txt), sep="\t", comment="#").apply(pd.to_numeric, errors="coerce")
    table = table.dropna(subset=["NIRCamID", "RA_ICRS", "DE_ICRS"])
    sky = SkyCoord(ra, dec, unit="deg")
    sep = sky.separation(SkyCoord(table.RA_ICRS.to_numpy(), table.DE_ICRS.to_numpy(), unit="deg")).arcsec
    (found,) = list(table.loc[sep < .03].itertuples(index=False))
    return dict(jades_nircam_id=int(found.NIRCamID), photo_z=float(found.zphot) if np.isfinite(found.zphot) else None,
                receipt=dict(url=url, path=path.relative_to(ROOT).as_posix(), sha256=digest(path)))


def source_image(cache, position):
    ra, dec = position
    url = API + "/thumb?" + urlencode(dict(ra=f"{ra:.9f}", dec=f"{dec:.9f}", size=5,
                                            filters="f444w-clear", all_filters=False, output="fits_weight"))
    path = cache.fetch(url, f"cross_detector/{STEM}_source_f444w.fits", survey="DAWN JWST Archive",
                       version="public NIRCam mosaic cutout", kind="observed_image_cutout")
    with fits.open(path) as f:
        image = f[0].data.copy()
        wcs = WCS(f[0].header).celestial
    centre = SkyCoord(ra, dec, unit="deg")
    return (image, wcs, centre), dict(url=url, path=path.relative_to(ROOT).as_posix(), sha256=digest(path))


def line_comparison(science, start, xy, ridge, predicted_centre, factor):
    tx, ty = xy
    cols = np.arange(round(tx) - 32, round(tx) + 33)
    rows = np.arange(round(ty) - 7, round(ty) + 8)
    data = science[np.ix_(rows - start, cols)]
    xx, yy = np.meshgrid(cols - tx, rows - ty)
    good = np.isfinite(data)
    x, y = xx[good], yy[good]
    background = [np.ones_like(x), x / 32, y / 7]
    target = gaussian_pixels(y, 0, 1.)
    width = np.mean([r["sigma_pix"] for r in ridge.values()])
    empirical = np.mean([r["centre_offset_pix"] for r in ridge.values()])
    models = {}
    for label, centre in (("projected", predicted_centre), ("measured", empirical)):
        c = gaussian_pixels(y, centre, width)
        continuum = [*background, target, target * x / 32, c, c * x / 32, c * (x / 32)**2]
        line_values, correlations = [], []
        for dx in (0, *DISPERSION_CONTROLS):
            line = gaussian_pixels(x, dx, 1.15)
            design = np.column_stack((target * line, c * line, *continuum))
            coeffs, _, rank, _ = np.linalg.lstsq(design, data[good], rcond=None)
            if rank != design.shape[1]:
                raise ValueError("Target and contaminant line fitting is underdetermined")
            cov = np.linalg.inv(design.T @ design)
            line_values.append(float(coeffs[0] * factor))
            correlations.append(float(cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])))
        models[label] = dict(ridge_centre_pix=float(centre), ridge_sigma_pix=float(width),
                             fitted_fluxes_e18=line_values, covariance_correlation=correlations)
    return models


def combined_lines(rows):
    results = {}
    groups = sorted({row["group"] for row in rows})
    for name in ("projected", "measured"):
        by_group = {g: np.mean([r["line_fit"][name]["fitted_fluxes_e18"] for r in rows if r["group"] == g], axis=0)
                    for g in groups}
        all_flux = np.mean(list(by_group.values()), axis=0)
        med = np.median(all_flux[1:])
        mad = 1.4826 * np.median(abs(all_flux[1:] - med))
        results[name] = dict(signed_e18=float(all_flux[0] - med), dispersion_control_mad_e18=float(mad),
                             combined_apertures_e18=all_flux.tolist(),
                             group_fluxes_e18={g: v.tolist() for g, v in by_group.items()})
    return results


def render(rows, sources, stamps, identity_record, cutout):
    fig = Figure(figsize=(13.6, 4.9), layout="constrained")
    ax, profiles = fig.add_subplot(131), fig.add_subplot(132)
    observed = np.nanmedian(stamps, axis=0) * 1000
    limit = np.nanpercentile(abs(observed), 97)
    rendered = ax.imshow(observed, origin="lower", aspect="auto", extent=(-13.5, 13.5, -10.5, 10.5),
                         cmap="RdBu_r", vmin=-limit, vmax=limit)
    ax.axhline(0, ls=":", lw=1.4, color="black", label="Expected transient trace")
    y = np.median([r["centre_offset_pix"] for row in rows for r in row["observed_ridge"].values()])
    ax.axhline(y, ls="--", lw=1.2, color="#4b122d", label="Measured ridge")
    ax.set(xlabel="Dispersion offset (detector pixels)", ylabel="Cross-dispersion offset (detector pixels)",
           title="Observed FRESCO detector residual")
    ax.legend(loc="lower left", fontsize=8)
    fig.colorbar(rendered, ax=ax, label="mDN/s", shrink=.8)
    for row in rows:
        observed_profile = row["observed_ridge"]["lower_detector_x"]
        profiles.plot(observed_profile["yy_pix"], observed_profile["profile_mdn_s"], color=".45", alpha=.28)
    for i, source in enumerate(sources[:3], 1):
        x = np.median([r["cross_offset_pix"] for r in source["exposures"]])
        name = f"JADES {identity_record['jades_nircam_id']}" if i == 1 else f"Catalogue row {source['catalogue_row']}"
        profiles.axvline(x, color=f"C{i}", lw=1.5, ls="--", label=name)
    profiles.set(xlim=(-6, 8), xlabel="Cross-dispersion offset (detector pixels)", ylabel="mDN/s per pixel",
                 title="Measured sidebands and projected source traces")
    profiles.legend(loc="upper left", fontsize=8)
    image, wcs, centre = cutout
    im = fig.add_subplot(133, projection=wcs)
    lo, hi = np.nanpercentile(image, [15, 99.5])
    im.imshow(image, origin="lower", cmap="gray_r", vmin=lo, vmax=hi)
    im.plot(*wcs.world_to_pixel(centre), marker="+", color="tab:orange", ms=12, mew=1.8)
    im.coords[0].set_axislabel("Right ascension (ICRS)")
    im.coords[1].set_axislabel("Declination (ICRS)")
    im.set_title(f"Observed F444W · JADES {identity_record['jades_nircam_id']}")
    save_figure(fig, FIGURES / STEM)


def main():
    geometry = json.loads(GEOMETRY.read_text(encoding="utf-8"))
    prior = json.loads(OBSERVATIONS.read_text(encoding="utf-8"))
    if text_digest(GEOMETRY) != prior["geometry_sha256"]:
        raise ValueError("Detector stripes and wavelength geometry disagree")
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    table, coords, catalogue = read_catalogue(cache, geometry["coordinates_icrs_deg"]["transient"])
    frames = {r["file"]: r for r in geometry["exposures"]}
    rows, stamps, pixel_data, photom = [], [], [], {}
    for row in prior["exposures"]:
        if row["filter"] != "F444W":
            continue
        frame = frames[row["file"]]
        target_xy = frame["positions"]["transient"]["conditional_lines"]["2.47"]["Pa beta"]["xy_pix"]
        model = response_model(frame, cache, photom)
        science, start = detector(row, prior["calibration_flats"][row["flat"]])
        _, stamp = line_cutout(science, *target_xy, 0, start)
        if stamp is None:
            raise ValueError("Previously qualified FRESCO aperture could not be reproduced")
        nearby = trace_sources(geometry, frame, table, coords, target_xy, model)
        ridge = band_profile(stamp, *target_xy)
        rows.append(dict(file=row["file"], group=row["group"], target_xy_pix=target_xy,
                         observed_ridge=ridge, projected_sources=nearby))
        stamps.append(stamp)
        flux_factor = equivalent_rate_conversion(
            frame["positions"]["transient"]["conditional_lines"]["2.47"]["Pa beta"]["wavelength_um"], model,
        )
        pixel_data.append((science, start, flux_factor))
        print(row["file"], len(nearby), [round(r["centre_offset_pix"], 2) for r in ridge.values()], flush=True)
    candidates = summarise(rows)
    if not candidates:
        raise ValueError("No photometric traces cross the comparison window")
    best = candidates[0]
    identity = identify_source(cache, best["coordinate_icrs_deg"])
    cutout, mosaic = source_image(cache, best["coordinate_icrs_deg"])
    for row, (science, start, flux_factor) in zip(rows, pixel_data, strict=True):
        (crossing,) = [r for r in row["projected_sources"] if r["catalogue_row"] == best["catalogue_row"]]
        row["line_fit"] = line_comparison(science, start, row["target_xy_pix"],
                                          row["observed_ridge"], crossing["cross_offset_pix"], flux_factor)
    lines = combined_lines(rows)
    render(rows, candidates, stamps, identity, cutout)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), geometry_sha256=text_digest(GEOMETRY),
        detector_apertures_sha256=text_digest(OBSERVATIONS), catalogue=catalogue, exposure_results=rows,
        candidates=candidates, strongest_geometric_match=identity, direct_image=mosaic,
        source_to_target_arcsec=float(cutout[2].separation(SkyCoord(*geometry["coordinates_icrs_deg"]["transient"],
                                                                  unit="deg")).arcsec),
        deblended_pa_beta=lines, dispersion_control_offsets_pix=DISPERSION_CONTROLS,
        photom_references=photom, search_radius_arcsec=RADIUS, trial_redshift=2.47,
        scope="First-order positions for detected, catalogued GOODS-S sources. Flux predictions assume "
        "a flat Fnu spectrum and catalogue Kron flux. Ridge fits use apertures at least six pixels "
        "away in dispersion from the line centre. Multiple traces, morphology and undiscovered "
        "sources can contribute to the observed band.",
    ))


if __name__ == "__main__":
    main()
