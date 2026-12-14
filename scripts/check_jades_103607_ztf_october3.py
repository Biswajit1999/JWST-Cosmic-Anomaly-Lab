"""Compare the weak 3 October optical excess with ZTF, HST and simultaneous TESS pixels."""

import json
from datetime import datetime

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from audit_jades_103607_hst_scene import hst_images
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.dates import DateFormatter, MinuteLocator
from matplotlib.figure import Figure
from measure_jades_103607_tess_history import (
    color_limit,
    fit_frames,
    prf_design,
    read_cutout,
    solve,
)
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

STEM = "module_b_001_ztf_october3_checks"
ZTF = OUT / "module_b_001_ztf_october.json"
TESS = OUT / "module_b_001_tess_inventory.json"
HST = OUT / "module_b_001_hst_optical_scene.json"
DAY = "2026-10-03"


def ztf_contrast(rows):
    by_filter = {}
    for band in ("zg", "zr", "zi"):
        selected = [r for r in rows if r["filtercode"] == band]
        (target,) = [r for r in selected if r["start_utc"].startswith(DAY)]
        reference = [r for r in selected if r is not target]
        common = sorted(set.intersection(*(set(map(tuple, r["accepted_control_offsets_arcsec"])) for r in selected)))
        if len(common) < 30 or len(reference) < 2:
            raise ValueError("Too few ZTF reference images or common controls")
        positions = []
        for row in selected:
            wcs = WCS(fits.getheader(ROOT / row["science"]["path"])).celestial
            dx, dy = np.asarray(common).T / row["pixel_scale_arcsec"]
            x, y = row["x_y_pixels"]
            positions.append(wcs.pixel_to_world(x + dx, y + dy))
        drift = max(float(np.max(positions[0].separation(p).arcsec)) for p in positions)
        if drift > .2:
            raise ValueError("ZTF control positions drift between reference visits")
        profiles = {}
        for profile in ("gaussian", "moffat"):
            target_phot = target["photometry"][profile]
            prior = [r["photometry"][profile] for r in reference]
            weights = 1 / np.array([v["local_mad_ujy"] for v in prior])**2
            baseline = np.average([v["signed_ujy"] for v in prior], weights=weights)
            control_rows = []
            for row in [target, *reference]:
                p = row["photometry"][profile]
                lookup = dict(zip(map(tuple, row["accepted_control_offsets_arcsec"]), p["control_fluxes_ujy"], strict=True))
                control_rows.append(np.array([lookup[v] for v in common]) - p["control_median_ujy"])
            controls = control_rows[0] - np.average(control_rows[1:], weights=weights, axis=0)
            med = np.median(controls)
            mad = 1.4826 * np.median(abs(controls - med))
            direct = target_phot["signed_ujy"]
            err = max(mad, np.hypot(target_phot["local_mad_ujy"], 1 / np.sqrt(weights.sum())))
            profiles[profile] = dict(oct3_signed_ujy=direct, other_nights_mean_ujy=float(baseline),
                                     signed_difference_ujy=float(direct - baseline - med), scatter_ujy=float(err),
                                     local_control_mad_ujy=float(mad), control_differences_ujy=controls.tolist())
        by_filter[band] = dict(oct3_id=target["expid"], reference_ids=[r["expid"] for r in reference],
                               common_controls=len(common), largest_control_drift_arcsec=drift, profiles=profiles)
    return by_filter


def hst_reference(scene, target):
    im, wcs, meta = hst_images(scene["products"]["hst"])["F606W"]
    x, y = map(float, wcs.world_to_pixel(target))
    yy, xx = np.indices(im.shape, dtype=float)
    r = np.hypot(xx - x, yy - y) * meta["pixel_scale_arcsec"]
    sky = np.nanmedian(im[(r > 3.1) & (r < 3.8)])
    fits_out = {}
    for radius in (1., 2., 3.):
        on = r <= radius
        fraction = float(np.isfinite(im[on]).mean())
        if fraction < .99:
            raise ValueError("Historical HST aperture has insufficient valid pixels")
        fits_out[str(radius)] = dict(radius_arcsec=radius, integrated_ujy=float(np.nansum(im[on] - sky) / 1000),
                                    coverage_fraction=fraction)
    sources = [dict(id=v["hlf_id"], separation_arcsec=v["gaia_corrected_separation_arcsec"],
                    f606w_ujy=v["flux_njy"]["F606W"] / 1000 if v["flux_njy"]["F606W"] is not None else None,
                    f814w_ujy=v["flux_njy"]["F814W"] / 1000 if v["flux_njy"]["F814W"] is not None else None)
               for v in scene["catalogue_sources"] if v["gaia_corrected_separation_arcsec"] < 3.]
    return dict(f606w_apertures=fits_out, hlf_sources_within_3_arcsec=sources, products=scene["products"],
                f606w_exposure_members=meta["hst_exposure_members"]), (im - sky, x, y, meta["pixel_scale_arcsec"])


def weighted_average(v, errors, selected):
    weights = 1 / errors[selected]**2
    norm = np.sum(weights, axis=0)
    return np.sum(v[selected] * weights, axis=0) / norm, 1 / np.sqrt(norm)


def tess_checks(cache, product, target, ztf):
    header, _, _, xy, t, counts, errors = read_cutout(product, target)
    models, _, inputs = prf_design(cache, product, header, xy, counts.shape[1:])
    cadence = float(header["TIMEDEL"] * 86400)
    start = min(row["start_utc"] for row in ztf)
    stop = max(row["end_utc"] for row in ztf)
    lo, hi = Time([start, stop], scale="utc").mjd
    in_window = (t >= lo) & (t < hi)
    mid = Time([r["mid_utc"] for r in ztf], scale="utc").mjd
    close = np.argmin(abs(t[:, None] - mid), axis=0)
    overlaps = []
    for row in ztf:
        a, b = Time([row["start_utc"], row["end_utc"]], scale="utc").mjd
        seconds = np.maximum(0, np.minimum(t + cadence / 172800, b) - np.maximum(t - cadence / 172800, a)) * 86400
        overlaps.append(dict(ztf_filter=row["filtercode"], ztf_start_utc=row["start_utc"],
                             cadence_midpoint_utc=Time(t[seconds > 0], format="mjd", scale="utc").isot.tolist(),
                             nominal_cadence_overlap_seconds=float(seconds.sum())))
    comparisons, resid = {}, None
    for label, col in (("spatial_background", False), ("column_background", True)):
        v, e, by_day, checked = fit_frames(t, counts, errors, models, column_adjustment=col)
        value, formal = weighted_average(v, e, in_window)
        samples = []
        for day in np.unique(t.astype(int)):
            delta = day - int(lo)
            select = (t >= lo + delta) & (t < hi + delta)
            if delta and int(select.sum()) >= int(.85 * in_window.sum()):
                samples.append(weighted_average(v, e, select)[0])
        if len(samples) < 15:
            raise ValueError("Too few other sector days for the TESS window comparison")
        control = np.asarray(samples)
        med = np.median(control, axis=0)
        scatter = np.maximum(formal, 1.4826 * np.median(abs(control - med), axis=0))
        required = 5 * scatter[1:] - (control[:, 1:] - med[1:])
        recovery = float(np.quantile(required * scatter[0] / scatter[1:], .9, method="higher"))
        comparisons[label] = dict(signed_tess_e_s=float(value[0] - med[0]), formal_error_e_s=float(formal[0]),
                                  empirical_scatter_e_s=float(scatter[0]), comparison_days=len(samples),
                                  model_linearity_check_e_s=checked, target_and_control_e_s=value.tolist(),
                                  reference_medians_e_s=med.tolist(), target_and_control_scatter_e_s=scatter.tolist(),
                                  reference_windows_e_s=control.tolist(), recovery90_e_s=recovery,
                                  approximate_recovery90_tess_mag=color_limit(recovery),
                                  closest_tess_cadence_target_e_s=v[close, 0].tolist(),
                                  closest_tess_cadence_formal_errors_e_s=e[close, 0].tolist())
        if col:
            reference, design, _ = by_day[int(lo)]
            raw = counts[in_window] - reference
            coefficient, _ = solve(design, raw, errors[in_window])
            nuisance = coefficient[:, len(models):] @ design[:, len(models):].T
            resid = np.mean(raw - nuisance.reshape(raw.shape), axis=0)
    return dict(sector=108, cutout=product["cutout"], prfs=inputs, all_good_cadences=len(t),
                cadence_seconds=cadence, window_start_utc=start, window_end_utc=stop,
                window_cadences=int(in_window.sum()), overlaps=overlaps, comparisons=comparisons), (resid, xy)


def plot(hst, tess, ztf):
    fig = Figure(figsize=(12.1, 4.5), layout="constrained")
    ax, residual_ax, phot_ax = fig.subplots(1, 3, gridspec_kw={"width_ratios": (1, 1, 1.3)})
    image, x, y, scale = hst
    extent = tuple(np.array([-.5 - x, image.shape[1] - .5 - x, -.5 - y, image.shape[0] - .5 - y]) * scale)
    ax.imshow(image, origin="lower", extent=extent, cmap="gray_r",
              vmin=np.nanpercentile(image, 10), vmax=np.nanpercentile(image, 99.6))
    ax.scatter(0, 0, s=55, marker="+", color="#b60169")
    ax.set(title="Archival Hubble F606W", xlabel="Detector x offset (arcsec)", ylabel="Detector y offset (arcsec)",
           xlim=(-3.1, 3.1), ylim=(-3.1, 3.1))
    residual, xy = tess
    scale = np.nanpercentile(abs(residual), 99)
    im = residual_ax.imshow(residual, origin="lower", cmap="RdBu_r", vmin=-scale, vmax=scale)
    residual_ax.scatter(*xy, s=70, marker="+", color="black")
    residual_ax.set(title="TESS residual across the 2 h window", xlabel="Cutout column", ylabel="Cutout row")
    fig.colorbar(im, ax=residual_ax, shrink=.75, label="Electrons/s/pixel")
    for band, color in (("zg", "#247153"), ("zr", "#a03739"), ("zi", "#713ea5")):
        rows = [r for r in ztf if r["filtercode"] == band]
        p = [r["photometry"]["moffat"] for r in rows]
        times = [datetime.fromisoformat(r["mid_utc"]) for r in rows]
        phot_ax.errorbar(times, [v["signed_ujy"] for v in p], [v["local_mad_ujy"] for v in p],
                         fmt="o", ms=5, capsize=3, color=color, label=band[-1])
    phot_ax.axhline(0, color=".5", lw=.7)
    phot_ax.xaxis.set_major_locator(MinuteLocator(byminute=(0, 30)))
    phot_ax.xaxis.set_major_formatter(DateFormatter("%H:%M"))
    phot_ax.set(title="ZTF optical measurements · 3 October", xlabel="UTC", ylabel="Signed flux (µJy)")
    phot_ax.legend(fontsize=8)
    save_figure(fig, FIGURES / STEM)


def main():
    ztf, tess, hst = [json.loads(p.read_text(encoding="utf-8")) for p in (ZTF, TESS, HST)]
    target = SkyCoord(*ztf["position_icrs_deg"], unit="deg")
    rows = ztf["measurements"]
    oct3 = [r for r in rows if r["start_utc"].startswith(DAY)]
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    baseline = ztf_contrast(rows)
    astro, hst_image = hst_reference(hst, target)
    t108 = next(p for p in tess["tesscut_products"] if p["sector"] == 108)
    opt, tess_image = tess_checks(cache, t108, target, oct3)
    plot(hst_image, tess_image, oct3)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        input_records_sha256={p.name: text_digest(p) for p in (ZTF, TESS, HST)},
        position_icrs_deg=[target.ra.deg, target.dec.deg], ztf_same_band_reference=baseline,
        historical_hst=astro, contemporaneous_tess=opt,
        scope="TESS cadence footprints are broader than the optical apertures, with dissimilar passbands. "
        "TESS recovery assumes constant extra light for the spanned window. "
        "Historical Hubble pixels and the other 2026 ZTF nights test the local scene and persistent light.",
    ))


if __name__ == "__main__":
    main()
