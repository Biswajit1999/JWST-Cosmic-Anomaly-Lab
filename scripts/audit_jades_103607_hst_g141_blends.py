"""Project nearby sources and measure point-line recovery in the 2011 G141 detector images."""

import csv
import json
from urllib.parse import urlencode

import numpy as np
from astropy.coordinates import SkyCoord
from audit_jades_103607_hst_scene import HLF, VIZIER
from download_jades_103607_hst_g141 import Request, download
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from measure_jades_103607_hst_g141 import (
    CONTROL_OFFSETS,
    INPUT,
    LINE_REST_A,
    PROFILE_SIGMA_PIX,
    SCENE,
    aperture,
    configuration,
    trace,
    wcs_and_data,
)
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates
from scipy.special import ndtr
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_g141_blends"
LEGACY = OUT / "module_b_001_legacy_spectra.json"
RADIUS_ARCSEC = 35
MIN_F140W_NJY = 50
Z = 2.244
LINE_NAMES = ("[O II] blend", "[Ne III]", "[O III] 5007")
RATES = (0., .25, .5, .75, 1., 1.25, 1.5, 2., 2.5, 3., 4., 5.)
INJECTED_PROFILES = {"compact": PROFILE_SIGMA_PIX, "broader": (1.35, 1.15)}
ANCHORS = ("grism_header", "direct_header")


def archive_scene(cache, centre):
    fields = ("Seq", "RAGdeg", "DEGdeg", "F125W", "F140W", "F160W", "e_F140W", "Flag", "Use1")
    params = {"-source": HLF, "-c": f"{centre.ra.deg} {centre.dec.deg}", "-c.rs": RADIUS_ARCSEC, "-out.max": 1200,
              "-sort": "_r", "-out": ",".join(fields)}
    url = VIZIER + "?" + urlencode(params)
    query = Request("hlf", url, f"metadata/{TAG}_hlf.tsv", "registered_optical_neighbour_catalogue")
    product = download(cache, [query])["hlf"]
    body = verified_path(product).read_text(encoding="utf-8-sig")
    rows = [line for line in body.splitlines() if line.strip() and not line.startswith("#")]
    units = dict(zip(rows[0].split("\t"), rows[1].split("\t"), strict=True))
    if (f"#Name: {HLF}" not in body or not 3 < len(rows) < 1203
            or any(units[key] != "0.3631uJy" for key in fields[3:7])):
        raise ValueError("Unexpected HLF catalogue schema or truncated response")
    sources = {}
    for row in csv.DictReader([rows[0], *rows[3:]], delimiter="\t"):
        if not all(row[k].strip() for k in ("RAGdeg", "DEGdeg", "F140W")):
            continue
        value = float(row["F140W"])*363.1
        position = SkyCoord(float(row["RAGdeg"]), float(row["DEGdeg"]), unit="deg")
        sources[int(row["Seq"])] = dict(
            position=position, f140w_njy=value, separation_arcsec=float(centre.separation(position).arcsec),
            catalogue_flag=int(row["Flag"]), use_flag=int(row["Use1"]),
        )
    return product, sources, len(rows)-3


def matching_pixel(conf, source_xy, x):
    # The WFC3 beam-A dispersion is linear in path length for this calibration.
    basis, _ = trace(conf, source_xy, np.array([11000., 16850.]))
    wave = 11000. + (x-basis[0, 0])*(16850.-11000.)/(basis[0, 1]-basis[0, 0])
    xy, _ = trace(conf, source_xy, wave)
    return xy, wave


def matches(sources, legacy):
    rows = []
    for name, id_ in (("clear", "id"), ("morris_2015", "catalogue_fields"), ("balestra_2010", "catalogue_fields")):
        for item in legacy[name]["rows"]:
            offset = sources.separation(SkyCoord(*item["position_deg"], unit="deg")).arcsec
            if offset <= .5:
                rows.append(dict(catalogue=name, identification=item[id_], separation_arcsec=float(offset),
                                 z_median=item.get("z_median")))
    return sorted(rows, key=lambda row: row["separation_arcsec"])


def lam_sample(conf, exposure, anchor, target, wave):
    wcs, _ = exposure[anchor]
    xy, _ = trace(conf, wcs.world_to_pixel(target), wave)
    return xy


def line_profiles(science, y0, point, sigma):
    x = np.arange(science.shape[1])-point[0]
    y = np.arange(len(science))+y0-point[1]
    sx, sy = sigma
    px = ndtr((x+.5)/sx)-ndtr((x-.5)/sx)
    py = ndtr((y+.5)/sy)-ndtr((y-.5)/sy)
    return np.multiply.outer(py, px)


def injected(pixels, at, sigma):
    science, err, dq, y0 = pixels
    return science + line_profiles(science, y0, at, sigma), err, dq, y0


def response_at(pixels, extract_at, inject_at, sigma, dqmask):
    original = aperture(pixels, extract_at, dqmask)
    result = aperture(injected(pixels, inject_at, sigma), extract_at, dqmask)
    return original, result-original


def describe_recovery(baselines, slopes, starts, target_offsets):
    valid = np.isfinite(baselines).all(axis=0) & np.isfinite(slopes).all(axis=0)
    baseline, gain = baselines[:, valid].mean(axis=0), slopes[:, valid].mean(axis=0)
    if len(baseline) < 10:
        return None
    background = float(np.median(baseline))
    scatter = float(robust_sigma(baseline, 10))
    if not np.isfinite(scatter) or scatter <= 0:
        raise ValueError("No usable empirical line scatter")
    threshold = 5*scatter
    results = [
        dict(injected_rate_e_per_s=a, recovered=int(np.count_nonzero(baseline+a*gain-background >= threshold)),
             trials=len(baseline), median_measured_gain=float(np.median(gain)))
        for a in RATES
    ]
    return dict(
        controls=len(baseline), control_offsets_pix=np.asarray(CONTROL_OFFSETS)[valid].tolist(),
        observed_control_scatter_e_per_s=scatter, observed_threshold_e_per_s=threshold, trial_rates=results,
        first_tested_rate_for_90pct_recovery_e_per_s=next((r["injected_rate_e_per_s"] for r in results
                                                         if r["recovered"]/r["trials"] >= .9), None),
        exact_position_observed_rate_e_per_s=float(np.mean(starts)-background) if np.all(np.isfinite(starts)) else None,
        exact_position_injection_gain=float(np.mean(target_offsets)) if np.all(np.isfinite(target_offsets)) else None,
    )


def recovery(conf, exposures, target, wave, anchor, inject_anchor, sigma, dqmask):
    baseline, slopes, target_rate, target_gain = [], [], [], []
    for exposure in exposures:
        pixels = exposure[anchor][1]
        extract_xy = lam_sample(conf, exposure, anchor, target, wave)
        inject_xy = lam_sample(conf, exposure, inject_anchor, target, wave)
        observed, gain = response_at(pixels, extract_xy, inject_xy, sigma, dqmask)
        target_rate.append(observed)
        target_gain.append(gain)
        result = np.asarray([
            response_at(pixels, extract_xy+offset, inject_xy+offset, sigma, dqmask)
            for offset in CONTROL_OFFSETS
        ])
        baseline.append(result[:, 0])
        slopes.append(result[:, 1])
    return describe_recovery(np.asarray(baseline), np.asarray(slopes), target_rate, target_gain)


def scene_overlap(sources, conf, exposures, target, obs_wave, dqmask, legacy):
    rows = []
    for id_, raw in sources.items():
        if raw["f140w_njy"] < MIN_F140W_NJY:
            continue
        sky = raw["position"]
        check = {}
        for anchor in ANCHORS:
            values = []
            for exposure in exposures:
                wcs, pixels = exposure[anchor]
                target_xy = lam_sample(conf, exposure, anchor, target, obs_wave)
                source_xy, wave = matching_pixel(conf, wcs.world_to_pixel(sky), target_xy[0])
                dy = float(source_xy[1]-target_xy[1])
                if not (11000 <= wave <= 16850 and abs(dy) <= 4.0):
                    continue
                _, leak = response_at(pixels, target_xy, source_xy, PROFILE_SIGMA_PIX, dqmask)
                values.append(dict(covering_exposure=exposure["root"], neighbour_wavelength_a=float(wave),
                                   trace_offset_rows=dy, point_line_leak_e_per_s=float(leak) if np.isfinite(leak) else None))
            check[anchor] = values
        if any(check.values()):
            rows.append(dict(
                hlf_id=id_, **{k: v for k, v in raw.items() if k != "position"},
                position_icrs_deg=[sky.ra.deg, sky.dec.deg], offsets=check, possible_catalogue_matches=matches(sky, legacy),
            ))
    return sorted(rows, key=lambda row: -row["f140w_njy"])


def neighbour_line_checks(sources, conf, exposures, target, dqmask, legacy):
    rows = []
    for hlf_id, clear_id, line in ((90135, 21199, "[O III] 5007"), (90214, 21147, "[O II] blend")):
        source = sources[hlf_id]["position"]
        record, = [row for row in matches(source, legacy)
                   if row["catalogue"] == "clear" and row["identification"] == clear_id]
        wave = LINE_REST_A[line]*(1+record["z_median"])
        for anchor in ANCHORS:
            measured, blank, geometry = [], [], []
            for exposure in exposures:
                pixels = exposure[anchor][1]
                xy = lam_sample(conf, exposure, anchor, source, wave)
                target_wcs = exposure[anchor][0].world_to_pixel(target)
                candidate_at_x, equivalent_wave = matching_pixel(conf, target_wcs, xy[0])
                measured.append(aperture(pixels, xy, dqmask))
                blank.append([aperture(pixels, xy+[jx, jy], dqmask)
                              for jx in (-20, -10, 0, 10, 20) for jy in (-7, 7, 11)])
                _, leakage = response_at(pixels, candidate_at_x, xy, PROFILE_SIGMA_PIX, dqmask)
                geometry.append(dict(
                    root=exposure["root"], candidate_equivalent_wavelength_a=float(equivalent_wave),
                    offset_from_candidate_rows=float(xy[1]-candidate_at_x[1]),
                    point_line_leak_e_per_s=float(leakage) if np.isfinite(leakage) else None,
                ))
            controls = np.asarray(blank)
            controls = controls[:, np.isfinite(controls).all(axis=0)].mean(axis=0)
            scatter = robust_sigma(controls, 8)
            rows.append(dict(
                hlf_id=hlf_id, catalogue_identification=record, line=line, wavelength_a=wave, anchor=anchor,
                detector_geometry=geometry, control_count=len(controls),
                fitted_rate_e_per_s=float(np.mean(measured)-np.median(controls))
                if len(controls) >= 8 and np.all(np.isfinite(measured)) else None,
                control_scatter_e_per_s=float(scatter) if np.isfinite(scatter) else None,
                raw_per_exposure_rates_e_per_s=[float(v) if np.isfinite(v) else None for v in measured],
            ))
    return rows


def stack_images(conf, exposures, target, sources):
    wave = np.linspace(11000, 16850, 155)
    offset = np.linspace(-17, 17, 69)
    maps = []
    for exposure in exposures:
        science, err, dq, y0 = exposure["grism_header"][1]
        coords = lam_sample(conf, exposure, "grism_header", target, wave)
        good = np.isfinite(science) & np.isfinite(err) & (err > 0) & ((dq & int(conf["DQMASK"][0])) == 0)
        level = np.nanmedian(np.where(good, science, np.nan), axis=0)
        image = np.where(good, science-level, np.nan)
        y = coords[1][None, :]+offset[:, None]-y0
        x = np.broadcast_to(coords[0], y.shape)
        maps.append(map_coordinates(image, (y, x), order=0, mode="constant", cval=np.nan))
    data = np.asarray(maps)
    finite = np.isfinite(data)
    count = finite.sum(axis=0)
    composed = np.divide(np.nansum(data, axis=0), count, out=np.full(count.shape, np.nan), where=count > 0)
    first = exposures[0]
    anchor_wcs, _ = first["grism_header"]
    target_xy = lam_sample(conf, first, "grism_header", target, wave)
    curves = {}
    for id_ in (90135, 90214, 90713):
        xy, at_wave = matching_pixel(conf, anchor_wcs.world_to_pixel(sources[id_]["position"]), target_xy[0])
        curves[id_] = np.where((at_wave >= 11000) & (at_wave <= 16850), xy[1]-target_xy[1], np.nan)
    return composed, wave, offset, curves


def render(image, waves, rows, curves, result):
    fig = Figure(figsize=(12, 7.5), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=(1.35, 1))
    sky = fig.add_subplot(grid[0, :])
    limits = np.nanpercentile(image, [3, 98])
    art = sky.imshow(image, origin="lower", aspect="auto", cmap="gray_r", vmin=limits[0], vmax=limits[1],
                     extent=(waves[0]/1e4, waves[-1]/1e4, rows[0], rows[-1]), interpolation="nearest")
    sky.axhline(0, color="#d84086", label="Candidate trace")
    for (id_, y), color in zip(curves.items(), ("#1368ab", "#008670", "#a16a21"), strict=True):
        sky.plot(waves/1e4, y, color=color, lw=1.4, label=f"HLF {id_}")
    sky.set(xlabel="Wavelength at the candidate position (µm)", ylabel="Rows from the candidate trace",
            title="Observed Hubble G141 pixels registered to the candidate trace")
    sky.legend(loc="upper left", ncols=4, fontsize=9)
    fig.colorbar(art, ax=sky, label="Mean detector rate after local background removal (e⁻/s)")
    for i, (name, analysis) in enumerate(result.items()):
        ax = fig.add_subplot(grid[1, i])
        for key, color, label in (
            ("grism_header/grism_header/compact", "#932760", "Matching grism WCS"),
            ("grism_header/direct_header/compact", "#006a73", "Shifted compact"),
            ("grism_header/direct_header/broader", "#a16a21", "Shifted broader"),
        ):
            trial = analysis["recovery"][key]
            if trial is None:
                continue
            x = [r["injected_rate_e_per_s"] for r in trial["trial_rates"]]
            y = [r["recovered"]/r["trials"] for r in trial["trial_rates"]]
            ax.plot(x, y, "o-", color=color, label=label, ms=3.3)
        ax.axhline(.9, color="gray", ls="--", lw=.9)
        ax.set(xlabel="Injected line rate (e⁻/s)", title=name, ylim=(-.03, 1.05))
        if i == 0:
            ax.set_ylabel("Recovered fraction")
            ax.legend(loc="lower right", fontsize=8)
    fig.suptitle("Neighbour traces and artificial-line recovery · 13 October 2011", fontsize=14)
    save_figure(fig, FIGURES / TAG)


def main():
    inventory = json.loads(INPUT.read_text(encoding="utf-8"))
    scene = json.loads(SCENE.read_text(encoding="utf-8"))
    legacy = json.loads(LEGACY.read_text(encoding="utf-8"))
    centre = SkyCoord(*scene["position_icrs_deg"], unit="deg")
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    product, sources, count = archive_scene(cache, centre)
    conf = configuration(inventory["calibrations"]["G141.F140W.V4.32.conf"])
    dqmask = int(conf["DQMASK"][0])
    exposures = []
    for g, d in zip(inventory["mosaics"]["goodss-08-G141"]["members"],
                    inventory["mosaics"]["goodss-08-F140W"]["members"], strict=True):
        g_wcs, pixels = wcs_and_data(inventory["exposures"][g])
        d_wcs, _ = wcs_and_data(inventory["exposures"][d])
        if pixels is None:
            raise ValueError("Missing usable native grism pixels for a pointing 08 exposure")
        exposures.append(dict(root=g, grism_header=(g_wcs, pixels), direct_header=(d_wcs, pixels)))
    analyses = {}
    for name in LINE_NAMES:
        wave = LINE_REST_A[name]*(1+Z)
        testing = {
            f"{measured}/{injection}/{shape}": recovery(conf, exposures, centre, wave, measured, injection, sigma, dqmask)
            for measured in ANCHORS for injection in ANCHORS for shape, sigma in INJECTED_PROFILES.items()
        }
        analyses[name] = dict(wavelength_a=wave, recovery=testing,
                              overlapping_first_orders=scene_overlap(sources, conf, exposures, centre, wave, dqmask, legacy))
    neighbours = neighbour_line_checks(sources, conf, exposures, centre, dqmask, legacy)
    render(*stack_images(conf, exposures, centre, sources), analyses)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), g141_products_sha256=text_digest(INPUT),
        optical_scene_sha256=text_digest(SCENE), catalogues_sha256=text_digest(LEGACY),
        hlf_product=product, catalogue_rows=count, min_hlf_f140w_njy=MIN_F140W_NJY,
        catalogue_radius_arcsec=RADIUS_ARCSEC, fixed_trial_redshift=Z, exposures=[r["root"] for r in exposures],
        injected_sigma_pix=INJECTED_PROFILES, line_results=analyses, neighbour_line_checks=neighbours,
        scope="Artificial signals are deterministic point-line profiles added to the observed detector pixels, "
              "with the extraction geometry and flags as for the observed source. The trials sample overlapping "
              "spatial control footprints and add no source Poisson noise. Recovery describes instrumental line "
              "rates at three fixed wavelengths in the 2011 data. Projected neighbours demonstrate geometric "
              "and extraction cross-talk potential. The targeted neighbour fits use published CLEAR redshifts, "
              "which may incorporate the same G141 exposures and broadband photometry. "
              "The experiment omits a global contaminant model.",
    ))


if __name__ == "__main__":
    main()
