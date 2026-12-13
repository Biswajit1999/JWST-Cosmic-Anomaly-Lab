"""Inject flux-calibrated lines into archival NIRCam WFSS detector stripes."""

import json
from collections import Counter, defaultdict

import numpy as np
from astropy.io import fits
from download_jwst_cross_detector import OUT, ROOT
from download_jwst_transient_grism_geometry import CRDS, fetch
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from measure_jades_103607_grism_host_lines import CONTROLS, JUMP_DET, line_cutout
from measure_jwst_epoch_candidate import verified_path
from read_jwst_i2d_cutout import end_of_block
from scipy.special import ndtr
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

STEM = "module_b_001_grism_recovery"
GEOMETRY = OUT / "module_b_001_grism_host_coverage.json"
OBSERVATIONS = OUT / "module_b_001_grism_host_lines.json"
POSITIONS = ("transient", "jades_103607")
OFFSETS = (0, *CONTROLS)
FLUXES = np.array([0, .05, .1, .15, .2, .3, .5, .75, 1, 1.5, 2, 3, 5, 8, 12, 20])
# Gaussian sigma, in native detector pixels along and across dispersion.
WIDTHS = {"compact": (1.15, 1.0), "broader": (2.0, 1.45)}
C_ANGSTROM_S = 2.99792458e18


def recorded_plane(header_record, data_record, kind):
    raw = verified_path(header_record).read_bytes()
    end = next(i + 80 for i in range(0, len(raw), 80) if raw[i:i + 8] == b"END     ")
    base = header_record["first_byte"] + end_of_block(end)
    hdr = fits.Header.fromstring(raw[:end_of_block(end)].decode("ascii"))
    dtype, bits = (">f4", -32) if kind == "SCI" else (">i4", 32)
    if hdr["EXTNAME"] != kind or hdr["BITPIX"] != bits or hdr.get("BSCALE", 1) != 1:
        raise ValueError("Unexpected native stripe encoding")
    stride = 4 * hdr["NAXIS1"]
    first, residue = divmod(data_record["first_byte"] - base, stride)
    path = verified_path(data_record)
    if residue or path.stat().st_size % stride or first < 0:
        raise ValueError("Native stripe does not hold whole detector rows")
    data = np.fromfile(path, dtype=dtype).reshape(-1, hdr["NAXIS1"])
    if first + len(data) > hdr["NAXIS2"]:
        raise ValueError("Native stripe extends beyond the detector")
    if kind == "DQ":
        return first, data.astype(np.int64) + hdr.get("BZERO", 0)
    if hdr["BUNIT"] != "DN/s" or hdr.get("BZERO", 0):
        raise ValueError("Unexpected native science units")
    return first, data.astype(float)


def detector(row, flat_record):
    _, sci_head, sci_data, _, dq_head, dq_data = row["data_ranges"]
    start, raw = recorded_plane(sci_head, sci_data, "SCI")
    dq_start, flags = recorded_plane(dq_head, dq_data, "DQ")
    if start != dq_start or raw.shape != flags.shape:
        raise ValueError("Science and quality stripes disagree")
    part = slice(start, start + len(raw))
    with fits.open(verified_path(flat_record), memmap=False) as flats:
        flat = flats["SCI"].data[part]
        good = (flats["DQ"].data[part] == 0) & ((flags & ~JUMP_DET) == 0) & (flat > 0)
        science = np.divide(raw, flat, out=np.full_like(raw, np.nan), where=good)
    return science, start


def response_model(frame, cache, references):
    with fits.open(verified_path(frame["x1d"])) as x1d:
        hdr = x1d[0].header
        name = hdr["R_PHOTOM"].removeprefix("crds://")
        if not name.startswith("jwst_nircam_photom_") or not name.endswith(".fits"):
            raise ValueError("Invalid CRDS photom file")
        if name not in references:
            references[name] = fetch(cache, CRDS + name, name, "calibration_reference",
                                     survey="JWST CRDS", version=hdr["CRDS_CTX"])
        with fits.open(verified_path(references[name])) as ref:
            area = float(ref[0].header["PIXAR_SR"])
            table = ref["PHOTOM"]
            if table.header["PHOTUNIT"] != "Angstrom MJy s / (DN sr)":
                raise ValueError("Unexpected slitless response units")
            t = table.data
            (row,) = t[(t["filter"] == hdr["FILTER"]) & (t["pupil"] == hdr["PUPIL"]) & (t["order"] == 1)]
            n = row["nelem"]
            wave, relative = row["wavelength"][:n], row["relresponse"][:n]
            valid = (wave > 0) & (relative > 0) & np.isfinite(wave * relative)
            wave, response = wave[valid].astype(float), relative[valid] * row["photmjsr"]
        if np.any(np.diff(wave) <= 0):
            raise ValueError("Wavelengths must increase in the response table")
        spec = x1d["EXTRACT1D"].data
        flux, brightness, npix = spec["FLUX"], spec["SURF_BRIGHT"], spec["NPIXELS"]
        ok = np.isfinite(flux) & np.isfinite(brightness) & (flux != 0) & (brightness != 0) & (npix > 0)
        measured_area = np.median(flux[ok] / brightness[ok] / npix[ok]) / 1e6
        if not np.isclose(area, measured_area, rtol=1e-5, atol=0.0):
            raise ValueError("Archived x1d flux and brightness disagree with the CRDS pixel area")
    return name, area, wave, response


def equivalent_rate_conversion(wavelength_um, model):
    _, area, wavelengths, response = model
    # The dispersion division in the density calibration cancels on integrating the line.
    factor = np.interp(wavelength_um, wavelengths, response, left=np.nan, right=np.nan)
    return float(factor * area * 1e6 * 1e-23 * C_ANGSTROM_S / (wavelength_um * 1e4)**2 / 1e-18)


def gaussian_pixels(pixels, center, width):
    edges = (pixels - center) / width
    return ndtr(edges + .5 / width) - ndtr(edges - .5 / width)


def trial_planes(science, start, x, y, factor):
    # An even column shift preserves the aperture's native round-to-even behavior.
    lo = (round(x) - 14) // 2 * 2
    hi = round(x) + 14
    if lo < 0 or hi > science.shape[1]:
        return None, None
    results = []
    observed_stamp = None
    for offset in OFFSETS:
        sy = y + offset
        bottom, top = round(sy) - 10, round(sy) + 11
        if bottom < start or top > start + len(science):
            return None, None
        stamp = science[bottom - start:top - start, lo:hi]
        baseline, corrected = line_cutout(stamp, x - lo, y, offset, bottom)
        if baseline is None:
            return None, None
        if offset == 0:
            observed_stamp = corrected
        tracks = []
        for sx, sw in WIDTHS.values():
            pgx = gaussian_pixels(np.arange(lo, hi), x, sx)
            pgy = gaussian_pixels(np.arange(bottom, top), sy, sw)
            shape = np.outer(pgy, pgx)
            recovered = [baseline]
            for flux in FLUXES[1:]:
                value, _ = line_cutout(stamp + (flux / factor) * shape, x - lo, y, offset, bottom)
                recovered.append(value)
            tracks.append(np.asarray(recovered) * factor / 1000)
        results.append(tracks)
    return np.array(results).transpose(1, 2, 0), observed_stamp


def control_scores(measurements, baseline, reference):
    bg = baseline[..., reference]
    median = np.median(bg, axis=-1)
    scatter = 1.4826 * np.median(abs(bg - median[..., None]), axis=-1)
    threshold = np.array([3, 1.5, 1.5])[:, None]
    return np.all((measurements - median[:, None]) >= threshold * scatter[:, None], axis=0)


def recovery(groups, profile):
    split = np.array([np.mean(values, axis=0)[profile] for values in groups.values()])
    rates = np.concatenate((np.mean(split, axis=0, keepdims=True), split))
    baseline = rates[:, 0, :]
    ref = np.arange(1, len(OFFSETS))
    target = control_scores(rates[:, :, 0], baseline, ref)
    controls = np.sum([control_scores(rates[:, :, i], baseline, ref[ref != i]) for i in ref], axis=0)
    criterion = target & (controls >= 7)
    qualifying = np.flatnonzero(np.logical_and.accumulate(criterion[::-1])[::-1])
    first = float(FLUXES[qualifying[0]]) if len(qualifying) else None
    center = np.median(baseline[0, 1:])
    scatter = 1.4826 * np.median(abs(baseline[0, 1:] - center))
    return dict(target_recovered=target.tolist(), controls_recovered=controls.tolist(),
                target_aperture_e18=float(baseline[0, 0] - center), control_mad_e18=float(scatter),
                target_apertures_e18=rates[0, :, 0].tolist(), split_baseline_apertures_e18=baseline.tolist(),
                first_stable_recovery_e18=first)


def render(results, observed):
    fig = Figure(figsize=(12, 8.4), layout="constrained")
    ax, detector_ax, trial_ax, excess_ax = fig.subplots(2, 2).ravel()
    subset = [r for r in results if r["z"] == 2.47 and r["position"] == "transient"]
    names = [r["line"] for r in subset]
    for j, profile in enumerate(WIDTHS):
        thresholds = [r["profiles"][profile]["first_stable_recovery_e18"] for r in subset]
        ax.scatter(np.arange(len(subset)) + .18 * (j - .5), thresholds, label=profile, s=38)
    ax.set(xticks=range(len(names)), xticklabels=names, ylabel=r"Injected line flux ($10^{-18}$ erg cm$^{-2}$ s$^{-1}$)",
           title="Recovery at the transient position · trial z = 2.47")
    ax.legend()
    stamp = np.nanmedian(observed, axis=0)
    limit = np.nanpercentile(abs(stamp), 97)
    pixels = detector_ax.imshow(stamp * 1000, origin="lower", cmap="RdBu_r", vmin=-limit * 1000, vmax=limit * 1000)
    fig.colorbar(pixels, ax=detector_ax, label="Background-subtracted mDN/s", shrink=.85)
    detector_ax.add_patch(Rectangle((10.5, 7.5), 5, 5, ec="#292621", ls="--", lw=1.3, fill=False))
    detector_ax.set(title="Observed FRESCO pixels near expected Pa beta",
                    xlabel="Along dispersion (cutout pixel)", ylabel="Across dispersion (cutout pixel)")
    example = next(r for r in subset if r["line"] == "Pa beta")
    visible = FLUXES <= 5
    for name, p in example["profiles"].items():
        trial_ax.plot(FLUXES[visible], np.asarray(p["controls_recovered"])[visible], ".-", label=name)
        local_median = np.median(p["split_baseline_apertures_e18"][0][1:])
        excess_ax.plot(FLUXES[visible], np.asarray(p["target_apertures_e18"])[visible] - local_median,
                       ".-", label=name)
    trial_ax.axhline(7, color=".4", ls=":", lw=1)
    trial_ax.set(xlabel=r"Injected Pa beta flux ($10^{-18}$ erg cm$^{-2}$ s$^{-1}$)",
                 ylabel="Control apertures recovered (of 8)", title="Recovery in the offset apertures", xlim=(-.02, 5))
    excess_ax.axhline(0, color=".4", ls=":", lw=1)
    excess_ax.set(xlabel=r"Injected Pa beta flux ($10^{-18}$ erg cm$^{-2}$ s$^{-1}$)",
                  ylabel=r"Signed aperture excess ($10^{-18}$ erg cm$^{-2}$ s$^{-1}$)",
                  title="Pa beta injections at the transient position", xlim=(-.02, 5))
    trial_ax.legend()
    excess_ax.legend()
    fig.suptitle("JADES 103607 pre-event NIRCam slitless spectroscopy", fontsize=15)
    save_figure(fig, FIGURES / STEM)


def main():
    geometry = json.loads(GEOMETRY.read_text(encoding="utf-8"))
    existing = json.loads(OBSERVATIONS.read_text(encoding="utf-8"))
    if text_digest(GEOMETRY) != existing["geometry_sha256"]:
        raise ValueError("Published detector stripes and wavelength geometry disagree")
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    frames = {r["file"]: r for r in geometry["exposures"]}
    flats, references = existing["calibration_flats"], {}
    grouped, records, observed = defaultdict(lambda: defaultdict(list)), [], []
    projected = defaultdict(Counter)
    for row in existing["exposures"]:
        frame = frames[row["file"]]
        model = response_model(frame, cache, references)
        science, start = detector(row, flats[row["flat"]])
        measurements = []
        for position in POSITIONS:
            for z, lines in frame["positions"][position]["conditional_lines"].items():
                for label, line in lines.items():
                    if not line["intersects"]:
                        continue
                    w = line["wavelength_um"]
                    key = (position, float(z), label, row["filter"], w)
                    projected[key][row["group"]] += 1
                    factor = equivalent_rate_conversion(w, model)
                    if not np.isfinite(factor) or factor <= 0:
                        continue
                    x, y = line["xy_pix"]
                    trials, stamp = trial_planes(science, start, x, y, factor)
                    if trials is None:
                        continue
                    grouped[key][row["group"]].append(trials)
                    measurements.append(dict(position=position, z=float(z), line=label, wavelength_um=w,
                                             xy_pix=[x, y], e18_per_dn_s=factor,
                                             observed_nominal_aperture_e18=trials[0, 0, 0]))
                    if position == "transient" and z == "2.47" and label == "Pa beta":
                        observed.append(stamp)
        records.append(dict(file=row["file"], group=row["group"], photom=model[0],
                            x1d_pixel_area_sr=model[1], apertures=measurements))
        print(row["file"], len(measurements), flush=True)
    results, gaps = [], []
    for key, covered in sorted(projected.items()):
        position, z, line, filt, w = key
        splits = grouped[key]
        record = dict(position=position, z=z, line=line, filter=filt, wavelength_um=w,
                      projected_exposure_counts=dict(covered), exposure_counts={k: len(v) for k, v in splits.items()})
        if len(splits) != 2 or min(map(len, splits.values())) < 2:
            gaps.append(record)
            continue
        results.append(dict(**record, profiles={name: recovery(splits, i) for i, name in enumerate(WIDTHS)}))
    if not results or not observed:
        raise ValueError("No valid calibrated recovery comparison")
    render(results, observed)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), geometry_sha256=text_digest(GEOMETRY),
        raw_apertures_sha256=text_digest(OBSERVATIONS), calibration_files=references, control_offsets_pix=list(CONTROLS),
        tested_line_flux_e18=FLUXES.tolist(), gaussian_sigma_pix=WIDTHS, exposures=records, results=results,
        unqualified_cases=gaps,
        combined_control_mad_threshold=3, per_group_control_mad_threshold=1.5, offset_recovery_required=7,
        line_flux_unit_e18="10^-18 erg cm^-2 s^-1",
        scope="Fixed positive Gaussian injections into archived flat-fielded pixels. "
        "The response assumes a constant photometric conversion within each narrow line and nominal pixel area. "
        "Recovery is conditional on the observed backgrounds, tested profiles, fixed positions and both exposure groups. "
        "These small correlated control samples do not calibrate completeness or confidence intervals.",
    ))


if __name__ == "__main__":
    main()
