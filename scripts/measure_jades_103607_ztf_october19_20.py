"""Measure newly released 19–20 October ZTF images at JADES 103607."""

import json

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from measure_jades_103607_ztf_october import evaluate, jointly_positive_nights
from measure_jades_103607_ztf_post_bright import PRIOR, plot, public_rows
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_ztf_october19_20"
PREVIOUS = OUT / "module_b_001_ztf_post_bright.json"


def main():
    pre = json.loads(PRIOR.read_text(encoding="utf-8"))
    previous = json.loads(PREVIOUS.read_text(encoding="utf-8"))
    sky = SkyCoord(*previous["position_icrs_deg"], unit="deg")
    first, last = Time(previous["bright_jwst_start_end_utc"], scale="utc")
    fade = Time(previous["faded_jwst_start_utc"], scale="utc")
    baseline = pre["measurements"] + previous["ztf_fits"]
    known_ids = {row["expid"] for row in baseline}
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    inventory, selected, archive, snapshot = public_rows(
        cache, sky, stem=TAG, version="2026-12-20 IBE calibrated science quadrants",
    )
    if not known_ids <= {row["expid"] for row in selected}:
        raise ValueError("Refresh lost previously measured ZTF exposures")
    measurements, images = [], []
    for entry in selected:
        if entry["expid"] in known_ids:
            continue
        start = Time(float(entry["obsjd"]), format="jd", scale="utc")
        if not last < start < fade:
            continue
        row, image = evaluate(entry, cache, sky, first)
        row["hours_after_last_bright_jwst"] = float((start - last).to_value("hour"))
        measurements.append(row)
        images.append(image)
        print(row["start_utc"], row["filtercode"], row["photometry"]["moffat"]["signed_ujy"], flush=True)
    if not measurements:
        raise ValueError("No new post-bright public ZTF images")
    comparison, _ = jointly_positive_nights(baseline + measurements)
    i_band = compare_i_band(pre["measurements"], previous["ztf_fits"] + measurements)
    plot(measurements, images, baseline, first, figure_path=FIGURES / TAG)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        earlier_result_sha256=text_digest(PRIOR), preceding_result_sha256=text_digest(PREVIOUS),
        photometry_code_sha256=text_digest(ROOT / "scripts/measure_jades_103607_ztf_october.py"),
        refresh_code_sha256=text_digest(ROOT / "scripts/measure_jades_103607_ztf_post_bright.py"),
        position_icrs_deg=previous["position_icrs_deg"], archive=archive,
        archive_retrieved_utc=snapshot, returned_metadata=inventory,
        bright_jwst_start_end_utc=[first.isot, last.isot], faded_jwst_start_utc=fade.isot,
        measurements=measurements, multiband_night_comparison=comparison, i_band_constant_comparison=i_band,
        scope="Science-image forced photometry and empirical recovery amplitudes in public ZTF visit quadrants. "
        "The expanded joint statistic uses the same fixed positions and models as the earlier October snapshots.",
    ))


def compare_i_band(before, after):
    groups = [[row for row in sample if row["filtercode"] == "zi"] for sample in (before, after)]
    all_rows = groups[0] + groups[1]
    common = sorted(set.intersection(*(set(map(tuple, row["accepted_control_offsets_arcsec"]))
                                      for row in all_rows)))
    if len(common) < 30:
        raise ValueError("Insufficient shared i-band control positions")
    positions = []
    for row in all_rows:
        wcs = WCS(fits.getheader(ROOT / row["science"]["path"])).celestial
        dx, dy = np.asarray(common).T / row["pixel_scale_arcsec"]
        x, y = row["x_y_pixels"]
        positions.append(wcs.pixel_to_world(x+dx, y+dy))
    drift = max(float(np.max(positions[0].separation(pos).arcsec)) for pos in positions)
    if drift > .2:
        raise ValueError("i-band controls no longer correspond to the same sky positions")
    summary = {}
    for model in ("gaussian", "moffat"):
        averages, errors, controls = [], [], []
        for group in groups:
            weights = np.array([1/row["photometry"][model]["local_mad_ujy"]**2 for row in group])
            targets, samples = [], []
            for row in group:
                p = row["photometry"][model]
                lookup = dict(zip(map(tuple, row["accepted_control_offsets_arcsec"]),
                                  p["control_fluxes_ujy"], strict=True))
                targets.append(p["signed_ujy"])
                samples.append(np.array([lookup[key] for key in common]) - p["control_median_ujy"])
            averages.append(float(np.average(targets, weights=weights)))
            errors.append(float(1/np.sqrt(weights.sum())))
            controls.append(np.average(samples, weights=weights, axis=0))
        estimates = {}
        for name, flux, formal, sample in (
            ("pre_bright", averages[0], errors[0], controls[0]),
            ("post_bright", averages[1], errors[1], controls[1]),
            ("post_minus_pre", averages[1]-averages[0], float(np.hypot(*errors)), controls[1]-controls[0]),
        ):
            bias = float(np.median(sample))
            scatter = float(1.4826*np.median(np.abs(sample-bias)))
            signed = flux-bias
            estimates[name] = dict(
                signed_ujy=signed, uncertainty_ujy=max(scatter, formal), empirical_scatter_ujy=scatter,
                diagonal_uncertainty_ujy=formal,
                controls_at_least_as_positive=int(np.sum(sample-bias >= signed)),
                control_residuals_ujy=(sample-bias).tolist(),
            )
        summary[model] = estimates
    return dict(
        pre_bright_exposures=[row["expid"] for row in groups[0]],
        post_bright_exposures=[row["expid"] for row in groups[1]],
        matched_control_count=len(common), largest_control_drift_arcsec=drift, profiles=summary,
        scope="Inverse-local-scatter-squared averages over the publicly sampled i-band times. "
        "Reported uncertainty is the larger of the matched-control scatter and the diagonal estimate. "
        "Control ranks describe the sampled sites.",
    )


if __name__ == "__main__":
    main()
