"""Measure first-order WFC3/G141 coverage and local count-rate residuals."""

import json
from collections import defaultdict

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_hst_g141 import parse_header
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_epoch_candidate import verified_path
from scipy.special import ndtr
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_g141_trace"
INPUT = OUT / "module_b_001_hst_g141_products.json"
SCENE = OUT / "module_b_001_hst_optical_scene.json"
LINE_REST_A = {"[O II] blend": 3728.5, "[Ne III]": 3869.86, "H beta": 4862.68,
               "[O III] 4959": 4960.30, "[O III] 5007": 5008.24}
TRIAL_REDSHIFTS = (1.918, 2.244, 2.47)
# Leave the predicted trace of HLF 90713, about +6 rows, out of the controls.
CONTROL_OFFSETS = [(dx, dy) for dx in (-20, -10, 0, 10, 20) for dy in (-14, -10, 10, 14)]
WAVELENGTHS_A = np.arange(10500, 17301, 25)
PROFILE_SIGMA_PIX = (1.0, 0.85)
MIN_PROFILE_FRACTION = .70


def configuration(product):
    config = {}
    for line in verified_path(product).read_text(encoding="ascii").splitlines():
        words = line.split(";")[0].split("#")[0].split()
        if words:
            config[words[0]] = words[1:]
    if (config["DFILTER"] != ["F140W"] or config["GFILTER"] != ["G141"]
            or config["DYDX_ORDER_A"] != ["1"] or config["DISP_ORDER_A"] != ["1"]
            or "REFX" in config or "REFY" in config):
        raise ValueError("Unexpected form of WFC3/G141 V4.32 calibration")
    return config


def trace(config, xy, wave):
    # aXe field polynomials use full, one-based detector coordinates.
    x, y = np.asarray(xy) + 1.
    terms = np.array([1., x, y, x*x, x*y, y*y])

    def field(key):
        values = np.asarray(config[key], dtype=float)
        return values @ terms[:len(values)]

    intercept, slope = (field(key) for key in ("DYDX_A_0", "DYDX_A_1"))
    zero, dispersion = (field(key) for key in ("DLDP_A_0", "DLDP_A_1"))
    path = (wave-zero) / dispersion
    dx = path / np.hypot(1, slope)
    return np.array([x-1 + field("XOFF_A") + dx, y-1 + field("YOFF_A") + intercept + slope*dx]), dx


def wcs_and_data(row):
    raw = verified_path(row["header"]).read_bytes()
    _, extension = parse_header(raw)
    sci, _ = parse_header(raw, extension)
    wcs = WCS(sci).celestial
    if "stripes" not in row:
        return wcs, None
    y0, y1 = row["stripe_y0_y1"]
    values = []
    for key, expected in (("science", -32), ("error", -32), ("dq", 16)):
        plane = row[key]
        if plane["bitpix"] != expected or plane["bscale"] != 1:
            raise ValueError(f"Unexpected {key} image encoding")
        path = verified_path(row["stripes"][key])
        encoded = np.fromfile(path, dtype=">f4" if expected < 0 else ">i2").reshape(y1-y0, 1014)
        values.append(encoded.astype(float if expected < 0 else np.int32) + plane["bzero"])
    return wcs, (*values, y0)


def coverage(xy, in_band, pixels, dqmask):
    ny, nx = 1014, 1014
    coords = np.rint(xy).astype(int)
    valid = in_band & (coords[0] >= 0) & (coords[0] < nx) & (coords[1] >= 0) & (coords[1] < ny)
    qualified = np.zeros_like(valid)
    if pixels is None:
        return valid, qualified
    sci, err, dq, y0 = pixels
    x, y = coords
    inside = valid & (y >= y0) & (y < y0+len(sci))
    p = (y[inside]-y0, x[inside])
    qualified[inside] = np.isfinite(sci[p]) & np.isfinite(err[p]) & (err[p] > 0) & ((dq[p] & dqmask) == 0)
    return valid, qualified


def aperture(pixels, point, dqmask):
    sci, err, dq, y0 = pixels
    x, y = np.rint(point).astype(int)
    yy, xx = np.mgrid[y-y0-3:y-y0+4, x-6:x+7]
    if not (0 <= yy.min() <= yy.max() < len(sci) and 0 <= xx.min() <= xx.max() < sci.shape[1]):
        return np.nan
    s, e, q = sci[yy, xx], err[yy, xx], dq[yy, xx]
    good = np.isfinite(s) & np.isfinite(e) & (e > 0) & ((q & dqmask) == 0)
    dx = xx-point[0]
    dy = yy+y0-point[1]
    sx, sy = PROFILE_SIGMA_PIX
    px = ndtr((dx+.5)/sx)-ndtr((dx-.5)/sx)
    py = ndtr((dy+.5)/sy)-ndtr((dy-.5)/sy)
    source = px*py
    if np.sum(source[good]) < MIN_PROFILE_FRACTION or good.sum() < 40:
        return np.nan
    # The trace-shaped term fits a local linear continuum while the planar
    # terms account for detector background and slowly varying adjacent traces.
    template = np.column_stack((source[good], py[good], (dx*py)[good], np.ones(good.sum()), dx[good], dy[good]))
    fit, _, rank, _ = np.linalg.lstsq(template/e[good, None], s[good]/e[good], rcond=None)
    return float(fit[0]) if rank == template.shape[1] else np.nan


def combine(rows):
    result = []
    for key, measurements in rows.items():
        # All contributing exposures must participate in the same control aperture.
        signed, blank = np.asarray(measurements)[:, 0], np.asarray(measurements)[:, 1:]
        controls = blank[:, np.isfinite(blank).all(axis=0)].mean(axis=0)
        scatter = robust_sigma(controls, 6)
        result.append(dict(anchor=key[0], redshift=key[1], line=key[2], exposures=len(signed),
                           signed_rate_e_per_s=float(signed.mean()-np.median(controls)) if len(controls) >= 6 else None,
                           control_scatter_e_per_s=float(scatter) if np.isfinite(scatter) else None,
                           control_count=len(controls), per_exposure_rate_e_per_s=signed.tolist()))
    return result


def check_lines(projection, config, waves, responses, pixels, dqmask, line_rows):
    ap_lines = [(z, label, rest*(1+z)) for z in TRIAL_REDSHIFTS for label, rest in LINE_REST_A.items()]
    min_dx, max_dx = (float(value) for value in config["BEAMA"])
    comparisons = {}
    for anchor, data in projection.items():
        result = {}
        for z, label, wave in ap_lines:
            fraction = float(np.interp(wave, waves, responses, left=0., right=0.))
            point, dx = trace(config, data["reference_xy"], wave)
            if not (fraction >= .3 and min_dx <= dx <= max_dx):
                continue
            value = aperture(pixels, point, dqmask)
            result[f"{z:.3f} {label}"] = dict(
                wavelength_a=wave, detector_xy=point.tolist(), sensitivity_fraction=fraction,
                signed_rate_e_per_s=float(value) if np.isfinite(value) else None,
            )
            if np.isfinite(value):
                line_rows[(anchor, z, label)].append(
                    [value, *[aperture(pixels, point + offset, dqmask) for offset in CONTROL_OFFSETS]]
                )
        comparisons[anchor] = result
    return comparisons


def samples(field, exposures, mosaics, positions, config, waves, responses):
    direct = mosaics[f"goodss-{field}-F140W"]["members"]
    grism = mosaics[f"goodss-{field}-G141"]["members"]
    records, display, line_rows = [], [], defaultdict(list)
    min_dx, max_dx = (float(value) for value in config["BEAMA"])
    dqmask = int(config["DQMASK"][0])
    for d, g in zip(direct, grism, strict=True):
        direct_wcs, _ = wcs_and_data(exposures[d])
        row = exposures[g]
        grism_wcs, pixels = wcs_and_data(row)
        if not 0 < row["expstart_mjd"] - exposures[d]["expstart_mjd"] < .005:
            raise ValueError(f"The grism exposure {g} is not paired with direct exposure {d}")
        projections, comparisons = {}, {}
        for label, sky in positions.items():
            projections[label] = {}
            for anchor, wcs in (("grism_header", grism_wcs), ("paired_direct_header", direct_wcs)):
                point = wcs.world_to_pixel(sky)
                xy, dx = trace(config, point, waves)
                enough_sensitivity = (responses >= .3) & (dx >= min_dx) & (dx <= max_dx)
                on_detector, observed = coverage(xy, enough_sensitivity, pixels, dqmask)
                projections[label][anchor] = dict(
                    reference_xy=[float(v) for v in point], geometry_samples=int(on_detector.sum()),
                    quality_samples=int(observed.sum()) if pixels is not None else None,
                    detector_bandpass_a=[int(waves[on_detector].min()), int(waves[on_detector].max())]
                    if np.any(on_detector) else None,
                    detector_positions_xy=xy.T.tolist(), qualified_wavelength_mask=observed.tolist() if pixels else None,
                )
        target_xy = np.array(projections["JWST"]["grism_header"]["detector_positions_xy"])
        if pixels is not None:
            comparisons = check_lines(projections["JWST"], config, waves, responses, pixels, dqmask, line_rows)
            display.append((g, pixels, target_xy, projections, comparisons["grism_header"]))
        summary = {label: {anchor: {k: v for k, v in entry.items()
                                    if k not in {"detector_positions_xy", "qualified_wavelength_mask"}}
                           for anchor, entry in anchors.items()} for label, anchors in projections.items()}
        records.append(dict(direct=d, grism=g, date_utc=Time(row["expstart_mjd"], format="mjd").isot,
                            pa_v3_deg=row["pa_v3_deg"], exposure_s=row["exptime_s"], positions=summary,
                            count_rate_apertures=comparisons))
    return dict(exposures=records, line_apertures=combine(line_rows)), display


def render(display, rates):
    fig = Figure(figsize=(11, 2.35*len(display)+3.8), layout="constrained")
    axes = fig.subplots(len(display)+1, 1, gridspec_kw={"height_ratios": [1]*len(display)+[1.65]})
    for index, (ax, (root, pixels, xy, projections, lines)) in enumerate(zip(axes[:-1], display, strict=True)):
        sci, _, _, y0 = pixels
        x0, x1 = int(xy[0, 0])-12, int(xy[-1, 0])+12
        data = sci[:, x0:x1]
        limits = np.nanpercentile(data, [8, 99])
        ax.imshow(data, origin="lower", cmap="gray_r", aspect="auto", interpolation="nearest",
                  extent=(x0-.5, x1-.5, y0-.5, y0+len(sci)-.5), vmin=limits[0], vmax=limits[1])
        for label, color in (("JWST", "#b32469"), ("HLF 90713", "#00777e")):
            row = projections[label]["grism_header"]
            line = np.ma.masked_where(~np.array(row["qualified_wavelength_mask"])[:, None].repeat(2, 1),
                                      row["detector_positions_xy"])
            ax.plot(line[:, 0], line[:, 1], color=color, lw=1.1, label=label)
        for label, item in lines.items():
            if label.startswith("2.244 "):
                x, y = item["detector_xy"]
                ax.plot(x, y, "+", color="#b32469")
                if index == 0 and not label.endswith("4959"):
                    caption = "[O III] doublet" if label.endswith("5007") else label[6:]
                    ax.annotate(caption, (x, y), xytext=(0, 9), textcoords="offset points", fontsize=8, ha="center",
                                bbox=dict(facecolor="white", alpha=.75, edgecolor="none", pad=1))
        ax.set(ylabel="Detector row", title=f"{root} · calibrated G141 detector rates")
        if index == 0:
            ax.legend(loc="lower right", fontsize=8, ncols=2)
    axes[-2].set_xlabel("Detector column")

    ax = axes[-1]
    labels = sorted({(r["redshift"], r["line"]) for r in rates})
    for anchor, shift, color, label in (
        ("grism_header", -.12, "#932760", "Grism WCS"),
        ("paired_direct_header", .12, "#006a73", "Paired direct-image WCS"),
    ):
        selected = [r for r in rates if r["anchor"] == anchor and r["control_scatter_e_per_s"] is not None]
        x = [labels.index((r["redshift"], r["line"]))+shift for r in selected]
        ax.errorbar(x, [r["signed_rate_e_per_s"] for r in selected],
                    yerr=[r["control_scatter_e_per_s"] for r in selected],
                    linestyle="none", marker="o", color=color, capsize=3, label=label)
    ax.axhline(0, color="gray", ls="--", lw=1)
    ax.set(xticks=range(len(labels)), xticklabels=[f"{line}\nz={z:.3f}" for z, line in labels],
           ylabel="Signed line amplitude (e⁻/s)", title="Fixed-wavelength fits and local control scatter")
    ax.tick_params(axis="x", labelsize=8)
    ax.legend(loc="upper left", fontsize=8)
    fig.suptitle("2011 Hubble slitless data at the JADES 103607 position")
    save_figure(fig, FIGURES / TAG)


def main():
    scene = json.loads(SCENE.read_text(encoding="utf-8"))
    inventory = json.loads(INPUT.read_text(encoding="utf-8"))
    positions = {"JWST": SkyCoord(*scene["position_icrs_deg"], unit="deg")}
    positions.update({
        f"HLF {row['hlf_id']}": SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
        for row in scene["catalogue_sources"] if row["hlf_id"] in (90752, 90713)
    })
    products = inventory["calibrations"]
    config = configuration(products["G141.F140W.V4.32.conf"])
    with fits.open(verified_path(products["WFC3.IR.G141.1st.sens.2.fits.gz"])) as hdus:
        table = hdus[1].data
        response = np.interp(WAVELENGTHS_A, table["WAVELENGTH"], table["SENSITIVITY"], left=0, right=0)
        response /= np.max(table["SENSITIVITY"])
    records, images = {}, []
    for field in ("08", "27"):
        records[field], panels = samples(field, inventory["exposures"], inventory["mosaics"], positions,
                                         config, WAVELENGTHS_A, response)
        images.extend(panels)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), product_sha256=text_digest(INPUT),
        scene_sha256=text_digest(SCENE), wavelength_samples_a=WAVELENGTHS_A.tolist(),
        relative_first_order_sensitivity=response.tolist(), fields=records,
        profile_sigma_xy_pix=PROFILE_SIGMA_PIX, min_unflagged_profile_fraction=MIN_PROFILE_FRACTION,
        control_offsets_xy_pix=CONTROL_OFFSETS,
        scope="The two nominal WCS mappings support a coordinate-convention check and do not replace a local "
              "spectral astrometric solution. The local point-profile fits use both header references and preserve "
              "signed detector rates. They omit a wavelength-dependent flat, global contaminant subtraction, "
              "aperture corrections and absolute line flux calibration. Historical coverage does not confirm the 2026 event.",
    ))
    render(images, records["08"]["line_apertures"])


if __name__ == "__main__":
    main()
