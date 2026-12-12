"""Measure independent HAWK-I Ks differences around the January 2011 VISTA residual."""

import json
from collections import defaultdict
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_hawki_epochs import TAG as PRODUCT_TAG
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_isaac_ks import recovered_apertures
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import joint, summarize
from measure_jwst_brightening_offset import convolve
from measure_jwst_epoch_candidate import centroids, pixel_scale, verified_path
from scipy.ndimage import map_coordinates, maximum_filter
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hawki_2011"
INPUT = OUT / f"{PRODUCT_TAG}.json"
HUGS = OUT / "module_b_001_vlt_nir_products.json"
MUSE = OUT / "module_b_001_muse_cube.json"
VISTA = OUT / "module_b_001_video_h_history.json"
HUGS_MOSAIC = "ADP.2014-09-29T13:05:48.797"
KS_VEGA_JY = 665.51
SVO = "https://svo2.cab.inta-csic.es/theory/fps/index.php?id=Paranal/HAWKI.Ks"
SCALE = 0.15
GRID = np.arange(-135, 136)
CENTER = len(GRID) // 2
RADIUS = np.array([0.56, 1.45, 2.2]) / SCALE
SMOOTHED_FWHM = 0.85
INGAIN = [0, 40, 120, 200, 300, 450, 600, 800, 1000, 1500, 2200, 3000]


def resample(image, world, sky):
    x, y = world.world_to_pixel(sky)
    area = abs(np.linalg.det(world.pixel_scale_matrix)) * 3600**2
    p = map_coordinates(image, [y, x], order=1, cval=np.nan, prefilter=False)
    return (p - np.nanmedian(p)) * SCALE**2 / area


def smooth(image, seeing):
    blur = np.sqrt(SMOOTHED_FWHM**2 - seeing**2) / (2.354820045 * SCALE)
    return convolve(image, (0.0, 0.0), blur)


def hugs_reference(sky):
    source = json.loads(HUGS.read_text(encoding="utf-8"))
    rec = next(r["science"] for r in source["products"] if r["metadata"]["dp_id"] == HUGS_MOSAIC)
    with fits.open(verified_path(rec)) as hf:
        one = hf[0]
        if (one.header["BUNIT"], one.header["FILTER"]) != ("nJy", "Ks"):
            raise ValueError("Unexpected HUGS Ks mosaic calibration")
        values = np.where(one.data != 0, one.data, np.nan)
        cut = resample(values, WCS(one.header).celestial, sky)
        return smooth(cut, one.header["PSF_FWHM"]), rec


def containing(hdus, target):
    for h in hdus[1:]:
        if h.data is None or h.data.ndim != 2:
            continue
        wcs = WCS(h.header).celestial
        x, y = wcs.world_to_pixel(target)
        if 0 <= x < h.shape[1] - 1 and 0 <= y < h.shape[0] - 1:
            return h, wcs
    return None, None


def extract(row, target, sky):
    files = (row["science"], row["confidence"])
    if any(not f or not f.get("path") for f in files):
        return {"status": "science or confidence pixels unavailable"}, None
    with fits.open(verified_path(files[0])) as sci, fits.open(verified_path(files[1])) as weight:
        image, world = containing(sci, target)
        confidence, mask_world = containing(weight, target)
        if image is None or confidence is None:
            return {"status": "exact position misses science or confidence pixels"}, None
        head = sci[0].header
        if (head["INSTRUME"], head["FILTER"], image.header["PHOTSYS"], image.header["BUNIT"]) != (
            "HAWKI",
            "Ks",
            "VEGA",
            "ADU",
        ):
            raise ValueError("Opposite instrument, filter or calibrated pixel units")
        info = dict(
            detector=image.name,
            native_pixel_arcsec=pixel_scale(world),
            fits_start_utc=head["DATE-OBS"],
            seeing=float(image.header["PSF_FWHM"]),
            vega_photzp=float(image.header["PHOTZP"]),
            photzp_error_mag=image.header.get("PHOTZPER"),
            declared_total_exposure_s=head.get("TEXPTIME"),
        )
        if not 0.22 <= info["seeing"] <= SMOOTHED_FWHM:
            return dict(info, status="seeing outside adopted PSF match"), None
        association = row["datalink"]
        if (
            image.name != confidence.name
            or head["ORIGFILE"] != association["filename"]
            or weight[0].header["ORIGFILE"] != association["auxiliaries"]["weight"]["filename"]
            or head["DATE-OBS"] != weight[0].header["DATE-OBS"]
        ):
            raise ValueError("HAWK-I science and confidence product identities differ")
        iy, ix = np.indices(image.shape)
        xx, yy = mask_world.world_to_pixel(world.pixel_to_world(ix, iy))
        max_offset = float(np.hypot(xx - ix, yy - iy).max())
        if not max_offset <= 2.5:
            return dict(
                info,
                status="science and confidence celestial grids differ",
                maximum_offset_pixels=max_offset,
            ), None
        info["maximum_confidence_grid_offset_pixels"] = max_offset
        mask = map_coordinates(
            (np.isfinite(confidence.data) & (confidence.data > 0)).astype(float),
            [yy, xx],
            order=0,
            cval=0,
            prefilter=False,
        )
        factor = KS_VEGA_JY * 1e9 * 10 ** (-0.4 * info["vega_photzp"])
        calibrated = np.where((mask > 0) & np.isfinite(image.data), image.data * factor, np.nan)
        patch = smooth(resample(calibrated, world, sky), info["seeing"])
        if not np.isfinite(patch[CENTER, CENTER]):
            return dict(info, status="no supported target centre"), None
    return dict(info, status="resampled", flux_scale_njy_per_count=factor), patch


def register(image, ref, radius):
    # Establish the Vega zeropoint convention with nearby sources in the same HAWK-I band.
    reference = np.where(np.isfinite(ref), ref, -np.inf)
    peaks = (reference == maximum_filter(reference, 13)) & (radius > 3) & (radius < 17)
    anchors = []
    for y, x in zip(*np.where(peaks), strict=True):
        a, b = [aperture(data, x, y, *RADIUS)[0] for data in (ref, image)]
        if np.isfinite(a + b) and a > 400 and b > 0:
            anchors.append((x, y))
    if len(anchors) < 6:
        raise ValueError("Insufficient HAWK-I sources for local registration")
    p = np.asarray(anchors)
    offsets = centroids(image, p, 0.65 / SCALE, search=3) - centroids(
        ref, p, 0.65 / SCALE, search=3
    )
    ok = np.all(np.isfinite(offsets), axis=1) & (np.linalg.norm(offsets, axis=1) * SCALE < 0.45)
    if ok.sum() < 5:
        raise ValueError("Fewer than five stable HAWK-I reference centroids")
    displacement = np.median(offsets[ok], axis=0)
    registered = convolve(image, -displacement[::-1], 0.0)
    comparisons = [
        aperture(registered, x, y, *RADIUS)[0] / aperture(ref, x, y, *RADIUS)[0] for x, y in p[ok]
    ]
    comparisons = [r for r in comparisons if np.isfinite(r) and r > 0]
    if len(comparisons) < 6:
        raise ValueError("Insufficient matched HAWK-I calibration sources")
    gain = float(np.median(comparisons))
    if not 0.50 < gain < 1.50:
        raise ValueError(f"HAWK-I flux scale disagrees with the HUGS calibration: {gain:g}")
    match = dict(
        anchors=p[ok].tolist(),
        new_minus_hugs_offset_arcsec=(displacement * SCALE).tolist(),
        median_absolute_anchor_residual_arcsec=float(
            np.median(np.linalg.norm(offsets[ok] - displacement, axis=1)) * SCALE
        ),
    )
    return registered / gain, dict(
        reference_aperture_ratios=comparisons,
        applied_gain=gain,
        registration=match,
    )


def aperture_stat(image, point, controls):
    values = np.array([aperture(image, *xy, *RADIUS)[0] for xy in controls])
    summary = summarize(aperture(image, *point, *RADIUS)[0], values)
    return summary, values


def stack(entries):
    arrays, weights = zip(*entries, strict=True)
    values = np.array(arrays)
    good = np.isfinite(values)
    w = np.array(weights)[:, None, None]
    weight = (good * w).sum(axis=0)
    return np.divide(
        np.sum(np.where(good, values, 0) * w, axis=0),
        weight,
        where=weight > 0,
        out=np.full(values.shape[1:], np.nan),
    )


def difference_stats(image, positions, controls):
    result = {}
    for i, key in enumerate(("jwst_position", "nearby_galaxy")):
        phot, blank = aperture_stat(image, positions[i], controls + (positions[i] - positions[0]))
        result[key] = {k: v for k, v in phot.items() if k != "control_points_njy"}
        if i == 0:
            control_scores = (blank - phot["center_njy"]) / phot["error_njy"]
    for name in ("gaussian", "moffat"):
        observed = joint(image, *positions, SMOOTHED_FWHM / SCALE, 2.45 / SCALE, name)
        blank = np.array(
            [
                joint(
                    image,
                    xy,
                    xy + positions[1] - positions[0],
                    SMOOTHED_FWHM / SCALE,
                    2.45 / SCALE,
                    name,
                )
                for xy in controls
            ]
        )
        results = [summarize(a, blank[:, i]) for i, a in enumerate(observed)]
        result[name] = [{k: r[k] for k in ("signed_njy", "error_njy", "controls")} for r in results]
    return result, control_scores


def peak_across_nights(nights, control_scores):
    scores = np.asarray(control_scores)
    target = np.array(
        [
            r["difference"]["jwst_position"]["signed_njy"]
            / r["difference"]["jwst_position"]["error_njy"]
            for r in nights
        ]
    )
    strongest = int(np.argmax(abs(target)))
    complete = np.all(np.isfinite(scores), axis=0)
    control_peaks = np.max(abs(scores[:, complete]), axis=0)
    return dict(
        date_utc=nights[strongest]["date_utc"],
        signed_local_scatter=float(target[strongest]),
        complete_control_positions=int(complete.sum()),
        controls_at_least_as_extreme=int((control_peaks >= abs(target[strongest])).sum()),
    )


def trials(image, positions, controls):
    stat, blank = aperture_stat(image, positions[0], controls)
    valid = np.flatnonzero(np.isfinite(blank))
    selected = valid[np.linspace(0, len(valid) - 1, min(len(valid), 64), dtype=int)]
    level = stat["center_njy"] + 5 * stat["error_njy"]
    output = {}
    for name in ("gaussian", "moffat"):
        sites = np.vstack([positions[0], controls[selected]])
        measures = np.array(
            [
                recovered_apertures(image, xy, SMOOTHED_FWHM / SCALE, name, RADIUS, INGAIN)
                for xy in sites
            ]
        )
        expected = np.r_[stat["original_njy"], blank[selected]]
        if not np.allclose(measures[:, 0], expected, atol=1e-4):
            raise ValueError(
                "Zero-flux HAWK-I injections did not reproduce the aperture photometry"
            )
        detected = measures >= level
        output[name] = [
            dict(
                input_njy=f,
                at_target=bool(at_target),
                recovered_controls=int(k),
                control_trials=len(selected),
            )
            for f, at_target, k in zip(INGAIN, detected[0], detected[1:].sum(axis=0), strict=True)
        ]
    return output


def render(records, panels, positions):
    fig = Figure(figsize=(10.8, 7.4), layout="constrained")
    gs = fig.add_gridspec(3, 3, height_ratios=(1.25, 1, 1))
    timeline = fig.add_subplot(gs[0, :])
    dates = Time([r["date_utc"] for r in records], scale="utc").to_datetime()
    for key, color, label in (
        ("jwst_position", "#0f766e", "JWST position"),
        ("nearby_galaxy", "#a16207", "JADES 103483"),
    ):
        q = [r["difference"][key] for r in records]
        timeline.errorbar(
            dates,
            [r["signed_njy"] for r in q],
            yerr=[r["error_njy"] for r in q],
            fmt="o",
            ms=4,
            capsize=3,
            color=color,
            label=label,
        )
    timeline.axvline(
        Time("2011-01-27", scale="utc").to_datetime(),
        ls="--",
        color="#7c3aed",
        label="VISTA H residual",
    )
    timeline.axhline(0, color="#94a3b8", lw=0.8)
    timeline.set(ylabel="Ks change from other nights (nJy)")
    timeline.legend(ncols=3, fontsize=8)
    half = 28
    cut = np.s_[CENTER - half : CENTER + half + 1, CENTER - half : CENTER + half + 1]
    lim = (half + 0.5) * SCALE
    for i, (date, values) in enumerate(panels.items()):
        for j, (img, title) in enumerate(
            zip(values, ("Observed Ks", "Night minus reference"), strict=True)
        ):
            ax = fig.add_subplot(gs[1 + j, i])
            stamp = img[cut]
            h = np.nanpercentile(abs(stamp), 98.5)
            ax.imshow(
                stamp,
                origin="lower",
                extent=(-lim, lim, -lim, lim),
                interpolation="nearest",
                cmap="gray" if j == 0 else "RdBu_r",
                vmin=-h if j else -h / 4,
                vmax=h,
            )
            for p, c in zip(positions, ("#2dd4bf", "#fbbf24"), strict=True):
                ax.add_patch(
                    Circle(
                        (p - positions[0]) * SCALE, RADIUS[0] * SCALE, color=c, fill=False, lw=1.4
                    )
                )
            ax.set(
                title=f"{date} · {title}",
                xlabel="West offset (arcsec)",
                ylabel="North offset (arcsec)",
            )
    fig.suptitle("VLT HAWK-I Ks observing blocks around the January 2011 VISTA residual")
    return fig


def main():
    archived, context, vista = [
        json.loads(p.read_text(encoding="utf-8")) for p in (INPUT, MUSE, VISTA)
    ]
    target = SkyCoord(*archived["target_icrs_deg"], unit="deg")
    neighbor = SkyCoord(*context["neighbor_icrs_deg"], unit="deg")
    east, north = target.spherical_offsets_to(neighbor)
    positions = np.array(
        [(CENTER, CENTER), (CENTER - east.arcsec / SCALE, CENTER + north.arcsec / SCALE)]
    )
    x, y = np.meshgrid(GRID * SCALE, GRID * SCALE)
    sky = target.spherical_offsets_by(-x * u.arcsec, y * u.arcsec)
    ref, reference_receipt = hugs_reference(sky)
    controls = np.array(
        [
            (CENTER + x, CENTER + y)
            for x in range(-110, 111, 11)
            for y in range(-110, 111, 11)
            if np.hypot(x, y) * SCALE >= 3.5
        ]
    )
    groups = defaultdict(list)
    records = []
    used = set()
    for row in archived["products"]:
        meta = row["metadata"]
        record, image = extract(row, target, sky)
        features = dict(
            dp_id=meta["dp_id"], utc_start=meta["utc_start"], utc_end=meta["utc_end"], **record
        )
        if image is not None:
            parents = set(row["datalink"]["progenitors"]) if row.get("datalink") else set()
            if used.intersection(parents):
                raise ValueError("HAWK-I observing blocks repeat raw exposure inputs")
            used.update(parents)
            try:
                aligned, numbers = register(image, ref, np.hypot(x, y))
                stat, _ = aperture_stat(aligned, positions[0], controls)
            except ValueError as exc:
                features.update(status="registration or calibration failed", reason=str(exc))
            else:
                if stat["error_njy"] is None or stat["signed_njy"] is None:
                    features.update(status="local aperture coverage insufficient")
                else:
                    date = meta["utc_start"][:10]
                    groups[date].append((aligned, stat["error_njy"] ** -2, meta["dp_id"]))
                    features.update(status="used", calibration=numbers, progenitors=len(parents))
        records.append(features)
        print(meta["utc_start"], meta["dp_id"], features["status"], flush=True)
    stacked = {k: stack([(im, w) for im, w, _ in rows]) for k, rows in groups.items()}
    weights = {
        k: aperture_stat(im, positions[0], controls)[0]["error_njy"] ** -2
        for k, im in stacked.items()
    }
    if len(stacked) < 6:
        raise ValueError("Fewer than six usable HAWK-I nights for a temporal baseline")
    exact = vista["peak_controls"]["strongest_date_utc"]
    epoch = Time(exact, scale="utc")
    ordered = sorted(stacked, key=lambda d: abs((Time(d, scale="utc") - epoch).to_value("day")))
    selected = set([d for d in ordered if d < exact][:2] + [d for d in ordered if d > exact][:1])
    output, panels, control_scores = [], {}, []
    for date, science in sorted(stacked.items()):
        reference = stack([(frame, weights[k]) for k, frame in stacked.items() if k != date])
        difference = science - reference
        photo, blank_scores = difference_stats(difference, positions, controls)
        limits = trials(difference, positions, controls) if date in selected else None
        row = dict(
            date_utc=date,
            observing_blocks=[q[2] for q in groups[date]],
            difference=photo,
            days_from_vista_utc_date=float((Time(date, scale="utc") - epoch).to_value("day")),
            recovery=limits,
        )
        output.append(row)
        control_scores.append(blank_scores)
        if date in selected:
            panels[date] = (science, difference)
    out = FIGURES / f"{TAG}.png"
    save_figure(render(output, panels, positions), out)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            inputs={p.name: digest(p) for p in (INPUT, HUGS, MUSE, VISTA)},
            target_icrs_deg=archived["target_icrs_deg"],
            neighbor_icrs_deg=context["neighbor_icrs_deg"],
            source_date_utc=exact,
            comparison_reference="leave-one-night-out same-band stack",
            hugs_alignment_reference=reference_receipt,
            vega_zero_point_jy=KS_VEGA_JY,
            filter_calibration=SVO,
            block_audits=records,
            nightly=output,
            psf_fwhm_arcsec=SMOOTHED_FWHM,
            strongest_night_and_spatial_controls=peak_across_nights(output, control_scores),
            figure=dict(path=out.relative_to(ROOT).as_posix(), sha256=digest(out)),
            aperture_radius_arcsec=float(RADIUS[0] * SCALE),
            scope="Historical Ks visits surrounding the VISTA H residual. HUGS is used for photometric and "
            "registration checks only. Nightly differences share reference observations. "
            "Simulated point sources are added to final difference images without additional shot noise. "
            "Recovery uses a five-local-scatter aperture threshold and correlated spatial controls.",
        ),
    )


if __name__ == "__main__":
    main()
