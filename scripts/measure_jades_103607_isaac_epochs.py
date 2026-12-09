"""Reduce jittered VLT/ISAAC J-band frames into separate historical epochs."""

import argparse
import json
import shutil
import subprocess
import warnings
from collections import defaultdict
from io import BytesIO
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.fits.verify import VerifyWarning
from astropy.wcs import WCS
from download_jades_103607_isaac_epochs import TAG as INVENTORY
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator
from measure_jades_103607_miri_followup import aperture, finite
from measure_jades_103607_vlt_nir import joint, photometric_factor, signed_difference, summarize
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_epoch_candidate import pixel_scale, verified_path
from scipy.ndimage import affine_transform, gaussian_filter, maximum_filter
from scipy.signal import fftconvolve
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_isaac_j_epochs"
NEIGHBOR_CONTEXT = OUT / "module_b_001_muse_cube.json"
ACS_CONTEXT = OUT / "module_b_001_hst_acs_goods_epochs.json"
RADII = np.array([0.6, 1.72, 2.38])
EDGE_PIXELS = 7
CALIBRATOR_MIN = 8
SEARCH_PIXELS = 160


def world(header):
    header = header.copy()
    if "RADECSYS" in header:
        header["RADESYS"] = header.pop("RADECSYS")
    for row in (1, 2):
        for col in (1, 2):
            old = f"PC{row:03d}{col:03d}"
            if old in header:
                header[f"PC{row}_{col}"] = header.pop(old)
    return WCS(header, fix=False).celestial


def open_raw(path, gzip_program):
    with path.open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x9d"
    if not compressed:
        return fits.open(path)
    if gzip_program:
        content = subprocess.run(
            [gzip_program, "-dc", str(path)],
            capture_output=True,
            check=True,
            timeout=25,
        ).stdout
    else:
        from unlzw3 import unlzw

        content = unlzw(path)
    return fits.open(BytesIO(content))


def raw_frame(product, tile, gzip_program, *, band="J"):
    path = verified_path(product)
    with open_raw(path, gzip_program) as hdus:
        h = hdus[0].header
        if (h["ARCFILE"], h["OBJECT"], h["ESO INS FILT1 NAME"], h["ESO DPR TYPE"]) != (
            product["id"] + ".fits",
            tile,
            band,
            "OBJECT",
        ):
            raise ValueError(f"Unexpected ISAAC exposure identity for {path.name}")
        data = np.array(hdus[0].data, dtype=np.float32)
        if data.shape != (1024, 1024):
            raise ValueError(f"Unexpected ISAAC detector shape for {path.name}")
        return dict(
            id=product["id"],
            utc=h["DATE-OBS"],
            mjd=float(h["MJD-OBS"]),
            template=h["ESO TPL START"],
            ob=int(h["ESO OBS ID"]),
            time_s=float(h["ESO DET DIT"]) * int(h["ESO DET NDIT"]),
            offset_xy=np.array([h["ESO SEQ CUMOFFSETX"], h["ESO SEQ CUMOFFSETY"]], float),
            frame=world(h),
            data=data,
        )


def affine_between(reference, native, shape):
    ny, nx = shape
    points_yx = np.array([[0, 0], [ny - 1, 0], [0, nx - 1], [ny - 1, nx - 1], [ny / 2, nx / 2]])
    sky = reference.pixel_to_world(*points_yx.T[::-1])
    mapped = np.asarray(native.world_to_pixel(sky)).T[:, ::-1]
    design = np.column_stack((points_yx, np.ones(len(points_yx))))
    fit = np.linalg.lstsq(design, mapped, rcond=None)[0].T
    error = np.hypot(*(design @ fit.T - mapped).T).max()
    if error > 0.15:
        raise ValueError(f"Header tangent-plane mapping error {error:.3f} pixel")
    return fit[:, :2], fit[:, 2]


def highpass(image, clip_sigma):
    sample = np.nan_to_num(image, nan=0.0)
    feature = gaussian_filter(sample, 0.75) - gaussian_filter(sample, 4.0)
    scatter = robust_sigma(feature[::4, ::4].ravel(), 50)
    if not np.isfinite(scatter) or scatter <= 0:
        return np.zeros_like(feature)
    return np.clip(feature / scatter, -clip_sigma, clip_sigma)


def alignment(image, matrix, offset, origin_yx, template, *, expected_yx=None,
              search_radius=SEARCH_PIXELS):
    patch = affine_transform(
        image,
        matrix,
        offset + matrix @ origin_yx,
        output_shape=template.shape,
        order=1,
        mode="constant",
        cval=0.0,
        prefilter=False,
    )
    xcorr = fftconvolve(highpass(patch, 12), template[::-1, ::-1], mode="full")
    center = np.array(template.shape) - 1
    r = search_radius
    search_center = center if expected_yx is None else center + np.rint(expected_yx).astype(int)
    yc, xc = search_center
    window = xcorr[yc - r : yc + r + 1, xc - r : xc + r + 1]
    ny, nx = center
    background = xcorr[ny - SEARCH_PIXELS : ny + SEARCH_PIXELS + 1,
                       nx - SEARCH_PIXELS : nx + SEARCH_PIXELS + 1]
    peak = np.array(np.unravel_index(np.argmax(window), window.shape))
    margin = np.hypot(*np.indices(window.shape) - peak[:, None, None]) > 4
    strongest = float(window[tuple(peak)])
    competing = float(np.max(window[margin]))
    significance = finite(
        (strongest - np.median(background)) / max(robust_sigma(background.ravel(), 50), 1e-6)
    )
    ratio = finite(strongest / competing) if competing > 0 else None
    if min(peak.min(), 2 * r - peak.max()) < 1 or significance < 6 or (ratio and ratio < 1.17):
        return None, significance, ratio
    subpixel = []
    for dimension in range(2):
        direction = np.eye(2, dtype=int)[dimension]
        left, right = window[tuple(peak - direction)], window[tuple(peak + direction)]
        subpixel.append(
            np.clip(0.5 * (left - right) / min(left + right - 2 * strongest, -1e-9), -0.5, 0.5)
        )
    return peak - r + subpixel + (search_center - center), significance, ratio


def center_slices(shape, width):
    return tuple(slice((size - width) // 2, (size + width) // 2) for size in shape)


def sky_frames(frames, *, donor_count=12, min_offset=22):
    raw = np.asarray([frame["data"] for frame in frames], np.float32)
    level = np.median(raw[:, ::4, ::4], axis=(1, 2))
    timestamps = np.array([frame["mjd"] for frame in frames])
    offsets = np.array([frame["offset_xy"] for frame in frames])
    for i, image in enumerate(raw):
        separation = np.hypot(*(offsets - offsets[i]).T)
        possible = np.flatnonzero(separation >= min_offset)
        order = np.argsort(abs(timestamps[possible] - timestamps[i]))
        indices = possible[order[:donor_count]]
        if len(indices) < 6:
            yield None
            continue
        # Divide each detector frame by its sky level before estimating the sky pattern.
        sky = np.median(raw[indices] / level[indices, None, None], axis=0) * level[i]
        reduced = (image - sky).astype(np.float32)
        for view in (
            reduced[:EDGE_PIXELS],
            reduced[-EDGE_PIXELS:],
            reduced[:, :EDGE_PIXELS],
            reduced[:, -EDGE_PIXELS:],
        ):
            view[:] = np.nan
        yield reduced


def calibrator_positions(image, target_xy, scale):
    # Clipping flattens bright source cores and turns several pixels into tied maxima.
    feature = highpass(image, np.inf)
    peaks = (feature == maximum_filter(feature, size=13)) & (feature > 13)
    y, x = np.nonzero(peaks)
    positions = []
    for i in np.argsort(feature[y, x])[::-1]:
        px, py = x[i], y[i]
        if np.hypot(px - target_xy[0], py - target_xy[1]) * scale < 10:
            continue
        if any(np.hypot(px - xx, py - yy) * scale < 4.2 for xx, yy, _ in positions):
            continue
        value, fraction = aperture(image, px, py, *(np.array([1.05, 1.65, 2.1]) / scale))
        width = growth_fwhm(image, px, py, scale)
        if np.isfinite(value) and value > 0 and fraction > 0.99 and 0.2 <= width <= 1.5:
            positions.append((float(px), float(py), float(value)))
        if len(positions) == 100:
            break
    return positions


def growth_fwhm(image, x, y, scale):
    core, _ = aperture(image, x, y, *(np.array([0.26, 1.65, 2.1]) / scale))
    outer, _ = aperture(image, x, y, *(np.array([1.05, 1.65, 2.1]) / scale))
    if not 0 < core < outer:
        return np.nan
    # Equivalent Gaussian seeing inferred from the inner/outer aperture ratio.
    return 0.26 * np.sqrt(-4 * np.log(2) / np.log1p(-core / outer))


def calibrate(image, anchors, scale):
    samples, seeing = [], []
    for x, y, reference in anchors:
        current, _ = aperture(image, x, y, *(np.array([1.05, 1.65, 2.1]) / scale))
        if np.isfinite(current) and current > 0:
            samples.append(reference / current)
            seeing.append(growth_fwhm(image, x, y, scale))
    samples, seeing = np.asarray(samples), np.asarray(seeing)
    if len(samples) < CALIBRATOR_MIN:
        return None
    center = np.median(samples)
    scatter = robust_sigma(samples, CALIBRATOR_MIN)
    res = abs(samples - center) <= max(3 * scatter, 0.10 * center)
    if res.sum() < CALIBRATOR_MIN:
        return None
    factor = np.median(samples[res])
    deviation = robust_sigma(samples[res], CALIBRATOR_MIN)
    seeing = seeing[res & np.isfinite(seeing) & (seeing >= 0.22) & (seeing <= 1.7)]
    return dict(
        njy_per_count=float(factor),
        calibrators=int(res.sum()),
        calibrator_relative_scatter=finite(deviation / factor),
        effective_fwhm_arcsec=finite(np.median(seeing)) if len(seeing) >= 5 else None,
    )


def register(raw, ref, image, target_xy, anchors, scale, *, sky_reducer=sky_frames,
             aligner=alignment):
    crop = center_slices(image.shape, 700)
    origin = np.array([bound.start for bound in crop])
    template = highpass(image[crop], 20)
    grouped = defaultdict(list)
    for frame in raw:
        grouped[frame["template"]].append(frame)
    records, coadds = [], defaultdict(list)
    for frames in grouped.values():
        for frame, reduced in zip(frames, sky_reducer(frames), strict=True):
            matrix, offset = affine_between(ref, frame["frame"], image.shape)
            xy = (matrix @ target_xy[::-1] + offset)[::-1]
            record = {key: frame[key] for key in ("id", "utc", "mjd", "ob", "template", "time_s")}
            record["nominal_target_xy"] = xy.tolist()
            records.append(record)
            if reduced is None:
                record["status"] = "insufficient jitter offsets for sky"
                continue
            shift, snr, contrast = aligner(reduced, matrix, offset, origin, template)
            record.update(alignment_snr=snr, alignment_peak_ratio=contrast)
            if shift is None:
                record["status"] = "ambiguous reference alignment"
                continue
            shift_xy = (matrix @ shift)[::-1]
            native_xy = xy + shift_xy
            stamp = affine_transform(
                reduced,
                matrix,
                offset + matrix @ shift,
                output_shape=image.shape,
                order=1,
                cval=np.nan,
                prefilter=False,
            )
            scale_fit = calibrate(stamp, anchors, scale)
            record.update(alignment_shift_ref_xy=shift[::-1].tolist(), target_xy=native_xy.tolist())
            _, covered = aperture(stamp, *target_xy, *(RADII / scale))
            record["target_aperture_fraction"] = covered
            if scale_fit is None:
                record["status"] = "insufficient photometric references"
                continue
            record.update(status="registered", calibration=scale_fit)
            coadds[frame["utc"][:10]].append((record, stamp * scale_fit["njy_per_count"]))
    return records, coadds


def sample(image, hits, target_xy, neighbor_xy, controls_xy, scale, seeing):
    # The target is at a tile boundary. Retain control apertures with comparable local depth.
    ix, iy = np.asarray(np.rint(target_xy), int)
    n = int(hits[iy, ix])
    if n < 3:
        return n, {}, {}
    keep = []
    for x, y in controls_xy:
        i, j = np.asarray(np.rint([x, y]), int)
        keep.append(
            0 <= i < hits.shape[1]
            and 0 <= j < hits.shape[0]
            and max(3, 0.70 * n) <= hits[j, i] <= 1.30 * n
        )
    controls = controls_xy[np.asarray(keep)]
    positions = np.vstack([target_xy, controls])
    values = np.array([aperture(image, *p, *(RADII / scale))[0] for p in positions])
    blanks = np.full(len(controls_xy), np.nan)
    blanks[keep] = values[1:]
    result = summarize(values[0], blanks)
    profiles = {}
    if seeing is not None:
        delta = neighbor_xy - target_xy
        for profile in ("gaussian", "moffat"):
            values = np.asarray(
                [
                    joint(image, p, p + delta, seeing / scale, 2.6 / scale, profile)[0]
                    for p in positions
                ]
            )
            blanks = np.full(len(controls_xy), np.nan)
            blanks[keep] = values[1:]
            profiles[profile] = summarize(values[0], blanks)
    return n, result, profiles


def median_image(images):
    data = np.asarray(images, np.float32)
    hits = np.isfinite(data).sum(axis=0)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        image = np.nanmedian(data, axis=0)
    image[hits < 3] = np.nan
    return image, hits


def coadd_epoch(date, members, positions, scale):
    records, images = zip(*members, strict=True)
    image, hits = median_image(images)
    widths = [
        r["calibration"]["effective_fwhm_arcsec"]
        for r in records
        if r["calibration"]["effective_fwhm_arcsec"] is not None
    ]
    seeing = float(np.median(widths)) if widths else None
    center_hits, result, profiles = sample(image, hits, *positions, scale, seeing)
    usable = [(r, frame) for r, frame in members if r["target_aperture_fraction"] >= 0.95]
    usable.sort(key=lambda item: item[0]["mjd"])
    covering = [r for r, _ in usable]
    splits = []
    if len(usable) >= 6:
        for parity in (0, 1):
            members_split = usable[parity::2]
            split_image, split_hits = median_image([frame for _, frame in members_split])
            _, aperture_result, profile_result = sample(
                split_image, split_hits, *positions, scale, seeing
            )
            splits.append(
                dict(
                    input_ids=[r["id"] for r, _ in members_split],
                    aperture=aperture_result,
                    profiles=profile_result,
                )
            )
    return (
        dict(
            utc_date=date,
            input_ids=[r["id"] for r in records],
            frames_registered=len(records),
            center_pixel_frames=center_hits,
            target_frames_95pct_aperture=len(covering),
            target_exposure_s_95pct_aperture=sum(r["time_s"] for r in covering),
            target_first_last_start_utc=[covering[0]["utc"], covering[-1]["utc"]]
            if covering
            else None,
            effective_fwhm_arcsec=seeing,
            aperture=result,
            profiles=profiles,
            alternating_covering_frame_splits=splits,
            status="measured"
            if result.get("signed_njy") is not None
            else "no qualified target photometry",
        ),
        image,
        hits,
    )


def reduce_tile(tile, target, neighbor, controls, gzip_program, *, sky_reducer=sky_frames):
    with fits.open(verified_path(tile["reference"])) as hdus:
        header = hdus[0].header
        ref = world(header)
        pixels = hdus[0].data
        ref_image = np.where(pixels != 0, pixels * photometric_factor(header), np.nan)
    scale = pixel_scale(ref)
    positions = tuple(
        np.asarray(ref.world_to_pixel(point)).T for point in (target, neighbor, controls)
    )
    anchors = calibrator_positions(ref_image, positions[0], scale)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Verification reported errors:", category=VerifyWarning
        )
        warnings.filterwarnings(
            "ignore", message="Card 'ESO DET CHIP PXSPACE'", category=VerifyWarning
        )
        warnings.filterwarnings(
            "ignore",
            message="Note: astropy.io.fits uses zero-based indexing.",
            category=VerifyWarning,
        )
        frames = [
            raw_frame(item, tile["tile"], gzip_program, band=tile.get("band", "J"))
            for item in tile["raw"]
        ]
    records, coadds = register(
        frames, ref, ref_image, positions[0], anchors, scale, sky_reducer=sky_reducer
    )
    night_results, images = [], []
    for date in sorted({r["utc"][:10] for r in records}):
        members = coadds.get(date)
        if not members:
            night_results.append(
                dict(
                    utc_date=date,
                    frames_registered=0,
                    target_frames_95pct_aperture=0,
                    status="no coadd passed registration and photometric scaling",
                )
            )
            continue
        row, image, hits = coadd_epoch(date, members, positions, scale)
        night_results.append(row)
        images.append((row, image, hits, positions[0], positions[1], scale))
        print(
            tile["tile"],
            date,
            row["target_frames_95pct_aperture"],
            row["status"],
            row["aperture"].get("signed_njy"),
            row["aperture"].get("error_njy"),
            flush=True,
        )
    return dict(tile=tile["tile"], raw_frames=records, nights=night_results), images


def plot(images):
    fig = Figure(figsize=(max(10, 2.35 * len(images)), 8.1), layout="constrained")
    layout = fig.add_gridspec(3, len(images), height_ratios=(1, 1, 1.15))
    photometry = fig.add_subplot(layout[2, :])
    for index, (night, pixels, hits, target, neighbor, scale) in enumerate(images):
        x, y = target
        half = int(5 / scale)
        start_x, end_x = max(0, round(x) - half), min(pixels.shape[1], round(x) + half + 1)
        start_y, end_y = max(0, round(y) - half), min(pixels.shape[0], round(y) + half + 1)
        extent = (np.array([start_x - x, end_x - x, start_y - y, end_y - y]) - 0.5) * scale
        section = np.s_[start_y:end_y, start_x:end_x]
        data = pixels[section]
        py, co = (fig.add_subplot(layout[k, index]) for k in (0, 1))
        finite_pixels = data[np.isfinite(data)]
        if finite_pixels.size:
            py.imshow(
                data,
                extent=extent,
                origin="lower",
                cmap="gray_r",
                clim=np.percentile(finite_pixels, [10, 96]),
            )
        py.set_title(night["utc_date"], fontsize=10)
        hits_ax = co.imshow(hits[section], extent=extent, origin="lower", cmap="viridis", vmin=0)
        co.set_xlabel("East-left x offset (arcsec)")
        co.set_title(f"{night['target_frames_95pct_aperture']} frames cover aperture", fontsize=9)
        fig.colorbar(hits_ax, ax=co, shrink=0.64, ticks=MaxNLocator(nbins=4, integer=True))
        if index == 0:
            py.set_ylabel("Y offset (arcsec)")
            co.set_ylabel("Y offset (arcsec)")
        for ax in (py, co):
            ax.set(xlim=(-5, 5), ylim=(-5, 5), aspect="equal")
            ax.set_facecolor("#e6eaeb")
            ax.add_patch(Circle((0, 0), 0.6, fill=False, ec="#b72b60", lw=1.25))
            ax.plot(*((neighbor - target) * scale), "x", color="#15b7ab", ms=4)
    for method, marker, color, shift in (
        ("Aperture", "o", "#2a5979", -0.14),
        ("Gaussian", "s", "#8b4c35", 0),
        ("Moffat", "D", "#5b6274", 0.14),
    ):
        points = []
        for index, (night, *_) in enumerate(images):
            measurement = (
                night["aperture"]
                if method == "Aperture"
                else night["profiles"].get(method.lower(), {})
            )
            if measurement.get("signed_njy") is not None:
                points.append((index + shift, measurement["signed_njy"], measurement["error_njy"]))
        if points:
            x, y, error = np.asarray(points).T
            photometry.errorbar(
                x,
                y,
                yerr=error,
                marker=marker,
                color=color,
                ls="none",
                lw=0.85,
                capsize=2,
                label=method,
                ms=4,
            )
    photometry.axhline(0, color=".5", lw=0.7)
    photometry.set_xticks(range(len(images)), [item[0]["utc_date"] for item in images])
    photometry.set(
        xlim=(-0.48, len(images) - 0.52),
        ylabel="Signed J-band flux (nJy)",
        title="Nightly measurements with local control scatter",
    )
    if photometry.get_legend_handles_labels()[0]:
        photometry.legend(frameon=False, ncols=3, loc="best")
    fig.suptitle("VLT/ISAAC J band near JADES 103607", fontsize=13)
    save_figure(fig, FIGURES / TAG)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--gzip", default=shutil.which("gzip"), help="gzip executable for Unix compress inputs"
    )
    args = parser.parse_args()
    path = OUT / f"{INVENTORY}.json"
    inventory = json.loads(path.read_text(encoding="utf-8"))
    if inventory["completed_tiles"] != 2:
        raise ValueError("Finish downloading both ISAAC tiles before writing the final result")
    context = json.loads(NEIGHBOR_CONTEXT.read_text(encoding="utf-8"))
    acs = json.loads(ACS_CONTEXT.read_text(encoding="utf-8"))
    if acs["position_icrs_deg"] != inventory["position_icrs_deg"]:
        raise ValueError("The ACS measurements refer to a different position")
    target = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    neighbor = SkyCoord(*context["neighbor_icrs_deg"], unit="deg")
    offset = np.arange(-28, 28.1, 2.4)
    dx, dy = np.meshgrid(offset, offset)
    include = (np.hypot(dx, dy) >= 4.5) & (np.hypot(dx, dy) <= 26)
    controls = target.spherical_offsets_by(dx[include] * u.arcsec, dy[include] * u.arcsec)
    tiles, images = [], []
    for tile in inventory["tiles"]:
        result, observed = reduce_tile(tile, target, neighbor, controls, args.gzip)
        tiles.append(result)
        images.extend(observed)
    if not images:
        raise RuntimeError("No night passed astrometric and photometric registration")
    plot(sorted(images, key=lambda entry: entry[0]["utc_date"]))
    nights = sorted(
        (n for t in tiles for n in t["nights"] if n["status"] == "measured"),
        key=lambda n: n["utc_date"],
    )
    differences = [
        dict(
            from_utc=first["utc_date"],
            to_utc=second["utc_date"],
            aperture=signed_difference(first["aperture"], second["aperture"]),
            profiles={
                method: signed_difference(value, second["profiles"][method])
                for method, value in first["profiles"].items()
                if method in second["profiles"]
            },
        )
        for i, first in enumerate(nights)
        for second in nights[i + 1 :]
    ]
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            products_sha256=text_digest(path),
            neighbor_context_sha256=text_digest(NEIGHBOR_CONTEXT),
            acs_context_sha256=text_digest(ACS_CONTEXT),
            hst_f850lp_context=[
                dict(
                    start_day_utc=row["selected"]["first_input_date"],
                    difference_njy=row["excess_njy"],
                    local_error_njy=row["empirical_scatter_njy"],
                )
                for row in acs["epochs"]
                if row["selected"]["first_input_date"].startswith("2002-")
            ],
            position_icrs_deg=inventory["position_icrs_deg"],
            neighbor_icrs_deg=context["neighbor_icrs_deg"],
            control_offsets_arcsec=np.stack([dx[include], dy[include]], axis=1).tolist(),
            tiles=tiles,
            paired_night_aperture_differences=differences,
            scope="Jitter sky estimated from nearby science frames in each template. "
            "The pilot uses no external flat or dark and scales to matched Phase 3 field apertures. "
            "Correlated sky and flat residuals can remain. The two raw-exposure lists are disjoint. "
            "Phase 3 photometric references share these exposures, and the listed aperture errors "
            "describe spatial scatter only. The Gaussian seeing estimate comes from reference-source growth curves. "
            "Alternating splits share reference and sky estimation inputs. The split check does not calibrate a false-alarm probability.",
        ),
    )


if __name__ == "__main__":
    main()
