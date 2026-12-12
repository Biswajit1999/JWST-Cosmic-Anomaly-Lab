"""Measure WISE Post-Cryo W1/W2 frames close to the January 2011 VISTA residual."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_omegacam import fetch
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import psf_integral, summarize
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_wise_vista_2011"
WISE_HISTORY = OUT / "module_b_001_wise_history.json"
VISTA_HISTORY = OUT / "module_b_001_video_h_history.json"
VISTA_PRODUCTS = OUT / "module_b_001_video_h_products.json"
ARCHIVE = "https://irsa.ipac.caltech.edu/ibe/data/wise/merge/merge_p1bm_frm"
VEGA_ZERO_JY = {1: 309.540, 2: 171.787}
MASK = 1076887130
SCALE = 2.75
AXIS = np.arange(-36, 37)
CENTER = len(AXIS) // 2
RADII = np.array([8.25, 17, 25]) / SCALE
FWHM = {1: 6.1, 2: 6.4}
INJECT = np.array([0, 0.03, 3, 10, 25, 50, 75, 100, 150, 250, 400, 650, 1000]) * 1000
CONTROLS = np.asarray(
    [
        (CENTER + x, CENTER + y)
        for x in range(-23, 24, 5)
        for y in range(-23, 24, 5)
        if np.hypot(x, y) * SCALE >= 28
    ]
)


def select_inventory(wise, date):
    (match,) = [
        g
        for g in wise["coverage"]["groups"]
        if g["first_last_utc"][0][:10] <= date <= g["first_last_utc"][1][:10]
    ]
    lo, hi = match["first_last_mjd"]
    with verified_path(wise["coverage"]["product"]).open(
        newline="", encoding="utf-8-sig"
    ) as stream:
        rows = [
            r
            for r in csv.DictReader(stream)
            if lo <= float(r["mjd_obs"]) <= hi and int(r["qual_frame"]) >= 5
        ]
    fields = ("scan_id", "frame_num", "band", "mjd_obs", "qual_frame", "image_set")
    rows = [{k: row[k] for k in fields} for row in rows]
    if set(row["image_set"] for row in rows) != {"2"} or len(rows) != match["frame_band_products"]:
        raise ValueError("The WISE visit inventory differs from the recorded Post-Cryo products")
    return sorted(rows, key=lambda r: (float(r["mjd_obs"]), r["band"]))


def cutout_response(url):
    try:
        return url, fetch(url, None)
    except requests.RequestException as initial:
        if initial.response is None or initial.response.status_code != 503:
            raise
    # The archive also serves cutouts with its default compression setting.
    default = url.removesuffix("&gzip=false")
    return default, fetch(default, None)


def exact_products(cache, rows, sky):
    params = urlencode(
        dict(center=f"{sky.ra.deg:.12f},{sky.dec.deg:.12f}", size="210arcsec", gzip="false")
    )
    cached = {(r["url"], r["path"]) for r in cache.records}
    output = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        pending = {}
        for row in rows:
            scan, frame, band = row["scan_id"], int(row["frame_num"]), int(row["band"])
            stem = f"{scan}{frame:03d}-w{band}"
            entry = dict(row, frame_band_id=stem, products={})
            output.append(entry)
            root = f"{ARCHIVE}/{scan[-2:]}/{scan}/{frame:03d}/{stem}"
            for kind, suffix in (("intensity", "int-1b.fits"), ("bitmask", "msk-1b.fits.gz")):
                url = f"{root}-{suffix}?{params}"
                name = f"wise_history/vista_2011/{stem}_{kind}.fits"
                archived = next(
                    (
                        candidate
                        for candidate in (url, url.removesuffix("&gzip=false"))
                        if (candidate, f"data/raw/{name}") in cached
                    ),
                    None,
                )
                if archived and (cache.raw / name).is_file():
                    entry["products"][kind] = receipt(cache.raw / name, archived)
                else:
                    pending[pool.submit(cutout_response, url)] = (entry, url, name, kind)
        for task in as_completed(pending):
            entry, url, name, kind = pending[task]
            try:
                url, response = task.result()
                path = cache.fetch(
                    url,
                    name,
                    survey="WISE Post-Cryo",
                    version="IRSA merge L1b",
                    kind=f"{kind}_cutout",
                    response=response,
                )
            except requests.RequestException as exc:
                entry["products"][kind] = dict(
                    url=exc.request.url if exc.request is not None else url,
                    status="request failed",
                    reason=type(exc).__name__,
                    http_status=exc.response.status_code if exc.response is not None else None,
                )
            else:
                entry["products"][kind] = receipt(path, url)
    count = sum("path" in product for row in output for product in row["products"].values())
    print(f"Retrieved {count} of {2 * len(rows)} WISE FITS products", flush=True)
    return output


def calibrated_image(row, grid):
    sci, mask = (row["products"][k] for k in ("intensity", "bitmask"))
    if not sci.get("path") or not mask.get("path"):
        return dict(status="intensity or bitmask unavailable"), None
    with fits.open(verified_path(sci)) as hdus, fits.open(verified_path(mask)) as msks:
        image, quality = hdus[0], msks[0]
        header, band = image.header, int(row["band"])
        for hdu in (image, quality):
            head = hdu.header
            if (head["SCAN"], int(head["FRNUM"]), int(head["BAND"])) != (
                row["scan_id"],
                int(row["frame_num"]),
                band,
            ) or abs(head["MJD_OBS"] - float(row["mjd_obs"])) > 1e-7:
                raise ValueError(
                    f"WISE cutout belongs to another scan frame: {row['frame_band_id']}"
                )
        if header["BUNIT"] != "DN" or image.shape != quality.shape:
            raise ValueError("Unexpected WISE intensity units or mask shape")
        wcs = WCS(header).celestial
        mask_wcs = WCS(quality.header).celestial
        x, y = wcs.world_to_pixel(grid)
        qx, qy = mask_wcs.world_to_pixel(grid)
        if not np.allclose([x, y], [qx, qy], rtol=0, atol=0.001):
            raise ValueError("WISE intensity and bitmask grids disagree")
        exposure = np.where((quality.data.astype(np.int64) & MASK) == 0, image.data, np.nan)
        sample = map_coordinates(exposure, [y, x], order=1, cval=np.nan, prefilter=False)
        pixarea = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600**2
        calibration = VEGA_ZERO_JY[band] * 1e9 * 10 ** (-0.4 * header["MAGZP"]) * SCALE**2 / pixarea
        sample = (sample - np.nanmedian(sample)) * calibration
        details = dict(
            exposure_s=header["EXPTIME"],
            midpoint_mjd=header["MJD_OBS"],
            magzp_vega=header["MAGZP"],
            grid_njy_per_dn=calibration,
        )
        if np.isfinite(sample[CENTER, CENTER]):
            return dict(details, status="usable target pixel"), sample
        return dict(details, status="target pixel masked"), None


def aperture_photometry(image):
    point = (CENTER, CENTER)
    values = np.array([aperture(image, *p, *RADII)[0] for p in CONTROLS])
    original = aperture(image, *point, *RADII)[0]
    return summarize(original, values)


def fit_profile(image, position, kernel, core):
    x, y = position
    values = image[y - 5 : y + 6, x - 5 : x + 6]
    good = core & np.isfinite(values)
    fraction = float(kernel[good].sum() / kernel[core].sum())
    if fraction < 0.80 or good.sum() < 0.60 * core.sum():
        return np.nan, fraction
    terms = kernel[good] - kernel[good].mean()
    flux = (terms @ values[good]) / (terms @ terms)
    return float(flux), fraction


def profile_photometry(image, band):
    point = (CENTER, CENTER)
    yy, xx = np.indices((11, 11)) - 5
    within = np.hypot(xx, yy) <= 5
    seeing = np.hypot(FWHM[band], 2.354820045 * SCALE / np.sqrt(6))
    results = {}
    for profile in ("gaussian", "moffat"):
        kernel = psf_integral(xx.ravel(), yy.ravel(), (0, 0), seeing / SCALE, profile).reshape(
            xx.shape
        )
        source, fraction = fit_profile(image, point, kernel, within)
        values = np.array([fit_profile(image, p, kernel, within)[0] for p in CONTROLS])
        data = summarize(source, values)
        ok = np.isfinite(values)
        data.update(psf_weight_kept=fraction, assumed_fwhm_arcsec=seeing, recovery=None)
        if data["signed_njy"] is not None and data["error_njy"]:
            # The fixed-mask least-squares amplitude is linear and has unit response to its own template.
            hits = values[ok, None] + INJECT >= data["center_njy"] + 5 * data["error_njy"]
            data["recovery"] = dict(
                threshold_sigma_local=5,
                input_njy=INJECT.tolist(),
                at_target=(data["signed_njy"] + INJECT >= 5 * data["error_njy"]).tolist(),
                recovered_controls=hits.sum(axis=0).tolist(),
                control_trials=int(ok.sum()),
            )
        results[profile] = data
    return results


def average(frames):
    data = np.asarray(frames)
    ok = np.isfinite(data)
    count = ok.sum(axis=0)
    valid = count >= np.ceil(0.6 * len(frames))
    return np.divide(
        np.where(ok, data, 0.0).sum(axis=0), count, where=valid, out=np.full(data.shape[1:], np.nan)
    )


def median_reference(frames):
    data = np.asarray(frames)
    adequate = np.isfinite(data).sum(axis=0) >= np.ceil(0.6 * len(frames))
    reference = np.full(data.shape[1:], np.nan)
    reference[adequate] = np.nanmedian(data[:, adequate], axis=0)
    return reference


def reference_outlier(rows, grids, mean, median):
    x, y = np.meshgrid(AXIS * SCALE, AXIS * SCALE)
    radius = np.hypot(x, y)
    mismatch = mean - median
    zone = np.isfinite(mismatch) & (radius > 8.25) & (radius <= 25)
    iy, ix = np.unravel_index(np.argmax(np.where(zone, abs(mismatch), -np.inf)), mean.shape)
    pixels = [
        {key: row[key] for key in ("frame_band_id", "midpoint_utc", "qual_frame")}
        | dict(grid_pixel_njy=float(grids[row["frame_band_id"]][iy, ix]))
        for row in rows
        if np.isfinite(grids[row["frame_band_id"]][iy, ix])
    ]
    return dict(
        east_north_arcsec=[float(x[iy, ix]), float(y[iy, ix])],
        arithmetic_mean_njy_per_pixel=float(mean[iy, ix]),
        median_njy_per_pixel=float(median[iy, ix]),
        frame_pixels=pixels,
        largest_absolute_contributor=max(pixels, key=lambda r: abs(r["grid_pixel_njy"]))[
            "frame_band_id"
        ],
    )


def analyze_band(band, records, grids, first, date):
    frames = [r for r in records if int(r["band"]) == band]
    (near,) = [r for r in frames if first[0] <= float(r["mjd_obs"]) <= first[1]]
    usable = [r for r in frames if r["frame_band_id"] in grids]
    refs = [r for r in usable if r["midpoint_utc"][:10] < date]
    night = [r for r in usable if r["midpoint_utc"][:10] == date]
    if len(refs) < 8 or len(night) < 2:
        raise ValueError(f"Insufficient comparison coverage for W{band}")
    key = near["frame_band_id"]
    instantaneous = grids.get(key)
    previous = [grids[r["frame_band_id"]] for r in refs]
    mean = average(previous)
    prior = median_reference(previous)
    nightly = average([grids[r["frame_band_id"]] for r in night])
    exact_diff = instantaneous - prior if instantaneous is not None else None
    exact_mean_diff = instantaneous - mean if instantaneous is not None else None
    night_diff = nightly - prior
    result = dict(
        closest_frame=key,
        closest_frame_status=near["status"],
        previous_utc_date_frames=[r["frame_band_id"] for r in refs],
        event_utc_date_frames=[r["frame_band_id"] for r in night],
        closest_frame_aperture=aperture_photometry(instantaneous)
        if instantaneous is not None
        else None,
        closest_minus_previous_aperture=aperture_photometry(exact_diff)
        if exact_diff is not None
        else None,
        event_date_minus_previous_aperture=aperture_photometry(night_diff),
        closest_minus_previous=profile_photometry(exact_diff, band)
        if exact_diff is not None
        else None,
        event_date_minus_previous=profile_photometry(night_diff, band),
        closest_minus_arithmetic_reference=profile_photometry(exact_mean_diff, band)
        if exact_mean_diff is not None
        else None,
        event_date_minus_arithmetic_reference=profile_photometry(nightly - mean, band),
        per_event_frame_minus_median={
            r["frame_band_id"]: profile_photometry(grids[r["frame_band_id"]] - prior, band)
            for r in night
        },
        brightest_reference_mismatch=reference_outlier(refs, grids, mean, prior),
    )
    return result, (instantaneous, prior, exact_mean_diff, exact_diff)


def plot(display, results):
    fig = Figure(figsize=(13.4, 7.0), layout="constrained")
    axes = fig.subplots(2, 4)
    half = 19
    extent = (half + 0.5) * SCALE
    for band, panels in display.items():
        for ax, img, title in zip(
            axes[band - 1],
            panels,
            (
                "27 Jan at 02:07 UTC",
                "26 Jan median reference",
                "Minus mean reference",
                "Minus median reference",
            ),
            strict=True,
        ):
            if img is None:
                ax.set(title=f"W{band} · {title}")
                ax.text(
                    0.5, 0.5, "Frame unavailable", ha="center", va="center", transform=ax.transAxes
                )
                ax.set_axis_off()
                continue
            shown = img[CENTER - half : CENTER + half + 1, CENTER - half : CENTER + half + 1]
            level = np.nanpercentile(np.abs(shown), 98.0)
            ax.imshow(
                shown,
                origin="lower",
                extent=(-extent, extent, -extent, extent),
                cmap="RdBu_r" if title.startswith("Minus") else "gray",
                vmin=-level,
                vmax=level,
            )
            ax.add_patch(Circle((0, 0), RADII[0] * SCALE, ec="#10b981", fc="none", lw=1.5))
            ax.set(
                title=f"W{band} · {title}",
                xlabel="East offset (arcsec)",
                ylabel="North offset (arcsec)",
            )
        for ax, key in zip(
            axes[band - 1, 2:],
            ("closest_minus_arithmetic_reference", "closest_minus_previous"),
            strict=True,
        ):
            measured = results[str(band)][key]
            if measured is None:
                continue
            q = measured["gaussian"]
            annotation = (
                "Point-source fit unavailable"
                if q["signed_njy"] is None
                else f"{q['signed_njy'] / 1000:+.0f} ± {q['error_njy'] / 1000:.0f} µJy"
            )
            ax.text(
                0.02,
                0.98,
                annotation,
                transform=ax.transAxes,
                va="top",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85),
            )
    fig.suptitle("Observed WISE Post-Cryo frames at JADES 103607 · 27 January 2011")
    return fig


def main():
    wise, vista, pawprints = [
        json.loads(p.read_text(encoding="utf-8"))
        for p in (WISE_HISTORY, VISTA_HISTORY, VISTA_PRODUCTS)
    ]
    position = vista["position_icrs_deg"]
    if position != wise["position_icrs_deg"] or position != pawprints["position_icrs_deg"]:
        raise ValueError("WISE and VISTA analyses used different sky positions")
    target = SkyCoord(*position, unit="deg")
    date = vista["peak_controls"]["strongest_date_utc"]
    pawprint_rows = [r for r in pawprints["products"] if r["start_utc"][:10] == date]
    first = min(pawprint_rows, key=lambda r: r["start_utc"])
    span = Time([first["start_utc"], first["stop_utc"]], scale="utc").mjd
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    selected = select_inventory(wise, date)
    selected.sort(key=lambda r: abs(float(r["mjd_obs"]) - span.mean()))
    rows = exact_products(cache, selected, target)
    axis = AXIS * SCALE * u.arcsec
    grid = target.spherical_offsets_by(*np.meshgrid(axis, axis))
    records, grids = [], {}
    for row in rows:
        metadata, img = calibrated_image(row, grid)
        midpoint = Time(float(row["mjd_obs"]), format="mjd", scale="utc").isot
        records.append(dict(row, **metadata, midpoint_utc=midpoint))
        if img is not None:
            grids[row["frame_band_id"]] = img
    found = {band: analyze_band(band, records, grids, span, date) for band in (1, 2)}
    results = {str(k): value[0] for k, value in found.items()}
    fig = FIGURES / f"{TAG}.png"
    save_figure(plot({k: value[1] for k, value in found.items()}, results), fig)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            inputs={p.name: digest(p) for p in (WISE_HISTORY, VISTA_HISTORY, VISTA_PRODUCTS)},
            target_icrs_deg=position,
            date_utc=date,
            first_vista_pawprint=first["product_id"],
            first_vista_pawprint_span_utc=[first["start_utc"], first["stop_utc"]],
            first_vista_raw_start_times_utc=[
                k.removeprefix("VCAM.") for k in first["links"]["progenitors"]
            ],
            wise_inventory=wise["coverage"]["product"],
            band_results=results,
            frame_audits=records,
            calibration_vega_zero_jy=VEGA_ZERO_JY,
            wide_aperture_radius_arcsec=RADII[0] * SCALE,
            bitmask=MASK,
            figure=dict(path=fig.relative_to(ROOT).as_posix(), sha256=digest(fig)),
            scope="The WISE frameset time is the boresight midpoint. The ESO pawprint span includes gaps "
            "between native dither exposures. WISE is confused with neighbouring galaxies at this "
            "resolution. Differences use header registration and a per-pixel median prior-date reference, "
            "with the arithmetic-mean reference retained as a contamination diagnostic. "
            "Fixed-centre point-source fits use the measured pixels and a local constant background. "
            "Recovery uses the linear response to the fitted profile and local control positions.",
        ),
    )


if __name__ == "__main__":
    main()
