"""Measure newly public ZTF science images before the October JWST bright visit."""

import csv
import json
from collections import defaultdict
from datetime import datetime, timezone
from urllib.parse import urlencode

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from check_jades_103607_ztf import IBE, SOURCE
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.dates import DateFormatter
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from scipy.special import ndtr
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

STEM = "module_b_001_ztf_october"
SCI = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/"
WINDOW = ("2026-10-01", "2026-11-27")
COLUMNS = (
    "pid", "expid", "obsjd", "obsdate", "ipac_pub_date", "filtercode", "maglimit", "infobits",
    "field", "ccdid", "qid", "filefracday", "imgtypecode", "seeing", "exptime",
)
BAD_BITS = 6141
SOURCE_BITS = 2050
BETA = 3.0
COLORS = {"zg": "#247153", "zr": "#a03739", "zi": "#713ea5"}


def receipt(path, url):
    return dict(path=path.relative_to(ROOT).as_posix(), sha256=digest(path), url=url)


def public_science(cache, sky):
    lo, hi = Time(WINDOW, scale="utc").jd
    params = dict(POS=f"{sky.ra.deg},{sky.dec.deg}", COLUMNS=",".join(COLUMNS), INTERSECT="CENTER",
                  CT="csv", WHERE=f"obsjd >= {lo:.1f} AND obsjd < {hi:.1f}")
    url = IBE + "?" + urlencode(params)
    path = cache.fetch(url, f"metadata/{STEM}_center.csv", survey="ZTF / IRSA",
                       version="IBE calibrated science quadrants", kind="observed_detector_footprint_metadata")
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None or not set(COLUMNS).issubset(reader.fieldnames):
            raise ValueError("Unexpected ZTF archive result schema")
        rows = sorted(reader, key=lambda row: float(row["obsjd"]))
    if len({row["expid"] for row in rows}) != len(rows):
        raise ValueError("Unexpected duplicate exposures at the target")
    now = datetime.now(timezone.utc)
    selected = [r for r in rows if r["ipac_pub_date"] not in ("", "null")
                and datetime.fromisoformat(r["ipac_pub_date"]) <= now and int(r["infobits"]) == 0]
    return rows, selected, receipt(path, url)


def ztf_cutout(cache, row, sky, suffix):
    obs = row["filefracday"]
    stem = f"ztf_{obs}_{int(row['field']):06d}_{row['filtercode']}_c{int(row['ccdid']):02d}"
    name = f"{stem}_{row['imgtypecode']}_q{row['qid']}_{suffix}.fits"
    params = urlencode(dict(center=f"{sky.ra.deg:.9f},{sky.dec.deg:.9f}", size="210arcsec", gzip="false"))
    url = f"{SCI}{obs[:4]}/{obs[4:8]}/{obs[8:]}/{name}?{params}"
    path = cache.fetch(url, "ztf/near_event/" + name, survey="ZTF / IRSA", version="public calibrated IBE",
                       kind="observed_fits_cutout")
    with fits.open(path) as hdus:
        values, header = hdus[0].data.copy(), hdus[0].header.copy()
    if abs(float(row["obsjd"]) - header["OBSJD"]) > 1e-7 or header["FILTER"][-1] != row["filtercode"][-1]:
        raise ValueError(f"Archive metadata and FITS file disagree for {name}")
    return values, header, receipt(path, url)


def profiles(x, y, fwhm):
    sigma = fwhm / (2 * np.sqrt(2 * np.log(2)))
    a = fwhm / (2 * np.sqrt(2**(1 / BETA) - 1))
    gx = ndtr((x + .5) / sigma) - ndtr((x - .5) / sigma)
    gy = ndtr((y + .5) / sigma) - ndtr((y - .5) / sigma)
    subs = (np.arange(5) + .5) / 5 - .5
    r2 = (x[..., None, None] + subs[:, None])**2 + (y[..., None, None] + subs[None, :])**2
    moffat = ((1 + r2 / a**2)**(-BETA)).mean(axis=(-1, -2)) * (BETA - 1) / (np.pi * a**2)
    return {"gaussian": gx * gy, "moffat": moffat}


def fit_position(data, flags, centre, fwhm, *, clean_control=False):
    x0, y0 = centre
    half = max(6, int(np.ceil(3 * fwhm)))
    ix, iy = round(x0), round(y0)
    if min(ix, iy, data.shape[1] - ix - 1, data.shape[0] - iy - 1) < half:
        return None
    x, y = np.meshgrid(np.arange(ix - half, ix + half + 1) - x0,
                       np.arange(iy - half, iy + half + 1) - y0)
    view = np.s_[iy - half:iy + half + 1, ix - half:ix + half + 1]
    values, bits = data[view], flags[view]
    radius = np.hypot(x, y)
    good = np.isfinite(values) & ((bits & BAD_BITS) == 0)
    core = radius <= fwhm
    if good[core].mean() < .8 or good.mean() < .8:
        return None
    if clean_control and np.any((bits[radius <= 1.5 * fwhm] & SOURCE_BITS) != 0):
        return None
    p = profiles(x[good], y[good], fwhm)
    sky = np.column_stack((np.ones(int(good.sum())), x[good], y[good]))
    fits_out = {}
    for name, shape in p.items():
        design = np.column_stack((shape, sky))
        opt = np.linalg.pinv(design)[0]
        fits_out[name] = dict(dn=float(opt @ values[good]),
                              response={label: float(opt @ source) for label, source in p.items()})
    return fits_out


def evaluate(row, cache, sky, first_jwst):
    data, h, science = ztf_cutout(cache, row, sky, "sciimg")
    mask, mh, quality = ztf_cutout(cache, row, sky, "mskimg")
    wcs = WCS(h).celestial
    control_wcs = WCS(mh).celestial
    x0, y0 = map(float, wcs.world_to_pixel(sky))
    if data.shape != mask.shape or not np.allclose((x0, y0), control_wcs.world_to_pixel(sky), atol=1e-4, rtol=0):
        raise ValueError("ZTF science and mask cutouts are not registered")
    scale = float(np.sqrt(np.prod(proj_plane_pixel_scales(wcs))) * 3600)
    fwhm = float(h["SEEING"]) / scale
    flags = mask.astype(np.int64)
    if not np.array_equal(flags, mask):
        raise ValueError("ZTF quality image does not contain integer bit masks")
    target = fit_position(data, flags, (x0, y0), fwhm)
    if target is None:
        raise ValueError(f"Target core failed the mask or coverage check in {row['expid']}")
    xy = [(x, y) for x in np.arange(-80, 81, 16) for y in np.arange(-80, 81, 16)
          if 18 <= np.hypot(x, y) <= 85]
    blank = [(dx, dy, v) for dx, dy in xy
             if (v := fit_position(data, flags, (x0 + dx / scale, y0 + dy / scale), fwhm, clean_control=True)) is not None]
    if len(blank) < 30:
        raise ValueError("Too few blank apertures passed the ZTF control mask")
    conversion = 3631e6 * 10**(-.4 * float(h["MAGZP"]))
    measurements = {}
    for name, fit in target.items():
        controls = np.array([v[name]["dn"] * conversion for _, _, v in blank])
        median = float(np.median(controls))
        sigma = float(1.4826 * np.median(abs(controls - median)))
        if not sigma > 0:
            raise ValueError("Optical control scatter vanished")
        # The fixed-mask least-squares estimator is linear in the recorded pixels.
        # Its exact additive response gives the recovery amplitude for each real control.
        thresholds = {
            injected: float(np.quantile(
                (5 * sigma - (controls - median)) / np.array([v[name]["response"][injected] for _, _, v in blank]),
                .9, method="higher"))
            for injected in target
        }
        measurements[name] = dict(signed_ujy=fit["dn"] * conversion - median, local_mad_ujy=sigma,
                                  five_scatter_ujy=5 * sigma, control_median_ujy=median,
                                  control_fluxes_ujy=controls.tolist(), recovery90_ujy=thresholds)
    start = Time(float(h["OBSJD"]), format="jd", scale="utc")
    duration = float(h["EXPTIME"]) * u.s
    mid, end = start + duration / 2, start + duration
    report = dict(**row, start_utc=start.isot, mid_utc=mid.isot, end_utc=end.isot,
                  hours_before_first_bright_jwst=float((first_jwst - end).to_value("hour")),
                  science=science, mask=quality, magzp=float(h["MAGZP"]), colour_coefficient=float(h["CLRCOEFF"]),
                  header_seeing_arcsec=float(h["SEEING"]), pixel_scale_arcsec=scale,
                  x_y_pixels=[x0, y0], mask_word_at_nearest_pixel=int(flags[round(y0), round(x0)]),
                  accepted_control_offsets_arcsec=[[int(dx), int(dy)] for dx, dy, _ in blank],
                  photometry=measurements)
    return report, (data, flags, (x0, y0), scale)


def plot(rows, example, first):
    fig = Figure(figsize=(11.6, 4.7), layout="constrained")
    ax, light = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1, 1.85]})
    data, mask, (x0, y0), scale = example
    size = int(np.ceil(34 / scale))
    ix, iy = round(x0), round(y0)
    stamp = data[iy - size:iy + size + 1, ix - size:ix + size + 1]
    bits = mask[iy - size:iy + size + 1, ix - size:ix + size + 1]
    observed = np.where((bits & BAD_BITS) == 0, stamp, np.nan)
    observed = observed - np.nanmedian(observed)
    extent = ((ix - size - .5 - x0) * scale, (ix + size + .5 - x0) * scale,
              (iy - size - .5 - y0) * scale, (iy + size + .5 - y0) * scale)
    vmin, vmax = np.nanpercentile(observed, [3, 99.5])
    img = ax.imshow(observed, origin="lower", extent=extent, cmap="gray_r", vmin=vmin, vmax=vmax)
    ax.add_patch(Circle((0, 0), 3., fc="none", ec="#7626ad", lw=1.5))
    ax.set(title=f"Observed ZTF i · {rows[-1]['mid_utc'][:10]}", xlabel="Detector X offset (arcsec)",
           ylabel="Detector Y offset (arcsec)")
    fig.colorbar(img, ax=ax, shrink=.77, label="Background-centred DN")
    for band, color in COLORS.items():
        series = [r for r in rows if r["filtercode"] == band]
        dates = [datetime.fromisoformat(r["mid_utc"]) for r in series]
        p = [r["photometry"]["moffat"] for r in series]
        light.errorbar(dates, [v["signed_ujy"] for v in p], [v["local_mad_ujy"] for v in p], fmt="o",
                       ms=4.5, color=color, capsize=2.5, label=band[-1])
    light.axhline(0, color=".45", lw=.8)
    light.axvline(first.to_datetime(), ls="--", lw=1.3, color=".25", label="First bright JWST exposure")
    light.xaxis.set_major_formatter(DateFormatter("%d %b"))
    light.set(xlabel="2026 date (UTC)", ylabel="Signed point-source flux (µJy)",
              title="Optical measurements at the JWST position")
    light.legend(ncol=2, fontsize=8)
    save_figure(fig, FIGURES / STEM)


def jointly_positive_nights(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["start_utc"][:10]].append(row)
    nights = {day: records for day, records in grouped.items()
              if len({r["filtercode"] for r in records}) >= 2}
    frames = [r for records in nights.values() for r in records]
    common = sorted(set.intersection(*(set(map(tuple, r["accepted_control_offsets_arcsec"])) for r in frames)))
    registrations = []
    for row in frames:
        wcs = WCS(fits.getheader(ROOT / row["science"]["path"])).celestial
        x, y = row["x_y_pixels"]
        dx, dy = np.asarray(common).T / row["pixel_scale_arcsec"]
        registrations.append(wcs.pixel_to_world(x + dx, y + dy))
    drift = float(max(np.max(registrations[0].separation(r).arcsec) for r in registrations))
    if len(common) < 30 or drift > .2:
        raise ValueError("Inadequate same-sky controls for the multiband comparison")
    summaries = {}
    for profile in ("gaussian", "moffat"):
        target_scores, control_scores = {}, {}
        for day, observations in nights.items():
            target, controls = [], []
            for row in observations:
                p = row["photometry"][profile]
                lookup = dict(zip(map(tuple, row["accepted_control_offsets_arcsec"]), p["control_fluxes_ujy"], strict=True))
                points = np.asarray([lookup[off] for off in common])
                controls.append((points - p["control_median_ujy"]) / p["local_mad_ujy"])
                target.append(p["signed_ujy"] / p["local_mad_ujy"])
            target_scores[day] = float(np.sum(target) / np.sqrt(len(target)))
            control_scores[day] = np.sum(controls, axis=0) / np.sqrt(len(target))
        best = max(target_scores, key=target_scores.get)
        maxima = np.max(list(control_scores.values()), axis=0)
        summaries[profile] = dict(target_scores=target_scores, strongest_night=best,
                                  control_scores_by_night={k: v.tolist() for k, v in control_scores.items()},
                                  control_maxima_at_least_as_large=int(np.sum(maxima >= target_scores[best])))
    return dict(common_control_offsets_arcsec=common, largest_control_registration_shift_arcsec=drift,
                frames_by_night={k: [r["expid"] for r in v] for k, v in nights.items()},
                scores=summaries), nights


def raster_night(rows, sky):
    offsets = np.arange(-3, 3.01, .5)
    east, north = np.meshgrid(offsets, offsets)
    position = sky.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    maps = {name: np.zeros(east.shape) for name in ("gaussian", "moffat")}
    stamps = []
    for row in rows:
        with fits.open(ROOT / row["science"]["path"]) as h:
            pixels = h[0].data.copy()
            wcs = WCS(h[0].header).celestial
        mask = fits.getdata(ROOT / row["mask"]["path"]).astype(np.int64)
        fwhm = row["header_seeing_arcsec"] / row["pixel_scale_arcsec"]
        conversion = 3631e6 * 10**(-.4 * row["magzp"])
        x, y = map(np.ravel, wcs.world_to_pixel(position))
        for i, (xx, yy) in enumerate(zip(x, y, strict=True)):
            fits_here = fit_position(pixels, mask, (xx, yy), fwhm)
            if fits_here is None:
                raise ValueError("Unable to trace the local point-source fit")
            for name, values in fits_here.items():
                baseline = row["photometry"][name]
                signed = values["dn"] * conversion - baseline["control_median_ujy"]
                maps[name].flat[i] += signed / baseline["local_mad_ujy"] / np.sqrt(len(rows))
        x0, y0 = row["x_y_pixels"]
        ix, iy = round(x0), round(y0)
        crop = pixels[iy - 12:iy + 13, ix - 12:ix + 13]
        mask_crop = mask[iy - 12:iy + 13, ix - 12:ix + 13]
        crop = np.where((mask_crop & BAD_BITS) == 0, crop, np.nan)
        stamps.append((crop - np.nanmedian(crop), (x0 - ix + 12, y0 - iy + 12)))
    result = {}
    for name, array in maps.items():
        i, k = np.unravel_index(np.argmax(array), array.shape)
        result[name] = dict(peak_east_north_arcsec=[float(offsets[k]), float(offsets[i])],
                            peak_score=float(array[i, k]), joint_score_map=array.tolist())
    return dict(east_north_grid_arcsec=offsets.tolist(), profiles=result), stamps


def plot_joint(rows, raster, images):
    fig = Figure(figsize=(12.5, 4.15))
    axes = fig.subplots(1, 4)
    fig.subplots_adjust(left=.02, right=.95, top=.80, bottom=.18, wspace=.30)
    for ax, row, (data, centre) in zip(axes[:3], rows, images, strict=True):
        low, high = np.nanpercentile(data, [2, 99])
        ax.imshow(data, origin="lower", cmap="gray_r", vmin=low, vmax=high)
        ax.add_patch(Circle(centre, 2.2, fc="none", ec="#7626ad", lw=1.3))
        ax.set(title=f"{row['filtercode'][-1]} · {row['start_utc'][11:16]} UTC", xticks=[], yticks=[])
    ax = axes[-1]
    level = raster["profiles"]["moffat"]["joint_score_map"]
    im = ax.imshow(level, origin="lower", extent=(-3.25, 3.25, -3.25, 3.25), cmap="RdBu_r", vmin=-3, vmax=3)
    ax.scatter(0, 0, marker="+", s=64, c="black")
    ax.set(title="Joint point-source score", xlabel="East offset (arcsec)", ylabel="North offset (arcsec)")
    fig.colorbar(im, ax=ax, shrink=.81, label="Combined score")
    fig.suptitle(f"ZTF images near JADES 103607 · {rows[0]['start_utc'][:10]}", y=.95)
    save_figure(fig, FIGURES / f"{STEM}_joint")


def main():
    jwst = json.loads(SOURCE.read_text(encoding="utf-8"))
    sky = SkyCoord(*jwst["icrs_deg"], unit="deg")
    starts = [h["start_utc"] for band in jwst["bands"].values() for v in band["inventory"]
              if v["visit"] == "jw12577001001" for h in v["fits_headers"]]
    first = Time(min(starts), scale="utc")
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    all_rows, selected, metadata = public_science(cache, sky)
    rows, display = [], None
    for entry in selected:
        row, image = evaluate(entry, cache, sky, first)
        rows.append(row)
        display = image
        print(row["mid_utc"], row["filtercode"],
              *[(round(v["signed_ujy"], 2), round(v["local_mad_ujy"], 2))
                for v in row["photometry"].values()], flush=True)
    if display is None:
        raise ValueError("No calibrated optical science files were measured")
    plot(rows, display, first)
    comparison, nights = jointly_positive_nights(rows)
    strongest = comparison["scores"]["moffat"]["strongest_night"]
    raster, images = raster_night(nights[strongest], sky)
    comparison["strongest_night_raster"] = raster
    plot_joint(nights[strongest], raster, images)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), jwst_inventory_sha256=text_digest(SOURCE),
        position_icrs_deg=[sky.ra.deg, sky.dec.deg], query_utc_window=WINDOW, archive=metadata,
        image_metadata=all_rows, measurements=rows, bright_jwst_first_utc=first.isot,
        multiband_night_comparison=comparison,
        masking_bad_bits=BAD_BITS, masking_control_source_bits=SOURCE_BITS, moffat_beta=BETA,
        flux_calibration="ZTF MAGZP at zero PS1 colour, 3631 Jy AB zero point",
        scope="Science-image forced point-source photometry with local planar backgrounds. "
        "PSF widths are from the quadrant seeing header. The recovery levels use observed blank apertures and "
        "the fixed linear fit's exact response to each injected profile. Unresolved persistent light and colour "
        "terms remain. The optical data precede the observed JWST bright phase.",
    ))


if __name__ == "__main__":
    main()
