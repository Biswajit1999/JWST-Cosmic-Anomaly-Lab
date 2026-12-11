"""Measure old Digitized Sky Survey exposures and local stellar recovery."""

import json
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from urllib.parse import urlencode

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from check_jades_103607_susi import sky_positions
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_lco import PS1, PS1_COLS, mad
from measure_jades_103607_miri_followup import aperture
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_dss"
SOURCE = OUT / "module_b_001_native_november_fade.json"
DSS = "https://archive.stsci.edu/cgi-bin/dss_search"
MODES = {
    "dss1": "g", "poss2ukstu_blue": "g", "poss2ukstu_red": "r", "poss2ukstu_ir": "i",
    "poss1_blue": "g", "poss1_red": "r",
}
RADIUS, INNER, OUTER = 4.5, 8, 12
SIZE_ARCMIN = 15
EXCLUSION = 13
MAG_EDGES = np.arange(15, 23.5, .5)
CONTROL_OFFSETS = np.array([(x, y) for x in range(-168, 169, 24) for y in range(-168, 169, 24)
                            if 24 <= np.hypot(x, y) <= 168])


def cutout_url(target, mode):
    ra = target.ra.to_string(unit=u.hourangle, sep=":", precision=6, pad=True)
    dec = target.dec.to_string(unit=u.deg, sep=":", precision=5, pad=True, alwayssign=True)
    return DSS + "?" + urlencode(dict(r=ra, d=dec, h=SIZE_ARCMIN, w=SIZE_ARCMIN,
                                     e="J2000", v=mode, f="fits", c="none"))


def get_scan(cache, mode, url):
    filename = f"dss/{TAG}_{mode}.fits"
    if (cache.raw / filename).is_file():
        return filename, None, None
    try:
        with requests.get(url, timeout=(10, 28)) as response:
            response.raise_for_status()
            if not response.content.startswith(b"SIMPLE"):
                return filename, None, "archive returned no FITS image"
            with fits.open(BytesIO(response.content)) as hdus:
                if hdus[0].data.ndim != 2 or not all(
                    key in hdus[0].header for key in ("PLATEID", "DATE-OBS", "PLTLABEL", "REGION")
                ):
                    return filename, None, "returned FITS lacks plate identity or image"
            # DownloadCache reads iter_content from the buffered HTTP response.
            return filename, response, None
    except (requests.RequestException, OSError, AttributeError) as error:
        return filename, None, str(error)


def catalog(cache, target):
    url = PS1 + "?" + urlencode({
        "ra": f"{target.ra.deg:.12f}", "dec": f"{target.dec.deg:.12f}",
        "radius": .18, "nDetections.gte": 3, "rMeanPSFMag.lte": 22.5,
        "columns": f"[{','.join(PS1_COLS)}]", "pagesize": 5000,
    })
    path = cache.fetch(url, f"metadata/{TAG}_ps1.csv", survey="STScI MAST / Pan-STARRS1",
                       version="PS1 DR2 mean photometry", kind="reference_star_catalogue")
    stars = pd.read_csv(path, dtype={"objID": str})
    if not 0 < len(stars) < 5000 or not set(PS1_COLS) <= set(stars.columns):
        raise ValueError("Missing or truncated Pan-STARRS1 calibration catalogue")
    coords = SkyCoord(stars.raMean, stars.decMean, unit="deg")
    offsets = sky_positions(target, coords)
    neighbors = cKDTree(offsets)
    isolated = neighbors.query(offsets, k=2)[0][:, 1] > EXCLUSION
    color = stars.gMeanPSFMag - stars.rMeanPSFMag
    ref = (isolated & (np.abs(offsets).max(axis=1) < 424)
           & stars.rMeanPSFMagErr.between(1e-6, .18)
           & (stars.rMeanPSFMag - stars.rMeanKronMag).abs().lt(.22)
           & color.between(.03, 1.15)
           & (stars.rMeanPSFMag - stars.iMeanPSFMag).between(-.15, .65))
    mask = ref.to_numpy()
    offsets = CONTROL_OFFSETS[neighbors.query(CONTROL_OFFSETS)[0] > EXCLUSION]
    control_sky = target.spherical_offsets_by(offsets[:, 0] * u.arcsec, offsets[:, 1] * u.arcsec)
    return stars.loc[mask], coords[mask], control_sky, receipt(path, url)


def registration(image, xy, bright, search_radius):
    smooth = gaussian_filter(image, .75)
    half = int(np.ceil(search_radius)) + 1
    offsets = []
    for x, y in xy[bright]:
        ix, iy = round(x), round(y)
        if min(ix, iy, image.shape[1] - ix - 1, image.shape[0] - iy - 1) < half:
            continue
        patch = smooth[iy-half:iy+half+1, ix-half:ix+half+1]
        dy, dx = np.unravel_index(np.argmax(patch), patch.shape)
        shift = np.array([ix+dx-half-x, iy+dy-half-y])
        if np.linalg.norm(shift) <= search_radius:
            offsets.append(shift)
    shifts = np.array(offsets)
    if len(shifts) < 8:
        raise ValueError("Insufficient stars for a local plate astrometry check")
    shift = np.median(shifts, axis=0)
    scatter = float(np.median(np.linalg.norm(shifts-shift, axis=1)))
    return shift, scatter, len(shifts)


def recovery(mags, signal, use, mag_edges=MAG_EDGES):
    bins = []
    for lo, hi in zip(mag_edges[:-1], mag_edges[1:], strict=True):
        group = use & (mags >= lo) & (mags < hi)
        n = int(group.sum())
        if n:
            hits = int(np.count_nonzero(signal[group] >= 5))
            p = hits / n
            # Wilson interval for the empirical fraction at z=1.
            middle = (p + .5/n)/(1 + 1/n)
            width = np.sqrt(p*(1-p)/n + .25/n**2)/(1 + 1/n)
            bins.append(dict(magnitude_range=[float(lo), float(hi)], tested=n, recovered=hits,
                             fraction=p, wilson_68=[float(max(0, middle-width)), float(min(1, middle+width))]))
    return bins


def measure(frame, target, stars, coords, control_sky, band):
    h = frame.header
    plate = np.asarray(frame.data, dtype=float)
    # Keep the original exposure timestamps, including nonstandard POSS-I
    # time strings, out of the spatial WCS calculation.
    spatial_header = h.copy()
    del spatial_header["DATE-OBS"]
    wcs = WCS(spatial_header).celestial
    scale = float(np.sqrt(np.prod(u.Quantity(wcs.proj_plane_pixel_scales()).to_value(u.arcsec))))
    if not .7 <= scale <= 2:
        raise ValueError("Unexpected digitized plate pixel scale")
    star_xy = np.asarray(wcs.world_to_pixel(coords)).T
    shift, astrometric_scatter, count = registration(plate, star_xy, stars.rMeanPSFMag < 19.5, 4.5/scale)
    if astrometric_scatter*scale > 2.5:
        raise ValueError("Local plate astrometry is too scattered for target photometry")
    center = np.asarray(wcs.world_to_pixel(target)) + shift
    control_xy = np.asarray(wcs.world_to_pixel(control_sky)).T + shift
    radii = np.array([RADIUS, INNER, OUTER]) / scale
    controls = np.array([aperture(plate, x, y, *radii)[0] for x, y in control_xy])
    controls = controls[np.isfinite(controls)]
    if len(controls) < 40 or (sigma := mad(controls)) <= 0:
        raise ValueError("Insufficient local DSS aperture controls")
    background = float(np.median(controls))
    value, fraction = aperture(plate, *center, *radii)
    if not np.isfinite(value):
        raise ValueError("Target aperture or annulus has insufficient native coverage")
    sums = np.array([aperture(plate, x, y, *radii)[0] for x, y in star_xy + shift])
    signal = (sums - background) / sigma
    good = np.isfinite(signal)
    mags = stars[f"{band}MeanPSFMag"].to_numpy()
    trials = [dict(ps1_id=i, magnitude=float(m), scatter_units=float(s))
              for i, m, s in zip(stars.objID[good], mags[good], signal[good], strict=True)]
    return dict(
        status="measured", date_obs=h["DATE-OBS"], plate_id=h["PLATEID"], plate_label=h["PLTLABEL"],
        field=h.get("REGION"), survey=h.get("SURVEY"), filter=h.get("FILTER"),
        exposure_minutes=h.get("EXPOSURE"), copyright=h.get("COPYRGHT"),
        telescope=h.get("TELESCOP"),
        observation_date=h["DATE-OBS"][:10],
        ps1_band=band, pixel_scale_arcsec=scale, local_alignment_pixels=shift.tolist(),
        aligned_star_count=count, median_alignment_residual_arcsec=astrometric_scatter*scale,
        target_xy=center.tolist(), target_aperture_valid_fraction=fraction,
        target_scan_sum=value-background, control_scatter_scan_sum=sigma,
        target_scatter_units=(value-background)/sigma, control_scan_sums=controls.tolist(),
        reference_star_trials=trials, stellar_recovery=recovery(mags, signal, good),
    ), plate


def plot(rows, panels):
    figure = Figure(figsize=(9, 2.45*len(rows)), layout="constrained")
    for axes, row, plate in zip(figure.subplots(len(rows), 2, squeeze=False), rows, panels, strict=True):
        x, y = row["target_xy"]
        ix, iy = round(x), round(y)
        half = int(round(62/row["pixel_scale_arcsec"]))
        stamp = plate[iy-half:iy+half+1, ix-half:ix+half+1]
        limits = np.percentile(stamp, (.5, 99.5))
        axes[0].imshow(stamp, origin="lower", cmap="gray", vmin=limits[0], vmax=limits[1])
        axes[0].add_patch(Circle((half+x-ix, half+y-iy), RADIUS/row["pixel_scale_arcsec"],
                                 fill=False, color="#00e1f5", linewidth=1))
        axes[0].set(title=f"{row['date_obs'][:10]} · {row['survey']} {row['plate_label']}", xticks=[], yticks=[])
        axes[0].set_xlabel(f"Target · {row['target_scatter_units']:+.2f} × local scatter")
        visible = [b for b in row["stellar_recovery"] if b["tested"] >= 3]
        mag = [np.mean(b["magnitude_range"]) for b in visible]
        frac = np.array([b["fraction"] for b in visible])
        if visible:
            low, high = np.array([b["wilson_68"] for b in visible]).T
            axes[1].errorbar(mag, frac, yerr=[frac-low, high-frac], fmt="o", color="#126b80", capsize=3)
        axes[1].set(xlabel=f"Pan-STARRS1 {row['ps1_band']} magnitude",
                    ylabel="Stellar recovery fraction", ylim=(-.06, 1.06), xlim=(15, 23))
        axes[1].grid(alpha=.2)
    figure.suptitle("JADES 103607 · Digitized Sky Survey plates · STScI / MAST")
    save_figure(figure, FIGURES / TAG)


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    sky = SkyCoord(*position, unit="deg")
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    modes = list(MODES)
    urls = [cutout_url(sky, mode) for mode in modes]
    rows, scans, seen = [], [], set()
    with ThreadPoolExecutor(max_workers=3) as executor:
        downloads = executor.map(lambda entry: get_scan(cache, *entry), zip(modes, urls, strict=True))
        stars, coords, controls, catalogue = catalog(cache, sky)
        for mode, url, (filename, response, error) in zip(modes, urls, downloads, strict=True):
            row = dict(archive_mode=mode, request_url=url)
            rows.append(row)
            if error:
                row.update(status="unmeasured archive request", error=error)
                print(mode, error, flush=True)
                continue
            path = cache.fetch(url, filename, survey="MAST DSS", version=mode,
                               kind="observed_dss_fits", response=response)
            row["receipt"] = receipt(path, url)
            with fits.open(path) as hdus:
                h = hdus[0].header
                row.update(plate_id=h["PLATEID"], plate_label=h["PLTLABEL"], date_obs=h["DATE-OBS"])
                identity = (h["PLTLABEL"], h["REGION"], h["DATE-OBS"])
                if identity in seen:
                    row["status"] = "alternate scan of the same plate"
                    continue
                try:
                    result, plate = measure(hdus[0], sky, stars, coords, controls, MODES[mode])
                except ValueError as error:
                    row.update(status="image coverage or calibration insufficient", error=str(error))
                    print(mode, error, flush=True)
                    continue
                seen.add(identity)
                row.update(result)
                scans.append(plate)
                print(mode, row["date_obs"], row["target_scatter_units"], flush=True)
    measured = [row for row in rows if row["status"] == "measured"]
    if measured:
        ordered = sorted(zip(measured, scans, strict=True), key=lambda pair: pair[0]["observation_date"])
        plot(*zip(*ordered, strict=True))
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_icrs_deg=position,
        position_source_sha256=text_digest(SOURCE), reference_catalogue=catalogue, requests=rows,
        aperture_arcsec=RADIUS, annulus_arcsec=[INNER, OUTER], reference_exclusion_arcsec=EXCLUSION,
        scope="Standard MAST cutout selections, one distinct observation per measured plate. "
        "Image sums are scan values, with no assumed linear relation to physical flux. "
        "Recovery uses real colour-selected Pan-STARRS1 point sources at the catalogue coordinates "
        "and a threshold of five local control scatters. The magnitude scale applies to the "
        "tested star population and the stated modern band, and depends on source colour and motion.",
    ))


if __name__ == "__main__":
    main()
