"""Inventory WISE visits and measure released W1/W2 stacks at JADES 103607."""

import gzip
import json
import re
import tarfile
from io import BytesIO
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import mad_std, sigma_clip
from astropy.time import Time
from astropy.wcs import WCS
from check_jades_103607_einstein_probe import POSITION, STORAGE_MIB
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.colors import SymLogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_wise_history"
BASE = "https://irsa.ipac.caltech.edu/ibe/search/wise/merge/merge_p1bm_frm"
CUTOUT = "https://unwise.me/cutout_fits"
RELEASES = {"allwise": "Original WISE", "neo11": "WISE + NEOWISE-R"}
AB_OFFSET = {1: 2.699, 2: 3.339}
APER_RADIUS = 8.25
SKY_ANNULUS = (17.0, 25.0)
VISIT_GAP_DAYS = 10


def pin(cache, url, name, survey, version, kind):
    path = cache.fetch(url, f"wise_history/{name}", survey=survey, version=version, kind=kind)
    return path, receipt(path, url)


def utc(values):
    return Time(values, format="mjd", scale="utc").isot


def coverage(cache, point):
    query = urlencode({
        "POS": f"{point.ra.deg},{point.dec.deg}", "where": "band <= 2",
        "columns": "scan_id,frame_num,band,mjd_obs,qual_frame,image_set", "ct": "CSV",
    })
    path, product = pin(cache, f"{BASE}?{query}", "level1b_inventory.csv", "WISE/NEOWISE",
                        "IRSA merge L1b", "archive_coverage_metadata")
    records = pd.read_csv(path).sort_values(["mjd_obs", "scan_id", "frame_num", "band"])
    if not records["band"].isin([1, 2]).all() or records.duplicated(
        ["scan_id", "frame_num", "band"]
    ).any():
        raise ValueError("Unexpected WISE L1b band or duplicate product")
    groups = []
    for _, rows in records.groupby(records["mjd_obs"].diff().gt(VISIT_GAP_DAYS).cumsum()):
        summary = {
            f"W{band}": dict(all=int(len(data)), nominal_quality_5_or_10=int(data["qual_frame"].ge(5).sum()))
            for band, data in rows.groupby("band")
        }
        times = rows["mjd_obs"]
        groups.append(dict(
            first_last_mjd=[float(times.min()), float(times.max())],
            first_last_utc=utc([times.min(), times.max()]).tolist(),
            image_set_codes=sorted(rows["image_set"].unique().astype(int).tolist()),
            band_counts=summary, frame_band_products=len(rows),
            distinct_scan_frames=len(rows[["scan_id", "frame_num"]].drop_duplicates()),
        ))
    return dict(product=product, group_gap_days=VISIT_GAP_DAYS, rows=len(records),
                frames_total=len(records[["scan_id", "frame_num"]].drop_duplicates()), groups=groups)


def read_fits(tar, member):
    with tar.extractfile(member) as stream:
        raw = stream.read()
        if member.name.endswith(".gz"):
            raw = gzip.decompress(raw)
    with fits.open(BytesIO(raw)) as hdus:
        return np.array(hdus[0].data, dtype=float), hdus[0].header.copy()


def tiles(path):
    records = {}
    with tarfile.open(path, mode="r:gz") as tar:
        for member in tar.getmembers():
            match = re.fullmatch(r"unwise-(\d{4}[pm]\d{3})-w([12])-(img|invvar|n)-m\.fits(?:\.gz)?",
                                 member.name)
            if match:
                tile, band, kind = match.groups()
                records.setdefault((tile, int(band)), {})[kind] = read_fits(tar, member)
    return records


def image_wcs(header):
    cards = header.copy()
    if "EPOCH" in cards and cards.comments["EPOCH"] == "epoch number":
        # unWISE stores its coadd index here. wcslib also accepts the obsolete
        # celestial EPOCH keyword and would interpret -1 as an FK4 equinox.
        cards.remove("EPOCH")
    return WCS(cards).celestial


def select_tile(records, band, point):
    candidates = []
    for (tile, channel), fields in records.items():
        if channel != band:
            continue
        arrays = {key: image for key, (image, _) in fields.items()}
        header = fields["img"][1]
        frame = image_wcs(header)
        offset = np.array(frame.world_to_pixel(point), float)
        ny, nx = arrays["img"].shape
        margin = np.min([*offset, nx-1-offset[0], ny-1-offset[1]])
        if margin < 0:
            continue
        for kind in ("invvar", "n"):
            other_frame = image_wcs(fields[kind][1])
            if arrays[kind].shape != (ny, nx) or not np.allclose(
                other_frame.world_to_pixel(point), offset, atol=1e-3, rtol=0
            ) or not np.allclose(frame.pixel_scale_matrix, other_frame.pixel_scale_matrix):
                raise ValueError("unWISE intensity, inverse-variance and coverage grids differ")
        candidates.append((float(margin), tile, arrays, header, frame))
    if not candidates:
        raise ValueError(f"No unWISE W{band} cutout contains the target")
    _, tile, arrays, header, frame = max(candidates, key=lambda item: item[0])
    return tile, arrays, header, frame


def measure_aperture(grids, data, ivar, n, x, y, scale):
    yy, xx = grids
    r = np.hypot(xx-x, yy-y)*scale
    # Supersample the circular top-hat weights on the native coadd grid.
    near = r < APER_RADIUS + scale
    dx, dy = xx[near] - x, yy[near] - y
    sub = (np.arange(9)+.5)/9-.5
    fractions = (
        np.hypot(dx[:, None, None]+sub[None, None, :], dy[:, None, None]+sub[None, :, None])
        *scale <= APER_RADIUS
    ).mean(axis=(1, 2))
    aperture = np.zeros(data.shape)
    aperture[near] = fractions
    positive = np.isfinite(data) & (ivar > 0) & np.isfinite(ivar) & (n > 0)
    region = aperture > 0
    sky = (r >= SKY_ANNULUS[0]) & (r <= SKY_ANNULUS[1]) & positive
    if not positive[region].all() or sky.sum() < 35:
        return None
    clipped = sigma_clip(data[sky], sigma=3, maxiters=4).compressed()
    local = float(np.median(clipped))
    weights = aperture[region]
    flux = float(np.dot(weights, data[region]-local))
    # This formal uncertainty omits resampling covariance, assessed with local apertures.
    variance = np.sum(weights**2 / ivar[region])
    return dict(nanomaggies=flux, formal_sigma=float(np.sqrt(variance)),
                local_sky_vega_nanomaggies_per_pixel=local,
                aperture_weighted_input_count=float(np.average(n[region], weights=weights)),
                minimum_aperture_input_count=int(n[region].min()))


def analyze(records, band, point):
    tile, arrays, hdr, frame = select_tile(records, band, point)
    if hdr["MAGZP"] != 22.5:
        raise ValueError("unWISE cutout lacks the expected Vega nanomaggy zero point")
    scale = frame.proj_plane_pixel_scales()[0].to_value(u.arcsec)
    x, y = map(float, frame.world_to_pixel(point))
    grids = np.indices(arrays["img"].shape)
    args = (grids, arrays["img"], arrays["invvar"], arrays["n"])
    target = measure_aperture(*args, x, y, scale)
    if target is None:
        raise ValueError("Unusable source aperture in selected unWISE cutout")
    controls = []
    for east in range(-98, 99, 21):
        for north in range(-98, 99, 21):
            if not 32 <= np.hypot(east, north) <= 105:
                continue
            ctrl = point.spherical_offsets_by(east*u.arcsec, north*u.arcsec)
            cx, cy = map(float, frame.world_to_pixel(ctrl))
            ny, nx = arrays["img"].shape
            if min(cx, cy, nx-1-cx, ny-1-cy)*scale < SKY_ANNULUS[1]:
                continue
            info = measure_aperture(*args, cx, cy, scale)
            if info:
                controls.append(dict(offset_arcsec=[east, north], **info))
    if len(controls) < 24:
        raise ValueError("Too few matched unWISE control apertures")
    samples = np.asarray([v["nanomaggies"] for v in controls])
    zero, empirical = float(np.median(samples)), float(mad_std(samples))
    sigma = max(target["formal_sigma"], empirical)
    # AB-equivalent flux density per Vega nanomaggy.
    factor = 3.631 * 10**(-0.4*AB_OFFSET[band])
    corrected = target["nanomaggies"] - zero
    return dict(
        tile=tile, pixel_scale_arcsec=float(scale), raw_aperture_vega_nanomaggies=target["nanomaggies"],
        tile_first_last_mjd=[hdr.get("MJDMIN"), hdr.get("MJDMAX")],
        coadd_epoch_header=hdr.get("EPOCH"), celestial_frame=frame.wcs.radesys,
        target=target, controls=controls,
        control_median_vega_nanomaggies=zero, control_mad_sigma_vega_nanomaggies=empirical,
        signed_excess_aperture_ujy=corrected*factor, adopted_scatter_aperture_ujy=sigma*factor,
        nominal_five_scatter_aperture_ujy=5*sigma*factor,
        nominal_positive_upper_aperture_ujy=(max(0, corrected)+5*sigma)*factor,
        ab_offset_mag=AB_OFFSET[band],
    ), (arrays["img"], x, y, scale)


def draw(records, maps):
    fig = Figure(figsize=(9.1, 8.55))
    fig.subplots_adjust(left=.10, right=.91, top=.89, bottom=.09, wspace=.36, hspace=.27)
    for i, (release, name) in enumerate(RELEASES.items()):
        for band in (1, 2):
            ax = fig.add_subplot(2, 2, i*2+band)
            image, x, y, scale = maps[release][band]
            stats = records[release]["measurements"][f"W{band}"]
            plane = image - stats["target"]["local_sky_vega_nanomaggies_per_pixel"]
            extent = np.array([-.5-x, image.shape[1]-.5-x, -.5-y, image.shape[0]-.5-y])*scale
            value = np.nanpercentile(np.abs(plane), 97)
            mesh = ax.imshow(plane, cmap="RdBu_r", origin="lower", interpolation="nearest",
                             norm=SymLogNorm(linthresh=value*.18, vmin=-value, vmax=value),
                             extent=extent)
            ax.add_patch(Circle((0, 0), APER_RADIUS, edgecolor="#132531", lw=1, facecolor="none"))
            ax.plot(0, 0, "+", color="#132531", ms=5)
            ax.set(title=f"{name} · W{band}", xlim=(-45, 45), ylim=(-45, 45))
            ax.tick_params(labelsize=8)
            if band == 1:
                ax.set_ylabel("North offset (arcsec)", fontsize=9)
            if i == 1:
                ax.set_xlabel("West offset (arcsec)", fontsize=9)
            bar = fig.colorbar(mesh, ax=ax, shrink=.76)
            bar.ax.tick_params(labelsize=7)
            if band == 2:
                bar.set_label("Vega nanomaggies per pixel", fontsize=9)
    fig.suptitle("Observed unWISE stacks at JADES 103607", fontsize=13, y=.965)
    fig.supxlabel("Cross marks the JWST position. Circle is the fixed 8.25 arcsec aperture.",
                  fontsize=9, y=.025)
    save_figure(fig, FIGURES / TAG)


def main():
    source = json.loads(POSITION.read_text(encoding="utf-8"))
    point = SkyCoord(*source["icrs_deg"], unit="deg")
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    visits = coverage(cache, point)
    releases, maps = {}, {}
    for release in RELEASES:
        args = urlencode(dict(version=release, ra=point.ra.deg, dec=point.dec.deg,
                              size=100, bands="12", file_img_m="on", file_invvar_m="on", file_n_m="on"))
        path, product = pin(cache, f"{CUTOUT}?{args}", release+".tar.gz", "unWISE", release,
                            "released_coadd_cutouts")
        cutouts = tiles(path)
        fits_rows, images = {}, {}
        for band in (1, 2):
            fits_rows[f"W{band}"], images[band] = analyze(cutouts, band, point)
        releases[release] = dict(product=product, measurements=fits_rows)
        maps[release] = images
    draw(releases, maps)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), position_icrs_deg=source["icrs_deg"], position_sha256=text_digest(POSITION),
        script_sha256=text_digest(__file__), coverage=visits, releases=releases,
        aperture_radius_arcsec=APER_RADIUS, sky_annulus_arcsec=SKY_ANNULUS,
        limitations=[
            "The IRSA visit inventory records covering single-exposure frame products as metadata.",
            "The original and extended stacks share input exposures.",
            "The 8.25 arcsec aperture blends multiple positions. Fluxes have no aperture correction.",
            "The local control scatter includes sky structure and source-confusion noise. "
            "The five-scatter level describes the empirical aperture noise, without a calibrated "
            "false-positive probability.",
            "These deep stack measurements constrain the time-averaged aperture signal. "
            "The individual WISE visits and short flares have no measured sensitivity here.",
        ],
    ))


if __name__ == "__main__":
    main()
