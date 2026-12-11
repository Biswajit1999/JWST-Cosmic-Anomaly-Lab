"""Measure ACS optical fluxes bracketing the January 2011 VISTA residual."""

import json
import re
from collections import defaultdict
from urllib.parse import urlencode

import numpy as np
from astropy.constants import c
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.wcs import WCS
from check_jades_103607_jan2011_hst import TAG as COVERAGE_TAG
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_hst_history import (
    ANNULUS,
    GRID,
    RADIUS,
    SCALE,
    aperture,
    control_centers,
    measure,
    positions,
)
from measure_jwst_brightening_offset import fit_core, patch
from read_jwst_i2d_cutout import MastImageSections, end_of_block
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_jan2011_hst_optical"
INPUT = OUT / f"{COVERAGE_TAG}.json"
BANDS = ("F775W", "F850LP")


class HubbleSections(MastImageSections):
    range_survey = "MAST HST ACS Hubble Advanced Products"
    range_cache_prefix = "cross_detector/hst_jan2011_stripes"

    def __init__(self, cache, filename):
        self.cache, self.filename = cache, filename
        self.url = "https://mast.stsci.edu/api/v0.1/Download/file?"+urlencode(dict(uri=f"mast:HST/product/{filename}"))
        with cache.session.head(self.url, timeout=(12, 35)) as response:
            response.raise_for_status()
            self.etag = response.headers["ETag"]
            self.size = int(response.headers["Content-Length"])
        self.ranges = []

    def image_extensions(self):
        primary, offset = self.header(0)
        if primary["FILENAME"] != self.filename or primary["INSTRUME"] != "ACS" or primary["DETECTOR"] != "WFC":
            raise ValueError("Unexpected Hubble Advanced Product primary header")
        images = {}
        for _ in range(4):
            hdr, start = self.header(offset)
            if hdr["XTENSION"] != "IMAGE" or hdr["NAXIS"] != 2:
                raise ValueError("Expected an ACS image extension")
            if hdr["EXTNAME"] in {"SCI", "WHT"}:
                images[hdr["EXTNAME"]] = hdr, start
            if set(images) == {"SCI", "WHT"}:
                return primary, images
            offset = start+end_of_block(hdr["NAXIS1"]*hdr["NAXIS2"]*abs(hdr["BITPIX"])//8)
        raise ValueError(f"Missing ACS science and weight images in {self.filename}")

    def stripe(self, entry, bounds):
        header, offset = entry
        x0, x1, y0, y1 = bounds
        row_bytes = 4*header["NAXIS1"]
        start, stop = offset+y0*row_bytes, offset+y1*row_bytes
        cached_name = f"{self.etag[1:-1]}-{start}-{stop-1}.bytes"
        full_stripe = self.cache.raw / self.range_cache_prefix / self.filename / cached_name
        if full_stripe.is_file():
            return super().stripe(entry, bounds)
        # Smaller exact ranges avoid the archive proxy stalling on a multi-megabyte stripe.
        rows_per_request = max(1, (512*1024)//row_bytes)
        return np.concatenate([super(HubbleSections, self).stripe(entry, (x0, x1, y, min(y+rows_per_request, y1)))
                               for y in range(y0, y1, rows_per_request)], axis=0)


def inventory(coverage):
    hits = {row["obs_id"][:8]: row for row in coverage["covering_native_exposures"]
            if row["instrument_name"] == "ACS/WFC" and row["t_exptime"] >= 100}
    targets = {}
    for entry in coverage["query_windows"]:
        for row in entry["rows"]:
            match = re.fullmatch(r"hst_\d+_[a-z0-9]+_acs_wfc_(f775w|f850lp)_([a-z0-9]{8})", row["obs_id"])
            if match and (root := match.group(2)) in hits:
                if root in targets and targets[root]["hap_id"] != row["obs_id"]:
                    raise ValueError(f"Several HAP variants of ACS exposure {root}")
                targets[root] = dict(native=hits[root], hap_id=row["obs_id"], band=match.group(1).upper())
    return sorted(targets.values(), key=lambda row: row["native"]["t_min"])


def read_cutout(cache, row, grid):
    src = HubbleSections(cache, row["hap_id"]+"_drc.fits")
    primary, entries = src.image_extensions()
    header = entries["SCI"][0]
    x, y = positions(header, grid)
    wx, wy = positions(entries["WHT"][0], grid)
    if not np.allclose([x, y], [wx, wy], atol=1e-3, rtol=0):
        raise ValueError("ACS science and weight grids disagree")
    expected = row["hap_id"]+"_flc.fits"
    inputs = [primary[f"D{i:03d}DATA"].split("[", 1)[0] for i in range(1, primary["NDRIZIM"]+1)]
    if (set(inputs) != {expected} or primary["FILTER"] != row["band"] or header["BUNIT"].upper() != "ELECTRONS/S"
            or abs(primary["EXPSTART"]-row["native"]["t_min"])*86400 > 30):
        raise ValueError("ACS product identity or exposure time disagrees with the archive exposure")
    x0, x1 = int(np.floor(x.min()))-2, int(np.ceil(x.max()))+3
    y0, y1 = int(np.floor(y.min()))-2, int(np.ceil(y.max()))+3
    if x0 < 0 or y0 < 0:
        raise ValueError("ACS analysis grid extends outside the archived pixels")
    science, weight = (src.stripe(entries[key], (x0, x1, y0, y1)) for key in ("SCI", "WHT"))
    area = abs(np.linalg.det(WCS(header, fix=False).celestial.pixel_scale_matrix))*3600**2
    flam = header.get("PHOTFLAM", primary.get("PHOTFLAM"))
    plam = header.get("PHOTPLAM", primary.get("PHOTPLAM"))
    factor = flam*plam**2/c.to_value("Angstrom/s")*1e32*SCALE**2/area
    pixels = map_coordinates(np.where((weight > 0) & np.isfinite(science), science, np.nan),
                             (y-y0, x-x0), order=1, cval=np.nan, prefilter=False)*factor
    row.update(fits_utc=Time(primary["EXPSTART"], format="mjd", scale="utc").isot,
               exptime_s=primary["EXPTIME"], input_file=expected, photflam=flam, photplam_angstrom=plam,
               effective_njy_per_resampled_electron_s=factor, cutout_xy=[x0, x1, y0, y1], etag=src.etag,
               valid_pixel_fraction=float(np.isfinite(pixels).mean()), ranges=src.ranges)
    print(row["hap_id"], row["fits_utc"], row["valid_pixel_fraction"], flush=True)
    return pixels


def nightly_stacks(group):
    series, images = [], []
    middle = len(GRID)//2
    distance = np.hypot(GRID[:, None], GRID[None, :])*SCALE
    for date, visits in sorted(group.items()):
        values = np.array([image for _, image in visits])
        good = np.isfinite(values)
        weights = np.asarray([r["exptime_s"] for r, _ in visits])[:, None, None]
        total_weight = (good*weights).sum(axis=0)
        pixels = np.divide((np.where(good, values, 0.)*weights).sum(axis=0), total_weight,
                           out=np.full_like(values[0], np.nan), where=total_weight>0)
        controls = np.asarray([aperture(pixels, x, y) for x,y in control_centers()])
        controls = controls[np.isfinite(controls)]
        target = aperture(pixels, middle, middle)
        core = distance <= RADIUS
        background = (distance >= ANNULUS[0]) & (distance < ANNULUS[1])
        record = dict(epoch=date, header_start_date=date, documented_window_utc=None,
                      ids=[r["native"]["obs_id"] for r, _ in visits], nominal_exposure_s=float(weights.sum()),
                      absolute_control_count=len(controls), core_valid_pixels=int(np.isfinite(pixels[core]).sum()),
                      core_pixels=int(core.sum()), annulus_valid_pixels=int(np.isfinite(pixels[background]).sum()),
                      annulus_pixels=int(background.sum()))
        if len(controls) >= 20 and np.isfinite(target):
            center = float(np.median(controls))
            record.update(status="measured", absolute_aperture_njy=target-center,
                          absolute_control_scatter_njy=float(1.4826*np.median(abs(controls-center))))
        else:
            record.update(status="insufficient aperture or control coverage", absolute_aperture_njy=None,
                          absolute_control_scatter_njy=None)
        series.append(record)
        images.append(pixels)
    measured = [(row, image) for row, image in zip(series, images, strict=True) if row["status"] == "measured"]
    if len(measured) >= 2:
        measure(*zip(*measured, strict=True))
    return series, images


def render(stacks, dates):
    panels = [(band, row, pixels) for band, (rows, images) in stacks.items()
              for row, pixels in zip(rows, images, strict=True)]
    fig = Figure(figsize=(9.4, 6.3), layout="constrained")
    layout = fig.add_gridspec(2, len(panels), height_ratios=(1., 1.))
    ax = fig.add_subplot(layout[0, :])
    for band, (records, _) in stacks.items():
        records = [r for r in records if r["status"] == "measured"]
        ax.errorbar([Time(r["epoch"]).mjd-dates for r in records], [r["absolute_aperture_njy"] for r in records],
                    yerr=[r["absolute_control_scatter_njy"] for r in records], fmt="o", capsize=3, label=band)
    ax.axvline(0, color="#ab3a76", ls="--", lw=.8, label="VISTA residual date")
    ax.axhline(0, color=".65", lw=.8)
    ax.set(xlabel="Days from 27 January 2011 UTC", ylabel="Signed optical aperture flux (nJy)")
    ax.legend(loc="best", fontsize=8)
    for i, (band, record, image) in enumerate(panels):
        panel = fig.add_subplot(layout[1, i])
        edge = (len(GRID)//2+.5)*SCALE
        lim = np.nanpercentile(image, [5, 99])
        panel.imshow(image, origin="lower", cmap="gray", vmin=lim[0], vmax=lim[1], extent=(-edge, edge, -edge, edge))
        panel.add_patch(Circle((0,0), RADIUS, fill=False, color="#dd579a", lw=1.4))
        suffix = " · masked" if record["status"] != "measured" else ""
        panel.set(xlim=(-1.8,1.8), ylim=(-1.8,1.8), xticks=(-1,0,1), yticks=(-1,0,1), title=f"{record['epoch']}\n{band}{suffix}",
                  xlabel="Offset (arcsec)")
    fig.suptitle("Hubble optical observations around the VISTA H-band residual", fontsize=13)
    save_figure(fig, FIGURES / TAG)


def split_check(group, stacked):
    records, images = stacked
    by_day = {row["epoch"]: image for row, image in zip(records, images, strict=True) if row["status"] == "measured"}
    if not {"2011-01-23", "2011-02-06"} <= by_day.keys():
        raise ValueError("The February check needs valid January and February references")
    center = len(GRID)//2
    baseline = by_day["2011-01-23"]
    frames = [(row["native"]["obs_id"], pixels-baseline) for row, pixels in group["2011-02-06"]]
    frames.append(("Feb 6 stack", by_day["2011-02-06"]-baseline))
    results = []
    for label, residual in frames:
        controls = np.asarray([aperture(residual, x, y) for x, y in control_centers()])
        controls = controls[np.isfinite(controls)]
        median = float(np.median(controls))
        value = aperture(residual, center, center)-median
        mad = float(1.4826*np.median(abs(controls-median)))
        core = fit_core(*patch(residual, center, center, SCALE, .34), .34)
        results.append(dict(exposure=label, difference_njy=value, local_scatter_njy=mad, core_fit=core,
                            control_count=len(controls), controls_at_least_as_positive=int(sum(controls-median >= value))))
    fig = Figure(figsize=(8.0, 3.35), layout="constrained")
    edge = (center+.5)*SCALE
    middle = np.s_[center-17:center+18, center-17:center+18]
    limit = np.nanpercentile(frames[-1][1][middle], 99.6)
    for panel, (name, pixels), result in zip(fig.subplots(1, len(frames)), frames, results, strict=True):
        panel.imshow(pixels, origin="lower", cmap="RdBu_r", vmin=-limit, vmax=limit,
                     extent=(-edge, edge, -edge, edge))
        panel.add_patch(Circle((0, 0), RADIUS, fill=False, color="#29222b", lw=1.1))
        if result["core_fit"]:
            panel.plot(*result["core_fit"]["offset_xy_arcsec"], marker="+", color="#faeaa9", ms=8)
        panel.set(xlim=(-1, 1), ylim=(-1, 1), xlabel="East offset (arcsec)", title=name)
    fig.suptitle("6 February 2011 F850LP exposures minus 23 January reference")
    save_figure(fig, FIGURES / f"{TAG}_splits")
    return results


def main():
    coverage = json.loads(INPUT.read_text(encoding="utf-8"))
    position = SkyCoord(*coverage["position_icrs_deg"], unit="deg")
    east, north = np.meshgrid(*(GRID*SCALE/3600,)*2)
    grid = position.spherical_offsets_by(east*position.ra.unit, north*position.dec.unit)
    cache = DownloadCache(ROOT, 42_000*1024**2)
    groups = {band: defaultdict(list) for band in BANDS}
    candidates = inventory(coverage)
    for row in candidates:
        array = read_cutout(cache, row, grid)
        groups[row["band"]][row["fits_utc"][:10]].append((row, array))
    stacks = {band: nightly_stacks(group) for band, group in groups.items()}
    if not all(rows for rows, _ in stacks.values()):
        raise ValueError("Both ACS optical bands need a measured epoch")
    render(stacks, Time(coverage["vista_residual_date_utc"], scale="utc").mjd)
    split_results = split_check(groups["F850LP"], stacks["F850LP"])
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), coverage_sha256=text_digest(INPUT),
        position_icrs_deg=coverage["position_icrs_deg"], exposures=candidates,
        aperture_radius_arcsec=RADIUS, nightly={band: rows for band,(rows,_) in stacks.items()},
        february_f850lp_against_january=split_results,
        scope="Single-exposure drizzled ACS images with positive release weight. Photometry uses local aperture "
              "scatter and omits point-spread and aperture corrections. Optical visits bracket the VISTA date. "
              "The HST and VISTA observations sample different times and passbands.",
    ))


if __name__ == "__main__":
    main()
