"""Measure Hubble ultraviolet flux in individual HDUV visits near JADES 103607."""

import json
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
from astropy.constants import c
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jwst_cross_detector import API, OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_miri_followup import aperture
from measure_jades_103607_vlt_nir import summarize
from measure_jwst_epoch_candidate import pixel_scale
from read_jwst_i2d_cutout import MastImageSections, end_of_block
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_ultraviolet"
SOURCE = OUT / "module_b_001_native_november_fade.json"
VISITS = (
    ("18", "F275W", "2015-02-17", "26622439"),
    ("20", "F336W", "2015-02-20", "26619949"),
    ("17", "F275W", "2015-11-14", "26622440"),
    ("19", "F336W", "2015-11-16", "26620667"),
)
DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file"
RADII = (.12, .18, .24, .36)
ANNULUS = (.55, .87)


class HubbleVisit(MastImageSections):
    """Read the SCI and WHT regions used from one MAST HAP product."""

    range_survey = "MAST Hubble Advanced Products"
    range_cache_prefix = "cross_detector/hst_uv_stripes"
    max_header_blocks = 12

    def __init__(self, cache, visit, band):
        self.cache = cache
        self.filename = f"hst_13872_{visit}_wfc3_uvis_{band.lower()}_icn6{visit}_drc.fits"
        self.url = DOWNLOAD + "?" + urlencode(dict(uri=f"mast:HST/product/{self.filename}"))
        pin = next((row for row in reversed(cache.records) if row["url"] == self.url
                    and row["path"].endswith("-0-23039.bytes")
                    and (cache.root / row["path"]).is_file()), None)
        if pin is not None:
            self.etag, extent = pin["version"].split(" bytes ", 1)
            self.size = int(extent.split("/", 1)[1])
        else:
            with cache.session.head(self.url, timeout=(20, 40)) as response:
                response.raise_for_status()
                self.etag = response.headers["ETag"]
                self.size = int(response.headers["Content-Length"])
        self.ranges = []

    def stripe(self, entry, bounds):
        x0, x1, y0, y1 = bounds
        header, data_start = entry
        row_bytes = 4 * header["NAXIS1"]
        start, end = data_start+y0*row_bytes, data_start+y1*row_bytes-1
        directory = self.cache.raw / self.range_cache_prefix / self.filename
        whole = directory / f"{self.etag[1:-1]}-{start}-{end}.bytes"
        read_stripe = super().stripe
        if whole.is_file():
            return read_stripe(entry, bounds)
        # Short ranges reduce interrupted transfers from the public download service.
        rows = max(1, 1_200_000 // row_bytes)
        return np.concatenate([
            read_stripe(entry, (x0, x1, first, min(first+rows, y1)))
            for first in range(y0, y1, rows)
        ])

    def sections(self, sky, band, date):
        pri, offset = self.header(0)
        start = Time(pri["EXPSTART"], format="mjd", scale="utc")
        end = Time(pri["EXPEND"], format="mjd", scale="utc")
        if (
            pri["FILENAME"] != self.filename or pri["INSTRUME"] != "WFC3"
            or pri["DETECTOR"] != "UVIS" or pri["FILTER"] != band
            or pri["NAXIS"] != 0 or not start.isot.startswith(date)
        ):
            raise ValueError(f"Unexpected primary header in {self.filename}")
        extensions = {}
        while set(extensions) != {"SCI", "WHT"}:
            hdr, data_start = self.header(offset)
            if hdr["NAXIS"] != 2 or hdr["EXTNAME"] not in {"SCI", "WHT"} or hdr["EXTNAME"] in extensions:
                raise ValueError(f"Unexpected HAP data layout in {self.filename}")
            extensions[hdr["EXTNAME"]] = hdr, data_start
            offset = data_start + end_of_block(hdr["NAXIS1"] * hdr["NAXIS2"] * abs(hdr["BITPIX"]) // 8)
        sci, wht = (extensions[key][0] for key in ("SCI", "WHT"))
        wcs = WCS(sci).celestial
        other_wcs = WCS(wht).celestial
        x, y = map(float, wcs.world_to_pixel(sky))
        if not np.allclose(other_wcs.world_to_pixel(sky), (x, y), atol=1e-5, rtol=0):
            raise ValueError("Science and weight pixel grids disagree")
        scale = pixel_scale(wcs)
        half = int(np.ceil(7.5 / scale))
        bounds = (round(x)-half, round(x)+half+1, round(y)-half, round(y)+half+1)
        if min(bounds[0], bounds[2]) < 0:
            raise ValueError("Requested aperture control grid extends beyond the mosaic")
        data, weights = (self.stripe(extensions[key], bounds) for key in ("SCI", "WHT"))
        units = sci.get("BUNIT", pri.get("BUNIT"))
        if units not in {"ELECTRONS/S", "electrons/s"}:
            raise ValueError(f"Expected count rates, received {units}")
        photflam = sci.get("PHOTFLAM", pri.get("PHOTFLAM"))
        pivot = sci.get("PHOTPLAM", pri.get("PHOTPLAM"))
        factor = float(photflam * pivot**2 / c.to_value(u.Angstrom/u.s) * 1e32)
        data = np.where(np.isfinite(weights) & (weights > 0), data, np.nan) * factor
        record = dict(
            archive_filename=self.filename, archive_url=self.url, archive_etag=self.etag,
            object_bytes=self.size, byte_ranges=self.ranges, band=band,
            start_utc=start.isot, end_utc=end.isot, total_exposure_s=pri["EXPTIME"],
            input_members=[str(pri[key]) for key in pri if key.startswith("D") and key.endswith("DATA")],
            science_wcs_name=sci.get("WCSNAME"),
            pixel_scale_arcsec=scale, target_x_y_full_pixels=[x, y],
            target_weight=float(weights[round(y)-bounds[2], round(x)-bounds[0]]),
            pivot_angstrom=pivot, photflam=photflam, njy_per_count_rate=factor, science_unit=units,
        )
        return data, wcs, (bounds[0], bounds[2]), record


def dja_stack(cache, sky):
    url = API + "/thumb?" + urlencode(dict(
        ra=sky.ra.deg, dec=sky.dec.deg, size=20, filters="f275w,f336w", all_filters=False, output="fits_weight",
    ))
    name = f"cross_detector/{TAG}_dja.fits"
    path = cache.fetch(
        url, name, survey="HST / DAWN JWST Archive",
        version="DJA public archival HST cutouts", kind="observed_uv_science_and_weight",
    )
    with fits.open(path) as hdus:
        sci, wht = (next(h for h in hdus if h.name == "F336W" and h.header.get("EXTVER") == extension)
                    for extension in ("SCI", "WHT"))
        wcs = WCS(sci.header).celestial
        if sci.data.shape != wht.data.shape or sci.header["INSTRUME"] != "WFC3":
            raise ValueError("Unexpected DJA F336W data layout")
        factor = float(sci.header["PHOTFNU"] * 1e9)
        data = np.where(wht.data > 0, sci.data, np.nan) * factor
        product = next(row for row in reversed(cache.records) if row["path"] == f"data/raw/{name}")
        members = [sci.header[key] for key in sci.header if key.startswith("FLT")]
        bands = sorted({h.name for h in hdus if h.header.get("EXTVER") == "SCI"})
    return data, wcs, (0, 0), dict(
        archive={key: product[key] for key in ("url", "path", "sha256")},
        band="F336W", bands_returned=bands, input_members=members,
        njy_per_count_rate=factor, pixel_scale_arcsec=pixel_scale(wcs),
    )


def measure(scene, sky, controls):
    image, wcs, origin, record = scene
    x, y = np.asarray(wcs.world_to_pixel(sky)) - origin
    xx, yy = np.asarray(wcs.world_to_pixel(controls)) - np.array(origin)[:, None]
    scale = record["pixel_scale_arcsec"]
    measurements = {}
    for radius in RADII:
        args = tuple(v / scale for v in (radius, *ANNULUS))
        value, valid = aperture(image, x, y, *args)
        blanks = np.array([aperture(image, cx, cy, *args)[0] for cx, cy in zip(xx, yy, strict=True)])
        measurements[f"{radius:.2f}"] = dict(covered_fraction=valid, **summarize(value, blanks))
    record["apertures"] = measurements
    offsets = np.array([(dx, dy) for dx in (-.1, 0, .1) for dy in (-.1, 0, .1)])
    offset_sky = sky.spherical_offsets_by(offsets[:, 0]*u.arcsec, offsets[:, 1]*u.arcsec)
    xx, yy = np.asarray(wcs.world_to_pixel(offset_sky)) - np.array(origin)[:, None]
    center = measurements["0.18"]["center_njy"]
    test = []
    for x, y in zip(xx, yy, strict=True):
        value, _ = aperture(image, x, y, .18/scale, ANNULUS[0]/scale, ANNULUS[1]/scale)
        test.append(float(value - center) if center is not None and np.isfinite(value) else None)
    record["astrometry_sensitivity_0p18"] = dict(
        east_north_offsets_arcsec=offsets.tolist(), signed_njy=test,
    )
    return record


def differences(records):
    changes = {}
    for band in ("F275W", "F336W"):
        early, late = [row for row in records if row["band"] == band]
        results = {}
        for key, first in early["apertures"].items():
            second = late["apertures"][key]
            flux = first["original_njy"], second["original_njy"]
            raw_delta = flux[1] - flux[0] if None not in flux else np.nan
            blanks = np.asarray(second["control_points_njy"], dtype=float)
            blanks -= np.asarray(first["control_points_njy"], dtype=float)
            results[key] = summarize(raw_delta, blanks)
        changes[band] = dict(
            starts_utc=[early["start_utc"], late["start_utc"]], apertures=results,
        )
    return changes


def plot(scenes, sky):
    fig = Figure(figsize=(11, 6.7), layout="constrained")
    axes = fig.subplots(2, 3)
    grid = np.arange(-2.4, 2.41, .04)
    east, north = np.meshgrid(grid, grid)
    world = sky.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    for ax, (data, wcs, origin, record) in zip(axes[:, :2].T.ravel(), scenes, strict=True):
        xx, yy = np.asarray(wcs.world_to_pixel(world)) - np.array(origin)[:, None, None]
        shown = map_coordinates(data, [yy, xx], order=0, mode="constant", cval=np.nan)
        low, high = np.nanpercentile(shown, [6, 98])
        ax.imshow(shown, extent=(-2.42, 2.42, -2.42, 2.42), origin="lower",
                  cmap="gray", vmin=low, vmax=high)
        ax.add_patch(Circle((0, 0), .18, fill=False, ec="#f9b34c", lw=1.4))
        ax.set_title(f"{record['band']} · {record['start_utc'][:10]}")
        ax.set_xlabel("East (arcsec)")
        ax.set_ylabel("North (arcsec)")
    for ax, band in zip(axes[:, 2], ("F275W", "F336W"), strict=True):
        for epoch, (_, _, _, row) in enumerate(scene for scene in scenes if scene[3]["band"] == band):
            ax.errorbar(
                np.asarray(RADII)+(epoch-.5)*.008,
                np.array([row["apertures"][f"{radius:.2f}"]["signed_njy"] for radius in RADII], dtype=float),
                yerr=np.array([row["apertures"][f"{radius:.2f}"]["error_njy"] for radius in RADII], dtype=float),
                fmt="o", capsize=3, label=row["start_utc"][:10],
            )
        ax.axhline(0, color=".45", lw=.8)
        ax.set(title=f"{band} aperture photometry", xlabel="Radius (arcsec)", ylabel="Flux (nJy)")
        ax.legend(loc="best")
    fig.suptitle("Observed Hubble ultraviolet visits at the JADES 103607 transient position")
    save_figure(fig, FIGURES / TAG)


def main():
    source = json.loads(SOURCE.read_text(encoding="utf-8"))
    sky = SkyCoord(*source["icrs_deg"], unit="deg")
    east, north = np.meshgrid(np.arange(-6, 7), np.arange(-6, 7))
    mask = (np.hypot(east, north) > 1.2) & (np.hypot(east, north) < 6.5)
    controls = sky.spherical_offsets_by(east[mask]*u.arcsec, north[mask]*u.arcsec)
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    scenes = []
    records = []
    for visit, band, date, obsid in VISITS:
        product = HubbleVisit(cache, visit, band)
        scene = product.sections(sky, band, date)
        record = measure(scene, sky, controls)
        record.update(mast_obsid=obsid, programme=13872, visit=visit)
        scenes.append(scene)
        records.append(record)
        print(visit, band, date, record["apertures"]["0.18"]["signed_njy"], flush=True)
    stack = measure(dja_stack(cache, sky), sky, controls)
    plot(scenes, sky)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_sha256=text_digest(SOURCE),
        position_icrs_deg=source["icrs_deg"], control_offsets_arcsec=np.column_stack((east[mask], north[mask])).tolist(),
        aperture_background_annulus_arcsec=ANNULUS,
        visits=records, november_minus_february=differences(records), dja_f336w_stack=stack,
        scope=(
            "Historical WFC3 ultraviolet aperture photometry. Scatter is measured from matched local "
            "control apertures. Fluxes are aperture-integrated and have no total-PSF correction. "
            "The DJA stack is a separate reduction of the same F336W observations."
        ),
    ))


if __name__ == "__main__":
    main()
