"""Inspect the native Hubble pixels behind the February 2011 residual."""

import json
from io import BytesIO
from math import prod

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_jan2011_hst import HubbleSections
from read_jwst_i2d_cutout import end_of_block
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_20110206_native"
SOURCE = OUT / "module_b_001_jan2011_hst_optical.json"
CR = 4096
HALF_WIDTH = 18


def native_extensions(source):
    primary, offset = source.header(0)
    if (primary["FILENAME"] != source.filename or
            (primary["INSTRUME"], primary["DETECTOR"]) != ("ACS", "WFC") or
            "F850LP" not in (primary["FILTER1"], primary["FILTER2"])):
        raise ValueError("Unexpected ACS native product")
    extensions = {}
    for _ in range(6):
        header, first_byte = source.header(offset)
        name, version = header["EXTNAME"], header["EXTVER"]
        extensions[name, version] = (header, first_byte)
        size = abs(header["BITPIX"]) // 8 * prod(header[f"NAXIS{i + 1}"] for i in range(header["NAXIS"]))
        offset = first_byte + end_of_block(size)
    if set(extensions) != {(name, v) for v in (1, 2) for name in ("SCI", "ERR", "DQ")}:
        raise ValueError("Expected ACS SCI, ERR, and DQ for both chips")
    # The native SCI headers reference small distortion arrays after the chip images.
    tail = b"".join(source.read(start, min(start + 245760, source.size)).read_bytes()
                    for start in range(offset, source.size, 245760))
    placeholder = fits.PrimaryHDU().header.tostring().encode("ascii")
    return primary, extensions, BytesIO(placeholder + tail)


def stamp(source, entry, center):
    header, offset = entry
    dtype = {-32: np.dtype(">f4"), 16: np.dtype(">i2")}[header["BITPIX"]]
    x, y = (int(round(value)) for value in center)
    x0, x1 = x - HALF_WIDTH, x + HALF_WIDTH + 1
    y0, y1 = y - HALF_WIDTH, y + HALF_WIDTH + 1
    if not (0 <= x0 < x1 <= header["NAXIS1"] and 0 <= y0 < y1 <= header["NAXIS2"]):
        raise ValueError("Native ACS inspection stamp crosses the chip boundary")
    ncols = header["NAXIS1"]
    row_bytes = dtype.itemsize * ncols
    start, stop = offset + y0 * row_bytes, offset + y1 * row_bytes
    full_name = f"{source.etag[1:-1]}-{start}-{stop - 1}.bytes"
    full_path = source.cache.raw / source.range_cache_prefix / source.filename / full_name
    step = stop - start if full_path.is_file() else 8 * row_bytes
    rows = np.concatenate([
        np.fromfile(source.read(block, min(block + step, stop)), dtype=dtype)
        for block in range(start, stop, step)
    ]).reshape(y1 - y0, ncols)
    return rows[:, x0:x1].astype(float) * header.get("BSCALE", 1) + header.get("BZERO", 0)


def inspect(cache, row, target, residual):
    source = HubbleSections(cache, row["input_file"])
    header, entries, distortion = native_extensions(source)
    if header["ROOTNAME"] != row["native"]["obs_id"] or abs(header["EXPTIME"] - row["exptime_s"]) > .01:
        raise ValueError("Calibrated and drizzled exposure identity or duration disagrees")
    matches = []
    with fits.open(distortion, memmap=False) as lookup:
        for version in (1, 2):
            science, _ = entries["SCI", version]
            wcs = WCS(science, fobj=lookup, fix=False).celestial
            x, y = map(float, wcs.world_to_pixel(residual))
            if 0 <= x < science["NAXIS1"] and 0 <= y < science["NAXIS2"]:
                matches.append((version, wcs, (x, y)))
    if len(matches) != 1:
        raise ValueError("The residual position must fall on one ACS chip")
    version, wcs, position = matches[0]
    science, quality = [stamp(source, entries[name, version], position) for name in ("SCI", "DQ")]
    quality = quality.astype(np.int32)
    x0, y0 = (round(v) - HALF_WIDTH for v in position)
    yy, xx = np.indices(science.shape)
    sky = wcs.pixel_to_world(xx + x0, yy + y0)
    radius = sky.separation(residual).arcsec
    good_sky = (radius >= .3) & (radius <= .48) & (quality == 0) & np.isfinite(science)
    if good_sky.sum() < 20:
        raise ValueError("Too few clean native sky pixels")
    background = float(np.median(science[good_sky]))
    signal = science - background
    closest = np.unravel_index(np.argmin(radius), radius.shape)
    peak = np.unravel_index(np.argmax(np.where(radius <= .16, signal, -np.inf)), signal.shape)
    peak_distance = float(radius[peak])
    peak_counts = float(signal[peak])
    error_header, error_offset = entries["ERR", version]
    peak_x, peak_y = int(peak[1] + x0), int(peak[0] + y0)
    if error_header["BITPIX"] != -32 or error_header["BUNIT"] != "ELECTRONS":
        raise ValueError("Unexpected ACS error image")
    error_byte = error_offset + 4 * (peak_x + peak_y * error_header["NAXIS1"])
    peak_error = float(np.fromfile(source.read(error_byte, error_byte + 4), dtype=">f4")[0])
    aperture = radius <= .24
    dq_values, counts = np.unique(quality[aperture], return_counts=True)
    good_aperture = aperture & (quality == 0)
    cr_flag = (quality & CR) != 0
    result = dict(
        id=row["native"]["obs_id"], filename=source.filename, chip=entries["SCI", version][0]["CCDCHIP"],
        utc_start=Time(header["EXPSTART"], format="mjd", scale="utc").isot, exposure_s=header["EXPTIME"],
        stamp_origin_xy=[x0, y0], residual_xy=list(position), jwst_xy=list(map(float, wcs.world_to_pixel(target))),
        background_electrons_per_pixel=background, dq_at_nearest_pixel=int(quality[closest]),
        peak_within_0p16_arcsec=dict(
            detector_xy=[peak_x, peak_y], offset_arcsec=peak_distance,
            electrons_above_sky=peak_counts, pipeline_error_electrons=peak_error,
            dq=int(quality[peak]), has_cosmic_ray_bit=bool(quality[peak] & CR),
        ),
        aperture_pixels=int(aperture.sum()), clean_aperture_pixels=int(good_aperture.sum()),
        dq_pixels_by_value={str(v): int(n) for v, n in zip(dq_values, counts, strict=True)},
        cosmic_ray_flagged_aperture_pixels=int(np.sum(aperture & cr_flag)),
        signed_aperture_electrons_per_s=float(signal[aperture].sum() / header["EXPTIME"]),
        cr_masked_aperture_electrons_per_s=float(signal[aperture & ~cr_flag].sum() / header["EXPTIME"]),
        clean_aperture_electrons_per_s=float(signal[good_aperture].sum() / header["EXPTIME"]),
        archive_ranges=source.ranges,
    )
    display = signal / header["EXPTIME"], quality, position[0] - x0, position[1] - y0, peak
    return result, display


def render(records, views):
    fig = Figure(figsize=(7.3, 7.0), layout="constrained")
    axes = fig.subplots(len(views), 2, squeeze=False)
    limit = float(np.nanpercentile(np.abs(np.asarray([view[0] for view in views])), 99))
    for panels, record, (signal, quality, x, y, peak) in zip(axes, records, views, strict=True):
        scale = panels[0].imshow(signal, origin="lower", cmap="magma", vmin=-limit / 4, vmax=limit)
        panels[1].imshow(quality != 0, origin="lower", cmap="Greys", vmin=0, vmax=1)
        yy, xx = np.where((quality & CR) != 0)
        panels[1].scatter(xx, yy, color="#cf5b37", marker="x", s=12, lw=.8)
        for axis in panels:
            axis.add_patch(Circle((x, y), 4.8, fill=False, color="#16b3bc"))
            axis.plot(peak[1], peak[0], "+", color="#f2aa27", ms=6)
            axis.set(xticks=[], yticks=[])
        panels[0].set_title(f"{record['id']} · ACS/WFC chip {record['chip']}")
        panels[1].set_title("DQ mask · crosses mark flag 4096")
    fig.colorbar(scale, ax=axes[:, 0], label="Sky-subtracted electrons per second")
    fig.suptitle("6 February 2011 · Native F850LP pixels near the optical residual")
    save_figure(fig, FIGURES / TAG)


def main():
    data = json.loads(SOURCE.read_text(encoding="utf-8"))
    target = SkyCoord(*data["position_icrs_deg"], unit="deg")
    february = data["february_f850lp_against_january"]
    bright = next(row for row in february if row["exposure"] == "jb5x5bqnq")
    east, north = bright["core_fit"]["offset_xy_arcsec"]
    residual = target.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    selected = [row for row in data["exposures"] if row["fits_utc"].startswith("2011-02-06")]
    if {row["native"]["obs_id"] for row in selected} != {"jb5x5bqlq", "jb5x5bqnq"}:
        raise ValueError("Unexpected February ACS exposure selection")
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    records, views = zip(*(inspect(cache, row, target, residual) for row in selected), strict=True)
    render(records, views)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        drizzled_result_sha256=text_digest(SOURCE), jwst_position_icrs_deg=data["position_icrs_deg"],
        fitted_residual_icrs_deg=[residual.ra.deg, residual.dec.deg], exposures=list(records),
        scope="Native calibrated FLC data used by the archive mosaics. Coordinates use the released SIP "
        "and detector-distortion tables. Electron rates omit pixel area, aperture and PSF corrections. "
        "Pipeline pixel errors are diagnostic values. Quality flags are defined by STScI.",
    ))


if __name__ == "__main__":
    main()
