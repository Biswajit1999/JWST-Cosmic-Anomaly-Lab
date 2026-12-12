"""Reconstruct the quality-screened October BAT snapshots with HEASoft."""

import json
import os
import subprocess

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from measure_jades_103607_fermi import verified_path
from scipy.ndimage import map_coordinates

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_swift_bat_imaging"
COVERAGE = OUT / "module_b_001_swift_bat_coverage.json"
CALDB = "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/swift/bat/"
CALIBRATION = {
    "index": "caldb.indx",
    "aperture": "bcf/swbaperflux20041120v001.fits",
    "teldef": "bcf/swb20070911v001.teldef",
    "distortion": "bcf/swbdistort20041120v001.fits",
    "badpix": "bcf/swbbadpix20041120v009.fits.gz",
}
CRAB = (83.6330, 22.0150)
CODING_TOLERANCE = .08


def calibrations():
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    results = {}
    for name, relative in CALIBRATION.items():
        url = CALDB + relative
        path = cache.fetch(url, f"swift_bat/calibration/{relative.rsplit('/', 1)[-1]}",
                           survey="NASA Swift BAT", version="Swift BAT CALDB 20230607",
                           kind="instrument_calibration_fits")
        results[name] = receipt(path, url)
    return results


def tool(work, commands, name, **params):
    args = [name, *(f"{key}={value}" for key, value in params.items()), "clobber=yes"]
    commands.append([item.replace(str(ROOT) + os.sep, "<repo>/") for item in args])
    print(work.name, name, flush=True)
    result = subprocess.run(args, cwd=work, capture_output=True, text=True, check=False)
    log = work / f"{len(commands):02d}_{name}.log"
    log.write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"{name} failed with exit {result.returncode}. See {log}.")


def detector_mask(enable_path, dph_path, calibration):
    with (
        fits.open(dph_path) as dph,
        fits.open(enable_path) as enable,
        fits.open(ROOT / calibration["index"]["path"]) as cif,
        fits.open(ROOT / calibration["badpix"]["path"]) as badpix,
    ):
        hist = dph["BAT_DPH"].header
        when = hist["DATE-OBS"][:10]
        table = cif["CIF"].data
        matches = table[(table["CAL_CNAM"] == "BADPIX") & (table["CAL_QUAL"] == 0)
                        & (table["CAL_VSD"] <= when)]
        selected = max(matches, key=lambda x: (x["CAL_VSD"], x["CAL_VST"]))
        if not calibration["badpix"]["url"].endswith(selected["CAL_FILE"]):
            raise ValueError("Unexpected Swift BAT CALDB bad-pixel filename")
        ext = int(selected["CAL_XNO"])
        maps = enable["Det_Enable_Map"].data
        start, stop = hist["TSTART"], hist["TSTOP"]
        usable = maps[(maps["TIME"] <= start) & (maps["DATA_FLAGS"] == 0)]
        if not len(usable) or np.any((maps["TIME"] > start) & (maps["TIME"] < stop)):
            raise ValueError("Cannot associate one valid detector-enable map with the snapshot")
        last = usable[np.argmax(usable["TIME"])]
        flight = last["FLAG"] == enable["Det_Enable_Map"].header["GOODVAL"]
        good = flight & (badpix[ext].data == 0)
        return (~good).astype(np.uint8), int(flight.sum()), ext


def source_catalog(path, target):
    center = SkyCoord(*target, unit="deg")
    azimuth = np.arange(16) * (360 / 16)
    controls = center.directional_offset_by(
        np.concatenate((azimuth, azimuth + 11.25)) * u.deg,
        np.repeat([3.5, 5.5], 16) * u.deg,
    )
    names = ["JADES 103607", "Crab", *(f"Control {i:02d}" for i in range(len(controls)))]
    table = Table(
        [names, [target[0], CRAB[0], *controls.ra.deg],
         [target[1], CRAB[1], *controls.dec.deg], np.arange(1, len(names) + 1)],
        names=("NAME", "RA_OBJ", "DEC_OBJ", "CATNUM"), dtype=("S30", "f8", "f8", "i4"),
    )
    for key in ("RA_OBJ", "DEC_OBJ"):
        table[key].unit = "deg"
    table.write(path, overwrite=True)


def extract_rows(path):
    table = Table.read(path, hdu=1)
    rows = {}
    for row in table:
        name = row["NAME"].strip()
        if name not in ("JADES 103607", "Crab") and not name.startswith("Control "):
            continue
        rate = "RATE" if "RATE" in row.colnames else "COUNTS"
        cols = (
            rate, f"{rate}_ERR", "BKG_VAR", "SNR", "PCODEFR", "DETECT_STATUS",
            "CONSTRAINT_FLAG", "RA_OBJ", "DEC_OBJ", "IMXPIX", "IMYPIX",
        )
        values = {}
        for key in cols:
            v = row[key]
            values[key.lower()] = float(v) if not np.ma.is_masked(v) and np.isfinite(v) else None
        rows[name] = values
    return rows


def rate_summary(sources, live):
    target = sources["JADES 103607"]
    if target["detect_status"] != 0 or target["constraint_flag"] != 11:
        raise ValueError("Failed fixed-position and fixed-width BAT fit")
    controls = [item for name, item in sources.items()
                if name.startswith("Control ") and item["detect_status"] == 0
                and item["constraint_flag"] == 11 and item["counts_err"] > 0
                and abs(item["pcodefr"] - target["pcodefr"]) <= CODING_TOLERANCE]
    z = np.asarray([item["counts"] / max(item["counts_err"], item["bkg_var"]) for item in controls])
    if len(z) < 12 or not np.isfinite(z).all():
        raise ValueError("Fewer than 12 valid BAT controls at comparable coding")
    scale = float(np.sqrt(np.mean(z**2)))
    sigma = max(target["counts_err"], target["bkg_var"]) * max(1., scale)
    signed = target["counts"] / live
    return dict(
        rate_count_per_s=signed, sigma_count_per_s=sigma / live,
        upper_3sigma_count_per_s=max(signed, 0.) + 3 * sigma / live,
        control_coding_tolerance=CODING_TOLERANCE,
        control_count=len(z), control_normalized_rms=scale,
        control_normalized_median=float(np.median(z)),
    )


def measure(row, calibration, target, energy, selection=None):
    suffix = "" if selection is None else f"_row{selection['index']}"
    work = ROOT / "tmp" / TAG / (row["filename"].split(".")[0] + suffix)
    work.mkdir(parents=True, exist_ok=True)
    bat = {key: str(verified_path(meta)) for key, meta in row["products"].items()}
    cal = {key: str(verified_path(meta)) for key, meta in calibration.items()}
    mask, enabled, calibration_extension = detector_mask(bat["detector_enable"], bat["dph"], calibration)
    fits.writeto(work / "flight_caldb.mask", mask, header=fits.Header({"GOODVAL": 0}), overwrite=True)
    source_catalog(work / "positions.fits", target)
    commands = []
    lo, hi = energy
    selection_args = {}
    if selection is not None:
        with fits.open(bat["dph"]) as hdus:
            start = float(hdus["BAT_DPH"].data["TIME"][selection["index"]])
        selection_args = dict(tstart=start, tstop=start + selection["exposure_s"])
    tool(work, commands, "batbinevt", infile=bat["dph"], outfile="observed.dpi",
         outtype="DPI", timedel=0, timebinalg="uniform", energybins=f"{lo}-{hi}",
         weighted="no", outunits="COUNT", **selection_args)
    tool(work, commands, "bathotpix", infile="observed.dpi", outfile="quality.mask",
         detmask="flight_caldb.mask", chatter=2)
    tool(work, commands, "batclean", infile="observed.dpi", outfile="background.dpi",
         incatalog="NONE", detmask="quality.mask", aperture="NONE", srcclean="no", outversion="fit")
    geometry = dict(attitude=bat["attitude"], detmask="quality.mask",
                    aperture=cal["aperture"], teldef=cal["teldef"], keepbits="ALL", copyall="no")
    tool(work, commands, "batfftimage", infile="observed.dpi", outfile="sky.fits",
         bkgfile="background.dpi", bkgvarmap="poisson.fits", bkgvartype="STDDEV",
         pcodemap="APPEND_LAST", **geometry)
    tool(work, commands, "batcelldetect", infile="sky.fits", outfile="sources.fits",
         rows=1, snrthresh=7.0, incatalog="positions.fits", pcodefile="sky.fits[1]",
         pcodethresh=.05, srcfit="yes", posfit="no", psfshape="GAUSSIAN",
         keepbadsources="yes", distfile=cal["distortion"], signifmap="significance.fits")
    with fits.open(work / "sky.fits") as hdus:
        header = hdus[0].header
        unit = header["BUNIT"]
        live = float(header["EXPOSURE"])
        if unit != "count" or not header["NGPIXAPP"] or not header["PCODEAPP"]:
            raise ValueError("Expected BAT mask-weighted counts normalized to the detector array")
        expected = row["measurement"]["exposure_s"] if selection is None else selection["exposure_s"]
        if abs(live - expected) > .01:
            raise ValueError(f"Expected {expected} s, received {live} s BAT exposure")
    with fits.open(work / "quality.mask") as hdus:
        n_good = int(np.count_nonzero(hdus[0].data == 0))
    sources = extract_rows(work / "sources.fits")
    return dict(
        snapshot=row["measurement"], selected_histogram=selection, exposure_s=live,
        obsid=row["obsid"], fits_unit=unit, n_enabled=enabled, n_good_detectors=n_good,
        caldb_mask_extension=calibration_extension, map_creator=header["CREATOR"],
        sources=sources, jades_rate=rate_summary(sources, live), commands=commands,
    ), work


def figure(reductions, position, energy):
    target = SkyCoord(*position, unit="deg")
    fig, axes = plt.subplots(1, len(reductions), figsize=(12, 4.5), layout="constrained",
                             sharex=True, sharey=True)
    bounds = 3.5
    offsets = np.linspace(-bounds, bounds, 121)
    east, north = np.meshgrid(offsets, offsets)
    grid = SkyCoord(lon=east * u.deg, lat=north * u.deg, frame=target.skyoffset_frame())
    for ax, (reduction, work) in zip(axes, reductions, strict=True):
        with fits.open(work / "significance.fits") as hdus:
            hdu = next(h for h in hdus if h.data is not None and h.data.ndim == 2)
            wcs = WCS(hdu.header, naxis=2).celestial
            x, y = wcs.world_to_pixel(grid)
            cutout = map_coordinates(hdu.data, [y, x], order=1, mode="constant", cval=np.nan)
            image = ax.imshow(cutout, extent=(-bounds, bounds, -bounds, bounds),
                              origin="lower", cmap="RdBu_r", vmin=-5, vmax=5)
        ax.scatter(0, 0, facecolor="none", edgecolor="black", s=100, linewidth=1)
        selected = reduction["selected_histogram"]
        start = (selected["interval_utc"][0] if selected else reduction["snapshot"]["gti_utc"][0][0])
        ax.set(xlim=(bounds, -bounds), xlabel="East offset (deg)",
               title=f"{start[11:19]} UTC · {reduction['exposure_s']:.0f} s")
    axes[0].set_ylabel("North offset (deg)")
    fig.colorbar(image, ax=axes, label="Local significance")
    fig.suptitle(f"Swift BAT sky reconstruction near JADES 103607 · {energy[0]}–{energy[1]} keV")
    path = ROOT / "figures/jwst_cross_detector" / f"{TAG}.png"
    fig.savefig(path, dpi=165)
    plt.close(fig)
    return path.relative_to(ROOT).as_posix()


def main():
    if not os.environ.get("HEADAS"):
        raise RuntimeError("Initialize HEASoft before running Swift BAT imaging.")
    coverage = json.loads(COVERAGE.read_text(encoding="utf-8"))
    target = coverage["position_icrs_deg"]
    energy = coverage["detector_rate_energy_kev"]
    calibration = calibrations()
    reductions = []
    for row in coverage["windows"]["oct"]["candidates"]:
        bins = row["measurement"]["histogram_screen"]
        if all(r["excludes_saa_and_low_boresight_elevation"] and not r["data_flags"] for r in bins):
            reductions.append(measure(row, calibration, target, energy))
            for interval in bins:
                if any(abs(v - interval["exposure_s"]) < .01
                       for v in interval["exact_jwst_overlap_s"].values()):
                    reductions.append(measure(row, calibration, target, energy, interval))
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        coverage_sha256=text_digest(COVERAGE), position_icrs_deg=target, energy_kev=energy,
        calibration=calibration, measurements=[r for r, _ in reductions],
        sky_figure=figure(reductions, target, energy),
    ))


if __name__ == "__main__":
    main()
