"""Measure time-matched Fermi LAT exposure around the January 2011 VISTA residual."""

import json
from io import BytesIO
from pathlib import Path

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from matplotlib.ticker import FuncFormatter
from measure_jades_103607_fermi import (
    APERTURE_DEG,
    EVENT_ZENITH_DEG,
    MAX_INCIDENCE_DEG,
    WIDE_INCIDENCE_DEG,
    measure,
)
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_fermi_vista_2011"
SOURCE = OUT / "module_b_001_maxi_vista_2011.json"
CALIBRATION = OUT / "module_b_001_fermi_products.json"
SPACECRAFT = (
    "https://nasa-heasarc.s3.us-east-1.amazonaws.com/fermi/data/lat/weekly/"
    "1s_spacecraft/lat_1sec_spacecraft_weekly_w139_p310_v001.fits"
)
QUERY_ID = "L261213121441F357373F14"
RESULT = f"https://fermi.gsfc.nasa.gov/cgi-bin/ssc/LAT/QueryResults.cgi?id={QUERY_ID}"
PHOTONS = f"https://fermi.gsfc.nasa.gov/FTP/fermi/data/lat/queries/{QUERY_ID}_PH00.fits"
RANGE_END = 3 * 1024**2 - 1
ROI_DEG = 8


def spacecraft_prefix(cache):
    name = f"fermi/lat_w139_p310_1s_prefix_{RANGE_END + 1}.bin"
    match = any(r["url"] == SPACECRAFT and r["path"] == f"data/raw/{name}" for r in cache.records)
    response = None
    if not match or not (cache.raw / name).is_file():
        response = requests.get(
            SPACECRAFT, headers={"Range": f"bytes=0-{RANGE_END}"}, timeout=(22, 55), stream=True
        )
        if response.status_code != 206 or not response.headers.get("Content-Range", "").startswith(
            f"bytes 0-{RANGE_END}/"
        ):
            response.close()
            raise ValueError("HEASARC spacecraft response did not honor the exact byte range")
    path = cache.fetch(
        SPACECRAFT,
        name,
        survey="NASA Fermi LAT",
        version="HEASARC week 139",
        kind="observed_FITS_byte_range",
        response=response,
    )
    if path.stat().st_size != RANGE_END + 1:
        raise ValueError("Incomplete spacecraft byte range")
    return path, dict(receipt(path, SPACECRAFT), byte_range_inclusive=[0, RANGE_END])


def decode_spacecraft(path, interval):
    payload = path.read_bytes()
    stream = BytesIO(payload)
    primary = fits.Header.fromfile(stream)
    extension = fits.Header.fromfile(stream)
    if primary["NAXIS"] != 0 or extension["EXTNAME"] != "SC_DATA" or extension["PCOUNT"] != 0:
        raise ValueError("Unexpected native spacecraft FITS layout")
    offset = stream.tell()
    n = (len(payload) - offset) // extension["NAXIS1"]
    body = payload[offset : offset + n * extension["NAXIS1"]]
    if not 0 < n <= extension["NAXIS2"]:
        raise ValueError("Invalid number of native spacecraft rows")
    for key in ("CHECKSUM", "DATASUM"):
        extension.remove(key, ignore_missing=True)
    extension["NAXIS2"] = n
    padded = body + b"\0" * ((-len(body)) % 2880)
    buffer = primary.tostring().encode("ascii") + extension.tostring().encode("ascii") + padded
    with fits.open(BytesIO(buffer)) as hdus:
        sc = hdus["SC_DATA"]
        epoch = Time(extension["MJDREFI"], extension["MJDREFF"], format="mjd", scale="tt")
        first, last = (epoch + np.array([sc.data["START"][0], sc.data["STOP"][-1]]) * u.s).utc
        if first > interval[0] or last < interval[1] or not np.all(np.diff(sc.data["START"]) > 0):
            raise ValueError("The spacecraft prefix does not bracket the complete analysis window")
        sc.header["TSTOP"] = float(sc.data["STOP"][-1])
        destination = ROOT / "tmp" / f"{TAG}_decoded_sc.fits"
        hdus.writeto(destination, overwrite=True)
    return destination, [first.isot, last.isot]


def files(cache, interval):
    listing = cache.fetch(
        RESULT,
        f"metadata/{TAG}_fermi_query.html",
        survey="NASA Fermi LAT",
        version="FSSC completed query",
        kind="archive_product_listing",
    )
    if PHOTONS not in listing.read_text(encoding="utf-8"):
        raise ValueError("The completed FSSC result does not list its photon FITS file")
    photons = cache.fetch(
        PHOTONS,
        f"fermi/{QUERY_ID}_PH00.fits",
        survey="NASA Fermi LAT",
        version="FSSC cutout",
        kind="observed_fermi_fits",
    )
    prefix, raw = spacecraft_prefix(cache)
    spacecraft, utc = decode_spacecraft(prefix, interval)
    return {
        "EVENTS": dict(record=receipt(photons, PHOTONS), result_page=receipt(listing, RESULT)),
        "SC_DATA": dict(
            record=dict(path=spacecraft.relative_to(ROOT).as_posix(), sha256=digest(spacecraft)),
            native_byte_receipt=raw,
            utc_coverage=utc,
        ),
    }


def plot(date, photons, summaries, windows):
    fig = Figure(figsize=(10.3, 4.4), layout="constrained")
    sky, time = fig.subplots(1, 2)
    points = sky.scatter(
        [r["offset_east_deg"] for r in photons],
        [r["offset_north_deg"] for r in photons],
        c=[np.log10(r["energy_mev"]) for r in photons],
        vmin=3,
        vmax=5,
        cmap="viridis",
        s=24,
    )
    if photons:
        bar = fig.colorbar(points, ax=sky, ticks=[3, 4, 5], shrink=0.85, label="Energy (GeV)")
        bar.set_ticklabels(["1", "10", "100"])
    else:
        sky.text(0.5, 0.90, "No photons pass the cuts", ha="center", transform=sky.transAxes)
    sky.add_patch(Circle((0, 0), APERTURE_DEG, fill=False, ec="#b45309"))
    sky.plot(0, 0, "+", color="#b45309")
    sky.set(
        xlim=(ROI_DEG, -ROI_DEG),
        ylim=(-ROI_DEG, ROI_DEG),
        aspect="equal",
        xlabel="East offset (deg)",
        ylabel="North offset (deg)",
        title="Selected LAT photons",
    )
    bins = [v for k, v in summaries.items() if k.startswith("bin ")]
    day = Time(date, scale="utc")
    for b in bins:
        lo, hi = (Time(b["utc_intervals"][0], scale="utc") - day).sec / 60
        time.bar(lo, b["livetime_s"], width=hi - lo, align="edge", color="#256b91", alpha=0.82)
    for key, color in zip(windows, ("#8dc58d", "#8dc58d", "#6d28d9"), strict=True):
        lo, hi = (Time(windows[key][0], scale="utc") - day).sec / 60
        time.axvspan(lo, hi, color=color, alpha=0.25)
        if key == "WISE frameset":
            time.axvline((lo + hi) / 2, color=color, ls="--", lw=1)
    time.xaxis.set_major_formatter(
        FuncFormatter(lambda x, _: f"{int(x // 60):02d}:{int(x % 60):02d}")
    )
    time.set(
        xlabel="UTC · VISTA intervals shaded, WISE dashed",
        ylabel="Qualified livetime per 10 min (s)",
        title="LAT pointing and livetime",
    )
    fig.suptitle(f"Fermi LAT · {date} · JADES 103607")
    return fig


def main():
    source = json.loads(SOURCE.read_text(encoding="utf-8"))
    calibration = json.loads(CALIBRATION.read_text(encoding="utf-8"))["calibration"]
    date = source["utc_date"]
    point = SkyCoord(*source["target_icrs_deg"], unit="deg")
    window = Time([f"{date}T01:00:00", f"{date}T04:30:00"], scale="utc")
    time_windows = {
        r["label"]: [[r["begin_utc"], r["end_utc"]]] for r in source["infrared_windows"]
    }
    bins = np.arange(0, (window[1] - window[0]).sec + 1, 600)
    times = (window[0] + bins * u.s).isot
    named_windows = {
        "full": [window.isot.tolist()],
        **time_windows,
        **{f"bin {lo[11:16]}": [[lo, hi]] for lo, hi in zip(times[:-1], times[1:], strict=True)},
    }
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    products = files(cache, window)
    with fits.open(ROOT / products["EVENTS"]["record"]["path"]) as hdus:
        zenith = hdus["EVENTS"].data["ZENITH_ANGLE"]
        photon_screen = dict(
            count=len(zenith),
            zenith_deg=[float(zenith.min()), float(zenith.max())] if len(zenith) else None,
            passing_zenith_cut_count=int(np.sum(zenith <= EVENT_ZENITH_DEG)),
        )
    selection = dict(products=products, bounds_utc=window.isot.tolist())
    results = {}
    for maximum in (MAX_INCIDENCE_DEG, WIDE_INCIDENCE_DEG):
        results[str(maximum)] = measure(
            selection,
            calibration,
            point,
            None,
            maximum,
            custom_windows=named_windows,
            roi_radius=ROI_DEG,
        )
        summaries = results[str(maximum)]["summaries"]
        print(
            maximum,
            [
                (
                    name,
                    r["aperture_count"],
                    round(r["livetime_s"], 2),
                    r["spectrum_models"][0]["upper_95_photons_cm2_s"],
                )
                for name, r in summaries.items()
                if not name.startswith("bin ")
            ],
            flush=True,
        )
    choice = results[str(MAX_INCIDENCE_DEG)]
    fig_path = FIGURES / f"{TAG}.png"
    save_figure(
        plot(date, choice["qualified_photons"], choice["summaries"], time_windows), fig_path
    )
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            timing_source_sha256=digest(SOURCE),
            target_icrs_deg=source["target_icrs_deg"],
            utc_date=date,
            input_products=products,
            downloaded_photon_screen=photon_screen,
            calibration=calibration,
            aperture_deg=APERTURE_DEG,
            results_by_incidence_deg=results,
            figure=dict(path=fig_path.relative_to(ROOT).as_posix(), sha256=digest(fig_path)),
            scope="Pass 8 SOURCE events selected by the FSSC and HEASARC week 139 spacecraft records. The one-second bins "
            "supply pointing and livetime. Flux limits use the front/back effective area, efficiency "
            "and aperture containment for a constant source in the stated time window and spectrum. "
            "Each selected count is permitted to be from the source. Zero exposure yields a null flux bound.",
        ),
    )


if __name__ == "__main__":
    main()
