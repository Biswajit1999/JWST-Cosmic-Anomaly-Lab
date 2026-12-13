"""Plot the actual date coverage and 2026 archival gaps at JADES 103607."""

import json
from datetime import datetime

from astropy.time import Time
from download_jwst_cross_detector import OUT
from matplotlib.dates import DateFormatter, MonthLocator, YearLocator
from matplotlib.figure import Figure
from measure_jades_103607_hst_history import epoch_start
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

PREFIX = "module_b_001_"
TAG = PREFIX + "cross_survey_timeline"
KEYS = (
    "dss",
    "hst_acs_f850lp_registered",
    "hst_f160w_history",
    "jan2011_hst_optical",
    "spitzer_epochs",
    "spitzer_aors_2006",
    "vista_spitzer_20110211",
    "spitzer_cbcd_40855552_ch2",
    "spitzer_cbcd_40861696_ch2",
    "spitzer_2016",
    "video_h_history",
    "hawki_2011",
    "chandra_full_history",
    "rapidxmm",
    "meerkat",
    "euclid_dr1_h_history",
    "native_november_fade",
    "hst_20261210_coverage",
    "optical_nir_20261211",
    "rubin_2026_alerts",
    "des_z_history",
    "ztf_coverage",
    "swift_coverage",
    "swift_xrt_history",
    "tess_history",
    "lco_r_history",
    "alma_continuum",
    "vla_radio_history",
    "xray_surveys",
    "maxi_2026",
    "fermi",
    "rubin_ppdb",
    "wise_history",
    "wise_vista_2011",
    "maxi_vista_2011",
    "fermi_vista_2011",
    "spherex_history",
    "miri_followup",
    "muse_eso",
    "isaac_j_epochs",
    "isaac_ks_same_night",
    "vimos_history",
    "sofi_history",
    "sofi_november",
    "susi_red_1998_flux",
    "askap",
    "atca",
)


def read_all():
    data, provenance = {}, {}
    for key in KEYS:
        path = OUT / f"{PREFIX}{key}.json"
        data[key] = json.loads(path.read_text(encoding="utf-8"))
        provenance[path.name] = text_digest(path)
    return data, provenance


def day_list(values):
    return sorted({str(value)[:10] for value in values})


def mjd_utc(value):
    return Time(value, format="mjd", scale="utc").isot


def collect(data, hashes):
    full_chandra = data["chandra_full_history"]
    chandra = []
    for meta in full_chandra["inputs"].values():
        path = OUT / meta["path"]
        if text_digest(path) != meta["sha256"]:
            raise ValueError("Chandra campaign changed after its combined audit")
        hashes[path.name] = meta["sha256"]
        chandra.extend(json.loads(path.read_text(encoding="utf-8"))["observations"])
    # The short Spitzer bands were observed in these independent epoch windows.
    # Exact input exposures are reported in the linked mosaic measurement.
    irac_windows = ("2004-08", "2005-08", "2006-02", "2011-09", "2012-03")
    cbcd_days = [
        data[key]["utc_day"] for key in ("spitzer_cbcd_40861696_ch2", "spitzer_cbcd_40855552_ch2")
        if data[key]["measurements"]
    ]
    radio = data["meerkat"]["contributing_date_range_utc"]
    xray = data["xray_surveys"]
    history = {
        "Palomar and UK Schmidt DSS plates": day_list(
            row["observation_date"] for row in data["dss"]["requests"] if row["status"] == "measured"
        ),
        "ROSAT PSPC": day_list(
            row["nominal_scc_dates_within_300_arcsec"][0]
            for row in xray["rosat"]["observations"]
            if row["status"] == "measured" and row["nominal_scc_dates_within_300_arcsec"]
        ),
        "Chandra ACIS": day_list(r["start_utc"] for r in chandra if r["status"] == "measured"),
        "XMM-Newton EPIC": day_list(
            r["start_date"] for r in data["rapidxmm"]["observations"] if r["band6_flags"] == 0
        ),
        "HST ACS optical measured": day_list([
            r["first_input_date"] for r in data["hst_acs_f850lp_registered"]["epochs"]
            if r["status"] == "covered"
        ] + [
            row["header_start_date"] for exposures in data["jan2011_hst_optical"]["nightly"].values()
            for row in exposures if row["status"] == "measured"
        ]),
        "NTT SOFI near-infrared measured": day_list(
            row["utc_date"] for key in ("sofi_history", "sofi_november")
            for row in data[key]["sequences"]
            if row["reductions"]["standard"]["result"]["status"] == "measured"
        ),
        "NTT SUSI red optical measured": day_list(
            group["all"]["utc_date"] for group in data["susi_red_1998_flux"]["results_by_sky_block_width"].values()
            if group["all"]["status"] == "measured"
        ),
        "VLT ISAAC J and Ks measured": day_list(
            night["utc_date"]
            for tile in [*data["isaac_j_epochs"]["tiles"],
                         data["isaac_ks_same_night"]["ks_reductions"]["standard"]]
            for night in tile["nights"]
            if night["status"] == "measured"
        ),
        "VLT VIMOS optical measured": day_list(
            row["first_last_utc"][0] for row in data["vimos_history"]["calibrated"]
            if row["collection"] == "VIMOS" and row["status"] == "measured"
        ),
        "Spitzer IRAC survey mosaics": list(irac_windows),
        "Spitzer IRAC individual visits": day_list([
            mjd_utc(row["mjd"][0])
            for row in [*data["spitzer_aors_2006"]["visits"], *data["vista_spitzer_20110211"]["spitzer"]]
            if row["status"] == "measured"
        ] + cbcd_days),
        "Spitzer IRAC 2016 stack inputs": data["spitzer_2016"]["channels"]["1"].get("used_dates_utc", []),
        "WISE L1b metadata": day_list(
            visit["first_last_utc"][0] for visit in data["wise_history"]["coverage"]["groups"]
        ),
        "WISE W1/W2 measured": day_list(
            row["midpoint_utc"] for row in data["wise_vista_2011"]["frame_audits"]
            if row["status"] == "usable target pixel"
        ),
        "MAXI GSC event timing": day_list(
            row["begin_utc"] for row in data["maxi_vista_2011"]["stream_results"]["gsc_low"]["clusters"]
        ),
        "Fermi LAT measured": day_list(
            start for start, _ in data["fermi_vista_2011"]["results_by_incidence_deg"]["60.0"]
            ["summaries"]["full"]["utc_intervals"]
        ),
        "SPHEREx Level 2 measured": day_list(
            row["start_utc"]
            for window in data["spherex_history"]["windows"] for row in window["exposures"]
            if row["status"] == "measured"
        ),
        "JWST MIRI measured": day_list(
            r["start_utc"] for r in data["miri_followup"]["independent_epochs"]
            if r["start_utc"] < "2026-10-01"
        ),
        "HST CANDELS": day_list(
            epoch_start(r) for r in data["hst_f160w_history"]["coverage"] if r["center_weight"] > 0
        ),
        "VLT MUSE spectra": day_list(
            r["date_utc"] for r in data["muse_eso"]["cube_measurements"] if r["status"] == "measured"
        ),
        "VISTA VIDEO H band measured": day_list(
            r["date_utc"]
            for r in data["video_h_history"]["nightly"]
            if r["status"] == "measured"
        ),
        "VLT HAWK-I Ks measured": day_list(r["date_utc"] for r in data["hawki_2011"]["nightly"]),
        "Swift XRT measured": day_list(
            row["xrt"]["date_obs_utc"]
            for row in data["swift_xrt_history"]["native_observations"] if row["status"] == "measured"
        ),
        "Swift UVOT snapshot": day_list([data["swift_coverage"]["uvot"]["date_obs_utc"]]),
        "eROSITA DR1": day_list(
            day for band in xray["erosita"]["dr1_maps"].values()
            for day in band["timing"]["local_photon_utc_dates"]
        ),
        "Blanco/DES z band": day_list(
            product["date_obs_utc"]
            for night in data["des_z_history"]["nightly_results"]
            if night["status"] == "measured"
            for product in night["products"]
            if product["status"] == "usable"
        ),
        "ZTF public image metadata": data["ztf_coverage"]["available_history"]["utc_days"],
        "TESS optical pixels": day_list(
            day for sector in data["tess_history"]["sectors"] for day in sector["valid_midpoint_dates_utc"]
            if day < "2026-10-01"
        ),
        "Las Cumbres r′ measured": day_list(
            row["first_utc"] for row in data["lco_r_history"]["epochs"]
            if row["first_utc"] < "2026-10-01"
        ),
        "MeerKAT MIGHTEE coadd": radio,
        "VLA dated continuum images": day_list(
            row["fits_start_utc"] for row in data["vla_radio_history"]["measurements"]
            if row["fits_start_utc"] is not None
        ),
        "ATCA C3171 file metadata": day_list(
            mjd_utc(float(row["t_min"]))
            for row in data["atca"]["archive"]["c3171_candidate_files"]["rows"]
        ),
        "ALMA continuum measured": day_list(
            row["start_utc"] for row in data["alma_continuum"]["datasets"]
        ),
        "Euclid DR1 H band": day_list(
            r["start_date_utc"]
            for r in data["euclid_dr1_h_history"]["visit_inventory"]
            if r.get("delta") is not None
        ),
    }
    jwst_epochs = [
        mjd_utc(product["expstart_mjd"])
        for band in data["native_november_fade"]["bands"].values()
        for visit in band["inventory"]
        for product in visit["products"]
    ]
    dates = {
        "JWST NIRCam measured": day_list(
            day for day in jwst_epochs if "2026-10-01" <= day < "2026-11-27"
        ),
        "JWST MIRI post-fade": day_list(
            r["start_utc"] for r in data["miri_followup"]["independent_epochs"]
            if r["start_utc"] >= "2026-10-01"
        ),
        "MAXI GSC measured": day_list(
            scan["scan_utc"][0]
            for window in data["maxi_2026"]["windows"].values() for scan in window["scans"]
        ),
        "Fermi LAT measured": day_list(
            key for window in data["fermi"]["windows"].values()
            for key, row in window["summaries"].items()
            if key.startswith("2026-") and row["livetime_s"] > 0
        ),
        "TESS optical pixels": day_list(
            day for sector in data["tess_history"]["sectors"] for day in sector["valid_midpoint_dates_utc"]
            if "2026-10-01" <= day < "2026-11-27"
        ),
        "Las Cumbres r′ measured": day_list(
            row["first_utc"] for row in data["lco_r_history"]["epochs"]
            if "2026-10-01" <= row["first_utc"] < "2026-11-27"
        ),
        "ASKAP footprints · sign-in required": day_list(
            r["archive_utc_range"][0]
            for r in data["askap"]["event_archive"]["calibrated_restored_stokes_i_products"]
        ),
        "DECam covers target · unreleased": sorted(data["optical_nir_20261211"]["decam"]["nights"]),
        "Rubin alerts near target": day_list(
            r[label]
            for r in data["rubin_2026_alerts"]["surrounding_field"]["objects"]
            for label in ("first_alert_utc", "latest_alert_utc")
        ),
        "Rubin PPDB · nearby forced": data["rubin_ppdb"]["neighbouring_event_records"]["forced"]["days"],
        "HST archives · footprints miss": day_list(
            mjd_utc(r["start_mjd"]) for r in data["hst_20261210_coverage"]["rows"] if r["contains"] is False
        ),
    }
    return history, dates


def write_timeline(history, recent):
    fig = Figure(figsize=(10.8, 9.6), layout="constrained")
    axes = fig.subplots(2, 1, gridspec_kw={"height_ratios": (1.8, 1)})
    for y, (name, values) in enumerate(history.items()):
        times = [
            datetime.fromisoformat(value if len(value) == 10 else f"{value}-15") for value in values
        ]
        if name == "MeerKAT MIGHTEE coadd":
            axes[0].plot(times, [y] * 2, "o--", color="#226e7f", ms=3, lw=1.15)
        elif name == "ATCA C3171 file metadata":
            axes[0].scatter(times, [y] * len(times), marker="o", s=12,
                            facecolors="none", edgecolors="#90522e")
        else:
            axes[0].scatter(times, [y] * len(times), marker="|", s=100, color="#226e7f")
    axes[0].set_yticks(range(len(history)), list(history), fontsize=9)
    axes[0].set(
        xlim=(datetime(1954, 1, 1), datetime(2026, 10, 1)),
        title="Earlier observations and archive records",
    )
    axes[0].xaxis.set_major_locator(YearLocator(8))
    axes[0].xaxis.set_major_formatter(DateFormatter("%Y"))
    axes[0].invert_yaxis()
    style = (
        ("o", "#17687c"), ("p", "#216382"), ("d", "#ac593d"), ("h", "#6c4a31"),
        ("|", "#317344"), ("s", "#365990"),
        ("P", "#46667d"), ("D", "#9f522c"), ("^", "#6d597c"), ("v", "#735784"), ("x", "#585858"),
    )
    for y, ((_, values), (mark, color)) in enumerate(zip(recent.items(), style, strict=True)):
        axes[1].scatter(
            [datetime.fromisoformat(v) for v in values],
            [y] * len(values),
            marker=mark,
            s=30,
            color=color,
        )
    axes[1].set_yticks(range(len(recent)), list(recent), fontsize=9)
    axes[1].set(
        xlim=(datetime(2026, 9, 30), datetime(2026, 12, 11)),
        title="2026 event and follow-up coverage",
        xlabel="UTC observation date",
    )
    axes[1].xaxis.set_major_locator(MonthLocator(bymonthday=(1, 9, 17, 25)))
    axes[1].xaxis.set_major_formatter(DateFormatter("%d %b"))
    axes[1].invert_yaxis()
    for axis in axes:
        axis.margins(y=0.18)
        axis.grid(axis="x", alpha=0.19)
    fig.suptitle("JADES 103607 transient | historical and contemporaneous records", fontsize=15)
    save_figure(fig, FIGURES / TAG)


def main():
    data, hashes = read_all()
    history, recent = collect(data, hashes)
    write_timeline(history, recent)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(__file__),
            input_result_sha256=hashes,
            historical_records=history,
            contemporaneous_records=recent,
            scope="Observation dates or published Spitzer mosaic months. The two Palomar plates "
            "share one calendar date. The individual Spitzer "
            "and January–February 2011 ACS marks require usable aperture measurements. "
            "The March 2016 Spitzer marks show contributing days for one stacked measurement. "
            "MeerKAT endpoints enclose "
            "the contributing observations in a single published coadd. Marks do not imply "
            "continuous exposure, equal depth or common flux limits. The DES dates are from usable "
            "FITS exposure headers on measured nights. ZTF dates are public footprint metadata. "
            "TESS dates contain usable optical cadences. Las Cumbres dates come from "
            "calibrated r-prime flux measurements. ALMA marks record the start dates of "
            "historical datasets that yielded continuum measurements, some spanning multiple dates. "
            "Fermi dates have verified LAT livetime after the aperture and data-quality cuts. "
            "ROSAT start days use the nominal spacecraft clock for local events in products with "
            "usable aperture coverage. The eROSITA dates come from local DR1 photons. "
            "WISE markers are group starts from the single-exposure metadata. "
            "SPHEREx markers are dates of usable spectral-image measurements. "
            "The JWST MIRI marks show usable aperture measurements, including the post-fade observation. "
            "The VLT MUSE markers are dates of exact-position spectral extractions. "
            "The VLT ISAAC markers are dates of usable nightly J or Ks flux measurements. "
            "The VLT VIMOS markers are dates with usable calibrated optical apertures. "
            "The NTT SOFI markers are dates with usable registered near-infrared apertures. "
            "ASKAP markers use released Stokes I product footprints with unmeasured sensitivity. "
            "ATCA circles are raw file start days from nearby nominal pointings, without a target measurement. "
            "The NTT SUSI mark is a night with calibrated WB #825 aperture photometry. "
            "The VLA row uses the dated FITS headers; the 1990s NVSS mosaic has no local observing date. "
            "The 2026 lower panel includes "
            "MAXI scan days as well as public metadata for unreleased DECam images, nearby "
            "Rubin alerts and PPDB photometry at distinct coordinates, and HST products "
            "whose footprints miss the position.",
        ),
    )


if __name__ == "__main__":
    main()
