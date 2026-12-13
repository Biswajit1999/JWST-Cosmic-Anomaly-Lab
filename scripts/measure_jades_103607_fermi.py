"""Measure GeV photon counts and aperture exposure in the two JWST windows."""

import json

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from download_jades_103607_fermi import SOURCE
from download_jades_103607_fermi import TAG as PRODUCTS
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jwst_epoch_candidate import verified_path
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import gamma
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_fermi"
APERTURE_DEG = 1.
EVENT_ZENITH_DEG = 90.
MAX_INCIDENCE_DEG = 60.
WIDE_INCIDENCE_DEG = 78.
ENERGY = np.geomspace(1_000., 100_000., 97)
MODELS = (2., 2.5)
JWST_VISITS = {"oct": "jw12577001001", "nov": "jw12577004001"}
JWST_UTC_DAYS = {"oct": ("2026-10-09", "2026-10-11"), "nov": ("2026-11-24", "2026-11-25")}


def grid_axes(row):
    log_energy = np.log10(np.sqrt(row["ENERG_LO"].astype(float) * row["ENERG_HI"]))
    cosine = (row["CTHETA_LO"] + row["CTHETA_HI"]) / 2
    return cosine, log_energy


def folded_psf_integral(row, scaling):
    """Integrate the calibrated two-component PSF on its native grid."""
    _, loge = grid_axes(row)
    par0, par1, index = scaling
    scale = np.hypot(par0 * (10**loge / 100.)**index, par1)
    core, tail = row["SCORE"] * scale, row["STAIL"] * scale
    weights = core**2, row["NTAIL"] * tail**2

    def at(radius):
        wc, wt = weights
        c, t = row["GCORE"], row["GTAIL"]
        angle = np.deg2rad(radius)
        core_int = -np.expm1((1-c)*np.log1p(.5*(angle/core)**2/c))
        tail_int = -np.expm1((1-t)*np.log1p(.5*(angle/tail)**2/t))
        return wc*core_int + wt*tail_int

    result = at(APERTURE_DEG) / at(90.)
    if not np.all(np.isfinite(result) & (result >= 0) & (result <= 1)):
        raise ValueError("Invalid CALDB containment probability")
    return result


def interpolate_response(row, values, cosine):
    x, y = grid_axes(row)
    coordinates = np.meshgrid(np.clip(cosine, x[0], x[-1]),
                              np.clip(np.log10(ENERGY), y[0], y[-1]), indexing="ij")
    return RegularGridInterpolator((x, y), values)(tuple(coordinates))


def efficiency_line(params):
    slope, intercept, slope_mid, break_1, slope_hi, break_2 = params
    loge = np.log10(ENERGY)
    return (slope*loge + intercept + (slope_mid-slope)*np.maximum(0., loge-break_1)
            + (slope_hi-slope_mid)*np.maximum(0., loge-break_2))


def aperture_response(calibration, cosine, livet_frac):
    response = np.zeros((len(cosine), len(ENERGY)))
    with (fits.open(verified_path(calibration["effective_area"])) as area,
          fits.open(verified_path(calibration["psf"])) as psf):
        for kind in ("FRONT", "BACK"):
            extension = area[f"EFFECTIVE AREA_{kind}"]
            row = extension.data[0]
            unit = u.Unit(extension.columns["EFFAREA"].unit)
            aeff = interpolate_response(row, row["EFFAREA"] * unit.to(u.cm**2), cosine)
            radial = psf[f"RPSF_{kind}"].data[0]
            scaling = psf[f"PSF_SCALING_PARAMS_{kind}"].data["PSFSCALE"][0]
            psf_fraction = interpolate_response(radial, folded_psf_integral(radial, scaling), cosine)
            params = area[f"EFFICIENCY_PARAMS_{kind}"].data["EFFICIENCY_PARS"]
            efficiency = livet_frac[:, None]*efficiency_line(params[0]) + efficiency_line(params[1])
            response += aeff * psf_fraction * efficiency
    if not np.all(np.isfinite(response) & (response >= 0)):
        raise ValueError("Nonfinite or negative aperture effective area")
    return response


def interval_overlap(starts, stops, ranges):
    lower, upper = np.asarray(ranges, dtype=float).T
    return np.maximum(0, np.minimum(stops[:, None], upper) - np.maximum(starts[:, None], lower)).sum(axis=1)


def contains(times, starts, stops):
    index = np.searchsorted(starts, times, side="right") - 1
    return (index >= 0) & (times < stops[np.maximum(index, 0)])


def checked_bounds(starts, stops):
    if not len(starts) or np.any(starts >= stops) or np.any(starts[1:] < stops[:-1]):
        raise ValueError("Invalid or overlapping Fermi timing intervals")
    return starts, stops


def exact_jwst_windows(epoch):
    native = json.loads(SOURCE.read_text(encoding="utf-8"))
    rows = []
    for band in ("F200W", "F150W"):
        visit = next(r for r in native["bands"][band]["inventory"] if r["visit"] == JWST_VISITS[epoch])
        for item in visit["products"]:
            h = fits.getheader(verified_path(item))
            if h["TIMESYS"] != "UTC" or h["EXPSTART"] >= h["EXPEND"]:
                raise ValueError("Unexpected JWST exposure timestamps")
            dates = Time([h["EXPSTART"], h["EXPEND"]], format="mjd", scale="utc")
            rows.append(dict(band=band, receipt=item, interval_utc=dates.isot.tolist()))
    return sorted(rows, key=lambda row: row["interval_utc"][0])


def summarize(ranges, events, sc_spans, lt_fraction, response, target_events):
    starts, stops = sc_spans
    live = lt_fraction * interval_overlap(starts, stops, ranges)
    energy_exposure = live @ response
    in_range = np.any((events[:, None] >= ranges[:, 0]) & (events[:, None] < ranges[:, 1]), axis=1)
    choices = target_events & in_range
    count = int(np.count_nonzero(choices))
    upper = float(gamma.ppf(.95, count+1))
    spectra = []
    for index in MODELS:
        weight = ENERGY**(-index)
        exposure = float(np.trapezoid(energy_exposure*weight, ENERGY) / np.trapezoid(weight, ENERGY))
        spectra.append(dict(photon_index=index, aperture_exposure_cm2_s=exposure,
                            upper_95_photons_cm2_s=upper/exposure if exposure > 0 else None))
    return dict(aperture_count=count, livetime_s=float(live.sum()), poisson_upper_95_counts=upper,
                spectrum_models=spectra, aperture_exposure_cm2_s_by_energy=energy_exposure.tolist())


def measure(selection, calibration, target, epoch, incidence_limit, *, custom_windows=None, roi_radius=None):
    observation = selection["products"]
    with (fits.open(verified_path(observation["EVENTS"]["record"])) as ft1,
          fits.open(verified_path(observation["SC_DATA"]["record"])) as ft2):
        h, hs = ft1["EVENTS"].header, ft2["SC_DATA"].header
        for field in ("TIMESYS", "MJDREFI", "MJDREFF", "TIMEZERO"):
            if h[field] != hs[field]:
                raise ValueError("Photon and spacecraft files use different time conventions")
        if h["TIMESYS"] != "TT" or h["TIMEZERO"] != 0 or h["PASS_VER"] != "P8R3":
            raise ValueError("Unexpected time reference or LAT event processing")
        ref = Time(h["MJDREFI"], h["MJDREFF"], format="mjd", scale="tt")
        raw_events = ft1["EVENTS"].data
        raw_sc = ft2["SC_DATA"].data
        if custom_windows is not None:
            lo, hi = (Time(selection["bounds_utc"], scale="utc").tt - ref).sec
            raw_events = raw_events[(raw_events["TIME"] >= lo) & (raw_events["TIME"] < hi)]
            raw_sc = raw_sc[(raw_sc["START"] < hi) & (raw_sc["STOP"] > lo)]
        events = raw_events.copy()
        gstart, gstop = checked_bounds(ft1["GTI"].data["START"], ft1["GTI"].data["STOP"])
        zenith = SkyCoord(raw_sc["RA_ZENITH"], raw_sc["DEC_ZENITH"], unit="deg")
        boresight = SkyCoord(raw_sc["RA_SCZ"], raw_sc["DEC_SCZ"], unit="deg")
        incidence = boresight.separation(target).deg
        good = (
            (raw_sc["DATA_QUAL"] > 0) & (raw_sc["LAT_CONFIG"] == 1) & ~raw_sc["IN_SAA"]
            & (raw_sc["LIVETIME"] > 0) & (incidence <= incidence_limit)
            & (zenith.separation(target).deg <= EVENT_ZENITH_DEG-APERTURE_DEG)
        )
        sc = raw_sc[good]
        start, stop = checked_bounds(sc["START"], sc["STOP"])
        lt_fraction = sc["LIVETIME"]/(stop-start)
        if not np.all((lt_fraction > 0) & (lt_fraction <= 1.000001)):
            raise ValueError("Invalid Fermi spacecraft livetime fractions")
        cosine = np.cos(np.deg2rad(incidence[good]))

    response = aperture_response(calibration, cosine, lt_fraction)
    gti = np.column_stack((gstart, gstop))
    coords = SkyCoord(events["RA"], events["DEC"], unit="deg")
    separations = coords.separation(target).deg
    time = events["TIME"]
    cut = (
        events["EVENT_CLASS"][:, -8] & (events["ZENITH_ANGLE"] <= EVENT_ZENITH_DEG)
        & (events["ENERGY"] >= ENERGY[0]) & (events["ENERGY"] <= ENERGY[-1])
        & contains(time, start, stop) & contains(time, gstart, gstop)
    )
    if roi_radius is not None:
        cut &= separations <= roi_radius
    in_aperture = cut & (separations <= APERTURE_DEG)
    nircam = exact_jwst_windows(epoch) if custom_windows is None else []

    def bounds(utc_pairs):
        utc = np.asarray(utc_pairs, dtype=str).tolist()
        met = (Time(utc, scale="utc").tt - ref).to_value(u.s)
        if np.any(met[:, 1] <= met[:, 0]) or np.any(met[1:, 0] < met[:-1, 1]):
            raise ValueError("Invalid or overlapping science windows")
        clipped = np.column_stack((np.maximum(met[:, None, 0], gstart).ravel(),
                                   np.minimum(met[:, None, 1], gstop).ravel()))
        return clipped[clipped[:, 1] > clipped[:, 0]]

    windows = custom_windows
    if windows is None:
        start_date, stop_date = np.asarray(selection["bounds_utc"], dtype="datetime64[D]")
        daily_edges = np.arange(start_date, stop_date + np.timedelta64(1, "D"))
        daily = [[str(first), str(last)] for first, last in zip(daily_edges[:-1], daily_edges[1:], strict=True)]
        windows = dict(full=[selection["bounds_utc"]], jwst_utc_days=[JWST_UTC_DAYS[epoch]])
        windows["nircam_exposures"] = [row["interval_utc"] for row in nircam]
        for d in daily:
            windows[d[0]] = [d]
    summaries = {}
    for label, pairs in windows.items():
        span = bounds(pairs)
        summary = summarize(span, time, (start, stop), lt_fraction, response, in_aperture)
        summaries[label] = dict(utc_intervals=pairs, **summary)
    east, north = target.spherical_offsets_to(coords)
    records = [dict(
        event_id=str(events["EVENT_ID"][i]), run_id=str(events["RUN_ID"][i]),
        utc=(ref + time[i]*u.s).utc.isot, energy_mev=float(events["ENERGY"][i]),
        offset_east_deg=float(east.deg[i]), offset_north_deg=float(north.deg[i]),
        separation_deg=float(separations[i]), within_aperture=bool(in_aperture[i]),
        target_incidence_deg=float(np.rad2deg(np.arccos(cosine[np.searchsorted(start, time[i], side="right")-1]))),
    ) for i in np.flatnonzero(cut)]
    return dict(query_rows=len(events), gti_rows=len(gti), qualified_photons=records,
                spacecraft_intervals_passing_quality=len(sc), nircam_exposure_boundaries=nircam,
                summaries=summaries)


def plot(windows):
    figure = Figure(figsize=(9.2, 7.3), layout="constrained")
    axes = figure.subplots(2, 2, height_ratios=(1.6, 1))
    for column, (label, run) in enumerate(windows.items()):
        observations = run["qualified_photons"]
        ax = axes[0, column]
        points = ax.scatter(
            [v["offset_east_deg"] for v in observations], [v["offset_north_deg"] for v in observations],
            c=np.log10([v["energy_mev"] for v in observations]), cmap="viridis", vmin=3, vmax=5,
            s=26, edgecolors="#253744", linewidth=.3,
        )
        ax.add_patch(Circle((0, 0), APERTURE_DEG, fill=False, color="#a35332"))
        ax.plot(0, 0, "+", color="#a35332")
        excluded = [row for row in run["wider_incidence_check"]["aperture_events"]
                    if row["target_incidence_deg"] > MAX_INCIDENCE_DEG]
        if excluded:
            ax.scatter([v["offset_east_deg"] for v in excluded], [v["offset_north_deg"] for v in excluded],
                       marker="D", facecolors="none", edgecolors="#a35332", s=48,
                       label="78° incidence check")
            ax.legend(loc="lower right", fontsize=8)
        ax.set(xlim=(8.3, -8.3), ylim=(-8.3, 8.3), aspect="equal", xlabel="East offset (deg)",
               ylabel="North offset (deg)", title=f"{dict(oct='October', nov='November')[label]} 2026")
        ax.grid(alpha=.15)
        days = [(k, v) for k, v in run["summaries"].items() if k.startswith("2026-")]
        ax = axes[1, column]
        ax.bar([d[0][-5:] for d in days], [d[1]["livetime_s"]/3600 for d in days], color="#346b82")
        ax.set(xlabel="UTC date", ylabel="Qualified LAT livetime (h)", ylim=(0, None))
        ax.grid(axis="y", alpha=.2)
    scale = figure.colorbar(points, ax=axes[0, :], ticks=[3, 4, 5], shrink=.8)
    scale.set_ticklabels(["1", "10", "100"])
    scale.set_label("Photon energy (GeV)")
    figure.suptitle("JADES 103607 · Observed Fermi LAT photons and 1° search aperture")
    save_figure(figure, FIGURES / TAG)


def main():
    products = OUT / f"{PRODUCTS}.json"
    inputs = json.loads(products.read_text(encoding="utf-8"))
    target = SkyCoord(*inputs["position_icrs_deg"], unit="deg")
    windows = {}
    for label, selection in inputs["selections"].items():
        windows[label] = measure(selection, inputs["calibration"], target, label, MAX_INCIDENCE_DEG)
        wide = measure(selection, inputs["calibration"], target, label, WIDE_INCIDENCE_DEG)
        windows[label]["wider_incidence_check"] = dict(
            maximum_incidence_deg=WIDE_INCIDENCE_DEG,
            aperture_events=[row for row in wide["qualified_photons"] if row["within_aperture"]],
            summaries={name: wide["summaries"][name] for name in ("full", "jwst_utc_days", "nircam_exposures")},
        )
        summaries = windows[label]["summaries"]
        print(label, [(k, y["aperture_count"], round(y["livetime_s"], 2),
                      y["spectrum_models"][0]["upper_95_photons_cm2_s"])
                      for k, y in summaries.items() if not k.startswith("2026-")], flush=True)
    plot(windows)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), products_sha256=text_digest(products),
        position_icrs_deg=inputs["position_icrs_deg"], aperture_deg=APERTURE_DEG,
        maximum_incidence_deg=MAX_INCIDENCE_DEG, maximum_event_zenith_deg=EVENT_ZENITH_DEG,
        energy_grid_mev=ENERGY.tolist(), windows=windows,
        scope="P8R3 SOURCE events with good LAT configuration and archive GTIs. "
        "The 95% one-sided Poisson aperture bounds allow all selected counts to come from the source. "
        "Exposure uses front/back CALDB effective area, PSF containment and livetime efficiency, "
        "averaged in azimuth and weighted for constant emission within each window and the stated spectrum. "
        "Spacecraft directions and live fractions are held fixed within each supplied interval. "
        "Energy dispersion, azimuth-dependent response and systematic uncertainties are omitted. "
        "Absence of gamma-ray photons provides no direct bound on the infrared light.",
    ))


if __name__ == "__main__":
    main()
