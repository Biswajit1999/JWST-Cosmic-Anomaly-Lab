"""Measure SPHEREx Level 2 photometry and matched wavelength bins at JADES 103607."""

import json
from collections import Counter, defaultdict
from contextlib import ExitStack
from io import BytesIO

import astropy.units as u
import numpy as np
import requests
from astropy import log
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import mad_std
from astropy.wcs import WCS
from download_jades_103607_spherex import STORAGE_MIB
from download_jades_103607_spherex import TAG as INPUT_TAG
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_spherex_history"
S3 = "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"
CONTEXT = OUT / "module_b_001_alma_continuum.json"
CALSWCS = "cal-swcs-v5-2026-191"
CALSAPM = "cal-sapm-v3-2026-191"
CALCHAN = "cal-sch-v2-2026-229"
WINDOW_GAP_DAYS = 12
FIT_RADIUS = 4.5
MIN_EFFECTIVE_WEIGHT = .75
REQUIRED_BANDWIDTH_OVERLAP = .5
CONTROL_OFFSETS = ((-48, 0), (48, 0), (0, -48), (0, 48), (-39, -39), (-39, 39),
                   (39, -39), (39, 39))
BANDS_FOR_COMPARISON = (1.15, 1.50, 2.00, 2.77, 3.56, 4.44)
ARCSEC2_TO_SR = (1 * u.arcsec**2).to_value(u.sr)
QR3_ACCESS_EXAMPLES = (("2026W41_2B", "286"), ("2026W43_2A", "303"))


def calibration(cache, detectors):
    products = {}

    def get(relative):
        name = relative.split("/")[-1]
        url = S3 + "dr1/" + relative
        path = cache.fetch(url, f"spherex/calibration/{name}", survey="SPHEREx",
                           version="DR1 calibration", kind="instrument_calibration")
        products[name] = receipt(path, url)
        return path

    path = get(f"spectral_channels/{CALCHAN}/spectral_channels_spx_{CALCHAN}.fits")
    with fits.open(path) as hdus:
        channels = np.array(hdus["SPECTRAL_CHANNELS"].data)
    maps = {
        d: (
            get(f"spectral_wcs/{CALSWCS}/{d}/spectral_wcs_D{d}_spx_{CALSWCS}.fits"),
            get(f"solid_angle_pixel_map/{CALSAPM}/{d}/solid_angle_pixel_map_D{d}_spx_{CALSAPM}.fits"),
        )
        for d in sorted(detectors)
    }
    return maps, channels, products


def qr3_release_examples(cache, point):
    """Verify dated public QR3 products outside the target footprint inventory."""
    examples = []
    for slice_name, build in QR3_ACCESS_EXAMPLES:
        version = f"l2b-v27-2026-{build}"
        name = f"level2_{slice_name}_0001_1D1_spx_{version}.fits"
        url = f"{S3}qr3/level2/{slice_name}/{version}/1/{name}"
        relative = f"spherex/metadata/{name}.header"
        byte_range = "bytes=0-28799"
        response = None
        pinned = any(r["path"] == f"data/raw/{relative}" and r["url"] == url for r in cache.records)
        if not pinned or not (cache.raw / relative).is_file():
            response = requests.get(url, headers={"Range": byte_range}, timeout=(20, 45))
            if response.status_code != 206 or len(response.content) != 28_800:
                raise ValueError(f"SPHEREx QR3 example FITS header range unavailable: {name}")
        path = cache.fetch(url, relative, survey="SPHEREx", version="QR3",
                           kind="public_release_example_fits_header_prefix", response=response)
        if path.stat().st_size != 28_800:
            raise ValueError(f"Unexpected SPHEREx FITS header prefix length: {name}")
        with BytesIO(path.read_bytes()) as stream:
            if fits.Header.fromfile(stream)["NAXIS"] != 0:
                raise ValueError("Expected an empty SPHEREx primary HDU")
            header = fits.Header.fromfile(stream)
        if header["TIMESYS"] != "UTC" or header["EXTNAME"] != "IMAGE":
            raise ValueError("Expected a SPHEREx IMAGE header with UTC dates")
        center = WCS(header).pixel_to_world((header["NAXIS1"]-1)/2, (header["NAXIS2"]-1)/2)
        examples.append(dict(product=receipt(path, url), http_range=byte_range,
                             center_icrs_deg=[center.icrs.ra.deg, center.icrs.dec.deg],
                             separation_from_target_deg=point.separation(center).deg,
                             first_last_utc=[header["DATE-BEG"], header["DATE-END"]]))
    return examples


def split_archive_windows(products):
    ordered = sorted(products, key=lambda row: (row["mjd"][0], row["uri"]))
    windows = []
    previous = -np.inf
    for row in ordered:
        if row["mjd"][0]-previous > WINDOW_GAP_DAYS:
            windows.append([])
        windows[-1].append(row)
        previous = max(previous, row["mjd"][1])
    return windows


def epsf_column(hdu, x, y, x0, y0, xshift, yshift):
    table = hdu.data
    index = int(np.argmin(np.hypot(table["XCENTER"] - x0 - xshift,
                                  table["YCENTER"] - y0 - yshift)))
    e = table["EPSF"][index]
    ny, nx = e.shape
    oy, ox = hdu.header["OVSMPY"], hdu.header["OVSMPX"]
    column = map_coordinates(e, [(ny-1)/2 + (y-y0)*oy, (nx-1)/2 + (x-x0)*ox],
                             order=3, mode="constant", cval=0)
    # Normalize on a complete native-pixel stamp before rejecting bad pixels.
    radius = np.arange(-5, 6)
    yy, xx = np.meshgrid(round(float(y0))+radius, round(float(x0))+radius, indexing="ij")
    total = np.sum(map_coordinates(
        e, [(ny-1)/2+(yy-y0)*oy, (nx-1)/2+(xx-x0)*ox], order=3, mode="constant", cval=0,
    ))
    if not np.isfinite(total) or total <= 0:
        raise ValueError("Invalid native ePSF normalization")
    return column/total, [int(table["BINX"][index]), int(table["BINY"][index])]


def weighted_fit(columns, data, variance):
    design = np.column_stack(columns) / np.sqrt(variance[:, None])
    values = data/np.sqrt(variance)
    params, _, rank, _ = np.linalg.lstsq(design, values, rcond=None)
    if rank != design.shape[1]:
        return None
    covariance = np.linalg.inv(design.T @ design)
    residual = values - design @ params
    reduced_chi2 = np.dot(residual, residual)/(len(residual)-rank)
    return params, covariance, float(reduced_chi2)


def photometry(data, variance, valid, epsf, parent_offset, x0, y0, neighbor=None):
    ny, nx = data.shape
    if not (.5 < x0 < nx-1.5 and .5 < y0 < ny-1.5):
        return None
    xshift, yshift = parent_offset
    y, x = np.indices(data.shape)
    in_window = np.hypot(x-x0, y-y0) <= FIT_RADIUS
    iy, ix = np.where(in_window)
    usable = valid[iy, ix]
    if usable.sum() < 24 or not valid[round(float(y0)), round(float(x0))]:
        return None
    profile, zone = epsf_column(epsf, ix, iy, x0, y0, xshift, yshift)
    eef = float(np.clip(profile[usable].sum(), 0, 1))
    if eef < MIN_EFFECTIVE_WEIGHT:
        return None
    i, j = iy[usable], ix[usable]
    basis = [np.ones(len(i)), (j-x0)/FIT_RADIUS, (i-y0)/FIT_RADIUS]
    fit = weighted_fit([profile[usable], *basis], data[i, j], variance[i, j])
    if fit is None:
        return None
    params, covariance, chi2 = fit
    sigma = float(np.sqrt(covariance[0, 0]))
    out = dict(flux_ujy=float(params[0]), variance_sigma_ujy=sigma,
               estimated_sigma_ujy=sigma*np.sqrt(max(1.0, chi2)), reduced_chi2=chi2,
               used_pixels=int(len(i)), usable_psf_fraction=eef, epsf_zone=zone)
    if neighbor is not None:
        second, _ = epsf_column(epsf, j, i, *neighbor, xshift, yshift)
        joint = weighted_fit([profile[usable], second, *basis], data[i, j], variance[i, j])
        if joint is not None:
            pair, cov, joint_chi2 = joint
            errors = np.sqrt(cov.diagonal()[:2])
            out["two_position"] = dict(
                fluxes_ujy=pair[:2].tolist(), errors_ujy=(errors*np.sqrt(max(1., joint_chi2))).tolist(),
                amplitude_correlation=float(cov[0, 1]/(errors[0]*errors[1])),
                target_error_factor=float(errors[0]/sigma),
            )
    return out


def pixel_slices(shape, shift, detector_array):
    y, x = np.indices(shape)
    # The alternate WCS defines the cutout translation into the 2040-pixel active array.
    x, y = x+round(shift[0]), y+round(shift[1])
    within = (x >= 0) & (x < detector_array.shape[1]) & (y >= 0) & (y < detector_array.shape[0])
    area = np.full(shape, np.nan)
    area[within] = detector_array[y[within], x[within]]
    return area


def eligible_flags(header):
    bits = {
        card.value: int(card.keyword[4:]) for card in header.cards if card.keyword.startswith("MSKN")
    }
    if bits.get("SOURCE") != 21 or bits.get("NONFUNC") != 6:
        raise ValueError("SPHEREx mask header has an unexpected flag definition")
    # Known-source and full-sampling flags carry information without spoiling the fit.
    return sum(1 << bit for name, bit in bits.items() if name not in {"SOURCE", "FULLSAMPLE"})


def wcs_wavelength(wave_cal, x, y):
    if not (0 <= x <= wave_cal["CWAVE"].shape[1]-1 and 0 <= y <= wave_cal["CWAVE"].shape[0]-1):
        return None, None
    # Interpolate the physical calibration at the fixed source position.
    return tuple(float(map_coordinates(wave_cal[key].data, [[y], [x]], order=1)[0])
                 for key in ("CWAVE", "CBAND"))


def measure(row, point, neighbor, controls, wave_cal, solid_angle):
    with fits.open(verified_path(row["product"])) as hdus:
        hdr = hdus["IMAGE"].header
        detector = int(hdr["DETECTOR"])
        if detector != int(row["detector"][-1]) or hdr["TIMESYS"] != "UTC":
            raise ValueError(f"Unexpected SPHEREx detector or clock in {row['uri']}")
        if not np.allclose([hdr["MJD-BEG"], hdr["MJD-END"]], row["mjd"], rtol=0, atol=2e-6):
            raise ValueError(f"FITS and archive time bounds disagree for {row['uri']}")
        frame = WCS(hdr)
        x0, y0 = map(float, frame.world_to_pixel(point))
        x1, y1 = map(float, frame.world_to_pixel(neighbor))
        shift = (1-hdr["CRPIX1A"], 1-hdr["CRPIX2A"])
        if not np.allclose(shift, np.round(shift), atol=1e-6, rtol=0):
            raise ValueError("SPHEREx detector-pixel translation is not integral")
        wave, bw = wcs_wavelength(wave_cal, x0+shift[0], y0+shift[1])
        meta = dict(
            detector=detector, expid=str(hdr["EXPIDN"]), start_utc=hdr["DATE-BEG"],
            release=row["release"], version=hdus[0].header["VERSION"],
            mid_mjd_utc=float(hdr["MJD-AVG"]), wavelength_um=wave, bandwidth_um=bw,
            shape_yx=list(hdus["IMAGE"].shape), target_xy=[x0, y0],
            target_detector_xy=[x0+shift[0], y0+shift[1]],
        )
        if wave is None or not np.isfinite(wave+bw) or not .7 <= wave <= 5.15 or bw <= 0:
            return dict(meta, status="no valid target wavelength", wavelength_um=None,
                        bandwidth_um=None), None
        if (u.Unit(hdr["BUNIT"]) != u.MJy/u.sr
                or u.Unit(hdus["VARIANCE"].header["BUNIT"]) != (u.MJy/u.sr)**2):
            raise ValueError("Unexpected SPHEREx surface-brightness calibration units")
        data = np.asarray(hdus["IMAGE"].data, float)
        data -= hdus["ZODI"].data
        area = pixel_slices(data.shape, shift, solid_angle)
        conversion = 1e12 * ARCSEC2_TO_SR * area
        data *= conversion
        variance = hdus["VARIANCE"].data.astype(float) * conversion**2
        flags = hdus["FLAGS"]
        mask = eligible_flags(flags.header)
        valid = (np.isfinite(data) & np.isfinite(variance) & (variance > 0)
                 & ((flags.data & mask) == 0))
        epsf = hdus["EPSF"]
        coords = frame.world_to_pixel(controls)
        control_fits = [
            photometry(data, variance, valid, epsf, shift, xx, yy)
            for xx, yy in zip(*coords, strict=True)
        ]
        fit = photometry(data, variance, valid, epsf, shift, x0, y0, neighbor=(x1, y1))
        if fit is None:
            return dict(meta, status="target masked or insufficient PSF coverage"), None
        fit["controls"] = [
            [f["flux_ujy"], f["estimated_sigma_ujy"]] if f is not None else None
            for f in control_fits
        ]
        scale_values = [f/e for f, e in (c for c in fit["controls"] if c is not None)]
        scale = max(1., float(mad_std(scale_values))) if len(scale_values) >= 4 else 1.
        fit["control_inflation"] = scale
        fit["adopted_sigma_ujy"] = fit["estimated_sigma_ujy"] * scale
        fit["nominal_5sigma_ujy"] = 5 * fit["adopted_sigma_ujy"]
        fit["nominal_positive_upper_5sigma_ujy"] = max(0, fit["flux_ujy"]) + fit["nominal_5sigma_ujy"]
        return dict(meta, status="measured", fit=fit), (data, frame)


def channels_for_window(measured, definitions):
    """Combine independent exposures assigned to each calibrated detector channel."""
    members = defaultdict(list)
    w = definitions["WAVELENGTH"]
    for row in measured:
        wl, det = row["wavelength_um"], row["detector"]
        found = np.flatnonzero((definitions["DETECTOR"] == det) & (definitions["WL_MIN"] <= wl)
                               & (definitions["WL_MAX"] >= wl))
        if found.size == 0:
            continue
        index = int(found[np.abs(w[found]-wl).argmin()])
        members[index].append(row)
    channels = []
    for channel, rows in members.items():
        ref = definitions[channel]
        values = np.array([row["fit"]["flux_ujy"] for row in rows])
        errors = np.array([row["fit"]["adopted_sigma_ujy"] for row in rows])
        weights = errors**-2
        mean = np.average(values, weights=weights)
        chi = float(np.dot(weights, (values-mean)**2)/(len(values)-1)) if len(values) > 1 else None
        sigma = np.sqrt(max(1., chi) if chi is not None else 1.)/np.sqrt(weights.sum())
        channels.append(dict(
            detector=int(ref["DETECTOR"]), subchannel=int(ref["SUBCHAN"]),
            nominal_um=float(ref["WAVELENGTH"]),
            lower_upper_um=[float(ref["WL_MIN"]), float(ref["WL_MAX"])],
            wavelength_weighted_um=float(np.average([r["wavelength_um"] for r in rows], weights=weights)),
            bandwidth_weighted_um=float(np.average([r["bandwidth_um"] for r in rows], weights=weights)),
            observations=len(rows), exposure_ids=[r["expid"] for r in rows],
            flux_ujy=float(mean), adopted_sigma_ujy=float(sigma), nominal_5sigma_ujy=float(5*sigma),
            nominal_positive_upper_5sigma_ujy=float(max(0, mean)+5*sigma),
            within_channel_reduced_chi2=chi,
        ))
    return sorted(channels, key=lambda channel: channel["nominal_um"])


def repeatability(windows):
    groups = defaultdict(list)
    for i, window in enumerate(windows):
        for channel in window["channels"]:
            key = (channel["detector"], channel["subchannel"])
            if channel["observations"] >= 2:
                groups[key].append((i, channel))
    comparisons = []
    for _, group in groups.items():
        for a, (i, first) in enumerate(group):
            for j, last in group[a+1:]:
                delta = last["flux_ujy"] - first["flux_ujy"]
                error = np.hypot(first["adopted_sigma_ujy"], last["adopted_sigma_ujy"])
                centers = [row["wavelength_weighted_um"] for row in (first, last)]
                widths = [row["bandwidth_weighted_um"] for row in (first, last)]
                intervals = [(c-bw/2, c+bw/2) for c, bw in zip(centers, widths, strict=True)]
                lo = max(bounds[0] for bounds in intervals)
                hi = min(bounds[1] for bounds in intervals)
                overlap = (max(0, hi-lo)/min(widths))
                comparisons.append(dict(
                    windows=[i, j], channel=[first["detector"], first["subchannel"]],
                    nominal_um=first["nominal_um"],
                    weighted_wavelengths_um=centers, weighted_bandwidths_um=widths,
                    top_hat_overlap_fraction=overlap,
                    passes_minimum_overlap=overlap >= REQUIRED_BANDWIDTH_OVERLAP,
                    signed_delta_ujy=float(delta), statistical_sigma_ujy=float(error),
                    abs_z=float(abs(delta)/error),
                ))
    return sorted(comparisons, key=lambda item: -item["abs_z"])


def plot_window_spectra(windows, images, point, neighbor):
    fig = Figure(figsize=(11.8, 7.8), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=(1.05, 1))
    spectrum = fig.add_subplot(grid[0, :])
    colors = ("#1a657c", "#aa5832", "#2c8060", "#7e64a8")
    for i, window in enumerate(windows):
        table = window["channels"]
        if not table:
            continue
        spectrum.errorbar(
            [r["nominal_um"] for r in table], [r["flux_ujy"] for r in table],
            yerr=[r["adopted_sigma_ujy"] for r in table], color=colors[i % len(colors)], markersize=2.7,
            fmt="o", lw=.7, alpha=.77, label=window["first_last_utc"][0][:10],
        )
    for band in BANDS_FOR_COMPARISON:
        spectrum.axvline(band, color=".82", lw=.6)
    spectrum.axhline(0, color=".45", lw=.6)
    spectrum.set(xlabel="Nominal SPHEREx channel wavelength (µm)", ylabel="Signed flux (µJy)",
                 title="Unresolved flux at the fixed JWST position")
    spectrum.legend(frameon=False, ncol=4, fontsize=8, loc="upper right")
    central = sorted(images)[:3]
    for col, i in enumerate(central):
        metadata, (image, frame) = images[i]
        ax = fig.add_subplot(grid[1, col], projection=frame)
        lo, hi = np.nanpercentile(image, [6, 94])
        source_xy = frame.world_to_pixel(point)
        nx, ny = frame.world_to_pixel(neighbor)
        handle = ax.imshow(image, origin="lower", cmap="gray_r", vmin=lo, vmax=hi)
        ax.add_patch(Circle(source_xy, 2, facecolor="none", edgecolor="#a53559", lw=1.2))
        ax.plot(*source_xy, "+", color="#a53559", markersize=5)
        ax.plot(nx, ny, "x", color="#168d81", markersize=4)
        ax.set_title(f"{metadata['start_utc'][:10]} · {metadata['wavelength_um']:.3f} µm",
                     fontsize=9)
        ax.coords[0].set_axislabel("Right ascension")
        ax.coords[1].set_axislabel("Declination" if col == 0 else "")
        for coordinate in ax.coords:
            coordinate.set_ticks(number=3)
            coordinate.set_ticklabel(size=7)
        fig.colorbar(handle, ax=ax, shrink=.68, label="µJy/pixel" if col == 2 else "")
    fig.suptitle("Historical SPHEREx measurements and detector images near JADES 103607", fontsize=13)
    save_figure(fig, FIGURES / TAG)


def main():
    log.setLevel("WARNING")
    inputs = OUT / f"{INPUT_TAG}.json"
    collection = json.loads(inputs.read_text(encoding="utf-8"))
    if len(collection["products"]) != collection["inventory_planes"]:
        raise ValueError("SPHEREx acquisition has not reached the end of the product inventory")
    point = SkyCoord(*collection["icrs_deg"], unit="deg")
    context = json.loads(CONTEXT.read_text(encoding="utf-8"))
    neighbor = SkyCoord(*context["neighbor_simbad_position_icrs_deg"], unit="deg")
    dx, dy = np.asarray(CONTROL_OFFSETS).T
    controls = point.spherical_offsets_by(dx*u.arcsec, dy*u.arcsec)
    archive_windows = split_archive_windows(collection["products"])
    cache = DownloadCache(ROOT, STORAGE_MIB*1024**2)
    qr3_examples = qr3_release_examples(cache, point)
    detectors = {int(row["detector"][-1]) for row in collection["products"] if row["status"] == "available"}
    maps, channels, calibrations = calibration(cache, detectors)
    windows, images = [], {}
    with ExitStack() as stack:
        calibration_data = {
            d: (stack.enter_context(fits.open(swcs)), stack.enter_context(fits.open(area))["IMAGE"].data)
            for d, (swcs, area) in maps.items()
        }
        for i, scope in enumerate(archive_windows):
            measurements = []
            score = np.inf
            for metadata in scope:
                if metadata["status"] != "available":
                    measurements.append(dict(uri=metadata["uri"], status="cutout unavailable"))
                    continue
                d = int(metadata["detector"][-1])
                row, image = measure(metadata, point, neighbor, controls, *calibration_data[d])
                measurements.append(dict(uri=metadata["uri"], **row))
                if image is not None:
                    distance = abs(row["wavelength_um"]-3.56)
                    if distance < score:
                        score = distance
                        images[i] = row, image
            measured = [r for r in measurements if r["status"] == "measured"]
            windows.append(dict(
                first_last_utc=[scope[0]["utc"][0], max(row["utc"][1] for row in scope)],
                counts_by_status=dict(Counter(r["status"] for r in measurements)),
                channels=channels_for_window(measured, channels), exposures=measurements,
                figure_expid=images[i][0]["expid"] if i in images else None,
            ))
            print(i, windows[-1]["counts_by_status"], len(windows[-1]["channels"]), flush=True)
    plot_window_spectra(windows, images, point, neighbor)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), icrs_deg=collection["icrs_deg"], script_sha256=text_digest(__file__),
        inventory_sha256=text_digest(inputs), neighbor_context_sha256=text_digest(CONTEXT),
        neighbor_icrs_deg=context["neighbor_simbad_position_icrs_deg"],
        neighbor_separation_arcsec=float(point.separation(neighbor).arcsec),
        cutout_calibrations=calibrations, fit_radius_detector_pixels=FIT_RADIUS,
        control_offsets_east_north_arcsec=CONTROL_OFFSETS,
        concurrent_planes=collection["event_window_matching_planes"],
        qr3_public_release_examples=qr3_examples,
        minimum_repeatability_top_hat_overlap=REQUIRED_BANDWIDTH_OVERLAP,
        group_gap_days=WINDOW_GAP_DAYS, windows=windows, comparisons=repeatability(windows),
        limitations=[
            "Only the released Level 2 products in the IRSA inventory were searched.",
            "Single-position flux estimates combine unresolved structure within the beam. "
            "The two-position fits only test confusion with the specified neighbor.",
            "Nominal limits and errors use the fixed-position fit, pixel variance, and control "
            "scatter. The profile and background model do not characterize all systematics.",
            "Channel comparisons use similar wavelengths within calibrated bins. "
            "The exact passbands and samples differ across visits.",
        ],
    ))


if __name__ == "__main__":
    main()
