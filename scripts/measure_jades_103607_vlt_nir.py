"""Measure historical VLT near-infrared images at the transient and its neighbor."""

import json
from itertools import combinations

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_vlt_nir import TAG as INVENTORY
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_miri_followup import aperture, finite
from measure_jwst_brightening_native import robust_sigma
from measure_jwst_epoch_candidate import pixel_scale, verified_path
from scipy.special import ndtr
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_vlt_nir_history"
CONTEXT = OUT / "module_b_001_muse_cube.json"
FILTERS = {"J": "J", "H": "H", "Ks": "Ks", "KS": "Ks", "K_S": "Ks"}
APERTURE_ARCSEC = (0.6, 1.72, 2.38)
FIT_RADIUS_ARCSEC = 2.6
MIN_CONTROLS = 20
MOFFAT_BETA = 2.5


def psf_integral(x, y, position, fwhm, profile):
    dx, dy = x - position[0], y - position[1]
    if profile == "gaussian":
        sigma = fwhm / 2.354820045
        return (ndtr((dx + 0.5) / sigma) - ndtr((dx - 0.5) / sigma)) * (
            ndtr((dy + 0.5) / sigma) - ndtr((dy - 0.5) / sigma)
        )
    alpha = fwhm / (2 * np.sqrt(2 ** (1 / MOFFAT_BETA) - 1))
    sub = np.linspace(-0.4, 0.4, 5)
    r2 = (dx[:, None, None] + sub[None, :, None]) ** 2 + (
        dy[:, None, None] + sub[None, None, :]
    ) ** 2
    pdf = (MOFFAT_BETA - 1) / (np.pi * alpha**2) * (1 + r2 / alpha**2) ** (-MOFFAT_BETA)
    return pdf.mean(axis=(1, 2))


def joint(image, first, second, fwhm_pixels, radius, profile):
    x0, y0 = first
    frame_y, frame_x = image.shape
    if not np.isfinite(x0 + y0) or not (0 <= x0 < frame_x - 0.5 and 0 <= y0 < frame_y - 0.5):
        return np.full(2, np.nan)
    ix, iy = round(x0), round(y0)
    half = int(np.ceil(radius)) + 1
    j, i = np.mgrid[
        max(0, iy - half) : min(frame_y, iy + half + 1),
        max(0, ix - half) : min(frame_x, ix + half + 1),
    ]
    use = (np.hypot(i - x0, j - y0) <= radius) & np.isfinite(image[j, i])
    x, y = i[use], j[use]
    if len(x) < 30 or not np.isfinite(image[iy, ix]):
        return np.full(2, np.nan)
    p1, p2 = [psf_integral(x, y, p, fwhm_pixels, profile) for p in (first, second)]
    if min(p1.sum(), p2.sum()) < 0.78:
        return np.full(2, np.nan)
    design = np.column_stack((p1, p2, np.ones(len(x)), (x - x0) / radius, (y - y0) / radius))
    coef, _, rank, _ = np.linalg.lstsq(design, image[y, x], rcond=None)
    return coef[:2] if rank == 5 else np.full(2, np.nan)


def summarize(flux, blanks):
    good = np.isfinite(blanks)
    center = np.median(blanks[good]) if good.sum() >= MIN_CONTROLS else np.nan
    scatter = robust_sigma(blanks, MIN_CONTROLS)
    delta = flux - center
    return dict(
        signed_njy=finite(delta),
        original_njy=finite(flux),
        error_njy=finite(scatter),
        controls=len(blanks[good]),
        center_njy=finite(center),
        nominal_depth_5sigma_njy=finite(5 * scatter) if np.isfinite(delta) else None,
        nominal_upper_5sigma_njy=finite(max(0.0, delta) + 5 * scatter)
        if np.isfinite(delta)
        else None,
        control_points_njy=[finite(v) for v in blanks],
    )


def number(value):
    if value is None:
        return None
    value = float(value)
    return value if np.isfinite(value) else None


def photometric_factor(header):
    unit = header["BUNIT"].strip().lower()
    zp = float(header["PHOTZP"])
    if unit == "njy" and np.isclose(zp, 31.4, atol=0.01, rtol=0):
        return 1.0
    if unit == "adu/s" and np.isclose(zp, 26.0, atol=0.01, rtol=0):
        return float(3631e9 * 10 ** (-0.4 * zp))
    raise ValueError(f"Unexpected survey photometry calibration: {unit}, ZP {zp}")


def measure(row, targets, sky_controls):
    path = verified_path(row["science"])
    primary = row["metadata"]
    id_ = primary["dp_id"]
    with fits.open(path) as hdus:
        hdr = hdus[0].header
        if (
            hdr["ARCFILE"] != id_ + ".fits"
            or hdr["PRODCATG"] != "SCIENCE.IMAGE"
            or hdr["NAXIS"] != 2
        ):
            raise ValueError(f"Unexpected VLT image product {id_}")
        window = [float(hdr["MJD-OBS"]), float(hdr["MJD-END"])]
        if "t_min" in primary and not np.allclose(
            window,
            [float(primary["t_min"]), float(primary["t_max"])],
            atol=2e-5,
            rtol=0,
        ):
            raise ValueError(f"VLT archive and FITS observation dates disagree for {id_}")
        counts = hdus[0].data
        factor = photometric_factor(hdr)
        image = np.where(np.isfinite(counts) & (counts != 0), counts * factor, np.nan)
        world_header = hdr.copy()
        if "RADECSYS" in world_header:
            world_header.setdefault("RADESYS", world_header.pop("RADECSYS"))
        frame = WCS(world_header, fix=False).celestial
        scale = pixel_scale(frame)
        positions = [np.asarray(frame.world_to_pixel(p), float) for p in targets]
        controls = np.asarray(frame.world_to_pixel(sky_controls)).T
        fwhm = number(hdr.get("PSF_FWHM"))
        date = Time(window, format="mjd", scale="utc").isot.tolist()
        raw_exposures = {
            str(c.value).removesuffix(".fits")
            for c in hdr.cards
            if c.keyword.startswith("PROV") and c.keyword[4:].isdigit()
        }
        result = dict(
            id=id_,
            origin=hdr["ORIGFILE"],
            collection=primary["obs_collection"],
            filter=FILTERS[hdr["FILTER"].strip()],
            first_last_utc=date,
            archive_mjd_utc=window,
            opening_provenance_count=len(raw_exposures),
            native_fwhm_arcsec=fwhm,
            scale_arcsec=scale,
            target_xy=positions[0].tolist(),
            photometric_factor_njy=factor,
            photometric_zero_point=number(hdr["PHOTZP"]),
            photometric_zero_point_uncertainty=number(hdr.get("PHOTZPER")),
            nominal_header_exptime_seconds=number(hdr.get("EXPTIME")),
            total_header_exptime_seconds=number(hdr.get("TEXPTIME")),
            nominal_weight_filename=hdr.get("ASSON1"),
        )
        radii = np.asarray(APERTURE_ARCSEC) / scale
        read = [aperture(image, *position, *radii) for position in [*positions, *controls]]
        samples, fractions = np.asarray(read).T
        result["target_aperture_fraction"] = float(fractions[0])
        result["aperture"] = summarize(samples[0], samples[2:])
        result["neighbor_aperture"] = summarize(samples[1], samples[2:])
        result["profiles"] = {}
        if fwhm and 0.18 <= fwhm <= 1.8 and np.isfinite(samples[0]):
            separation = positions[1] - positions[0]
            for profile in ("gaussian", "moffat"):
                source = joint(image, *positions, fwhm / scale, FIT_RADIUS_ARCSEC / scale, profile)
                blank = np.asarray(
                    [
                        joint(
                            image,
                            p,
                            p + separation,
                            fwhm / scale,
                            FIT_RADIUS_ARCSEC / scale,
                            profile,
                        )
                        for p in controls
                    ]
                )
                result["profiles"][profile] = dict(
                    target=summarize(source[0], blank[:, 0]),
                    neighbor=summarize(source[1], blank[:, 1]),
                )
    status = (
        "measured"
        if result["aperture"]["signed_njy"] is not None
        else "no validated aperture measurement"
    )
    return dict(result, status=status), (image, positions), raw_exposures


def compare(entries, raw_exposures):
    comparisons = []
    for band in ("J", "H", "Ks"):
        same_band = [r for r in entries if r["status"] == "measured" and r["filter"] == band]
        for first, second in combinations(sorted(same_band, key=lambda r: r["archive_mjd_utc"]), 2):
            if first["archive_mjd_utc"][1] >= second["archive_mjd_utc"][0]:
                continue
            profiles = {
                key: signed_difference(
                    first["profiles"][key]["target"], second["profiles"][key]["target"]
                )
                for key in first["profiles"]
                if key in second["profiles"]
            }
            comparisons.append(
                dict(
                    filter=band,
                    from_id=first["id"],
                    to_id=second["id"],
                    aperture_difference=signed_difference(first["aperture"], second["aperture"]),
                    profile_differences=profiles,
                    shared_progenitors=len(
                        raw_exposures[first["id"]] & raw_exposures[second["id"]]
                    ),
                )
            )
    return comparisons


def signed_difference(before, after):
    fl, fh = before["original_njy"], after["original_njy"]
    if fl is None or fh is None:
        return None
    paired = np.asarray(after["control_points_njy"], float) - np.asarray(
        before["control_points_njy"], float
    )
    return summarize(fh - fl, paired)


def plot(entries, images):
    fig = Figure(figsize=(11.3, 7.4), layout="constrained")
    gs = fig.add_gridspec(2, 3)
    image_labels = {
        "GOODS_ISAAC_19_KS_V2.0.fits": "ISAAC Kₛ · Jan–Feb 2002",
        "GOODS_ISAAC_13_J_V2.0.fits": "ISAAC J · Oct–Dec 2002",
        "HUGS_GOODSS_K_homogenizedseeing.fits": "HAWK-I Kₛ · HUGS mosaic",
    }
    selected = [
        r
        for name in image_labels
        for r in entries
        if r["origin"] == name and r["status"] == "measured"
    ]
    for i, r in enumerate(selected):
        ax = fig.add_subplot(gs[0, i])
        image, pos = images[r["id"]]
        scale = r["scale_arcsec"]
        x, y = pos[0]
        ix, iy = round(x), round(y)
        half = int(4.5 / scale)
        x0, x1 = max(0, ix - half), min(image.shape[1], ix + half + 1)
        y0, y1 = max(0, iy - half), min(image.shape[0], iy + half + 1)
        stamp = image[y0:y1, x0:x1]
        local = np.array([x0 - 0.5 - x, x1 - 0.5 - x, y0 - 0.5 - y, y1 - 0.5 - y]) * scale
        low, high = np.nanpercentile(stamp, [14, 96])
        ax.imshow(stamp, extent=local, origin="lower", cmap="gray_r", vmin=low, vmax=high)
        ax.set_facecolor("#e5eaec")
        ax.add_patch(
            Circle((0, 0), APERTURE_ARCSEC[0], facecolor="none", edgecolor="#aa3258", lw=1.25)
        )
        ax.plot(*((pos[1] - pos[0]) * scale), "x", color="#067b74", ms=5)
        ax.set(
            xlim=(-4.5, 4.5),
            ylim=(-4.5, 4.5),
            xlabel="Detector x offset (arcsec)",
            title=image_labels[r["origin"]],
            aspect="equal",
        )
        if i == 0:
            ax.set_ylabel("Detector y offset (arcsec)")
    ax = fig.add_subplot(gs[1, :])
    for band, label, color in (
        ("J", "J", "#536942"),
        ("H", "H", "#a2543f"),
        ("Ks", "Kₛ", "#286f8d"),
    ):
        samples = [
            r for r in entries if r["filter"] == band and r["aperture"]["signed_njy"] is not None
        ]
        if samples:
            date = np.array([r["archive_mjd_utc"] for r in samples])
            ax.errorbar(
                date.mean(axis=1),
                [r["aperture"]["signed_njy"] for r in samples],
                xerr=(date[:, 1] - date[:, 0]) * 0.5,
                yerr=[r["aperture"]["error_njy"] for r in samples],
                marker="o",
                linestyle="none",
                lw=0.75,
                capsize=2,
                color=color,
                label=label,
            )
    ax.axhline(0, lw=0.65, color=".55")
    ax.set(
        xlabel="MJD UTC · horizontal bars show archive coadd date ranges",
        ylabel="Signed 0.6″ aperture flux (nJy)",
        title="Flux at the JWST position and scatter in nearby controls",
    )
    ax.legend(frameon=False, ncol=3)
    fig.suptitle("JADES 103607 · historical GOODS/ISAAC and HUGS images", fontsize=14)
    save_figure(fig, FIGURES / TAG)


def main():
    source = OUT / f"{INVENTORY}.json"
    inventory = json.loads(source.read_text(encoding="utf-8"))
    nearby = json.loads(CONTEXT.read_text(encoding="utf-8"))
    target = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    neighbor = SkyCoord(*nearby["neighbor_icrs_deg"], unit="deg")
    grid = np.arange(-19, 19.1, 2.3)
    x, y = np.meshgrid(grid, grid)
    keep = (np.hypot(x, y) >= 4.5) & (np.hypot(x, y) <= 18)
    controls = target.spherical_offsets_by(x[keep] * u.arcsec, y[keep] * u.arcsec)
    entries, images, raw = [], {}, {}
    for product in inventory["products"]:
        record, frame, exposures = measure(product, [target, neighbor], controls)
        entries.append(record)
        images[record["id"]] = frame
        raw[record["id"]] = exposures
        print(record["origin"], record["status"], record["aperture"]["signed_njy"], flush=True)
    plot(entries, images)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(__file__),
            inventory_sha256=text_digest(source),
            neighbor_context_sha256=text_digest(CONTEXT),
            position_icrs_deg=inventory["position_icrs_deg"],
            neighbor_icrs_deg=nearby["neighbor_icrs_deg"],
            aperture_radius_annulus_arcsec=APERTURE_ARCSEC,
            control_offsets_arcsec=np.stack((x[keep], y[keep]), axis=1).tolist(),
            measurements=entries,
            disjoint_same_band_coadd_comparisons=compare(entries, raw),
            scope="Only finite nonzero science pixels are included. Control apertures supply empirical scatter. "
            "These are calibrated science-only cuts, with ancillary weight filenames retained for provenance. "
            "Header date ranges describe entire products. Exposure time or uninterrupted sensitivity at the target "
            "cannot be inferred from those ranges. Matched comparisons use disjoint date windows in each filter.",
        ),
    )


if __name__ == "__main__":
    main()
