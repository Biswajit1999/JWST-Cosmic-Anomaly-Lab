"""Register and measure pre-JWST near-infrared scenes from NTT/SOFI raw images."""

import argparse
import json
import shutil
import warnings
from collections import Counter, defaultdict
from functools import partial

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.fits.verify import VerifyWarning
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_sofi import TAG as INVENTORY
from download_jades_103607_sofi_november import TAG as NOVEMBER_INVENTORY
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator
from measure_jades_103607_isaac_epochs import (
    NEIGHBOR_CONTEXT,
    affine_between,
    alignment,
    calibrator_positions,
    coadd_epoch,
    open_raw,
    register,
    sky_frames,
    world,
)
from measure_jades_103607_isaac_ks import recovery
from measure_jades_103607_vlt_nir import photometric_factor
from measure_jwst_epoch_candidate import pixel_scale, verified_path
from scipy.ndimage import affine_transform
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_sofi_history"
NOVEMBER_TAG = "module_b_001_sofi_november"
GRID_SHAPE = (800, 800)
SCALE_ARCSEC = 0.29
CROSSTALK = 1.4e-5
FLUX_GRID_NJY = (0, 40, 250, 500, 1000, 2000, 3000, 5000, 7500, 10000, 15000, 20000, 30000, 50000)
SKY_VARIANTS = {"standard": (12, 22), "wide_jitter": (12, 42)}
CONSENSUS_RADIUS_PIXELS = 5
REFIT_RADIUS_PIXELS = 10


def reference_grid(target):
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.radesys = "ICRS"
    wcs.wcs.crval = [target.ra.deg, target.dec.deg]
    wcs.wcs.crpix = (np.asarray(GRID_SHAPE[::-1]) + 1) / 2
    wcs.wcs.cdelt = [-SCALE_ARCSEC / 3600, SCALE_ARCSEC / 3600]
    return wcs


def reference_image(ref, source, band):
    with fits.open(verified_path(source)) as hdus:
        header = hdus[0].header
        if header["ARCFILE"] != source["id"] + ".fits" or header["FILTER"] != band:
            raise ValueError(f"Incorrect GOODS ISAAC reference for {band}")
        native = world(header)
        matrix, offset = affine_between(ref, native, GRID_SHAPE)
        data = hdus[0].data
        image = np.where(data != 0, data * photometric_factor(header), np.nan)
        sampled = affine_transform(image, matrix, offset, output_shape=GRID_SHAPE,
                                   order=1, mode="constant", cval=np.nan, prefilter=False)
        return sampled * (SCALE_ARCSEC / pixel_scale(native))**2


def observed_frame(row, gzip_program):
    metadata, product = row["metadata"], row["image"]
    id_ = metadata["dp_id"]
    band = {"J": "J", "H": "H", "KS": "Ks"}[metadata["filter_path"].split(",")[0]]
    with open_raw(verified_path(product), gzip_program) as hdus:
        h = hdus[0].header
        if (h["ARCFILE"], h["OBJECT"].casefold(), h["ESO INS FILT1 NAME"], h["INSTRUME"]) != (
            id_ + ".fits", metadata["target"].casefold(), band, "SOFI",
        ):
            raise ValueError(f"Unexpected SOFI exposure identity for {id_}")
        data = np.array(hdus[0].data, dtype=np.float32)
        if data.shape != (1024, 1024):
            raise ValueError(f"Unexpected SOFI detector shape for {id_}")
        # Paired rows cross-talk between the two detector halves, with the same row term.
        row_flux = np.sum(data, axis=1, dtype=np.float64)
        data -= (CROSSTALK * (row_flux + np.roll(row_flux, 512)))[:, None]
        mjd = float(h["MJD-OBS"])
        ob = int(h["ESO OBS ID"])
        return band, dict(
            id=id_, utc=Time(mjd, format="mjd", scale="utc").isot, mjd=mjd,
            template=h.get("ESO TPL START", str(ob)), ob=ob,
            time_s=float(h["ESO DET DIT"]) * int(h["ESO DET NDIT"]),
            offset_xy=np.array([h["ESO SEQ CUMOFFSETX"], h["ESO SEQ CUMOFFSETY"]], float),
            frame=world(h), data=data,
        )


def pointing_consensus(candidates, total_frames):
    if not candidates:
        return [], None
    xy = np.array([row[1] for row in candidates])
    separation = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))
    counts = (separation <= CONSENSUS_RADIUS_PIXELS).sum(axis=1)
    use = separation[counts.argmax()] <= CONSENSUS_RADIUS_PIXELS
    seed_ids = [r[0] for r, include in zip(candidates, use, strict=True) if include]
    if len(seed_ids) < max(3, int(np.ceil(total_frames / 4))):
        return seed_ids, None
    return seed_ids, np.median(xy[use], axis=0)


def reduce_sequence(frames, ref, image, positions, settings):
    target_xy, _, controls_xy = positions
    anchors = calibrator_positions(image, target_xy, SCALE_ARCSEC)
    sky = partial(sky_frames, donor_count=settings[0], min_offset=settings[1])
    accepted = []
    pilot, pilot_coadds = register(frames, ref, image, target_xy, anchors, SCALE_ARCSEC,
                                  sky_reducer=sky)
    del pilot_coadds
    for row in pilot:
        if row["status"] == "registered":
            accepted.append((row["id"], row["alignment_shift_ref_xy"]))
    seed_ids, prior = pointing_consensus(accepted, len(frames))
    date = frames[0]["utc"][:10]
    record = dict(utc_date=date, input_count=len(frames), reference_anchors=len(anchors),
                  unconstrained_alignment_candidates=dict(accepted), seed_ids=seed_ids,
                  seed_shift_xy=None if prior is None else prior.tolist())
    if prior is None:
        return dict(record, frames=pilot, result=dict(status="no consensus astrometric registration")), None
    refine = partial(alignment, expected_yx=prior[::-1], search_radius=REFIT_RADIUS_PIXELS)
    records, coadds = register(frames, ref, image, target_xy, anchors, SCALE_ARCSEC,
                                    sky_reducer=sky, aligner=refine)
    record.update(frame_status_counts=dict(Counter(r["status"] for r in records)), frames=records)
    if date not in coadds:
        return dict(record, result=dict(status="no registered coadd")), None
    result, registered, hits = coadd_epoch(date, coadds[date], positions, SCALE_ARCSEC)
    if result["status"] == "measured":
        result["image_level_injection_recovery"] = recovery(
            registered, target_xy, controls_xy, result, SCALE_ARCSEC, fluxes=FLUX_GRID_NJY,
        )
    return dict(record, result=result), (registered, hits)


def plot(panels, positions, output_tag):
    fig = Figure(figsize=(9.4, 3 * len(panels)), layout="constrained")
    axes = fig.subplots(len(panels), 3, squeeze=False, width_ratios=(1, 1, 1.4))
    target, neighbor, _ = positions
    x, y = target
    radius = int(6.5 / SCALE_ARCSEC)
    x0, x1 = round(x) - radius, round(x) + radius + 1
    y0, y1 = round(y) - radius, round(y) + radius + 1
    extent = SCALE_ARCSEC * (np.array([x0 - x, x1 - x, y0 - y, y1 - y]) - .5)
    section = np.s_[y0:y1, x0:x1]
    for ax, (band, record, panel) in zip(axes, panels, strict=True):
        if panel is None:
            ax[0].set_title(f"{record['utc_date']} {band} · no registered image")
            for axis in ax:
                axis.set_axis_off()
            continue
        observed, hits = panel
        result = record["result"]
        cut = observed[section]
        good = np.isfinite(cut)
        if good.any():
            ax[0].imshow(cut, extent=extent, origin="lower", cmap="gray_r",
                         clim=np.percentile(cut[good], [10, 98]))
        title = f"{record['utc_date']} {band} · observed"
        aperture = result.get("aperture") or {}
        if aperture.get("signed_njy") is not None:
            title += f"\n{aperture['signed_njy'] / 1000:+.2f} ± {aperture['error_njy'] / 1000:.2f} µJy"
        ax[0].set_title(title)
        scale_bar = ax[1].imshow(hits[section], extent=extent, origin="lower",
                                 cmap="viridis", vmin=0)
        ax[1].set_title("Contributing exposures")
        fig.colorbar(scale_bar, ax=ax[1], ticks=MaxNLocator(nbins=4, integer=True), shrink=.7)
        for axis in ax[:2]:
            axis.set(xlabel="West offset (arcsec)", ylabel="North offset (arcsec)")
            axis.set_facecolor("#dde5e8")
            axis.add_patch(Circle((0, 0), .6, facecolor="none", edgecolor="#bd205e", lw=1))
            axis.plot(*((neighbor - target) * SCALE_ARCSEC), "x", color="#17ab9f", ms=4)
        trial = result.get("image_level_injection_recovery")
        if trial:
            for profile, values in trial["models"].items():
                ax[2].plot([v["injected_total_njy"] / 1000 for v in values],
                           [v["control_recovered"] / v["control_trials"] for v in values],
                           marker="o", ms=3, label=profile.capitalize())
            ax[2].axhline(.9, color=".55", linestyle="--", lw=.7)
            ax[2].legend(loc="lower right", frameon=False)
            ax[2].set(xlabel="Injected point-source flux (µJy)", ylabel="Recovered fraction",
                      xscale="symlog", xlim=(0, max(FLUX_GRID_NJY) / 1000 * 1.2),
                      ylim=(-.05, 1.05), title="Simulated sensitivity")
        else:
            ax[2].set_title("Insufficient coverage for recovery test")
            ax[2].set_axis_off()
    fig.suptitle("Observed NTT/SOFI images at the JADES 103607 transient position", fontsize=13)
    save_figure(fig, FIGURES / output_tag)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gzip", default=shutil.which("gzip"),
                        help="path to gzip for legacy Unix-compressed FITS")
    parser.add_argument("--november-1998", action="store_true",
                        help="measure both November 1998 ECDFS dither sequences")
    args = parser.parse_args()
    tag = NOVEMBER_TAG if args.november_1998 else TAG
    inventory_tag = NOVEMBER_INVENTORY if args.november_1998 else INVENTORY
    path = OUT / f"{inventory_tag}.json"
    inventory = json.loads(path.read_text(encoding="utf-8"))
    context = json.loads(NEIGHBOR_CONTEXT.read_text(encoding="utf-8"))
    target = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    neighbor = SkyCoord(*context["neighbor_icrs_deg"], unit="deg")
    grid = np.arange(-42, 42.1, 3)
    dx, dy = np.meshgrid(grid, grid)
    keep = (np.hypot(dx, dy) <= 42) & (np.hypot(dx, dy) >= 6)
    offsets = np.column_stack((dx[keep], dy[keep]))
    controls = target.spherical_offsets_by(*(offsets.T * u.arcsec))
    center = SkyCoord(*inventory.get("reference_center_icrs_deg", inventory["position_icrs_deg"]),
                      unit="deg")
    ref = reference_grid(center)
    positions = tuple(np.asarray(ref.world_to_pixel(p)).T for p in (target, neighbor, controls))
    rows_by_date_filter = defaultdict(list)
    filter_names = {"H": "H", "J": "J", "KS": "Ks"}
    for row in inventory["raw"]:
        metadata = row["metadata"]
        date = metadata["dp_id"][5:15]
        band = filter_names[metadata["filter_path"].split(",")[0]]
        rows_by_date_filter[date, band].append(row)
    output, panels = [], []
    for (date, band), rows in sorted(rows_by_date_filter.items()):
        print(f"{date} {band}: {len(rows)} raw exposures", flush=True)
        frames = []
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=VerifyWarning)
            for row in rows:
                frame_band, frame = observed_frame(row, args.gzip)
                if (frame["utc"][:10], frame_band) != (date, band):
                    raise ValueError(f"FITS date or filter disagrees with ESO listing: {frame['id']}")
                frames.append(frame)
        reference = reference_image(ref, inventory["reference"][band], band)
        reductions = {}
        for method, settings in SKY_VARIANTS.items():
            record, panel = reduce_sequence(frames, ref, reference, positions, settings)
            reductions[method] = record
            if method == "standard":
                panels.append((band, record, panel))
        output.append(dict(utc_date=date, band=band, reductions=reductions))
        del frames
    plot(panels, positions, tag)
    write_json(
        OUT / f"{tag}.json",
        dict(
            executed_utc=utcnow(), script_sha256=text_digest(__file__),
            inventory_sha256=text_digest(path), neighbor_context_sha256=text_digest(NEIGHBOR_CONTEXT),
            position_icrs_deg=inventory["position_icrs_deg"],
            reference_center_icrs_deg=[center.ra.deg, center.dec.deg],
            neighbor_icrs_deg=context["neighbor_icrs_deg"],
            control_offsets_arcsec=offsets.tolist(), grid_scale_arcsec=SCALE_ARCSEC,
            row_crosstalk_coefficient=CROSSTALK, sky_variants=SKY_VARIANTS,
            astrometry=dict(consensus_radius_pixels=CONSENSUS_RADIUS_PIXELS,
                            minimum_sequence_fraction=0.25, minimum_frames=3,
                            refit_radius_pixels=REFIT_RADIUS_PIXELS),
            sequences=output,
            limitations=[
                "Sky subtraction uses dithered frames and includes a linear row crosstalk correction. "
                "Separate dark, illumination, bad-pixel and flat calibration files are omitted.",
                "A consistent translation across dithered frames constrains the final astrometric "
                "search so isolated maxima far from the common pointing solution are rejected.",
                "VLT/ISAAC reference stars and compact sources anchor both SOFI sky variants. "
                "Differences between the SOFI and ISAAC bandpasses, flat-field response and PSF "
                "aperture losses can contribute systematic errors.",
                "Simulated point sources are added to the registered sky-subtracted coadd. "
                "Recovery does not test self-subtraction or brief flares within the sequence.",
            ],
        ),
    )


if __name__ == "__main__":
    main()
