"""Measure historical and post-fade MIRI images at the JADES 103607 position."""

import json
from collections import defaultdict
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_area
from download_jades_103607_miri_followup import TAG as INPUT_TAG
from download_jwst_cross_detector import OUT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jwst_brightening_native import SUBPIXEL_CENTRES, median_with_minimum, robust_sigma
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_miri_followup"
NEIGHBOR = OUT / "module_b_001_alma_continuum.json"
PIXEL_ARCSEC = .11
CALIBRATION = {
    "F560W": (3.87, 10.78, 18.39, 1.436),
    "F770W": (4.22, 8.92, 14.64, 1.442),
    "F1000W": (4.60, 6.70, 11.58, 1.453),
}
CALIBRATION_URL = (
    "https://jwst-docs.stsci.edu/jwst-mid-infrared-instrument/miri-performance/"
    "miri-zero-magnitude-flux-densities-aperture-corrections-and-color-corrections"
)
PIVOT_MICRON = {"F560W": 5.635, "F770W": 7.639, "F1000W": 9.953}
SCATTER_MIN_CONTROLS = 20
JUMP_DET = 4


def finite(value):
    return float(value) if np.isfinite(value) else None


def aperture(image, x, y, source, inner, outer):
    """Integrate only observed pixels with fractional aperture weights."""
    if not np.isfinite(x+y):
        return np.nan, 0.
    ix, iy = round(x), round(y)
    half = int(np.ceil(outer)) + 1
    if min(ix, iy, image.shape[1]-1-ix, image.shape[0]-1-iy) < half:
        return np.nan, 0.
    yy, xx = np.mgrid[iy-half:iy+half+1, ix-half:ix+half+1]
    dy, dx = yy-y, xx-x
    value = image[yy, xx]
    good = np.isfinite(value)
    dist = np.hypot(dx, dy)
    annulus = (dist >= inner) & (dist <= outer)
    edge = abs(dist-source) <= np.sqrt(.5)
    area = (dist < source-np.sqrt(.5)).astype(float)
    sx = dx[edge, None, None] + SUBPIXEL_CENTRES[None, :, None]
    sy = dy[edge, None, None] + SUBPIXEL_CENTRES[None, None, :]
    area[edge] = ((sx*sx+sy*sy) <= source*source).mean(axis=(1, 2))
    fraction = float(area[good].sum()/area.sum())
    if fraction < .95 or not np.isfinite(image[iy, ix]) or (good & annulus).sum() < .8*annulus.sum():
        return np.nan, fraction
    sky = np.median(value[good & annulus])
    return float(np.dot(area[good], value[good]-sky)), fraction


def aperture_summary(value, controls):
    good = np.isfinite(controls)
    center = np.median(controls[good]) if good.sum() >= SCATTER_MIN_CONTROLS else np.nan
    sigma = robust_sigma(controls, SCATTER_MIN_CONTROLS)
    return dict(
        point_equivalent_ujy=finite(value-center),
        uncentered_point_equivalent_ujy=finite(value),
        original_aperture_control_median_point_equivalent_ujy=finite(center),
        local_1sigma_ujy=finite(sigma),
        nominal_5sigma_depth_ujy=finite(5*sigma),
        nominal_upper_5sigma_ujy=finite(max(0.,value-center)+5*sigma) if np.isfinite(value-center) else None,
        control_count=int(good.sum()),
        controls_at_least_as_far_from_median=(
            int(np.count_nonzero(np.abs(controls[good]-center) >= abs(value-center)))
            if np.isfinite(value-center) else None
        ),
        control_point_equivalent_ujy=[finite(v) for v in controls],
    )


def nearest_usable_pixel(valid, x, y, scale):
    if valid[round(y),round(x)]:
        return float(np.hypot(round(x)-x, round(y)-y)*scale)
    cy, cx = np.where(valid)
    if not len(cx):
        return None
    return float(np.hypot(cx-x, cy-y).min()*scale)


def measure(record, sky, neighbor, controls):
    path = verified_path(record["product"])
    mosaic = path.name.endswith("_i2d.fits")
    with fits.open(path, memmap=False) as hdus:
        primary = hdus[0].header
        sci = hdus["SCI"]
        band = primary["FILTER"]
        if primary["FILENAME"] != path.name or primary["INSTRUME"] != "MIRI" or sci.header["BUNIT"] != "MJy/sr":
            raise ValueError(f"Unexpected MIRI observation identity or units: {path.name}")
        if band not in CALIBRATION:
            return dict(filter=band, file=record, status="filter outside calibrated comparison"), None
        frame = WCS(sci.header, fix=False).celestial
        area_deg = float(proj_plane_pixel_area(frame))
        area_sr = float(sci.header["PIXAR_SR"])
        wcs_area_sr = (area_deg*u.deg**2).to_value(u.sr)
        if not np.isfinite(area_sr) or area_sr <= 0:
            raise ValueError(f"Invalid MIRI pixel area for {path.name}")
        scale = np.sqrt(area_deg)*3600
        tx, ty = map(float, frame.world_to_pixel(sky))
        stamp = dict(
            file=record, mosaic=mosaic, filter=band,
            start_utc=primary["DATE-BEG"], end_utc=primary["DATE-END"],
            elapsed_exposure_seconds=float(primary.get("XPOSURE") or primary["EFFEXPTM"]),
            pipeline=primary["CAL_VER"], crds_context=primary["CRDS_CTX"],
            pixel_scale_arcsec=float(scale), pixel_area_sr=area_sr, wcs_pixel_area_sr=wcs_area_sr,
            target_xy=[finite(tx), finite(ty)], image_shape=list(sci.shape),
        )
        if not (0 <= tx <= sci.shape[1]-1 and 0 <= ty <= sci.shape[0]-1):
            return dict(stamp, status="position outside detector image"), None
        ix, iy = round(tx), round(ty)
        if mosaic:
            weight = hdus["WHT"].data
            stamp["central_mosaic_weight"] = finite(weight[iy, ix])
            valid = np.isfinite(weight) & (weight > 0)
        else:
            dq = hdus["DQ"].data
            stamp["central_detector_dq"] = int(dq[iy, ix])
            valid = (dq & ~np.uint32(JUMP_DET)) == 0
        valid &= np.isfinite(sci.data)
        stamp["central_pixel_valid"] = bool(valid[iy, ix])
        stamp["nearest_usable_pixel_arcsec"] = nearest_usable_pixel(valid, tx, ty, scale)
        flux = np.where(valid, sci.data.astype(float)*area_sr*1e12, np.nan)
        x, y = frame.world_to_pixel(controls)
        nx, ny = map(float, frame.world_to_pixel(neighbor))
        radii = np.asarray(CALIBRATION[band][:3])*PIXEL_ARCSEC/scale
        corr = CALIBRATION[band][3]
        measurements = [aperture(flux, x0, y0, *radii)
                        for x0, y0 in zip(np.r_[tx,nx,x], np.r_[ty,ny,y], strict=True)]
        values, cover = np.asarray(measurements).T
        values *= corr
        stamp.update(
            target=aperture_summary(values[0], values[2:]),
            neighbor=aperture_summary(values[1], values[2:]),
            target_valid_area_fraction=float(cover[0]),
            neighbor_valid_area_fraction=float(cover[1]),
            status="measured" if np.isfinite(values[0]) else "no valid target aperture",
        )
        if not mosaic and np.isfinite(values[0]):
            strict, strict_area = aperture(np.where(dq == 0, flux, np.nan), tx, ty, *radii)
            stamp["strict_zero_flag_uncentered_ujy"] = finite(corr*strict)
            stamp["strict_zero_flag_area_fraction"] = strict_area
    return stamp, (flux, frame)


def aggregate_native(rows):
    by_visit = defaultdict(list)
    for row in rows:
        if row["status"] == "measured":
            visit = row["file"]["name"][:13]
            by_visit[visit, row["filter"]].append(row)
    combined = []
    for (visit, band), items in sorted(by_visit.items()):
        required = (len(items)+1)//2

        def pool(label):
            values = np.array([r[label]["uncentered_point_equivalent_ujy"] for r in items], dtype=float)
            blanks = np.array([r[label]["control_point_equivalent_ujy"] for r in items], dtype=float)
            return aperture_summary(median_with_minimum(values, required, axis=0),
                                    median_with_minimum(blanks, required, axis=0))

        combined.append(dict(
            visit=visit, filter=band, start_utc=min(r["start_utc"] for r in items),
            end_utc=max(r["end_utc"] for r in items), exposures=len(items),
            exposure_seconds=sum(r["elapsed_exposure_seconds"] for r in items),
            images=[r["file"]["name"] for r in items], target=pool("target"), neighbor=pool("neighbor"),
            minimum_frames_per_control=required,
        ))
    return combined


def compare_epochs(epochs):
    comparisons = []
    for band in CALIBRATION:
        entries = sorted([row for row in epochs if row["filter"] == band], key=lambda row: row["start_utc"])
        for i, last in enumerate(entries):
            for before in entries[:i]:
                result = difference(before, last)
                if result is not None:
                    comparisons.append(dict(filter=band, from_id=before["id"], to_id=last["id"],
                                            times_utc=[before["start_utc"], last["start_utc"]], difference=result))
    return comparisons


def difference(before, last):
    target_a, target_b = before["target"], last["target"]
    values = [r["uncentered_point_equivalent_ujy"] for r in (target_a, target_b)]
    if any(v is None for v in values):
        return None
    paired = (np.asarray(target_b["control_point_equivalent_ujy"], float)
              - np.asarray(target_a["control_point_equivalent_ujy"], float))
    return aperture_summary(values[1]-values[0], paired)


def test_centering(epochs, frames, sky, controls):
    same_band = [r for r in epochs if r["filter"] == "F1000W" and r.get("mosaic")]
    if len(same_band) < 2:
        return []
    before, latest = same_band[-2:]
    image, frame = frames[latest["images"][0]]
    radii = np.asarray(CALIBRATION["F1000W"][:3])*PIXEL_ARCSEC/latest["pixel_scale_arcsec"]
    corr = CALIBRATION["F1000W"][3]
    result = []
    for east, north in ((0., 0.), (-.11, 0.), (.11, 0.), (0., -.11), (0., .11)):
        moved = sky.spherical_offsets_by(east*u.arcsec, north*u.arcsec)
        positions = controls.spherical_offsets_by(east*u.arcsec, north*u.arcsec)
        tx, ty = frame.world_to_pixel(moved)
        cx, cy = frame.world_to_pixel(positions)
        value = aperture(image, float(tx), float(ty), *radii)[0]*corr
        background = np.array([aperture(image, x, y, *radii)[0]
                               for x,y in zip(cx,cy,strict=True)])*corr
        shifted = dict(target=aperture_summary(value, background))
        pair = difference(before, shifted)
        result.append(dict(offset_east_north_arcsec=[east,north], reference_id=before["id"],
                           shifted_id=latest["id"], comparison=pair))
    return result


def image_panel(axis, panels, grid, extent, neighbor, title, radius):
    sampled = []
    for image, frame in panels:
        x, y = frame.world_to_pixel(grid)
        sampled.append(map_coordinates(image, [y, x], order=1, mode="constant", cval=np.nan))
    if sampled:
        image = median_with_minimum(np.asarray(sampled), (len(sampled)+1)//2, axis=0)
        if np.isfinite(image).any():
            low, high = np.nanpercentile(image, [5, 98.5])
            axis.imshow(image, origin="lower", extent=extent, cmap="gray_r", vmin=low, vmax=high)
        axis.set_facecolor("#e5eaec")
        axis.add_patch(Circle((0, 0), radius, facecolor="none", edgecolor="#af3a60", lw=1.4))
        axis.plot(*neighbor, "x", color="#068275", ms=5)
    axis.set(title=title, xlabel="East offset (arcsec)", aspect="equal", xlim=extent[:2], ylim=extent[2:])


def plot(epochs, native, frames, mosaics, sky, neighbor):
    fig = Figure(figsize=(12.5, 6.8), layout="constrained")
    g = fig.add_gridspec(2, 4, height_ratios=(1, .95))
    offset = [p.arcsec for p in sky.spherical_offsets_to(neighbor)]
    historical = [r for r in epochs if r["filter"] == "F1000W" and r["start_utc"] < "2026-01-01"]
    late = [r for r in mosaics if r["filter"] == "F1000W" and r["start_utc"] >= "2026-01-01"]
    panels = [dict(r, images=[r["file"]["name"]]) for r in late]
    future = [r for r in epochs if r["filter"] == "F770W" and r["start_utc"] >= "2026-01-01"]
    selections = historical[-2:] + panels[:1] + future[:1]
    for i, row in enumerate(selections):
        ax = fig.add_subplot(g[0, i])
        band = row["filter"]
        half = 12 if row["status"] == "no valid target aperture" else 4.
        d = np.arange(-half, half+.05, .08)
        east, north = np.meshgrid(d, d)
        grid = sky.spherical_offsets_by(east*u.arcsec, north*u.arcsec)
        extent = [d[0]-.04, d[-1]+.04, d[0]-.04, d[-1]+.04]
        image_panel(ax, [frames[id_] for id_ in row["images"]], grid, extent, offset,
                    f"{row['start_utc'][:10]} · {band}", CALIBRATION[band][0]*PIXEL_ARCSEC)
        if i == 0:
            ax.set_ylabel("North offset (arcsec)")
    ax = fig.add_subplot(g[1, :])
    colours = dict(F560W="#805a9f", F770W="#a65b36", F1000W="#1e7184")
    for band, color in colours.items():
        records = [r for r in epochs if r["filter"] == band and r["target"]["point_equivalent_ujy"] is not None]
        if records:
            ax.errorbar(Time([r["start_utc"] for r in records], format="isot", scale="utc").to_datetime(),
                        [r["target"]["point_equivalent_ujy"] for r in records],
                        yerr=[r["target"]["local_1sigma_ujy"] for r in records], marker="o", ls="none",
                        color=color, capsize=3, label=f"{band} · {PIVOT_MICRON[band]:.2f} µm")
    check = [r for r in native if r["filter"] == "F1000W" and r["target"]["point_equivalent_ujy"] is not None]
    if check:
        dates = Time([r["start_utc"] for r in check], format="isot", scale="utc")
        ax.errorbar(dates.to_datetime(), [r["target"]["point_equivalent_ujy"] for r in check],
                    yerr=[r["target"]["local_1sigma_ujy"] for r in check], marker="D", ls="none",
                    color="#121b29", mfc="white", capsize=3, label="F1000W native check")
    ax.axhline(0, color=".5", lw=.55)
    ax.set(xlabel="UTC date", ylabel="Signed flux (µJy)", title="Fixed-position point-source-equivalent photometry")
    ax.legend(frameon=False, ncol=3)
    fig.suptitle("JADES 103607 · historical and post-fade JWST/MIRI imaging", fontsize=14)
    save_figure(fig, FIGURES / TAG)


def main():
    source = OUT / f"{INPUT_TAG}.json"
    inventory = json.loads(source.read_text(encoding="utf-8"))
    sky = SkyCoord(*inventory["position_icrs_deg"], unit="deg")
    context = json.loads(NEIGHBOR.read_text(encoding="utf-8"))
    neighbor = SkyCoord(*context["neighbor_simbad_position_icrs_deg"], unit="deg")
    grid = np.arange(-13., 13.1, 2.4)
    x, y = np.meshgrid(grid, grid)
    good = (np.hypot(x, y) >= 3.5) & (np.hypot(x, y) <= 13)
    controls = sky.spherical_offsets_by(x[good]*u.arcsec, y[good]*u.arcsec)
    mosaics, detectors, frames = [], [], {}
    for product in inventory["products"]:
        record, frame = measure(product, sky, neighbor, controls)
        name = product["name"]
        if frame is not None and (record["mosaic"] or record["status"] == "measured"):
            frames[name] = frame
        if product["kind"] == "miri_visit_mosaic":
            mosaics.append(record)
        else:
            detectors.append(record)
        print(name, record["status"], record.get("target", {}).get("point_equivalent_ujy"), flush=True)
    native = aggregate_native(detectors)
    epochs = [
        dict(r, id=Path(r["file"]["name"]).stem, images=[r["file"]["name"]], source="MAST stage 3")
        for r in mosaics if r["status"] == "measured"
    ]
    for row in native:
        if not any(r["filter"] == row["filter"] and r["start_utc"][:10] == row["start_utc"][:10]
                   for r in epochs):
            source_type = "native detector median" if row["exposures"] > 1 else "single calibrated detector"
            epochs.append(dict(row, id=row["visit"], source=source_type, status="measured"))
    # FITS date strings can have different fractional-second precision.
    epochs.sort(key=lambda row: row["start_utc"])
    plot(epochs, native, frames, mosaics, sky, neighbor)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        product_inventory_sha256=text_digest(source), neighbor_context_sha256=text_digest(NEIGHBOR),
        target_icrs_deg=inventory["position_icrs_deg"], neighbor_icrs_deg=context["neighbor_simbad_position_icrs_deg"],
        neighbor_separation_arcsec=float(sky.separation(neighbor).arcsec),
        control_offsets_arcsec=np.stack((x[good],y[good]),axis=1).tolist(),
        instrument_aperture_calibration_url=CALIBRATION_URL, native_reference_pixel_scale_arcsec=PIXEL_ARCSEC,
        calibration_radius_annulus_and_correction=CALIBRATION, mosaic_measurements=mosaics,
        detector_measurements=detectors, within_visit_native_medians=native, independent_epochs=epochs,
        same_band_comparisons=compare_epochs(epochs),
        native_same_band_comparisons=compare_epochs([dict(r,id=r["visit"]) for r in native]),
        centering_sensitivity_last_two_f1000w_mosaics=test_centering(epochs, frames, sky, controls),
        scope="The uncertainties use the robust scatter of matching sky apertures. The fluxes describe "
        "the full underlying signal near the fixed position with a point-source aperture correction. "
        "No color correction was applied. The matched epoch comparisons use the same filter. "
        "MIRI is a different JWST instrument and the 2026 data are after the NIRCam fade.",
    ))


if __name__ == "__main__":
    main()
