"""Trace the post-fade MIRI F770W mosaic to its contributing exposures."""

import json

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_miri_followup import CALIBRATION, PIXEL_ARCSEC, measure
from read_jwst_i2d_cutout import S3
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_miri_stage3"
BASELINE = OUT / "module_b_001_miri_followup.json"
FILENAME = "jw10202-o006_t001_miri_f770w_i2d.fits"
URL = f"{S3}/jw10202/L3/t/o006/{FILENAME}"


def input_indices(bits):
    return [plane*32 + bit for plane,value in enumerate(bits)
            for bit in range(32) if int(value) & (1 << bit)]


def context_map(path, mosaic):
    x, y = mosaic["target_xy"]
    radius = CALIBRATION["F770W"][0]*PIXEL_ARCSEC/mosaic["pixel_scale_arcsec"]
    with fits.open(path) as hdus:
        con = hdus["CON"].data.astype(np.uint32)
        members = hdus["HDRTAB"].data
        ix, iy = round(x),round(y)
        central = input_indices(con[:,iy,ix])
        yy, xx = np.indices(con.shape[1:])
        # The half diagonal includes every pixel that can intersect the source circle.
        heart = np.hypot(xx-x,yy-y) <= radius+np.sqrt(.5)
        indices = input_indices(np.bitwise_or.reduce(con[:,heart],axis=1))
        if set(indices+central)-set(range(len(members))):
            raise ValueError("A mosaic context bit has no HDRTAB entry")
        names = [str(n) for n in members["FILENAME"]]
        starts = [str(n) for n in members["DATE-BEG"]]
        bundle = [dict(filename=n, start_utc=t) for n,t in zip(names,starts,strict=True)]
        count = np.bitwise_count(con).sum(axis=0)
    return dict(association_members=bundle, target_center_inputs=[bundle[i] for i in central],
                aperture_touching_inputs=[bundle[i] for i in indices],
                footprint_context_count=[int(count[heart].min()),int(count[heart].max())]), count, radius


def plot(frame, sampling, counts, radius, mosaic, native):
    image, _ = frame
    x, y = mosaic["target_xy"]
    ix, iy = round(x),round(y)
    half = 34
    window = np.s_[iy-half:iy+half+1,ix-half:ix+half+1]
    pix = mosaic["pixel_scale_arcsec"]
    bounds = np.array([ix-half-.5-x,ix+half+.5-x,iy-half-.5-y,iy+half+.5-y])*pix
    fig = Figure(figsize=(11.4,4.0),layout="constrained")
    ax, context, flux = fig.subplots(1,3)
    local = image[window]
    lo, hi = np.nanpercentile(local,[8,96])
    ax.imshow(local,extent=bounds,origin="lower",cmap="gray_r",vmin=lo,vmax=hi)
    ax.set_facecolor("#e5eaec")
    maximum = max(1,int(counts[window].max()))
    grid = context.imshow(counts[window],extent=bounds,origin="lower",cmap="viridis",
                          vmin=0,vmax=maximum,interpolation="nearest")
    fig.colorbar(grid,ax=context,label="Input exposures",ticks=range(maximum+1),shrink=.68)
    for a in (ax,context):
        a.add_patch(Circle((0,0),radius*pix,edgecolor="#db4671",facecolor="none",lw=1.3))
        a.set(xlabel="Mosaic x offset (arcsec)",ylabel="Mosaic y offset (arcsec)")
    ax.set_title("Observed F770W mosaic")
    context.set_title("Per-pixel context count")
    for j,row in enumerate((native,mosaic)):
        sample = row["target"]
        flux.errorbar(j,sample["point_equivalent_ujy"],yerr=sample["local_1sigma_ujy"],
                      fmt="o",capsize=4,color=("#ae5938","#256b86")[j])
    flux.axhline(0,color=".55",lw=.65)
    flux.set(xticks=(0,1),xticklabels=("Detector","Stage 3"),xlim=(-.5,1.5),ylabel="Signed flux (µJy)",
             title="Two measurements of one exposure")
    fig.suptitle(f"JADES 103607 · MIRI F770W on {sampling['target_center_inputs'][0]['start_utc'][:10]}",fontsize=13)
    save_figure(fig,FIGURES/TAG)


def main():
    earlier = json.loads(BASELINE.read_text(encoding="utf-8"))
    target = SkyCoord(*earlier["target_icrs_deg"],unit="deg")
    neighbor = SkyCoord(*earlier["neighbor_icrs_deg"],unit="deg")
    east,north = np.asarray(earlier["control_offsets_arcsec"]).T
    controls = target.spherical_offsets_by(east*u.arcsec,north*u.arcsec)
    cache = DownloadCache(ROOT,40_000*1024**2)
    path = cache.fetch(URL,f"miri_followup/{FILENAME}",survey="MAST JWST public S3",
                       version="public pipeline files",kind="miri_visit_mosaic")
    mosaic, frame = measure(dict(name=FILENAME,product=receipt(path,URL)),target,neighbor,controls)
    if mosaic["status"] != "measured":
        raise ValueError("Stage 3 mosaic has no usable target aperture")
    context, counts, radius = context_map(path,mosaic)
    first = context["target_center_inputs"]
    if len(first) != 1 or first != context["aperture_touching_inputs"]:
        raise ValueError("The mosaic aperture does not have the expected single input")
    (native,) = [r for r in earlier["detector_measurements"]
                 if r["status"]=="measured" and r["start_utc"]==first[0]["start_utc"]
                 and r["filter"]=="F770W"]
    plot(frame,context,counts,radius,mosaic,native)
    write_json(OUT/f"{TAG}.json",dict(
        executed_utc=utcnow(),script_sha256=text_digest(__file__),baseline_sha256=text_digest(BASELINE),
        position_icrs_deg=earlier["target_icrs_deg"],stage3=mosaic,raw_context=context,
        matched_detector=native,scope="CON records the input images with nonzero contributions. "
        "CON and HDRTAB specify the contributors. The detector and Stage 3 measurements "
        "from the same exposure do not provide independent evidence.",
    ))


if __name__ == "__main__":
    main()
