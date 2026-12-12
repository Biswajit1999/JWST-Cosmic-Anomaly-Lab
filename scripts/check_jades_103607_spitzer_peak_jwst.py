"""Compare HST and JWST images around the off-target Spitzer infrared peak."""

import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from audit_jades_103607_hst_scene import hst_images
from compare_jwst_brightening_mast import REGION_ARCSEC, common_grid
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jwst_brightening_offset import local_alignment, match_pair
from measure_jwst_epoch_candidate import aperture, photometry, pixel_scale, verified_path
from read_jwst_i2d_cutout import MastImageSections
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_spitzer_peak_jwst"
SPITZER = OUT/"module_b_001_spitzer_two_positions.json"
HST = OUT/"module_b_001_hst_optical_scene.json"
JWST = OUT/"module_b_001_november_photometry.json"
RADII = (.24,.44)
ANNULUS = (.59,.76)
EPOCHS = ("Oct 2025","Oct 2026","Nov 2026")


class RecordedMosaic(MastImageSections):
    """Reopen the exact STScI FITS byte ranges used in the earlier analysis."""

    def __init__(self,row):
        self.filename = row["filename"]
        self.url = row["url"]
        self.etag = row["etag"]
        self.size = row["object_bytes"]
        self.ranges = []
        self.records = {(r["first_byte"],r["last_byte"]+1):r for r in row["ranges"]}

    def read(self,start,stop):
        row = self.records[start,stop]
        self.ranges.append(row)
        return verified_path(row)


def near_control_scatter(old,diff,template,anchors,xy,scale,radius):
    fraction = []
    brighter = 0
    target = aperture(template,*xy,scale,radius,ANNULUS)
    for x,y in anchors:
        if np.hypot(x-xy[0],y-xy[1])*scale<1.4:
            continue
        flux = aperture(old,x,y,scale,radius,ANNULUS)
        delta = aperture(diff,x,y,scale,radius,ANNULUS)
        if np.isfinite(flux+delta) and .1*target<flux<10*target and flux>200:
            fraction.append(delta/flux)
            brighter += flux>.25*target
    if len(fraction)<5:
        return dict(control_count=len(fraction),controls_above_quarter_target=brighter,
                    fractional_scatter=None,estimated_flux_scatter_njy=None)
    mid = np.median(fraction)
    scatter = float(1.4826*np.median(np.abs(np.array(fraction)-mid)))
    return dict(control_count=len(fraction),controls_above_quarter_target=brighter,fractional_scatter=scatter,
                estimated_flux_scatter_njy=abs(float(target))*scatter)


def measure_band(rows,origin,optical,irac,hlf_catalogue):
    stamps = [RecordedMosaic(row).cutout(origin,REGION_ARCSEC)[0] for row in rows]
    baseline = stamps[0]
    _, wcs, _, _, sx, sy = baseline
    scale = pixel_scale(wcs)
    px = np.subtract(wcs.world_to_pixel(optical),(sx,sy))
    ir = np.subtract(wcs.world_to_pixel(irac),(sx,sy))
    fx,fy = wcs.world_to_pixel(hlf_catalogue)
    controls = np.column_stack((fx-sx,fy-sy))
    cases,views = [],[]
    for i,j in ((0,1),(0,2),(1,2)):
        _,old = common_grid(baseline,stamps[i])
        _,new = common_grid(baseline,stamps[j])
        aligned = local_alignment(old,new,*px,scale,.22)
        template,registered,diff = match_pair(old,new,aligned,scale,0)
        here = []
        for name, location in (("hlf_90135",px),("spitzer_peak",ir)):
            apertures = photometry(diff,*location,scale,RADII,ANNULUS)
            for measurement in apertures:
                rad = measurement["radius_arcsec"]
                measurement["old_njy"] = aperture(template,*location,scale,rad,ANNULUS)
                measurement["nearby_galaxy_control"] = near_control_scatter(
                    old,diff,template,controls,location,scale,rad,
                )
                if not np.isfinite(measurement["old_njy"]) or measurement["flux_njy"] is None:
                    raise ValueError("One of the historical source locations lacks complete JWST coverage")
            here.append(dict(location=name,apertures=apertures))
        label=f"{EPOCHS[j]} minus {EPOCHS[i]}"
        cases.append(dict(label=label,alignment=aligned,positions=here))
        views.append((template,registered,diff))
    return cases, (views, px, ir, scale)


def image_panel(axis,image,center,other,scale,title,cmap):
    x,y = center
    ix,iy = round(x),round(y)
    k = round(1.6/scale)
    part = image[iy-k:iy+k+1,ix-k:ix+k+1]
    extent = np.array([ix-k-.5-x,ix+k+.5-x,iy-k-.5-y,iy+k+.5-y])*scale
    lo,hi = np.nanpercentile(part,(8,99.5))
    if cmap=="RdBu_r":
        hi=max(abs(lo),abs(hi))
        lo=-hi
    axis.imshow(part,origin="lower",extent=extent,cmap=cmap,vmin=lo,vmax=hi,interpolation="nearest")
    axis.add_patch(Circle((0,0),.24,fill=False,color="#2dd4bf",lw=1.2,label="HLF 90135"))
    off=(other-center)*scale
    axis.add_patch(Circle(off,.20,fill=False,color="#a78bfa",ls="--",lw=1.2,label="Spitzer peak"))
    axis.set(title=title,xticks=[-1,0,1],yticks=[-1,0,1])
    axis.tick_params(labelsize=8)


def plot(hst_view,jwst_views):
    fig = Figure(figsize=(10.5,6.3),layout="constrained")
    axs=fig.subplots(2,3)
    image,xy,other,scale=hst_view
    image_panel(axs[0,0],image,xy,other,scale,"Hubble F814W","gray")
    axs[0,0].legend(loc="lower left",fontsize=8)
    for j,band in enumerate(("F200W","F356W"),1):
        views,xy,other,scale=jwst_views[band]
        image_panel(axs[0,j],views[0][0],xy,other,scale,f"JWST {band} · Oct 2025","gray")
    image_panel(axs[1,0],jwst_views["F356W"][0][0][1],*jwst_views["F356W"][1:],
                "JWST F356W · Oct 2026","gray")
    views,xy,other,scale=jwst_views["F356W"]
    image_panel(axs[1,1],views[0][2],xy,other,scale,"F356W · Oct 2026 − Oct 2025","RdBu_r")
    image_panel(axs[1,2],views[2][2],xy,other,scale,"F356W · Nov − Oct 2026","RdBu_r")
    for ax in axs[1]:
        ax.set_xlabel("Image x offset (arcsec)")
    fig.suptitle("Resolved field around the Spitzer infrared peak near JADES 103607")
    return fig


def main():
    irac,hst,jwst = [json.loads(p.read_text(encoding="utf-8")) for p in (SPITZER,HST,JWST)]
    original = SkyCoord(*irac["target_icrs_deg"],unit="deg")
    peak = SkyCoord(*irac["bright_irac_peak"]["icrs_deg"],unit="deg")
    counterpart = next(row for row in hst["catalogue_sources"] if row["hlf_id"]==90135)
    optical = SkyCoord(*counterpart["gaia_corrected_icrs_deg"],unit="deg")
    cat = SkyCoord([r["gaia_corrected_icrs_deg"] for r in hst["catalogue_sources"]],unit="deg")
    optical_pixels,wcs,_ = hst_images(hst["products"]["hst"])["F814W"]
    hst_view = (optical_pixels,np.array(wcs.world_to_pixel(optical)),
                np.array(wcs.world_to_pixel(peak)),pixel_scale(wcs))
    result,views = {},{}
    for band in ("F200W","F356W"):
        products = [next(r for r in jwst["official_mosaics"] if r["filter"]==band and r["epoch"]==epoch)
                    for epoch in EPOCHS]
        measurements,panel = measure_band(products,original,optical,peak,cat)
        closure = {}
        for k,name in enumerate(("hlf_90135","spitzer_peak")):
            flux = [row["positions"][k]["apertures"][-1]["flux_njy"] for row in measurements]
            closure[name] = float(flux[0]+flux[2]-flux[1])
        result[band] = dict(filenames=[r["filename"] for r in products],measurements=measurements,
                            aperture_0p44_epoch_closure_njy=closure)
        views[band] = panel
        for row in measurements:
            q = row["positions"][0]["apertures"][-1]
            print(band,row["label"],q,flush=True)
    path=FIGURES/f"{TAG}.png"
    save_figure(plot(hst_view,views),path)
    write_json(OUT/f"{TAG}.json",dict(
        executed_utc=utcnow(),script_sha256=text_digest(Path(__file__)),
        inputs={p.name:digest(p) for p in (SPITZER,HST,JWST)},spitzer_peak_icrs_deg=irac["bright_irac_peak"]["icrs_deg"],
        hlf_catalogue_counterpart=counterpart,angular_separation_arcsec=float(optical.separation(peak).arcsec),
        jwst_results=result,figure=dict(path=path.relative_to(ROOT).as_posix(),sha256=digest(path)),
        scope="The HST catalogue position and Spitzer peak are separately measured. Local registration and "
              "similar-brightness catalogue controls share the same NIRCam images. The dates and passbands "
              "do not coincide with the February 2006 Spitzer visits.",
    ))


if __name__=="__main__":
    main()
