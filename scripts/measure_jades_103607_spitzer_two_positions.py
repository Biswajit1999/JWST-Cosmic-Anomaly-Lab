"""Separate the two JADES positions in measured Spitzer 4.5-micron differences."""

import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_spitzer_epochs import GRID, SCALE
from measure_jades_103607_spitzer_neighbor import XX, YY, match_background
from measure_jades_103607_vlt_nir import psf_integral, summarize
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import map_coordinates, maximum_filter
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_spitzer_two_positions"
SCENE = OUT / "module_b_001_muse_cube.json"
MOSAICS = OUT / "module_b_001_spitzer_neighbor.json"
VISITS = OUT / "module_b_001_spitzer_aors_2006.json"
SETTINGS = (
    (1.93,"gaussian",7.2,5.4,(0.,0.)),
    (1.55,"gaussian",7.2,5.4,(0.,0.)),
    (2.35,"gaussian",7.2,5.4,(0.,0.)),
    (1.93,"moffat",7.2,5.4,(0.,0.)),
    (1.93,"gaussian",4.2,5.4,(0.,0.)),
    (1.93,"gaussian",7.2,4.4,(0.,0.)),
    (1.93,"gaussian",7.2,5.4,(.18,.18)),
    (1.93,"gaussian",7.2,5.4,(-.18,-.18)),
)
CONTROL = [(x*SCALE,y*SCALE) for x in range(-39,40,7) for y in range(-39,40,7)
           if np.hypot(x,y)*SCALE>8.]
ADD_NJY = (25.,250.,500.,750.,1000.,1500.,2000.)
CENTER = len(GRID)//2


def read_stripe(receipts, sky, order):
    header_record = next(r for r in receipts if r["first_byte"]==0)
    with verified_path(header_record).open("rb") as stream:
        header = fits.Header.fromfile(stream)
        offset = stream.tell()
    raw = next(r for r in receipts if r["first_byte"]>0)
    columns = header["NAXIS1"]
    first, remainder = divmod(raw["first_byte"]-offset,4*columns)
    rows, tail = divmod(raw["last_byte"]-raw["first_byte"]+1,4*columns)
    if remainder or tail or header["BITPIX"]!=-32 or header.get("BSCALE",1)!=1 or header.get("BZERO",0):
        raise ValueError("Unexpected archived IRAC FITS stripe format")
    pixels = np.memmap(verified_path(raw),dtype=">f4",mode="r",shape=(rows,columns))
    wcs = WCS(header,fix=False).celestial
    x,y = wcs.world_to_pixel(sky)
    values = map_coordinates(pixels,[y-first,x],order=order,cval=np.nan,prefilter=False)
    return values,header


def read_mosaic(row,sky):
    inputs = {}
    for rec in row["data_ranges"]:
        inputs.setdefault(rec["url"],[]).append(rec)
    by_unit = [read_stripe(records,sky,1) for records in inputs.values()]
    result = {header["BUNIT"].strip():image for image,header in by_unit}
    if set(result)!={"DN/sec","sec"}:
        raise ValueError("Expected merged IRAC science and exposure pixels")
    return np.where(result["sec"]>0,result["DN/sec"]*row["calibration_njy_per_dn_second"],np.nan)


def read_visit(row,sky):
    arrays = []
    for role,order in (("science",1),("coverage",0)):
        with fits.open(verified_path(row[role]),memmap=True) as hdus:
            header = hdus[0].header
            if str(header["AORKEY"])!=row["aor"] or header["CHNLNUM"]!=2:
                raise ValueError("Misidentified IRAC visit or observing channel")
            wcs = WCS(header,fix=False).celestial
            x,y = wcs.world_to_pixel(sky)
            if order and header["BUNIT"].replace(" ","").lower() not in {"mjy/sr","mjy/ster"}:
                raise ValueError("Unexpected individual IRAC visit flux unit")
            arrays.append(map_coordinates(hdus[0].data,[y,x],order=order,cval=np.nan,prefilter=False))
    science,coverage = arrays
    return np.where(coverage>0,science*(SCALE*u.arcsec).to_value(u.rad)**2*1e15,np.nan)


def frame_cases(mosaic, visits, grid):
    cold = {y:read_mosaic(r,grid) for y,r in mosaic["cold_image_ranges"].items()}
    warm_rows = [r for r in mosaic["warm_2011_products"]["channels"]["2"]["attempts"]
                 if r["status"]=="included"]
    if len(warm_rows)!=3:
        raise ValueError("The September 2011 control stack should contain three IRAC ch2 visits")
    warm_frames = [read_visit(row,grid) for row in warm_rows]
    stack = np.stack([f-np.nanmedian(f) for f in warm_frames])
    good = np.isfinite(stack).sum(axis=0)>=2
    warm = np.where(good,np.ma.median(np.ma.masked_invalid(stack),axis=0).filled(np.nan),np.nan)
    rows = [r for r in visits["visits"] if r["status"]=="measured" and r["channel"]=="2"]
    visit_ids = [r["aor"] for r in rows]
    if visit_ids!=["15561728","15562752","15564032"]:
        raise ValueError("Unexpected February 2006 IRAC visit inputs")
    individual = [(Time(r["mjd"],format="mjd",scale="utc").isot.tolist(),read_visit(r,grid)) for r in rows]
    cases = [("SIMPLE 2006 − GOODS 2004",cold["2004"],cold["2006"],None),
             ("SIMPLE 2006 − S-CANDELS 2011",warm,cold["2006"],None)]
    cases += [(f"AOR {row['aor']} − GOODS 2004",cold["2004"],img,dates)
              for row,(dates,img) in zip(rows,individual,strict=True)]
    cases += [("11 Feb − 10 Feb, deeper AORs",individual[1][1],individual[2][1],
              [individual[1][0][0],individual[2][0][1]])]
    return cases


def stamp(x,y,center,width,profile):
    return psf_integral(x.ravel()/SCALE,y.ravel()/SCALE,
                        np.array(center)/SCALE,width/SCALE,profile).reshape(x.shape)


def extra_reference_source(image):
    r = np.hypot(XX,YY)
    smooth = np.where(np.isfinite(image),image,-np.inf)
    peaks = (r>=2.8) & (r<=5.8) & (smooth==maximum_filter(smooth,3))
    if not np.isfinite(smooth[peaks]).any():
        raise ValueError("The GOODS reference has no off-target IRAC peak in the search region")
    px = np.unravel_index(np.argmax(np.where(peaks,smooth,-np.inf)),image.shape)
    xy = np.array([XX[px],YY[px]])
    local = (np.hypot(XX-xy[0],YY-xy[1])<=1.0) & np.isfinite(image)
    bg = np.nanmedian(image[(r>6.5)&(r<9.)])
    weights = np.maximum(image[local]-bg,0)
    return np.average(np.column_stack((XX[local],YY[local])),axis=0,weights=weights)


def pair_fit(image,pivot,offset,width,profile,radius,ais,extra=None):
    x = XX-pivot[0]
    y = YY-pivot[1]
    disk = np.hypot(x,y)<=radius
    use = disk & np.isfinite(image)
    has_extra = extra is not None
    count = 3 if has_extra else 2
    if use.sum()<max(45,.70*disk.sum()):
        return np.full(count,np.nan),None
    x,y = x[use],y[use]
    point = stamp(x,y,ais,width,profile)
    neighbour = stamp(x,y,offset+ais,width,profile)
    templates = [point,neighbour]
    if has_extra:
        templates.append(stamp(x,y,extra+ais,width,profile))
    design = np.column_stack((*templates,np.ones(len(x)),x,y))
    if np.linalg.matrix_rank(design)<design.shape[1]:
        raise ValueError("Singular fixed-position IRAC fit")
    measured = np.linalg.lstsq(design,image[use],rcond=None)[0][:count]
    return measured,dict(used_pixels=len(x),template_cosine=float(
        np.dot(point,neighbour) / (np.linalg.norm(point)*np.linalg.norm(neighbour))
    ))


def measures(ref, epoch, offset, setting):
    width, profile, exclusion, radius, astro_shift = setting
    aligned,info = match_background(ref,epoch,exclusion)
    astrometry = np.asarray(astro_shift)
    target,geometry = pair_fit(aligned,(0.,0.),offset,width,profile,radius,astrometry)
    controls = np.array([pair_fit(aligned,p,offset,width,profile,radius,astrometry)[0] for p in CONTROL])
    common = controls[np.isfinite(controls).all(axis=1)]
    if geometry is None or len(common)<25:
        raise ValueError("Insufficient overlapping pixels for the target and paired IRAC controls")
    sums = [summarize(value,common[:,i]) for i,value in enumerate(target)]
    covariance = np.corrcoef(np.clip((common-np.median(common,axis=0)) /
                                    [r["error_njy"] for r in sums],-4,4),rowvar=False)[0,1]
    metadata = dict(
        fwhm_arcsec=width,profile=profile,matching_exclusion_arcsec=exclusion,
        fit_radius_arcsec=radius, common_shift_west_north_arcsec=astro_shift,
        matching=info,fit_geometry=geometry,
        controls=len(common),control_flux_correlation=float(covariance),
        jwst_position={k:v for k,v in sums[0].items() if k!="control_points_njy"},
        nearby_galaxy={k:v for k,v in sums[1].items() if k!="control_points_njy"},
    )
    return metadata,aligned,target,common


def recover(ref,epoch,offset,baseline,observed,controls):
    errors = [baseline[k]["error_njy"] for k in ("jwst_position","nearby_galaxy")]
    center = np.median(controls,axis=0)
    settings = (("jwst_position",np.array([0.,0.])),("nearby_galaxy",offset))
    output = []
    for n,(name,xy) in enumerate(settings):
        for width in (1.55,1.93,2.35):
            for flux in ADD_NJY:
                synthetic = stamp(XX,YY,xy,width,"gaussian")*flux
                injected, _ = match_background(ref,epoch+synthetic,7.2)
                fitted, _ = pair_fit(injected,(0.,0.),offset,1.93,"gaussian",5.4,np.zeros(2))
                increment = fitted-observed
                scores = (controls-center+increment)/errors
                correct = (scores[:,n]>=3) & (scores[:,n]>scores[:,1-n])
                wrong = (scores[:,1-n]>=3) & (scores[:,1-n]>scores[:,n])
                output.append(dict(
                    source=name,injected_fwhm_arcsec=width,input_njy=flux,
                    fitted_increment_both_positions_njy=increment.tolist(),correct=int(correct.sum()),
                    assigned_other_position=int(wrong.sum()),trials=len(controls),
                ))
    return output


def bright_neighbour_check(aligned,offset,extra):
    results = []
    for profile in ("gaussian","moffat"):
        params = (offset,1.93,profile,6.6,np.zeros(2),extra)
        values,geo = pair_fit(aligned,(0.,0.),*params)
        controls = np.array([pair_fit(aligned,p,*params)[0] for p in CONTROL])
        good = controls[np.isfinite(controls).all(axis=1)]
        if geo is None or len(good)<25:
            raise ValueError("Insufficient overlap for the three-position Spitzer fit")
        fits = {}
        for i,name in enumerate(("jwst_position","nearby_galaxy","bright_irac_peak")):
            stat = summarize(values[i],good[:,i])
            fits[name] = {k:stat[k] for k in ("signed_njy","error_njy","controls")}
        results.append(dict(profile=profile,**fits))
    return results


def figure(rows, views, offset, extra):
    fig = Figure(figsize=(12.4,6.8),layout="constrained")
    gs = fig.add_gridspec(2,3,width_ratios=[1,1,1.75])
    colors = ("#14b8a6","#c58b17")
    k = round(5./SCALE)
    view = np.s_[CENTER-k:CENTER+k+1,CENTER-k:CENTER+k+1]
    extent = np.array([-1,1,-1,1])*(k+.5)*SCALE
    for j,(observed,residual) in enumerate(views[:2]):
        for i,(data,title) in enumerate(zip((observed,residual),("Observed SIMPLE 2006",
                                    f"Difference from {('2004','2011')[j]}"),strict=True)):
            ax = fig.add_subplot(gs[j,i])
            image = data[view]
            if i==0:
                lo,hi = np.nanpercentile(image,[6,99.7])
            else:
                hi = np.nanpercentile(abs(image),98.5)
                lo = -hi
            ax.imshow(image,origin="lower",extent=extent,cmap="gray" if i==0 else "RdBu_r",
                      vmin=lo,vmax=hi,interpolation="nearest")
            for xy,color in zip(((0,0),offset),colors,strict=True):
                ax.add_patch(Circle(xy,.63,fill=False,lw=1.5,color=color))
            ax.add_patch(Circle(extra,.63,fill=False,lw=1.35,ls="--",color="#a78bfa",
                                label="Bright GOODS infrared peak"))
            if i==0 and j==0:
                ax.legend(loc="lower left",fontsize=7.3)
            ax.set(title=title,xlabel="West offset (arcsec)",ylabel="North offset (arcsec)")
    ax = fig.add_subplot(gs[:,2])
    for index,row in enumerate(rows):
        for name,color,step,label in zip(("jwst_position","nearby_galaxy"),colors,(-.13,.13),
                                        ("JWST position","JADES 103483"),strict=True):
            stat = row["settings"][0][name]
            ax.errorbar(stat["signed_njy"]/1000,index+step,xerr=stat["error_njy"]/1000,
                        fmt="o",capsize=3,color=color,label=label if index==0 else None)
    ax.axvline(0,color="#94a3b8",lw=.9)
    ax.set(yticks=range(len(rows)),yticklabels=[r["label"] for r in rows],
           ylim=(len(rows)-.5,-.6),xlabel="Signed 4.5 µm difference (µJy)",title="Separate positions")
    ax.legend(loc="lower right",fontsize=8)
    fig.suptitle("Historical Spitzer 4.5 µm images near JADES 103607")
    return fig


def main():
    scene,mosaic,visits = [json.loads(p.read_text(encoding="utf-8")) for p in (SCENE,MOSAICS,VISITS)]
    target,nearby = (SkyCoord(*scene[k],unit="deg") for k in ("target_icrs_deg","neighbor_icrs_deg"))
    east,north = target.spherical_offsets_to(nearby)
    offset = np.array([-east.arcsec,north.arcsec])
    grid = target.spherical_offsets_by(-XX*u.arcsec,YY*u.arcsec)
    cases = frame_cases(mosaic,visits,grid)
    extra = extra_reference_source(cases[0][1])
    bright = target.spherical_offsets_by(-extra[0]*u.arcsec,extra[1]*u.arcsec)
    rows,views = [],[]
    for label,ref,epoch,dates in cases:
        variants = [measures(ref,epoch,offset,opt) for opt in SETTINGS]
        data,aligned,observed,controls = variants[0]
        injection = recover(ref,epoch,offset,data,observed,controls) if dates is None else None
        rows.append(dict(label=label,dates_utc=dates,settings=[v[0] for v in variants],
                         bright_neighbour_check=bright_neighbour_check(aligned,offset,extra),
                         baseline_injection_trials=injection))
        views.append((epoch,aligned))
        print(label.replace("−","-"),[(k,round(data[k]["signed_njy"]),round(data[k]["error_njy"]))
                     for k in ("jwst_position","nearby_galaxy")],flush=True)
    out = FIGURES/f"{TAG}.png"
    save_figure(figure(rows,views,offset,extra),out)
    write_json(OUT/f"{TAG}.json",dict(
        executed_utc=utcnow(),script_sha256=text_digest(Path(__file__)),
        inputs={p.name:digest(p) for p in (SCENE,MOSAICS,VISITS)},
        target_icrs_deg=scene["target_icrs_deg"],neighbor_icrs_deg=scene["neighbor_icrs_deg"],
        separation_arcsec=float(target.separation(nearby).arcsec),
        bright_irac_peak=dict(west_north_arcsec=extra.tolist(),icrs_deg=[bright.ra.deg,bright.dec.deg],
                              separation_arcsec=float(bright.separation(target).arcsec),
                              identified_in="GOODS-S August 2004 4.5-micron reference"),
        differences=rows,figure=dict(path=out.relative_to(ROOT).as_posix(),sha256=digest(out)),
        scope="Joint signed compact-source amplitudes in historical IRAC ch2 differences. The fits "
              "depend on the matching model and assumed profiles. Shared images and spatially "
              "correlated controls preclude interpreting the variants or comparisons as independent trials.",
    ))


if __name__=="__main__":
    main()
