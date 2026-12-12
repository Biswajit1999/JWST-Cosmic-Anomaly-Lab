"""Fit two historical Chandra positions with observed local point-spread functions."""

import json
import tarfile
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_chandra_persistent import BANDS, catalogue, open_member
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import brentq, minimize
from scipy.special import xlogy
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_chandra_source_blend"
CHANDRA = OUT / "module_b_001_chandra_persistent.json"
POSITIONS = OUT / "module_b_001_muse_cube.json"
TEMPLATE_RADIUS = 4.5
FIT_RADII = (5.0, 6.5)
OFFSETS = ((0.,0.),(-.154,.290),(.25,0.),(-.25,0.),(0.,.25),(0.,-.25))
INJECTION_COUNTS = (0,8,16,24,32,48)
TRIALS_PER_SITE = 16
RECOVERY_DEVIANCE = 9.


def grid(center, scale, radius):
    x, y = np.rint(center).astype(int)
    edge = int(np.ceil(radius/scale))+4
    yy, xx = np.mgrid[y-edge:y+edge+1,x-edge:x+edge+1]
    return xx, yy


def reference_stamp(image, wcs, scale, source, neighbors):
    """Use source photons and a catalogue-masked local background annulus."""
    xy = np.array(wcs.world_to_pixel(source))
    xx, yy = grid(xy,scale,9)
    distance = np.hypot(xx-xy[0],yy-xy[1])*scale
    usable = (distance>=6) & (distance<=9)
    for neighbor in neighbors[(neighbors.separation(source).arcsec>0.1)
                              & (neighbors.separation(source).arcsec<15)]:
        a,b = wcs.world_to_pixel(neighbor)
        usable &= np.hypot(xx-a,yy-b)*scale>4.5
    if usable.sum()<120:
        raise ValueError("Insufficient unmasked Chandra PSF reference sky")
    pixels = image[yy,xx].astype(float)
    rest = gaussian_filter(pixels-np.mean(pixels[usable]),.4)
    return dict(data=np.maximum(rest,0),xy=xy-np.array([xx.min(),yy.min()]),
                background_per_pixel=float(np.mean(pixels[usable])),
                raw_4p5arcsec_counts=int(pixels[distance<=TEMPLATE_RADIUS].sum()))


def template(reference, xx, yy, x, y, scale):
    px,py = reference["xy"]
    dx,dy = xx-x,yy-y
    sampled = map_coordinates(reference["data"],[py+dy,px+dx],order=1,prefilter=False)
    sampled[np.hypot(dx,dy)*scale>TEMPLATE_RADIUS] = 0
    if sampled.sum()<=0:
        raise ValueError("Nonpositive empirical PSF normalization")
    return sampled / sampled.sum()


class SceneFit:
    """Two nonnegative compact components with a positive Poisson background."""

    def __init__(self, xx, yy, radius, x, y, scale, refs, primary, neighbor, plane):
        use = np.hypot(xx-x,yy-y)*scale<=radius
        self.xx,self.yy = xx[use],yy[use]
        coords = [(self.xx-x)*scale/radius,(self.yy-y)*scale/radius]
        self.background = np.column_stack([np.ones(use.sum()),*coords] if plane else [np.ones(use.sum())])
        profiles = []
        for point in (primary,neighbor):
            shares = [template(ref,xx,yy,*point,scale)[use] for ref in refs]
            profiles.append(np.mean(shares,axis=0))
        self.profiles = np.column_stack(profiles)
        self.template_cosine = float(
            np.dot(*self.profiles.T) / np.prod(np.linalg.norm(self.profiles,axis=0))
        )

    def fit(self, observed, fixed=None):
        fixed = fixed or {}
        bg_columns = self.background.shape[1]
        free = [i for i in range(2) if i not in fixed]
        constant = sum((value*self.profiles[:,i] for i,value in fixed.items()),
                       np.zeros_like(observed,dtype=float))
        src = self.profiles[:,free]
        design = self.background

        def loss(x):
            bg = np.exp(design @ x[:bg_columns])
            mean = bg + src @ x[bg_columns:] + constant
            score = 1 - observed/mean
            derivative = np.r_[design.T @ (score*bg),src.T @ score]
            return float(np.sum(mean-xlogy(observed,mean))),derivative

        initial = np.r_[np.log(max(.01,observed.mean())),np.zeros(bg_columns-1),np.ones(len(free))]
        bounds = [(-10.,6.)]+[(-1.5,1.5)]*(bg_columns-1)+[(0.,None)]*len(free)
        result = minimize(loss,initial,method="L-BFGS-B",jac=True,bounds=bounds,
                          options={"ftol":1.e-11,"gtol":1.e-6})
        if not result.success:
            raise ValueError(f"Poisson fit failed: {result.message}")
        counts = dict(fixed)
        counts.update(zip(free,result.x[bg_columns:],strict=True))
        total = np.array([counts[0],counts[1]])
        background = np.exp(design @ result.x[:bg_columns])
        return float(result.fun),total,background

    def result(self,image,profile=True):
        data = image[self.yy,self.xx]
        cost, counts, background = self.fit(data)
        null = self.fit(data,{0:0.,1:0.})[0]
        change = []
        upper = []
        for i in range(2):
            cost0 = self.fit(data,{i:0.})[0]
            change.append(max(0.,2*(cost0-cost)))
            if profile:
                def curve(value):
                    return 2*(self.fit(data,{i:value})[0]-cost)-2.706
                upper.append(brentq(curve,counts[i],counts[i]+12*np.sqrt(data.sum()+1)+50))
        return dict(
            total_image_counts=int(data.sum()),fit_pixels=len(data), fitted_background_counts=float(background.sum()),
            point_source_counts_in_template=counts.tolist(),two_source_deviance_improvement=max(0.,2*(null-cost)),
            conditional_deviance_improvement=change,conditional_profile_caps_counts=upper,
            template_cosine=self.template_cosine,profile_encircled_in_fit=self.profiles.sum(axis=0).tolist(),
        ),background


def fit_scene(image,wcs,scale,refs,target,nearby,offset,radius,plane):
    a,b = [p.spherical_offsets_by(offset[0]*u.arcsec,offset[1]*u.arcsec)
           for p in (target,nearby)]
    x,y = wcs.world_to_pixel(target)
    xx,yy = grid((x,y),scale,radius)
    model = SceneFit(xx,yy,radius,x,y,scale,refs,
                     wcs.world_to_pixel(a),wcs.world_to_pixel(b),plane)
    return model


def ring_checks(image,wcs,scale,refs,target,nearby,all_sky,agn,inject):
    separation = agn.separation(target)
    direction = agn.position_angle(target)
    dx,dy = target.spherical_offsets_to(nearby)
    output = []
    recovery = []
    for angle in range(30,360,30):
        blank = agn.directional_offset_by(direction+angle*u.deg,separation)
        second = blank.spherical_offsets_by(dx,dy)
        if np.min(blank.separation(all_sky).arcsec)<=7.2 or np.min(second.separation(all_sky).arcsec)<=5.0:
            continue
        model = fit_scene(image,wcs,scale,refs,blank,second,(0.,0.),FIT_RADII[0],True)
        measured,_ = model.result(image,profile=False)
        output.append(dict(azimuth_offset_deg=angle,icrs_deg=[blank.ra.deg,blank.dec.deg],
                           **measured))
        if inject:
            recovery.append((angle,model))
    return output, recovery


def recovery_trials(image, controls):
    if len(controls)<6:
        raise ValueError("Too few local Chandra control scenes for recovery")
    rng = np.random.default_rng(103607)
    output = []
    for i, label in enumerate(("jwst","nearby_galaxy")):
        for strength in INJECTION_COUNTS:
            per_site = []
            for angle, model in controls:
                observed = image[model.yy,model.xx]
                added = rng.poisson(strength*model.profiles[:,i],
                                    size=(TRIALS_PER_SITE,len(observed)))
                right, wrong = 0,0
                for delta in added:
                    trial = observed+delta
                    combined = model.fit(trial)[0]
                    scores = [2*(model.fit(trial,{j:0.})[0]-combined) for j in range(2)]
                    if max(scores)>=RECOVERY_DEVIANCE:
                        winner = int(np.argmax(scores))
                        right += winner==i
                        wrong += winner!=i
                per_site.append(dict(azimuth_offset_deg=angle,correct_position=right,
                                     other_position=wrong,trials=len(added)))
            output.append(dict(
                injected_position=label,expected_counts_within_psf_template=strength,
                correct_position=sum(r["correct_position"] for r in per_site),
                other_position=sum(r["other_position"] for r in per_site),
                trials=sum(r["trials"] for r in per_site),per_site=per_site,
            ))
    return dict(deviance_threshold=RECOVERY_DEVIANCE,simulated_injections=output)


def run_band(bundle,band,target,nearby,main,sky,all_sky,refs,agn):
    prefix,lo,hi = BANDS[band]
    image_name = f"CDFS-7Ms-{band}-asca-im-bin1-01.fits.gz"
    with open_member(bundle,image_name) as hdus:
        image = hdus[0].data.copy()
        wcs = WCS(hdus[0].header,fix=False).celestial
        scale = 3600*abs(hdus[0].header["CDELT2"])
    ids = [idx for idx in refs if float(main[idx][prefix+"_COUNTS"])>=100]
    ids = sorted(ids,key=lambda i:target.separation(sky[i]).arcsec)
    stamps = {int(main[idx]["ID"]):reference_stamp(image,wcs,scale,sky[idx],all_sky) for idx in ids}
    keys = list(stamps)
    if len(keys)<4 or keys[0]!=818:
        raise ValueError("Unexpected sample of bright local Chandra references")
    local_psfs = [stamps[i] for i in keys[:4]]
    baseline = fit_scene(image,wcs,scale,local_psfs,target,nearby,(0.,0.),FIT_RADII[0],True)
    primary,background = baseline.result(image)
    cases = []
    tests = [(keys[:4],pos,FIT_RADII[0],True) for pos in OFFSETS]
    tests += [(keys[:4],(0.,0.),FIT_RADII[1],True),(keys[:4],(0.,0.),FIT_RADII[0],False)]
    tests += [([key],(0.,0.),FIT_RADII[0],True) for key in keys]
    for ref_ids,pos,radius,plane in tests:
        model = fit_scene(image,wcs,scale,[stamps[i] for i in ref_ids],target,nearby,pos,radius,plane)
        data,_ = model.result(image)
        cases.append(dict(reference_ids=ref_ids,offset_east_north_arcsec=pos,radius_arcsec=radius,
                          background_spatial_plane=plane,**data))
    controls, injection_sites = ring_checks(
        image,wcs,scale,local_psfs,target,nearby,all_sky,agn,band=="0p5to7",
    )
    x,y = wcs.world_to_pixel(target)
    xx,yy = grid((x,y),scale,5.2)
    bg = np.full(xx.shape,np.nan)
    bg[baseline.yy-yy.min(),baseline.xx-xx.min()] = background
    nx,ny = wcs.world_to_pixel(nearby)
    extent = np.array([xx.min()-x-.5,xx.max()-x+.5,yy.min()-y-.5,yy.max()-y+.5])*scale
    return dict(
        band=band,energy_kev=[lo,hi],science_member=image_name,pixel_arcsec=scale,
        psf_references=[dict(id=k,raw_counts=stamps[k]["raw_4p5arcsec_counts"],
                             sky_per_pixel=stamps[k]["background_per_pixel"]) for k in keys],
        primary=primary,variants=cases,agn_matched_radius_controls=controls,
        recovery=recovery_trials(image,injection_sites) if injection_sites else None,
    ),(image[yy,xx],bg,extent,((nx-x)*scale,(ny-y)*scale))


def figure(results,panels):
    fig = Figure(figsize=(10.8,9),layout="constrained")
    axes = fig.subplots(len(results),3)
    for axs,item,(counts,bg,extent,two) in zip(axes,results,panels,strict=True):
        for ax,data,label,cmap in zip(axs[:2],(counts,counts-bg),
                                     ("Observed counts","Counts minus fitted background"),("magma","RdBu_r"),strict=True):
            cap = max(1,float(np.nanpercentile(abs(data),97)))
            ax.imshow(data,origin="lower",extent=extent,cmap=cmap,
                      vmin=0 if cmap=="magma" else -cap,vmax=cap,interpolation="nearest")
            ax.add_patch(Circle((0,0),.5,fill=False,color="#2dd4bf",lw=1.25))
            ax.add_patch(Circle(two,.5,fill=False,color="#fbbf24",lw=1.25))
            ax.set(title=label,xlabel="Image x offset (arcsec)",ylabel="Image y offset (arcsec)",
                   xlim=(-5.2,5.2),ylim=(-5.2,5.2))
        stats = item["primary"]
        labels = ["JWST position","JADES 103483"]
        for y,color,value,cap in zip([0,1],("#0f766e","#a16207"),
                                     stats["point_source_counts_in_template"],
                                     stats["conditional_profile_caps_counts"],strict=True):
            axs[2].plot([value,cap],[y,y],color=color,lw=1.7)
            axs[2].plot(value,y,"o",color=color)
            axs[2].plot(cap,y,">",color=color)
        lo,hi = item["energy_kev"]
        axs[2].set(title=f"{lo:g}–{hi:g} keV",yticks=[0,1],yticklabels=labels,ylim=(1.6,-.6),
                   xlabel="Fitted counts and profile-likelihood caps",xlim=(0,None))
    fig.suptitle("Historical 7 Ms Chandra scene around JADES 103607")
    return fig


def main():
    old = json.loads(CHANDRA.read_text(encoding="utf-8"))
    anchors = json.loads(POSITIONS.read_text(encoding="utf-8"))
    target,nearby = (SkyCoord(*anchors[key],unit="deg") for key in
                     ("target_icrs_deg","neighbor_icrs_deg"))
    path = verified_path(old["bundle"])
    results,panels = [],[]
    with tarfile.open(path,"r:gz") as bundle:
        main,sky,all_sky,refs,_,agn_row = catalogue(bundle,target)
        agn = SkyCoord(agn_row["ra_deg"],agn_row["dec_deg"],unit="deg")
        for band in ("0p5to2","2to7","0p5to7"):
            result,panel = run_band(bundle,band,target,nearby,main,sky,all_sky,refs,agn)
            results.append(result)
            panels.append(panel)
            print(band,result["primary"],flush=True)
    out = FIGURES/f"{TAG}.png"
    save_figure(figure(results,panels),out)
    write_json(OUT/f"{TAG}.json",dict(
        executed_utc=utcnow(),script_sha256=text_digest(Path(__file__)),
        inputs={p.name:digest(p) for p in (CHANDRA,POSITIONS)},
        archive=old["bundle"],target_icrs_deg=anchors["target_icrs_deg"],
        neighbor_icrs_deg=anchors["neighbor_icrs_deg"],agn_catalogue=agn_row,
        template_radius_arcsec=TEMPLATE_RADIUS,results=results,
        figure=dict(path=out.relative_to(ROOT).as_posix(),sha256=digest(out)),
        scope="Two fixed positions on deep historical mosaics. PSFs are empirical proxies from nearby "
              "catalogue sources. Caps use delta Poisson deviance 2.706 conditional on the proxy and "
              "background model. The full band reuses soft and hard photons. Azimuth controls share "
              "image pixels and are diagnostic rather than independent trials.",
    ))


if __name__=="__main__":
    main()
