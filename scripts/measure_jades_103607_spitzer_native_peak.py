"""Rebuild the two February 2006 IRAC visits at the off-target infrared peak."""

import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_spitzer_cbcd import collect_frames, read_frames
from measure_jades_103607_spitzer_epochs import SCALE
from measure_jades_103607_spitzer_neighbor import XX, YY, match_background
from measure_jades_103607_spitzer_two_positions import (
    CENTER,
    VISITS,
    bright_neighbour_check,
)
from measure_jwst_epoch_candidate import verified_path
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_spitzer_native_peak_2006"
PRIOR = OUT/"module_b_001_spitzer_two_positions.json"
HST = OUT/"module_b_001_hst_optical_scene.json"
AORS = ("15562752","15564032")
MIN_EDGE = 11.


def stack(images,subset):
    chosen = np.ma.masked_invalid(images[subset])
    # Retain only pixels with multiple independent detector samples.
    support = chosen.count(axis=0)
    choice = np.ma.median(chosen,axis=0).filled(np.nan)
    return np.where(support>=3,choice,np.nan),support


def omitted_frame_check(epochs,offset,point):
    all_stacks = [stack(images,slice(None))[0] for images in epochs]
    cases = []
    for night,images in enumerate(epochs):
        for i in range(len(images)):
            pair = all_stacks.copy()
            pair[night] = stack(images,np.arange(len(images))!=i)[0]
            residual,_ = match_background(*pair,7.2)
            fit = bright_neighbour_check(residual,offset,point)[0]
            cases.append(dict(visit=AORS[night],omitted_frame_index=i,peak=fit["bright_irac_peak"]))
    return cases


def figure(analyses, panels, bright, counterpart):
    fig = Figure(figsize=(12.2,8),layout="constrained")
    axes = fig.subplots(len(analyses),4)
    half = round(7.2/SCALE)
    index = np.s_[CENTER-half:CENTER+half+1,CENTER-half:CENTER+half+1]
    extent = np.array([-1,1,-1,1])*(half+.5)*SCALE
    for row,data,(early,late,residual) in zip(axes,analyses,panels,strict=True):
        both = np.r_[early[index].ravel(),late[index].ravel()]
        lo,hi = np.nanpercentile(both,(5,99.5))
        amplitude = np.nanpercentile(abs(residual[index]),98)
        for axis,pixels,title in zip(row[:3],(early,late,residual),
                                     ("10 Feb detector stack","11 Feb detector stack",
                                      "11 Feb minus matched 10 Feb"),strict=True):
            same = title.startswith("11 Feb minus")
            axis.imshow(pixels[index],origin="lower",extent=extent,interpolation="nearest",
                        cmap="RdBu_r" if same else "gray",
                        vmin=-amplitude if same else lo,vmax=amplitude if same else hi)
            axis.add_patch(Circle((0,0),.58,fill=False,color="#2dd4bf",lw=1.4))
            axis.add_patch(Circle(bright,.64,fill=False,color="#a78bfa",lw=1.4))
            axis.plot(*counterpart,marker="+",ms=6,color="#fde047")
            axis.set(title=title,xlabel="West offset (arcsec)",ylabel="North offset (arcsec)")
        ax = row[3]
        ax.axvline(0,lw=.85,color="#94a3b8")
        for j,(key,color) in enumerate((("jwst_position","#0f766e"),
                                         ("bright_irac_peak","#7c3aed"))):
            q=data["fits"][0][key]
            ax.errorbar(q["signed_njy"]/1000,j,xerr=q["error_njy"]/1000,
                        fmt="o",capsize=4,color=color)
        ax.set(yticks=[0,1],yticklabels=["JWST position","IRAC peak"],ylim=(1.55,-.55),
               xlabel="Signed difference (µJy)",title=data["subset"])
    fig.suptitle("Spitzer 4.5 µm detector reconstruction near JADES 103607")
    return fig


def main():
    prior,hst,visits = [json.loads(p.read_text(encoding="utf-8")) for p in (PRIOR,HST,VISITS)]
    original,neighbour = (SkyCoord(*prior[k],unit="deg") for k in ("target_icrs_deg","neighbor_icrs_deg"))
    peak = SkyCoord(*prior["bright_irac_peak"]["icrs_deg"],unit="deg")
    hlf = next(row for row in hst["catalogue_sources"] if row["hlf_id"]==90135)
    hlf_coord = SkyCoord(*hlf["gaia_corrected_icrs_deg"],unit="deg")
    for item in visits["queries"]:
        verified_path(item["response"])
    cache = DownloadCache(ROOT,46_000*1024**2)
    grid = original.spherical_offsets_by(-XX*u.arcsec,YY*u.arcsec)
    epochs, inventories = [],[]
    for aor in AORS:
        inventory = collect_frames(peak,visits["queries"],(aor,"2"))
        selected = [r for r in inventory if r["inside"] and r["edge_arcsec"]>=MIN_EDGE
                    and set(r["products"])=={"cbcd","bimsk"}]
        attempts,pixels = read_frames(cache,selected,grid)
        if len(pixels)<10:
            raise ValueError(f"Insufficient calibrated detector frames for AOR {aor}")
        epochs.append(np.array(pixels))
        inventories.append(dict(aor=aor,queried_frames=inventory,selected_attempts=attempts,used=len(pixels)))
    point = np.array(prior["bright_irac_peak"]["west_north_arcsec"])
    east,north = original.spherical_offsets_to(neighbour)
    offset = np.array([-east.arcsec,north.arcsec])
    hlf_east,hlf_north = original.spherical_offsets_to(hlf_coord)
    counterpart = [-hlf_east.arcsec,hlf_north.arcsec]
    results,panels = [],[]
    for label,split in (("All usable frames",slice(None)),("Odd frames",slice(0,None,2)),
                        ("Even frames",slice(1,None,2))):
        (early,es),(late,ls) = [stack(images,split) for images in epochs]
        residual,diagnostics = match_background(early,late,7.2)
        fits = bright_neighbour_check(residual,offset,point)
        at_hlf = bright_neighbour_check(residual,offset,np.array(counterpart))
        xpos,ypos = np.rint(point/SCALE).astype(int)+CENTER
        results.append(dict(
            subset=label,frames_each_visit=[len(images[split]) for images in epochs],
            peak_support_each_visit=[int(es[ypos,xpos]),int(ls[ypos,xpos])],
            matching=diagnostics,fits=fits,alternative_hlf_90135_fits=at_hlf,
        ))
        panels.append((early,late,residual))
        print(label,"peak",fits[0]["bright_irac_peak"],"JWST",fits[0]["jwst_position"],flush=True)
    fp = FIGURES/f"{TAG}.png"
    save_figure(figure(results,panels,point,counterpart),fp)
    omitted = omitted_frame_check(epochs,offset,point)
    print("Peak range after omitting one frame:",
          min(c["peak"]["signed_njy"] for c in omitted),max(c["peak"]["signed_njy"] for c in omitted),
          flush=True)
    write_json(OUT/f"{TAG}.json",dict(
        executed_utc=utcnow(),script_sha256=text_digest(Path(__file__)),
        inputs={p.name:digest(p) for p in (PRIOR,HST,VISITS)},
        jwst_position_icrs_deg=prior["target_icrs_deg"],bright_irac_peak=prior["bright_irac_peak"],
        hlf_90135=dict(position_icrs_deg=hlf["gaia_corrected_icrs_deg"],
                       separation_from_irac_peak_arcsec=float(peak.separation(hlf_coord).arcsec)),
        minimum_edge_arcsec_from_irac_peak=MIN_EDGE,frame_inventories=inventories,comparisons=results,
        omit_one_frame_checks=omitted,
        figure=dict(path=fp.relative_to(ROOT).as_posix(),sha256=digest(fp)),
        scope="Artifact-corrected detector frames underlying the two published PBCD visits. "
              "Odd and even stacks use disjoint frames but share the instrument, dither pattern and "
              "matching method. The optical and IRAC positions are alternatives due to their close separation.",
    ))


if __name__=="__main__":
    main()
