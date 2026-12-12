"""Measure native WFC3/IR imaging on either side of the February 2011 ACS residual."""

import argparse
import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.constants import c
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from download_jades_103607_hst_g141 import CLOUD
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_isaac_ks import recovered_apertures
from measure_jades_103607_miri_followup import aperture, finite
from measure_jades_103607_vlt_nir import summarize
from measure_jwst_epoch_candidate import pixel_scale
from scipy.ndimage import gaussian_filter, map_coordinates, shift
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_hst_native_ir_2011"
COVERAGE = OUT / "module_b_001_jan2011_hst_coverage.json"
PAM = ("https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/"
       "data-analysis/pixel-area-maps/_documents/ir_wfc3_map.fits")
SCALE = .065
GRID = np.arange(-125, 126)
CENTER = len(GRID)//2
RADII = np.array([.32, .52, .76]) / SCALE
TRIAL_FLUX = (0, 30, 60, 90, 120, 160, 200, 250, 350, 500)
EXPECTED_DATES = ("2011-01-18", "2011-03-06")


def inputs(cache):
    coverage = json.loads(COVERAGE.read_text(encoding="utf-8"))
    rows = [r for r in coverage["covering_native_exposures"]
            if r["instrument_name"] == "WFC3/IR" and 1.e-6 < r["em_min"] < 1.5e-6]
    if len(rows) != 8 or tuple(sorted({r["start_utc"][:10] for r in rows})) != EXPECTED_DATES:
        raise ValueError("The covering WFC3/IR F125W and F160W selection changed")
    ref = cache.fetch(PAM, "instrument/ir_wfc3_map.fits", survey="STScI WFC3",
                      version="WFC3/IR pixel area map", kind="instrument_calibration")
    products = []
    for row in rows:
        name = row["obs_id"]
        url = f"{CLOUD}/{name[:4]}/{name}/{name}_flt.fits"
        path = cache.fetch(url, f"hst_native_ir/{name}_flt.fits", survey="HST MAST",
                           version="Public HST WFC3/IR FLT", kind="observed_native_image")
        products.append((row, path, receipt(path, url)))
        print(f"Cached {name}", flush=True)
    return coverage["position_icrs_deg"], ref, products


def masked_interpolation(image, transform, threshold):
    usable = np.isfinite(image)
    weights = transform(usable.astype(float))
    values = transform(np.where(usable,image,0))
    return np.divide(values,weights,where=weights>=threshold,out=np.full_like(values,np.nan))


def read_frame(row, path, product, target, sky, pam):
    with fits.open(path, memmap=False) as hdus:
        header, sci, dq = hdus[0].header, hdus["SCI", 1], hdus["DQ", 1]
        date = Time(header["EXPSTART"], format="mjd", scale="utc")
        end = Time(header["EXPEND"], format="mjd", scale="utc")
        if (
            header["ROOTNAME"].lower() != row["obs_id"] or header["FILTER"] not in {"F125W","F160W"}
            or header["DETECTOR"] != "IR" or sci.header["BUNIT"] != "ELECTRONS/S"
            or abs((date.mjd-row["t_min"]) * 86400) > 2.0 or abs(header["EXPTIME"]-row["t_exptime"]) > 0.2
        ):
            raise ValueError(f"Unexpected WFC3/IR product {path.name}")
        if (sci.data.shape != (1014,1014) or pam.shape != (1014,1014)
                or (sci.header.get("LTV1",0), sci.header.get("LTV2",0)) != (0,0)):
            raise ValueError("Unexpected WFC3 detector geometry or PAM dimensions")
        frame = WCS(sci.header, fobj=hdus).celestial
        x, y = frame.world_to_pixel(sky)
        tx, ty = map(float, frame.world_to_pixel(target))
        scale = pixel_scale(frame)
        factor = header["PHOTFLAM"] * header["PHOTPLAM"]**2 / c.to_value("Angstrom/s") * 1e32
        good = np.isfinite(sci.data) & (dq.data == 0)
        sky_level = np.median(sci.data[good])
        image = np.where(good, (sci.data-sky_level)*pam, np.nan)
        image = masked_interpolation(
            image, lambda data: map_coordinates(data,[y,x],order=1,cval=0,prefilter=False), .65,
        )
        image *= factor * (SCALE/scale)**2
        pixels = dq.data[round(ty)-2:round(ty)+3,round(tx)-2:round(tx)+3]
        values, counts = np.unique(pixels, return_counts=True)
        info = dict(
            exposure_id=row["obs_id"], filter=header["FILTER"], utc_start=date.isot, utc_end=end.isot,
            exptime_s=header["EXPTIME"], native_target_xy=[tx, ty], native_pixel_scale_arcsec=scale,
            calibration_njy_per_electron_second=factor, pam_at_target=float(pam[round(ty),round(tx)]),
            central_dq_values={str(k):int(v) for k,v in zip(values,counts,strict=True)}, archive=product,
        )
    return info, image


def register(records, frames, radius):
    # Fit offsets outside the transient scene, using sharp structure across the common field.
    offsets = np.arange(-6, 7)/2
    for index, (record, image) in enumerate(zip(records, frames, strict=True)):
        if index == 0:
            record["east_north_shift_arcsec"] = [0.,0.]
            continue
        reference = frames[0]
        trials = []
        for dy in offsets:
            for dx in offsets:
                moved = shift(image, (dy,dx), order=1, cval=np.nan, prefilter=False)
                good = (radius > 1.6) & (radius < 7) & np.isfinite(moved+reference)
                # Exclude blank sky from the alignment estimate.
                peaks = good & (reference > np.nanpercentile(reference[good], 92))
                first = reference[peaks]
                second = moved[peaks]
                rms = np.mean((first - second - np.median(first-second))**2)
                trials.append((float(rms), float(dy), float(dx)))
        minimum, dy, dx = min(trials)
        if max(abs(dy),abs(dx)) == max(offsets):
            raise ValueError(f"WFC3 registration reached its search boundary: {record['exposure_id']}")
        record["east_north_shift_arcsec"] = [dx*SCALE,dy*SCALE]
        record["registration_rms_njy_per_pixel"] = np.sqrt(minimum)
        frames[index] = masked_interpolation(
            image, lambda data: shift(data,(dy,dx),order=1,cval=0,prefilter=False), .65,
        )


def combine(frames):
    finite = np.isfinite(frames)
    counts = finite.sum(axis=0)
    mix = np.divide(np.nansum(frames,axis=0), counts, where=counts>0,
                    out=np.full(frames.shape[1:],np.nan))
    # Mild common smoothing reduces sampling-phase and interpolation differences.
    return masked_interpolation(mix,lambda data: gaussian_filter(data,1),.85)


def measure(band, records, frames, radius):
    register(records, frames, radius)
    stacks = [combine(frames[[r["utc_start"].startswith(day) for r in records]])
              for day in EXPECTED_DATES]
    difference = stacks[1]-stacks[0]
    offset = np.arange(-99,100,18)
    controls = [(CENTER+x,CENTER+y) for x in offset for y in offset if np.hypot(x,y)>24]
    blank = np.array([aperture(difference,*xy,*RADII)[0] for xy in controls])
    summary = summarize(aperture(difference,CENTER,CENTER,*RADII)[0],blank)
    if summary["error_njy"] is None or summary["signed_njy"] is None:
        raise ValueError("Native WFC3/IR comparison has insufficient control coverage")
    good = [xy for xy,t in zip(controls,blank,strict=True) if np.isfinite(t)]
    recovery = {}
    for fwhm in (.22,.28):
        runs = np.array([recovered_apertures(difference,xy,fwhm/SCALE,"gaussian",RADII,TRIAL_FLUX)
                         for xy in good])
        if not np.allclose(runs[:,0],blank[np.isfinite(blank)],atol=1e-7):
            raise ValueError("Null recovery disagrees with measured native image apertures")
        passing = runs >= summary["center_njy"]+5*summary["error_njy"]
        recovery[str(fwhm)] = [dict(njy=val,recovered=int(k),positions=len(good))
                               for val,k in zip(TRIAL_FLUX,passing.sum(axis=0),strict=True)]
    return dict(
        band=band, exposures=records, difference_march_minus_january=summary, recovery=recovery,
        target_stack_fluxes_njy=[finite(aperture(stack,CENTER,CENTER,*RADII)[0]) for stack in stacks],
        same_day_difference_njy=[
            finite(aperture(combine(frames[[i]])-combine(frames[[j]]),CENTER,CENTER,*RADII)[0])
            for i,j in ((1,0),(3,2))
        ],
    ), (*stacks,difference)


def render(results, views):
    fig = Figure(figsize=(10.5,7.2),layout="constrained")
    grid = fig.add_gridspec(3,3,height_ratios=[1,1,.48])
    axes = [[fig.add_subplot(grid[y,x]) for x in range(3)] for y in range(2)]
    half = round(1.9/SCALE)
    cut = (half+.5)*SCALE
    win = np.s_[CENTER-half:CENTER+half+1,CENTER-half:CENTER+half+1]
    for panels,result,images in zip(axes,results,views,strict=True):
        diff = result["difference_march_minus_january"]
        titles = ["18 January", "6 March", f"March − January  {diff['signed_njy']:+.0f} ± {diff['error_njy']:.0f} nJy"]
        for axis,image,title in zip(panels,images,titles,strict=True):
            data = image[win]
            limit = np.nanpercentile(abs(data),98.5)
            axis.imshow(data,origin="lower",extent=[-cut,cut,-cut,cut],cmap="RdBu_r",
                        vmin=-limit,vmax=limit,interpolation="nearest")
            axis.add_patch(Circle((0,0),RADII[0]*SCALE,fill=False,lw=1.3,color="#10b981"))
            axis.set(title=f"{result['band']} · {title}",xlabel="East offset (arcsec)",
                     ylabel="North offset (arcsec)")
    photometry = fig.add_subplot(grid[2,:])
    photometry.axvline(0,color="#94a3b8",lw=1)
    for loc,result in enumerate(results):
        row = result["difference_march_minus_january"]
        photometry.errorbar(row["signed_njy"],loc,xerr=row["error_njy"],
                            fmt="o",color="#0369a1",capsize=4)
    photometry.set(yticks=[0,1],yticklabels=[r["band"] for r in results],
                   ylim=(1.65,-.65),xlabel="6 March minus 18 January aperture flux (nJy)")
    fig.suptitle("Native Hubble WFC3/IR images around the February 2011 ACS residual")
    save_figure(fig, FIGURES/TAG)


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--download-only",action="store_true")
    args = cli.parse_args()
    coords, ref, products = inputs(DownloadCache(ROOT,46_000*1024**2))
    if args.download_only:
        return
    pam = fits.getdata(ref)
    if pam.shape == (1024,1024):
        pam = pam[5:-5,5:-5]
    target = SkyCoord(*coords,unit="deg")
    east,north = np.meshgrid(GRID*SCALE,GRID*SCALE)
    sky = target.spherical_offsets_by(east*u.arcsec,north*u.arcsec)
    rows,frames = zip(*(read_frame(*item,target,sky,pam) for item in products),strict=True)
    outputs,panels = [],[]
    for band in ("F125W","F160W"):
        use = [i for i,row in enumerate(rows) if row["filter"]==band]
        if len(use)!=4:
            raise ValueError("Expected four F125W and four F160W native images")
        output,view = measure(band,[rows[i] for i in use],np.array([frames[i] for i in use]),
                              np.hypot(east,north))
        outputs.append(output)
        panels.append(view)
    render(outputs,panels)
    png = FIGURES/f"{TAG}.png"
    data = dict(
        executed_utc=utcnow(),script_sha256=text_digest(Path(__file__)),target_icrs_deg=coords,
        coverage_input_sha256=digest(COVERAGE),pam=receipt(ref,PAM),band_results=outputs,
        figure=dict(path=png.relative_to(ROOT).as_posix(),sha256=digest(png)),
        scope="Native WFC3/IR pixels from two short visits. Comparison uses 0.32 arcsec aperture, "
              "an image-grid fit, matched local controls and approximate Gaussian injection PSFs. "
              "The dates bracket the ACS residual and leave its exact epoch uncovered in these bands.",
    )
    write_json(OUT/f"{TAG}.json",data)
    for output in outputs:
        print(output["band"],{k:v for k,v in output["difference_march_minus_january"].items()
                              if k!="control_points_njy"},flush=True)


if __name__ == "__main__":
    main()
