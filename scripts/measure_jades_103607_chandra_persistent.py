"""Measure persistent, spectrum-conditional Chandra flux limits at JADES 103607."""

import gzip
import json
import tarfile
from io import BytesIO

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from check_jades_103607_chandra_spitzer_history import CDFS_NAME, SOURCE, centered_image
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from scipy.stats import binom, chi2
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_chandra_persistent"
PRIOR = OUT / "module_b_001_chandra_spitzer_history.json"
BANDS = {"0p5to2": ("SB", .5, 2.), "2to7": ("HB", 2., 7.), "0p5to7": ("FB", .5, 7.)}
RADII = (1., 1.5, 2., 3.)
PRIMARY_RADIUS = "1.5"
GAMMA = 1.4
KEV_ERG = (1*u.keV).to_value(u.erg)
# Bracket the TENIS-to-Gaia shift quoted by Luo et al. and arbitrary shifts of similar size.
OFFSETS = [(0., 0.), (-.154, .290)] + [(.35*np.cos(a), .35*np.sin(a)) for a in np.arange(8)*np.pi/4]


def open_member(bundle, name):
    with bundle.extractfile("./" + name) as member:
        payload = member.read()
    return fits.open(BytesIO(gzip.decompress(payload) if name.endswith(".gz") else payload))


def mean_photon_energy(lo, hi):
    return ((hi**(2-GAMMA)-lo**(2-GAMMA))/(2-GAMMA)
            / ((hi**(1-GAMMA)-lo**(1-GAMMA))/(1-GAMMA)))


def aperture(data, x, y, radius, scale):
    half = int(np.ceil(radius/scale))+1
    ix, iy = round(x), round(y)
    if not (half <= ix < data.shape[1]-half and half <= iy < data.shape[0]-half):
        raise ValueError("Chandra aperture intersects an image edge")
    ys, xs = np.ogrid[iy-half:iy+half+1, ix-half:ix+half+1]
    cutout = data[iy-half:iy+half+1, ix-half:ix+half+1]
    return cutout[np.hypot(xs-x, ys-y)*scale <= radius]


def offset_positions(wcs, sky):
    dx, dy = np.asarray(OFFSETS).T
    return np.column_stack(wcs.world_to_pixel(sky.spherical_offsets_by(dx*u.arcsec, dy*u.arcsec)))


def catalogue(bundle, target):
    with open_member(bundle, "tbl04.fits") as hdus:
        main = hdus[1].data.copy()
    with open_member(bundle, "tbl05.fits") as hdus:
        supplemental = hdus[1].data.copy()
    main_sky = SkyCoord(main["RA"], main["DEC"], unit="deg")
    supp_sky = SkyCoord(supplemental["RA"], supplemental["DEC"], unit="deg")
    all_sky = SkyCoord(np.r_[main_sky.ra.deg, supp_sky.ra.deg], np.r_[main_sky.dec.deg, supp_sky.dec.deg], unit="deg")
    dist = target.separation(main_sky).arcsec
    neighbor = int(np.argmin(dist))
    isolation = main_sky.match_to_catalog_sky(all_sky, nthneighbor=2)[1].arcsec
    # Approximate the local effective off-axis angle from the five closest measured sources.
    theta = float(np.median(main["AXIS_ANGLE"][np.argsort(dist)[:5]]))
    refs = np.flatnonzero((dist < 120) & (abs(main["AXIS_ANGLE"]-theta) < 1.) & (isolation > 8.))
    nearby = dict(id=int(main["ID"][neighbor]), separation_arcsec=float(dist[neighbor]),
                  ra_deg=float(main_sky[neighbor].ra.deg), dec_deg=float(main_sky[neighbor].dec.deg),
                  catalog_type=main["TYPE"][neighbor], catalog_redshift=float(main["ZFINAL"][neighbor]),
                  catalog_supplement_nearest_arcsec=float(np.min(target.separation(supp_sky).arcsec)))
    return main, main_sky, all_sky, refs, theta, nearby


def calibrate(counts, background, main, projected_refs, prefix, radius, scale):
    records = []
    for idx, positions in projected_refs.items():
        row = main[idx]
        net, error = [float(row[prefix+"_"+key]) for key in ("COUNTS", "UE")]
        if net < 100 or error <= 0:
            continue
        samples = []
        for x, y in positions:
            observed = aperture(counts, x, y, radius, scale)
            filled = aperture(background, x, y, radius, scale)
            samples.append(float(observed.sum()-filled.sum()))
        records.append(dict(id=int(row["ID"]), offaxis_arcmin=float(row["AXIS_ANGLE"]),
                            ae_net_counts=net, ae_upper_error_counts=error,
                            centered_enclosed_ratio=samples[0]/net,
                            minimum_shifted_enclosed_ratio=min(samples)/(net+error)))
    if len(records) < 4:
        raise ValueError("Fewer than four bright local aperture references in a Chandra band")
    return records, min(row["minimum_shifted_enclosed_ratio"] for row in records)


def background_scene(counts, background, target, all_sky, neighbor, w, scale):
    pixels, (x, y) = centered_image(counts[0], target, 55)
    bkg, bpos = centered_image(background[0], target, 55)
    if not np.allclose((x, y), bpos, atol=.02, rtol=0):
        raise ValueError("Chandra counts and background grids disagree")
    yy, xx = np.indices(pixels.shape)
    cx, cy = w.world_to_pixel(target)
    local = all_sky[target.separation(all_sky).arcsec < 30]
    sx, sy = w.world_to_pixel(local)
    sources = list(zip(sx-cx+x, sy-cy+y, strict=True))
    # The release background replaces catalogue apertures with sampled local events.
    # Compare its annulus with a catalogue-masked annulus on the original image.
    rad = np.hypot(xx-x, yy-y)*scale
    ann = (rad >= 8) & (rad <= 20)
    clear = ann.copy()
    for i, j in sources:
        clear &= np.hypot(xx-i, yy-j)*scale >= 6
    sep = neighbor.separation(target)
    angle = neighbor.position_angle(target)
    controls = []
    for k in range(1, 12):
        point = neighbor.directional_offset_by(angle+k*30*u.deg, sep)
        if np.min(point.separation(all_sky).arcsec) > 6:
            x_test, y_test = map(float, w.world_to_pixel(point))
            num = int(aperture(counts[0].data, x_test, y_test, 1.5, scale).sum())
            controls.append(dict(azimuth_offset_deg=k*30, raw_counts=num))
    info = dict(annulus_arcsec=[8, 20], catalog_mask_radius_arcsec=6,
                raw_annulus_counts=int(pixels[ann].sum()), raw_annulus_pixels=int(ann.sum()),
                masked_annulus_counts=int(pixels[clear].sum()), masked_annulus_pixels=int(clear.sum()),
                release_annulus_counts=int(bkg[ann].sum()), azimuth_controls_at_neighbor_radius=controls)
    return info, (pixels, x, y, scale, sources)


def band_result(bundle, key, target, main, main_sky, all_sky, refs, nearby):
    prefix, lo, hi = BANDS[key]
    names = [f"CDFS-7Ms-{key}-{suffix}.fits.gz" for suffix in
             ("asca-im-bin1-01", "bin1-bkg-01", "bin1-02.emap")]
    neighbor = SkyCoord(nearby["ra_deg"], nearby["dec_deg"], unit="deg")
    with open_member(bundle, names[0]) as counts, open_member(bundle, names[1]) as background, \
            open_member(bundle, names[2]) as exposure:
        if exposure[0].header["BUNIT"] != "cm**2 s":
            raise ValueError("Chandra exposure map does not have effective-area-time units")
        scale = 3600*abs(counts[0].header["CDELT2"])
        wcs, wcs_bg, wcs_exp = (WCS(product[0].header, fix=False).celestial for product in (counts, background, exposure))
        target_pixels = offset_positions(wcs, target)
        exposure_pixels = offset_positions(wcs_exp, target)
        projected_refs = {idx: offset_positions(wcs, main_sky[idx]) for idx in refs}
        for idx, pixels in projected_refs.items():
            if not np.allclose(pixels, offset_positions(wcs_bg, main_sky[idx]), atol=.02, rtol=0):
                raise ValueError("Chandra counts and background grids disagree at an aperture reference")
        if not np.allclose(target_pixels, exposure_pixels, atol=.02, rtol=0):
            raise ValueError("Chandra counts and exposure grids disagree at the target")
        scene, display = background_scene(counts, background, target, all_sky, neighbor, wcs, scale)
        observed, background_pixels = counts[0].data, background[0].data
        nb, npix = scene["masked_annulus_counts"], scene["masked_annulus_pixels"]
        results = {}
        for radius in RADII:
            reference, fraction = calibrate(observed, background_pixels, main, projected_refs, prefix, radius, scale)
            if not 0 < fraction <= 1:
                raise ValueError("Unusable empirical Chandra aperture fraction")
            variants = []
            for (dx, dy), (x, y), (exp_x, exp_y) in zip(OFFSETS, target_pixels, exposure_pixels, strict=True):
                photons = aperture(observed, x, y, radius, scale)
                eff = float(exposure[0].data[round(exp_y), round(exp_x)])
                num = int(photons.sum())
                if eff <= 0:
                    raise ValueError("No Chandra exposure at candidate position")
                upper = float(chi2.ppf(.95, 2*(num+1))/2)
                raw_bg = float(photons.size*nb/npix)
                variants.append(dict(offset_east_north_arcsec=[dx, dy], aperture_pixels=photons.size,
                                     raw_counts=num, effective_area_time_cm2_s=eff,
                                     release_background_pixels_sum_counts=int(aperture(background_pixels, x, y, radius, scale).sum()),
                                     expected_background_from_masked_annulus=raw_bg, signed_net_counts=num-raw_bg,
                                     binomial_tail=float(binom.sf(num-1, num+nb, photons.size/(npix+photons.size))),
                                     poisson_aperture_count_upper95=upper,
                                     energy_flux_upper95_erg_cm2_s=upper/eff/fraction*mean_photon_energy(lo, hi)*KEV_ERG))
            results[str(radius)] = dict(empirical_fraction_floor=fraction, reference_sources=reference,
                                        astrometry_variants=variants,
                                        maximum_conditional_flux_upper95=max(v["energy_flux_upper95_erg_cm2_s"] for v in variants))
    return dict(archive_members=names, band_kev=[lo, hi], mean_photon_energy_kev=mean_photon_energy(lo, hi),
                background_diagnostics=scene, radii_arcsec=results), display


def render(bands, displays):
    fig = Figure(figsize=(10.4, 6.7), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.2, .9))
    for i, key in enumerate(("0p5to2", "2to7")):
        ax = fig.add_subplot(grid[0, i])
        image, x, y, scale, positions = displays[key]
        n = image.shape[0]
        limits = (np.array([-.5-x, n-.5-x, -.5-y, n-.5-y]))*scale
        ax.imshow(image, origin="lower", extent=limits, vmin=0, vmax=7, cmap="Blues")
        ax.add_patch(Circle((0, 0), 1.5, fill=False, edgecolor="#cb432c", lw=1.4, label="JWST aperture"))
        for j, (sx, sy) in enumerate(positions):
            ax.plot((sx-x)*scale, (sy-y)*scale, marker="+", color="#e48119", ms=8,
                    label="Chandra catalogue" if j == 0 else None)
        ax.set(xlim=(-20, 20), ylim=(-20, 20), title=f"Observed {BANDS[key][1]:g}–{BANDS[key][2]:g} keV counts",
               xlabel="Image offset (arcsec)")
        if i == 0:
            ax.set_ylabel("Image offset (arcsec)")
            ax.legend(loc="upper right", fontsize=8)
    ax = fig.add_subplot(grid[1, :])
    for key, data in bands.items():
        rows = data["radii_arcsec"]
        ax.plot(RADII, [rows[str(r)]["maximum_conditional_flux_upper95"] for r in RADII],
                "o-", label=f"{BANDS[key][1]:g}–{BANDS[key][2]:g} keV")
    ax.set(xticks=RADII, xlabel="Aperture radius (arcsec)", yscale="log",
           ylabel="Conditional 95% energy-flux bound\n(erg cm⁻² s⁻¹)")
    ax.axvline(1.5, ls=":", color=".5", lw=1)
    ax.legend(loc="upper left", ncols=3, fontsize=8)
    fig.suptitle("7 Ms Chandra Deep Field South exposure at JADES 103607")
    save_figure(fig, FIGURES / TAG)


def main():
    prior = json.loads(PRIOR.read_text(encoding="utf-8"))["chandra"]["product"]
    path = ROOT / "data/raw/cross_detector" / CDFS_NAME
    if digest(path) != prior["sha256"]:
        raise ValueError("Chandra release bundle checksum changed")
    source = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    target = SkyCoord(*source, unit="deg")
    bands, displays = {}, {}
    with tarfile.open(path, "r:gz") as bundle:
        main_catalog, main_sky, all_sky, refs, theta, nearby = catalogue(bundle, target)
        for key in BANDS:
            bands[key], displays[key] = band_result(bundle, key, target, main_catalog, main_sky, all_sky, refs, nearby)
    render(bands, displays)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_source_sha256=text_digest(SOURCE),
        bundle=prior, prior_result_sha256=text_digest(PRIOR), position_icrs_deg=source,
        photon_index=GAMMA, primary_aperture_arcsec=float(PRIMARY_RADIUS), proxy_off_axis_arcmin=theta,
        closest_main_catalog_source=nearby, bands=bands,
        scope="Conditional energy-flux caps use the exact Poisson upper bound on all aperture counts, "
              "a Gamma=1.4 mean photon energy and the released spectrum-weighted area-time. Aperture "
              "corrections use the smallest count ratio in nearby detected sources and tested offsets, "
              "with one reported catalog error added to the denominator. The empirical calibration "
              "does not have 95% coverage. The full band shares the soft and hard counts. These historical "
              "coadds measure exposure-weighted persistent emission in 1999–2016.",
    ))


if __name__ == "__main__":
    main()
