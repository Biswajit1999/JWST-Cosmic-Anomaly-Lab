"""Test repeatability of the 2015 MUSE line candidate using public ESO cubes."""

import json

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from audit_jades_103607_optical_host import line_fit
from download_jades_103607_muse_eso import TAG as INPUT
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from measure_jades_103607_muse_cube import (
    CONTROL_OFFSETS_ARCSEC,
    FIT_RADIUS_ARCSEC,
    FOLLOW_UP_TRIAL_Z,
    LINES,
    NEIGHBOR_LINES,
    OI_SKY_A,
    PHOTOMETRIC_Z,
    WIDTHS,
    air,
    ciii_without_airglow,
    extract,
    line_map,
    screen,
    summarize_line,
)
from measure_jades_103607_muse_cube import TAG as RELEASED_CUBE
from measure_jwst_epoch_candidate import verified_path
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import text_digest, utcnow, write_json
from cosmic_anomaly_lab.spectroscopy import pixel_edges
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_muse_eso"
SPATIAL_WIDTH_FACTORS = (.8, 1., 1.2)
NOISE_BIN_A = 100.


def guide_fwhm(header):
    terms = [header.get(f"ESO OCS SGS AG FWHM{axis} MED") for axis in ("X", "Y")]
    return float(np.sqrt(np.prod(terms))) if all(t and t > 0 for t in terms) else None


def psf_model(header, wave, same_as_aip, aip_psf):
    guide = guide_fwhm(header)
    n = int(header.get("ESO QC EXPCOMB FWHM NVALID", 0))
    pairs = [[header.get(f"ESO QC EXPCOMB FWHM{i} {axis}") for axis in ("X", "Y")] for i in range(1, n+1)]
    quality_widths = [float(np.sqrt(x*y)) for x, y in pairs if x and y and x > 0 and y > 0]
    qc = float(np.median(quality_widths)) if quality_widths else None
    if same_as_aip:
        p0 = float(aip_psf["p0"])
        p1 = float(aip_psf["p1"])
        method = "MUSE-Wide DR1 field-26 PSF for the same observations"
    elif qc and (guide is None or .75 <= qc/guide <= 1.50):
        p0, p1 = qc, 0.
        method = "median geometric mean of ESO combined-cube source widths"
    elif guide:
        p0, p1 = guide, 0.
        method = "ESO guide-camera geometric-mean width"
    else:
        raise ValueError("No usable spatial profile calibration in the ESO cube")
    return p0+p1*(wave-7050.), dict(fwhm_at_7050_arcsec=p0, slope_arcsec_per_a=p1, method=method,
                                    guide_arcsec=guide, source_qc_widths_arcsec=quality_widths)


def local_variance_multiplier(wave, controls):
    """Estimate a spectral error scale from locally demeaned observed control fits."""
    data = np.asarray([v[0] for v in controls])
    errors = np.asarray([v[1] for v in controls])
    indices = np.floor((wave-wave[0])/NOISE_BIN_A).astype(int)
    out = np.ones(len(wave))
    for k in np.unique(indices):
        block = indices == k
        local_data, local_error = data[:, block], errors[:, block]
        keep = np.count_nonzero(np.isfinite(local_data), axis=1) >= .7*block.sum()
        if keep.sum() < 6:
            continue
        local_data, local_error = local_data[keep], local_error[keep]
        residual = (local_data-np.nanmedian(local_data, axis=1, keepdims=True))/local_error
        center = np.nanmedian(residual)
        scale = 1.4826*np.nanmedian(abs(residual-center))
        out[block] = max(1., float(scale))
    return out


def cube_coverage(data, variance, positions):
    coverage = []
    for px, py in positions:
        x, y = round(px), round(py)
        if 0 <= x < data.shape[2] and 0 <= y < data.shape[1]:
            finite = np.isfinite(data[:,y,x]) & np.isfinite(variance[:,y,x]) & (variance[:,y,x] > 0)
            coverage.append(int(finite.sum()))
        else:
            coverage.append(0)
    return coverage


def pair_controls(data, var, xy, jump, sigmas, radius):
    fits = [extract(data, var, None, [pos, pos+jump], sigmas, radius)[:2] for pos in xy]
    return [[(f[i], e[i]) for f,e in fits] for i in range(2)]


def narrow_lines(wave, edges, spectra, controls, candidate_z, neighbor_z):
    tested = {}
    for label, z, lines in (
        *((str(z), z, LINES) for z in (*PHOTOMETRIC_Z, FOLLOW_UP_TRIAL_Z, candidate_z)),
        ("neighbor_nirspec", neighbor_z, NEIGHBOR_LINES),
    ):
        tested[label] = dict(z=z, fits={
            name: {
                line: [summarize_line(wave, edges, spec, blanks, rest, z, width) for width in WIDTHS]
                for line, rest in lines.items()
            }
            for name, spec, blanks in zip(("target", "neighbor"), spectra, controls, strict=True)
        })
    return tested


def width_response(data, variance, positions, sigma, radius, wave, z):
    results = []
    center = float(air(np.mean(LINES["C III]"])*(1+z)))
    nearby = abs(wave-center) <= 26.
    local_edges = pixel_edges(wave[nearby])
    for factor in SPATIAL_WIDTH_FACTORS:
        fs, es, _, _ = extract(data[nearby], variance[nearby], None, positions, sigma[nearby]*factor, radius)
        fit = line_fit(wave[nearby], local_edges, fs[0], es[0], LINES["C III]"], z, WIDTHS[0])
        results.append(dict(spatial_fwhm_multiplier=factor, formal_fit=fit))
    return results


def measure(item, sky_positions, controls, aip):
    file = verified_path(item["cutout"])
    id_ = item["metadata"]["dp_id"]
    prior_z = aip["prior_tdose_candidate_z"]
    with fits.open(file) as hdus:
        hdr, science, noise = hdus[0].header, hdus["DATA"], hdus["STAT"]
        spec = science.header
        if (
            hdr["ARCFILE"] != id_+".fits" or spec["CTYPE3"] != "AWAV" or spec["CUNIT3"] != "Angstrom"
            or spec["BUNIT"] != "10**(-20)*erg/s/cm**2/Angstrom"
            or noise.header["BUNIT"] != "(10**(-20)*erg/s/cm**2/Angstrom)**2"
            or science.shape != noise.shape
        ):
            raise ValueError(f"Unexpected ESO cutout FITS identity, axes or flux units for {id_}")
        if not np.isclose(hdr["MJD-OBS"],float(item["metadata"]["t_min"]),atol=1e-7,rtol=0):
            raise ValueError(f"FITS and ESO TAP observing dates disagree for {id_}")
        raw = [card.value.removesuffix(".fits") for card in hdr.cards
               if card.keyword.startswith("PROV") and card.keyword[4:].isdigit()]
        if sorted(raw) != sorted(item["datalink"]["raw_exposure_ids"]):
            raise ValueError(f"FITS and DataLink progenitor records disagree for {id_}")
        same = aip["survey"]["first_raw_exposure_id"] in raw
        frame = WCS(spec).celestial
        scale = float(np.mean(proj_plane_pixel_scales(frame))*3600.)
        positions = [list(map(float, frame.world_to_pixel(p))) for p in sky_positions]
        coverage = cube_coverage(science.data, noise.data, positions)
        record = dict(
            id=id_, date_utc=hdr["DATE-OBS"], field=hdr["OBJECT"],
            programme=hdr["ESO OBS PROG ID"], nominal_exposure_seconds=float(hdr["TEXPTIME"]),
            raw_exposure_ids=raw, shares_2015_aip_observations=same,
            center_valid_planes=coverage, available_spectral_planes=int(spec["NAXIS3"]), pixel_positions=positions,
        )
        if min(coverage) == 0:
            return dict(record, status="no usable target or neighbor center"), None
        wave = spec["CRVAL3"]+(np.arange(spec["NAXIS3"])+1-spec["CRPIX3"])*spec["CD3_3"]
        edges = pixel_edges(wave)
        fwhm, psf = psf_model(hdr, wave, same, aip["survey"]["psf_gaussian_coefficients"])
        sigma = fwhm/(scale*2.354820045)
        radius = FIT_RADIUS_ARCSEC/scale
        signal, se, support, corr = extract(science.data, noise.data, None, positions, sigma, radius)
        valid = np.isfinite(corr)
        if not valid.any():
            return dict(record, status="insufficient joint profile coverage"), None
        xy = np.asarray(frame.world_to_pixel(controls)).T
        delta = np.asarray(positions[1])-positions[0]
        blanks = pair_controls(science.data, noise.data, xy, delta, sigma, radius)
        scales = [local_variance_multiplier(wave, pairs) for pairs in blanks]
        spectra = [(f, e*m) for f,e,m in zip(signal,se,scales,strict=True)]
        controls_scaled = [[(v,e*m) for v,e in pairs] for pairs,m in zip(blanks,scales,strict=True)]
        fixed = narrow_lines(wave, edges, spectra, controls_scaled, prior_z,
                             aip["fixed_lines"]["neighbor_nirspec"]["z"])
        center = float(air(np.mean(LINES["C III]"])*(1+prior_z)))
        image = line_map(wave, science.data, center)
        narrow = (abs(wave-center) <= 24.)
        local = dict(image=image, scale=scale, positions=positions, wave=wave[narrow],
                     flux=spectra[0][0][narrow], error=spectra[0][1][narrow])
        record.update(
            status="measured", psf=psf, fitted_joint_planes=int(valid.sum()),
            minimum_retained_profile_fraction=float(support[valid].min()),
            median_amplitude_correlation=float(np.nanmedian(corr)),
            spectral_noise_multiplier_quantiles=[np.quantile(m,[0.,.5,1.]).tolist() for m in scales],
            fixed_line_fits=fixed, host_redshift_screen=screen(wave,edges,spectra[0]),
            ciii_airglow_masked_fit=ciii_without_airglow(wave,edges,spectra[0],controls_scaled[0],prior_z),
            ciii_spatial_width_sensitivity=width_response(science.data, noise.data, positions, sigma, radius,
                                                         wave, prior_z),
        )
    return record, local


def render(results, images, aip, old_line):
    fig = Figure(figsize=(10.7, 7.5), layout="constrained")
    ax_top0, ax_top1, spec, flux = fig.subplots(2, 2).flat
    plot_rows = [r for r in results if r["status"] == "measured"]
    panels = [plot_rows[0], plot_rows[-1]] if len(plot_rows)>1 else plot_rows
    center = float(np.mean(old_line["components_air_a"]))
    for ax, row, color in zip((ax_top0,ax_top1), panels, ("#1f6c89","#a84949")):
        g = images[row["id"]]
        xy = np.array(g["positions"])
        ny, nx = g["image"].shape
        extent = (np.array([-.5,nx-.5,-.5,ny-.5])-xy[0].repeat(2))*g["scale"]
        hi = np.nanpercentile(abs(g["image"]),90)
        image = ax.imshow(g["image"], extent=extent, origin="lower", cmap="RdBu_r",
                          vmin=-hi,vmax=hi, interpolation="nearest")
        ax.plot(0,0,"+",color="#6f1f4f",ms=7)
        ax.plot(*((xy[1]-xy[0])*g["scale"]),"x",color="#087c6d",ms=7)
        ax.set(xlim=(-5,5),ylim=(-5,5),xlabel="Cube x offset (arcsec)",ylabel="Cube y offset (arcsec)",
               title=f"{row['date_utc'][:10]} · residual near {center:.1f} Å")
        fig.colorbar(image, ax=ax, shrink=.77, label="Residual per spaxel")
        spec.errorbar(g["wave"], g["flux"]*.01, yerr=g["error"]*.01, fmt="o", ms=2.1, lw=.55,
                      color=color,label=row["date_utc"][:10],alpha=.7)
    if len(panels)<2:
        ax_top1.set_visible(False)
    spec.axvline(OI_SKY_A,color="gray",ls=":",lw=.65,label="[O I] airglow")
    for fn in old_line["components_air_a"]:
        spec.axvline(fn, color=".3", alpha=.55, lw=.65)
    spec.axhline(0,color=".55",lw=.65)
    spec.set(xlabel="Air wavelength (Å)",ylabel="Flux density (10⁻¹⁸ erg cm⁻² s⁻¹ Å⁻¹)",
             title="Observed spectra at the JWST position")
    spec.legend(frameon=False,fontsize=7)
    zlabel = str(aip["prior_tdose_candidate_z"])
    comparisons = [(aip["survey"]["first_exposure_utc"][:10]+"\nMUSE-Wide",old_line)]
    comparisons += [(row["date_utc"][:10]+"\nESO",row["fixed_line_fits"][zlabel]["fits"]["target"]["C III]"][0])
                    for row in plot_rows]
    values = [(title, estimate) for title, estimate in comparisons
              if estimate and estimate["adopted_sigma_1e20"] is not None]
    for i, (_, d) in enumerate(values):
        flux.errorbar(i,d["signed_flux_1e20"]*.01,yerr=d["adopted_sigma_1e20"]*.01,
                      fmt="o",capsize=3,color="#246c83" if i<2 else "#a84949")
    flux.axhline(0,color=".55",lw=.65)
    flux.set(xticks=range(len(values)),xticklabels=[label for label,_ in values],
             ylabel="Signed line flux (10⁻¹⁸ erg cm⁻² s⁻¹)",title=f"Fixed C III] fit at z = {zlabel}")
    fig.suptitle("Historical VLT/MUSE exposures at the JADES 103607 transient position",fontsize=13)
    save_figure(fig,FIGURES/TAG)


def main():
    archive_path, old_path = (OUT/f"{name}.json" for name in (INPUT, RELEASED_CUBE))
    archive = json.loads(archive_path.read_text(encoding="utf-8"))
    aip = json.loads(old_path.read_text(encoding="utf-8"))
    if archive["position_icrs_deg"] != aip["target_icrs_deg"]:
        raise ValueError("Archive and released-cube transient coordinates differ")
    sky = [SkyCoord(*aip[k],unit="deg") for k in ("target_icrs_deg","neighbor_icrs_deg")]
    east,north = np.asarray(CONTROL_OFFSETS_ARCSEC).T
    controls = sky[0].spherical_offsets_by(east*u.arcsec,north*u.arcsec)
    rows, images = [], {}
    for product in archive["products"]:
        record, local = measure(product,sky,controls,aip)
        rows.append(record)
        if local is not None:
            images[record["id"]] = local
        print(record["id"],record["date_utc"],record["status"],record["center_valid_planes"],flush=True)
    z = aip["prior_tdose_candidate_z"]
    baseline = aip["fixed_lines"][f"target_at_{z}"]["fits"]["target_joint"]["C III]"][0]
    alternatives = [("AIP MUSE-Wide", baseline)]
    for row in rows:
        if row["status"]=="measured" and row["shares_2015_aip_observations"]:
            alternatives.append((row["id"],row["fixed_line_fits"][str(z)]["fits"]["target"]["C III]"][0]))
    comparisons = []
    for row in rows:
        if row["status"]!="measured" or row["shares_2015_aip_observations"]:
            continue
        line = row["fixed_line_fits"][str(z)]["fits"]["target"]["C III]"][0]
        if line and line["adopted_sigma_1e20"] is not None:
            for ref_id, ref in alternatives:
                if ref and ref["adopted_sigma_1e20"] is not None:
                    error = float(np.hypot(line["adopted_sigma_1e20"],ref["adopted_sigma_1e20"]))
                    delta = line["signed_flux_1e20"]-ref["signed_flux_1e20"]
                    comparisons.append(dict(id=row["id"], reference=ref_id,
                                            delta_1e20=delta, sigma_1e20=error, score=delta/error))
    render(rows,images,aip,baseline)
    write_json(OUT/f"{TAG}.json",dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        extraction_script_sha256=text_digest(ROOT/"scripts/measure_jades_103607_muse_cube.py"),
        inventory_sha256=text_digest(archive_path), aip_measurement_sha256=text_digest(old_path),
        position_icrs_deg=archive["position_icrs_deg"], candidate_redshift=z, cube_measurements=rows,
        ciii_independent_repeat_comparisons=comparisons, control_noise_bin_angstrom=NOISE_BIN_A,
        scope="Positive finite ESO STAT variance and finite science pixels are required. The formal variance "
        "is scaled upward from local control spectra and fixed lines can receive a further control inflation. "
        "The 14 October 2015 reductions of shared raw files count as a single observing block. The line search "
        "uses compact Gaussian spatial profiles and a local continuum and has no global false-alarm calibration.",
    ))


if __name__ == "__main__":
    main()
