"""Verify the detector footprint of the 1998 SUSI optical sequence."""

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from download_jades_103607_sofi import PORTAL, cached_fetch, path_slug, tap_url
from download_jades_103607_vlt_nir import SOURCE
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_isaac_epochs import open_raw
from measure_jwst_epoch_candidate import verified_path
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_susi_red_1998"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
FIELD = (53.16, -27.77)
DATE = "1998-10-22"
SCALE = 0.1612
# Raw FIERA mosaics have one 1024-pixel science strip per chip in 2x2 binning.
# The two strips have the same on-sky orientation and an 8-arcsec sky gap.
CHIPS = ((25, (-185, -172)), (1097, (-12, -173)))
MATRIX_SEED = np.array([[SCALE, .001], [-.001, SCALE]])


def download_inputs(cache, center):
    fields = "dp_id,instrument,ra,dec,filter_path,mjd_obs,exposure,prog_id,dp_tech,dp_type,target"
    start = Time(DATE, scale="utc").mjd
    raw_query = (
        f"SELECT TOP 100 {fields} FROM dbo.raw WHERE instrument LIKE 'SUSI%' AND dp_cat='SCIENCE' "
        f"AND dp_tech='IMAGE' AND mjd_obs>={start} AND mjd_obs<{start + 1} "
        "AND target='SUSI_AXAF2' AND filter_path='WB655#825' ORDER BY mjd_obs,dp_id"
    )
    gaia_query = (
        "SELECT TOP 1000 source_id,ra,dec,ref_epoch,pmra,pmdec,phot_g_mean_mag "
        "FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
        f"CIRCLE('ICRS',{center.ra.deg},{center.dec.deg},0.09)) AND phot_g_mean_mag<21 "
        "ORDER BY phot_g_mean_mag"
    )
    gaia_url = GAIA + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                                          QUERY=gaia_query))
    sources = {}
    for key, url, survey, cap in (
        ("eso", tap_url(raw_query), "ESO", 100),
        ("gaia", gaia_url, "ESA Gaia", 1000),
    ):
        p = cache.fetch(url, f"metadata/{TAG}_{key}.csv", survey=survey,
                        version="public TAP", kind="archive_metadata")
        with p.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream))
        if not 0 < len(rows) < cap:
            raise ValueError(f"Empty or truncated {key} response")
        sources[key] = dict(rows=rows, receipt=receipt(p, url))
    frames = sources["eso"]["rows"]
    if len({r["dp_id"] for r in frames}) != len(frames):
        raise ValueError("Duplicate SUSI exposure IDs")
    with ThreadPoolExecutor(max_workers=5) as pool:
        products = cached_fetch(cache, pool, [
            (r["dp_id"], PORTAL + r["dp_id"], f"susi1998/{path_slug(r['dp_id'])}.fits",
             "raw_susi_optical_image")
            for r in frames
        ])
    return sources, products


def sky_positions(center, coord):
    return np.asarray([angle.arcsec for angle in center.spherical_offsets_to(coord)]).T


def astrometric_catalogue(rows, center):
    coords = SkyCoord([float(r["ra"]) for r in rows], [float(r["dec"]) for r in rows], unit="deg")
    elapsed = Time(DATE, scale="utc").jyear - np.array([float(r["ref_epoch"]) for r in rows])
    motion = [np.array([float(r[key] or "0") for r in rows]) * elapsed * u.mas
              for key in ("pmra", "pmdec")]
    return sky_positions(center, coords.spherical_offsets_by(*motion))


def find_peaks(image):
    residual = image - np.median(image, axis=1, keepdims=True)
    feature = gaussian_filter(residual, 2) - gaussian_filter(residual, 8)
    sample = feature[20:-20:6, 20:-20:6]
    scatter = 1.4826 * np.median(abs(sample - np.median(sample)))
    peaks = (feature == maximum_filter(feature, size=17)) & (feature > 8 * scatter)
    peaks[:25], peaks[-25:], peaks[:, :25], peaks[:, -25:] = False, False, False, False
    y, x = np.where(peaks)
    keep = np.argsort(feature[y, x])[::-1][:120]
    return np.column_stack((x[keep], y[keep]))


def fit_astrometry(peaks, sky, expected_translation):
    xy = peaks @ MATRIX_SEED.T
    translations = (sky[:, None, :] - xy[None, :, :]).reshape(-1, 2)
    translations = translations[np.linalg.norm(translations - expected_translation, axis=1) < 22]
    if len(translations) < 5:
        return None
    votes = cKDTree(translations).query_ball_point(translations, 1, return_length=True)
    if max(votes) < 5:
        return None
    matrix = MATRIX_SEED
    shift = translations[np.argmax(votes)]
    tree = cKDTree(sky)
    for tolerance in (1.1, .55, .45):
        distances, match = tree.query(peaks @ matrix.T + shift)
        good = np.flatnonzero(distances < tolerance)
        good = good[np.argsort(distances[good])]
        _, unique = np.unique(match[good], return_index=True)
        good = good[unique]
        if len(good) < 5:
            return None
        design = np.column_stack((peaks[good], np.ones(len(good))))
        if np.linalg.cond(design[:, :2] - design[:, :2].mean(axis=0)) > 4:
            return None
        coef = np.linalg.lstsq(design, sky[match[good]], rcond=None)[0]
        matrix, shift = coef[:2].T, coef[2]
    error = np.linalg.norm(design @ coef - sky[match[good]], axis=1)
    rms = np.sqrt(np.mean(error**2))
    if rms > .25 or not all(abs(np.linalg.svd(matrix, compute_uv=False) - SCALE) < .002):
        return None
    return matrix, shift, match[good], float(rms)


def observe(cache, gzip):
    target = SkyCoord(*json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"], unit="deg")
    center = SkyCoord(*FIELD, unit="deg")
    target_sky = sky_positions(center, target)
    sources, products = download_inputs(cache, center)
    stars = astrometric_catalogue(sources["gaia"]["rows"], center)
    records = []
    for row in sources["eso"]["rows"]:
        product = products[row["dp_id"]]
        with open_raw(verified_path(product), gzip) as f:
            h = f[0].header
            data = np.array(f[0].data, dtype=np.float32)
            if ((h["ARCFILE"], h["INSTRUME"], h["ESO DET WIN1 BINX"], h["ESO DET WIN1 BINY"])
                    != (row["dp_id"] + ".fits", row["instrument"], 2, 2) or data.shape != (2048, 2144)):
                raise ValueError(f"Unexpected legacy SUSI data layout for {row['dp_id']}")
            nominal = sky_positions(center, SkyCoord(h["RA"], h["DEC"], unit="deg"))
            chips = []
            for index, (x_start, expected) in enumerate(CHIPS, 1):
                image = data[:, x_start:x_start + 1024]
                peaks = find_peaks(image)
                solution = fit_astrometry(peaks, stars, nominal + expected)
                chip = dict(chip=index, chip_x_start=x_start, detected_peaks=len(peaks),
                            status="unresolved sky geometry")
                if solution is not None:
                    matrix, shift, matched, rms = solution
                    pos = np.linalg.solve(matrix, target_sky - shift)
                    margins = np.minimum(pos + .5, np.array([1023.5, 2047.5]) - pos)
                    chip.update(status="inside active silicon" if margins.min() > 0 else "outside active silicon",
                                target_chip_xy=pos.tolist(), min_edge_distance_arcsec=float(margins.min() * SCALE),
                                astrometry_rms_arcsec=rms, pix_xy_to_sky_offset_matrix_arcsec=matrix.tolist(),
                                sky_offset_zero_xy_arcsec=shift.tolist(),
                                gaia_source_ids=[sources["gaia"]["rows"][i]["source_id"] for i in matched])
                chips.append(chip)
            records.append(dict(metadata=row, archive=product, chips=chips))
    return dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_source_sha256=text_digest(SOURCE), position_icrs_deg=[target.ra.deg, target.dec.deg],
        tangent_center_icrs_deg=FIELD,
        archive_inputs={key: source["receipt"] for key, source in sources.items()},
        frames=records, target_flux_njy=None,
        scope="Gaia DR3 matches solve local affine geometry in the uncalibrated optical frames. "
        "The target coordinate is projected into active silicon. Exposure times and signed flux limits "
        "require calibration, masking and photometry beyond this geometric audit.",
    )


def plot_coverage(result, gzip):
    solved = [(row, chip) for row in result["frames"] for chip in row["chips"]
              if chip["status"] == "inside active silicon"]
    if not solved:
        return
    row, chip = max(solved, key=lambda pair: pair[1]["min_edge_distance_arcsec"])
    x, y = np.asarray(chip["target_chip_xy"])
    x0, y0 = round(x), round(y)
    start = chip["chip_x_start"]
    with open_raw(verified_path(row["archive"]), gzip) as f:
        pixels = np.array(f[0].data[:, start:start + 1024], dtype=np.float32)
    radius = 70
    cut = pixels[max(0, y0 - radius):y0 + radius + 1, max(0, x0 - radius):x0 + radius + 1]
    extent = np.array([max(0, x0 - radius) - x, min(1024, x0 + radius + 1) - x,
                       max(0, y0 - radius) - y, min(2048, y0 + radius + 1) - y]) - .5
    fig = Figure(figsize=(9.7, 4.1), layout="constrained")
    image_ax, coverage_ax = fig.subplots(1, 2)
    image_ax.imshow(cut, cmap="gray_r", origin="lower", extent=extent * SCALE,
                    clim=np.percentile(cut, [5, 99]))
    image_ax.add_patch(Circle((0, 0), 1.2, fill=False, ec="#ba2768", lw=1.2))
    image_ax.set(xlabel="Offset along CCD columns (arcsec)", ylabel="Offset along CCD rows (arcsec)",
                 title="Observed WB #825 image")
    utc = Time(float(row["metadata"]["mjd_obs"]), format="mjd", scale="utc").isot
    image_ax.text(.02, .03, f"{utc[11:19]} UTC  ·  CCD {chip['chip']}",
                  transform=image_ax.transAxes, fontsize=9,
                  bbox=dict(facecolor="white", edgecolor="none", alpha=.85))
    fitted = [(i, fit) for i, record in enumerate(result["frames"], 1)
              for fit in record["chips"] if fit["chip"] == chip["chip"] and "target_chip_xy" in fit]
    coverage_ax.scatter([i for i, _ in fitted], [fit["min_edge_distance_arcsec"] for _, fit in fitted],
                        color="#267482", s=25)
    coverage_ax.axhline(0, color=".45", linestyle="--", lw=.8)
    coverage_ax.set(xlabel="Exposure in UTC order", ylabel="Signed distance to nearest CCD edge (arcsec)",
                    title=f"Geometric coverage on CCD {chip['chip']}")
    fig.suptitle("JADES 103607 position in the 22 October 1998 NTT/SUSI images")
    save_figure(fig, FIGURES / TAG)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gzip", required=True)
    args = parser.parse_args()
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    result = observe(cache, args.gzip)
    plot_coverage(result, args.gzip)
    write_json(OUT / f"{TAG}.json", result)


if __name__ == "__main__":
    main()
