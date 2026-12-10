"""Check historical slit and slitless spectra and the deep MUSE exposure map."""

import csv
import json
import re
from urllib.parse import urlencode

import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from check_jades_103607_followup import signed_margin_arcsec
from download_jades_103607_susi_calibration import VIZIER
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_legacy_spectra"
SCENE = OUT / "module_b_001_hst_optical_scene.json"
CLEAR = "https://archive.stsci.edu/hlsps/clear/"
REGIONS = "https://archive.stsci.edu/prepds/3d-hst/images_3dhst/GOODS-S_wfc3.3dhst.reg"
MUSE = "https://amused.univ-lyon1.fr/data/UDF/HUDF/download/EXPMAP-IMAGE_UDF-MOSAIC.fits"
CATALOG_RADIUS = 15
RECORD_LIMIT = 200


def fetch(cache, url, name, survey, version, kind):
    filename = f"metadata/{TAG}_{name}"
    cached = (cache.raw / filename).is_file() and any(
        row["url"] == url and row["path"] == f"data/raw/{filename}" for row in cache.records
    )
    response = None if cached else requests.get(url, timeout=(12, 35))
    path = cache.fetch(url, filename, survey=survey, version=version, kind=kind, response=response)
    print(f"{survey}: {name} ({path.stat().st_size:,} bytes)", flush=True)
    return path, receipt(path, url)


def rank(rows, positions):
    for row in rows:
        point = SkyCoord(*row["position_deg"], unit="deg")
        row["separation_arcsec"] = {key: float(sky.separation(point).arcsec) for key, sky in positions.items()}
    return sorted(rows, key=lambda row: row["separation_arcsec"]["JWST"])


def published_catalogue(cache, label, table, fields, positions):
    target = positions["JWST"]
    args = {
        "-source": table, "-c": f"{target.ra.deg:.9f} {target.dec.deg:.9f}", "-c.rs": CATALOG_RADIUS,
        "-out.max": RECORD_LIMIT, "-sort": "_r", "-oc.form": "d",
        "-out.add": "_RAJ2000,_DEJ2000", "-out": ",".join(fields),
    }
    path, product = fetch(cache, VIZIER + "?" + urlencode(args), f"{label}.tsv",
                          "CDS VizieR", table, "published_spectroscopy_catalogue")
    body = path.read_text(encoding="utf-8-sig")
    lines = [line for line in body.splitlines() if line.strip() and not line.startswith("#")]
    if f"#Name: {table}" not in body or not 3 <= len(lines) < RECORD_LIMIT + 3:
        raise ValueError(f"Unexpected catalogue response for {table}")
    rows = []
    for raw in csv.DictReader([lines[0], *lines[3:]], delimiter="\t"):
        pos = [float(raw[key]) for key in ("_RAJ2000", "_DEJ2000")]
        info = {key: raw[key].strip() or None for key in fields}
        rows.append(dict(position_deg=pos, catalogue_fields=info))
    return dict(
        input=product, radius_arcsec=CATALOG_RADIUS, rows=rank(rows, positions),
        scope="Catalogue positions are used as delivered. A catalogue search gives no local spectral limit.",
    )


def clear_catalogue(cache, positions):
    cat, cat_receipt = fetch(
        cache, CLEAR + "catalogs/gds/spectroscopic_catalog/hlsp_clear_hst_wfc3_gds_multi_v4.1_clear.fits",
        "clear.fits", "MAST CLEAR", "GOODS-S v4.1", "published_spectroscopy_catalogue",
    )
    index, index_receipt = fetch(
        cache, CLEAR + "download_scripts/hlsp_clear_wfc3_multi_g102-g141_v1_1d-download.sh",
        "clear_1d_index.txt", "MAST CLEAR", "v1", "published_spectrum_file_index",
    )
    with fits.open(cat) as hdus:
        data = hdus[1].data
        sky = SkyCoord(data["RA"], data["DEC"], unit="deg")
        usable = positions["JWST"].separation(sky).arcsec <= CATALOG_RADIUS
        rows = [
            dict(id=int(row["ID"]), position_deg=[float(row["RA"]), float(row["DEC"])],
                 nlines=int(row["nlines"]), z_median=float(row["z_50"]) if row["z_50"] >= 0 else None)
            for row in data[usable]
        ]
        total = len(data)
        host_in_catalogue = bool(np.any(data["ID"] == 21067))
    names = re.findall(r"hlsp_clear_hst_wfc3_([a-z0-9]+)-(\d+)_g102-g141_v4_1d\.fits",
                       index.read_text(encoding="utf-8"))
    if not names or total != 2577:
        raise ValueError("Unexpected release inventory for CLEAR")
    matches = [field for field, number in names if int(number) == 21067 and field.startswith(("gs", "ers"))]
    return dict(
        catalogue=cat_receipt, file_index=index_receipt, full_catalogue_rows=total,
        unique_listed_spectra=len(set(names)), radius_arcsec=CATALOG_RADIUS,
        rows=rank(rows, positions), three_d_hst_source_id=21067, id_in_clear_catalogue=host_in_catalogue,
        fields_with_individual_spectrum=sorted(set(matches)),
        scope="CLEAR redshifts can incorporate photometric constraints. Catalogue and file-list exclusions give no flux limits.",
    )


def grism_coverage(cache, positions):
    path, product = fetch(cache, REGIONS, "g141.reg", "MAST 3D-HST", "GOODS-S WFC3", "archive_footprints")
    body = path.read_text(encoding="utf-8")
    polygons = re.findall(r"polygon\(([^)]+)\)[^\n]*\n[^\n]*text=\{(GOODS-SOUTH-[^}]+)\}", body)
    if not body.startswith("fk5") or len(polygons) != 34:
        raise ValueError("Unexpected 3D-HST footprint file")
    rows = []
    for values, name in polygons:
        ra, dec = np.asarray(values.split(","), dtype=float).reshape(-1, 2).T
        corners = SkyCoord(ra, dec, unit="deg", frame="fk5").icrs
        region = "POLYGON " + " ".join(str(v) for p in zip(corners.ra.deg, corners.dec.deg, strict=True) for v in p)
        margins = {key: signed_margin_arcsec(region, point) for key, point in positions.items()}
        rows.append(dict(id=name, vertices_icrs_deg=np.column_stack((corners.ra.deg, corners.dec.deg)).tolist(),
                         geometry={key: dict(contains=hit, signed_edge_margin_arcsec=margin)
                                   for key, (hit, margin) in margins.items()}))
    return dict(
        product=product, rows=sorted(rows, key=lambda row: -row["geometry"]["JWST"]["signed_edge_margin_arcsec"]),
        scope="Direct-image polygons are a search aid. Wavelength-dependent coverage and trace overlap need the grism pixels.",
    )


def muse_coverage(cache, positions):
    path, product = fetch(cache, MUSE, "muse_expmap.fits", "AMUSED", "MUSE HUDF DR2 MOSAIC", "exposure_map")
    with fits.open(path) as hdus:
        exposure = hdus["DATA"].data.copy()
        wcs = WCS(hdus["DATA"].header).celestial
    valid = np.isfinite(exposure) & (exposure > 0)
    if valid.ndim != 2 or not np.any(valid):
        raise ValueError("The MUSE exposure map is empty")
    y, x = np.nonzero(valid)
    exposed_sky = wcs.pixel_to_world(x, y)
    samples = {}
    for key, point in positions.items():
        x0, y0 = (float(v) for v in wcs.world_to_pixel(point))
        ix, iy = int(round(x0)), int(round(y0))
        within = 0 <= ix < exposure.shape[1] and 0 <= iy < exposure.shape[0]
        samples[key] = dict(
            pixel_xy_zero_based=[x0, y0], within_array=within,
            positive_exposure=bool(valid[iy, ix]) if within else False,
            median_exposure_count=float(exposure[iy, ix]) if within and np.isfinite(exposure[iy, ix]) else None,
            nearest_positive_pixel_centre_arcsec=float(np.min(point.separation(exposed_sky).arcsec)),
        )
    return dict(product=product, samples=samples, shape=list(exposure.shape)), exposure, wcs


def render(exposure, wcs, positions, g141):
    fig = Figure(figsize=(11, 5), layout="constrained")
    ax = fig.add_subplot(1, 2, 1, projection=wcs)
    art = ax.imshow(np.ma.masked_where(exposure <= 0, exposure), origin="lower", cmap="viridis")
    x, y = wcs.world_to_pixel(positions["JWST"])
    ax.plot(x, y, "x", color="#a32c6c", markersize=9, label="JWST excess position")
    ax.set(xlim=(min(-10, float(x) - 55), exposure.shape[1] + 10),
           ylim=(-10, exposure.shape[0] + 10), title="MUSE HUDF DR2 · median exposure count")
    ax.set_xlabel("Right ascension (ICRS)")
    ax.set_ylabel("Declination (ICRS)")
    ax.legend(loc="lower right")
    fig.colorbar(art, ax=ax, shrink=.72, pad=.03)

    ax = fig.add_subplot(1, 2, 2)
    j = positions["JWST"]
    for row in g141["rows"][:5]:
        v = SkyCoord(row["vertices_icrs_deg"], unit="deg")
        east, north = (value.arcsec for value in j.spherical_offsets_to(v))
        hit = row["geometry"]["JWST"]["contains"]
        color = "#206b76" if hit else "#747a91"
        ax.plot(np.r_[east, east[0]], np.r_[north, north[0]], color=color)
        ax.text(np.mean(east), np.mean(north), row["id"].split("-")[2], color=color, ha="center")
    ax.plot(0, 0, "x", color="#a32c6c", markersize=9)
    ax.set(xlabel="East of JWST position (arcsec)", ylabel="North of JWST position (arcsec)",
           title="Nearest 3D-HST WFC3 field footprints", aspect="equal")
    save_figure(fig, FIGURES / TAG)


def main():
    scene = json.loads(SCENE.read_text(encoding="utf-8"))
    positions = {"JWST": SkyCoord(*scene["position_icrs_deg"], unit="deg")}
    positions.update({
        f"HLF {row['hlf_id']}": SkyCoord(*row["gaia_corrected_icrs_deg"], unit="deg")
        for row in scene["catalogue_sources"] if row["hlf_id"] in (90752, 90713)
    })
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    clear = clear_catalogue(cache, positions)
    g141 = grism_coverage(cache, positions)
    muse, exposure, wcs = muse_coverage(cache, positions)
    morris = published_catalogue(cache, "morris", "J/AJ/149/178/table1",
                                 ("Galaxy", "Hmag", "zgr", "q_zgr", "zsp", "Line"), positions)
    balestra = published_catalogue(cache, "balestra", "J/A+A/512/A12/catalogM",
                                   ("GOODS", "z", "q_z", "Res", "Ver"), positions)
    write_json(
        OUT / f"{TAG}.json",
        dict(executed_utc=utcnow(), script_sha256=text_digest(__file__), scene_sha256=text_digest(SCENE),
             positions_icrs_deg={key: [point.ra.deg, point.dec.deg] for key, point in positions.items()},
             clear=clear, goodss_g141_geometry=g141, muse_hudf_dr2=muse,
             morris_2015=morris, balestra_2010=balestra),
    )
    render(exposure, wcs, positions, g141)


if __name__ == "__main__":
    main()
