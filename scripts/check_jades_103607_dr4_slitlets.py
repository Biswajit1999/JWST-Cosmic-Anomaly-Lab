"""Check the nearest JADES DR4 NIRSpec target and its released slitlets."""

import json
from pathlib import Path
from warnings import catch_warnings, simplefilter

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.fits.verify import VerifyWarning
from astropy.table import Table
from astropy.wcs import WCS
from matplotlib.figure import Figure
from matplotlib.patches import Polygon
from matplotlib.path import Path as PolygonPath

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/jwst_cross_detector"
SOURCE = OUT / "module_b_001_native_november_fade.json"
STEM = "module_b_001_jades_dr4_slitlets"
BASE = "https://jades.herts.ac.uk/DR4/"
CATALOGUE = BASE + "Combined_DR4_external_v1.2.1.fits"
MODES = {
    "clear-prism": "tExp_PRISM",
    "f070lp-g140m": "tExp_G140M",
    "f170lp-g235m": "tExp_G235M",
    "f290lp-g395m": "tExp_G395M",
    "f290lp-g395h": "tExp_G395H",
}


def nearby_rows(path, target):
    with catch_warnings():
        simplefilter("ignore", VerifyWarning)
        table = Table.read(path, hdu="Obs_info")
    good = np.isfinite(table["RA_TARG"]) & np.isfinite(table["Dec_TARG"]) & (table["Field"] == "GS")
    positions = SkyCoord(table["RA_TARG"][good], table["Dec_TARG"][good], unit="deg")
    distances = target.separation(positions).arcsec
    local = distances <= 10
    rows = table[good][local]
    separations = distances[local]
    nearby = []
    for i in np.argsort(separations):
        row = rows[i]
        redshift = float(row["z_Spec"])
        nearby.append(dict(
            catalogue_id=str(row["Unique_ID"]), nirspec_id=int(row["NIRSpec_ID"]),
            nircam_dr5_id=int(row["NIRCam_DR5_ID"]), programme=int(row["PID"]),
            date_utc=str(row["ObsDate"]), z_spec=redshift if np.isfinite(redshift) and redshift > 0 else None,
            z_quality=str(row["z_Spec_flag"]), separation_arcsec=float(separations[i]),
            icrs_deg=[float(row["RA_TARG"]), float(row["Dec_TARG"])],
            exposure_seconds={k: float(row[v]) for k, v in MODES.items() if row[v] > 0},
        ))
    return int(good.sum()), nearby


def slitlets(hdus, target):
    rows = []
    for row in hdus["REGION"].data:
        ra, dec = np.asarray(row["RA"], float), np.asarray(row["DEC"], float)
        if len(ra) != 4 or len(dec) != 4 or not np.isfinite([ra, dec]).all():
            raise ValueError("Unexpected slitlet vertex table")
        offsets = target.spherical_offsets_to(SkyCoord(ra, dec, unit="deg"))
        vertices = np.column_stack([v.arcsec for v in offsets])
        segments = np.roll(vertices, -1, axis=0) - vertices
        nearest = np.clip(-np.sum(vertices * segments, axis=1) / np.sum(segments**2, axis=1), 0, 1)
        edge = np.linalg.norm(vertices + nearest[:, None] * segments, axis=1).min()
        inside = bool(PolygonPath(vertices).contains_point((0, 0)))
        rows.append(dict(component=int(row["COMPONENT"]), ra_deg=ra.tolist(), dec_deg=dec.tolist(),
                         contains_transient=inside, nearest_edge_arcsec=float(edge)))
    if not rows:
        raise ValueError("Empty slitlet table")
    return rows


def nearest_spectra(cache, neighbour, target):
    tier, number = neighbour["catalogue_id"].rsplit("_", 1)
    products = {}
    for mode in neighbour["exposure_seconds"]:
        name = f"hlsp_jades_jwst_nirspec_{tier}-{int(number):08d}_{mode}_v1.0_x1d.fits"
        url = BASE + f"goods-s/spectra/{mode}/{tier}/{name}"
        path = cache.fetch(url, f"independent/{name}", survey="JADES", version="DR4", kind="observed_spectrum")
        with fits.open(path) as hdus:
            header = hdus[0].header
            centre = SkyCoord(header["RA"], header["DEC"], unit="deg")
            checked = centre.separation(SkyCoord(*neighbour["icrs_deg"], unit="deg")).arcsec
            if int(header["TARGET"]) != int(number) or header["HLSPTIER"] != tier or checked > .2:
                raise ValueError(f"{name} does not match the nearest catalogue row")
            regions = slitlets(hdus, target)
            observing_header = {k: header[k] for k in ("PROPOSID", "DATE-BEG", "DATE-END", "XPOSURE")}
        products[mode] = dict(url=url, path=path.relative_to(ROOT).as_posix(), sha256=digest(path),
                              catalogue_header_offset_arcsec=float(checked), fits_header=observing_header,
                              slitlets=regions)
    return products


def plot(records, target, neighbour):
    fig = Figure(figsize=(7.6, 6.0), layout="constrained")
    prism = records["clear-prism"]
    with fits.open(ROOT / prism["path"]) as hdus:
        stamp = hdus["F150W"]
        wcs = WCS(stamp.header).celestial
        img = np.asarray(stamp.data, dtype=float)
    ax = fig.add_subplot(projection=wcs)
    ax.imshow(img, origin="lower", cmap="gray_r", vmin=np.nanpercentile(img, 20), vmax=np.nanpercentile(img, 99.5))
    for row in prism["slitlets"]:
        vertices = wcs.world_to_pixel_values(row["ra_deg"], row["dec_deg"])
        ax.add_patch(Polygon(np.column_stack(vertices), fill=False, edgecolor="#12716b", lw=1.4))
    ax.plot(*wcs.world_to_pixel(target), marker="+", color="#bd1469", mew=2.2, ms=11,
            linestyle="none", label="2026 JWST transient position")
    centre = SkyCoord(*neighbour["icrs_deg"], unit="deg")
    ax.plot(*wcs.world_to_pixel(centre), marker="x", color="#18635f", mew=1.8, ms=9,
            linestyle="none", label="JADES 103483, prism slitlets in teal")
    ax.coords[0].set_axislabel("Right ascension (ICRS)")
    ax.coords[1].set_axislabel("Declination (ICRS)")
    ax.set(title="Observed JWST/NIRCam F150W around JADES 103483",
           xlim=(-.5, img.shape[1]-.5), ylim=(-.5, img.shape[0]-.5))
    ax.legend(loc="upper left", fontsize=9)
    save_figure(fig, ROOT / "figures/jwst_cross_detector" / STEM)


def main():
    target = SkyCoord(*json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"], unit=u.deg)
    cache = DownloadCache(ROOT, 64_000 * 1024**2)
    cat = cache.fetch(CATALOGUE, "jades_dr4.fits", survey="JADES", version="DR4-1.2.1", kind="catalogue")
    total, nearby = nearby_rows(cat, target)
    if not nearby or nearby[0]["nirspec_id"] != 103483:
        raise ValueError("Unexpected nearest JADES DR4 target")
    neighbour = nearby[0]
    cache.session.headers["Range"] = "bytes=0-"
    products = nearest_spectra(cache, neighbour, target)
    plot(products, target, neighbour)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_source_sha256=text_digest(SOURCE),
        transient_icrs_deg=[target.ra.deg, target.dec.deg],
        catalogue=dict(url=CATALOGUE, path=cat.relative_to(ROOT).as_posix(), sha256=digest(cat),
                       goods_s_rows_with_coordinates=total, search_radius_arcsec=10,
                       row_count_within_1_arcsec=sum(row["separation_arcsec"] <= 1 for row in nearby)),
        nearby_rows=nearby, nearest_target_spectra=products,
        scope="Pre-event DR4 catalogue and slitlet geometry for its nearest listed target. "
              "This search provides neither a host redshift nor a flux limit for the transient.",
    ))


if __name__ == "__main__":
    main()
