"""Check four mission logs and measure archival NuSTAR counts near JADES 103607."""

import json
from urllib.parse import urlencode
from xml.etree import ElementTree

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from download_jwst_cross_detector import OUT, ROOT
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from scipy.stats import chi2
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

STEM = "module_b_001_nustar_history"
SOURCE = OUT / "module_b_001_native_november_fade.json"
CHANDRA = OUT / "module_b_001_chandra_persistent.json"
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
FTP = "https://heasarc.gsfc.nasa.gov/FTP/nustar/data/obs/00/6/"
MISSIONS = ("numaster", "xrismmastr", "ixmaster", "nicermastr")
WINDOW = ("2026-10-01", "2026-12-16")
APERTURE = 25
BANDS = ((3, 8), (8, 24))


def receipt(path, url):
    return dict(path=path.relative_to(ROOT).as_posix(), url=url, sha256=digest(path))


def tap(cache, label, query):
    url = TAP + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=query))
    path = cache.fetch(url, f"metadata/{STEM}_{label}.vot", survey="NASA HEASARC",
                       version="TAP public archive snapshot", kind="archive_metadata")
    infos = ElementTree.parse(path).findall(".//{*}INFO")
    status = [i.get("value") for i in infos if i.get("name") == "QUERY_STATUS"]
    if status != ["OK"]:
        raise ValueError(f"Unverified or truncated archive query for {label}: {status}")
    table = Table.read(path, format="votable", use_names_over_ids=True)
    return dict(query=query, product=receipt(path, url), rows=json.loads(table.to_pandas().to_json(orient="records")))


def cone(point, radius):
    return (f"CONTAINS(POINT('ICRS',ra,dec),"
            f"CIRCLE('ICRS',{point.ra.deg:.12f},{point.dec.deg:.12f},{radius}))=1")


def inventory(cache, point):
    start, end = Time(list(WINDOW)).mjd
    missions = {}
    for name in MISSIONS:
        region = tap(cache, name + "_field", (
            f"SELECT TOP 100 obsid,time,ra,dec,name FROM {name} WHERE "
            f"time >= {start} AND time < {end} AND {cone(point, .75)} ORDER BY time"
        ))
        latest = tap(cache, name + "_latest", (
            f"SELECT TOP 3 obsid,time,ra,dec,name FROM {name} WHERE time < {end} ORDER BY time DESC"
        ))
        if len(region["rows"]) >= 100 or not latest["rows"]:
            raise ValueError(f"Missing positive control or a truncated field query for {name}")
        missions[name] = dict(target_cone=region, all_sky_latest=latest)
    historical = tap(cache, "numaster_history", (
        "SELECT TOP 100 obsid,time,ra,dec,name,exposure_a,exposure_b,public_date FROM numaster "
        f"WHERE {cone(point, .2)} ORDER BY time"
    ))
    for row in historical["rows"]:
        centre = SkyCoord(row["ra"], row["dec"], unit="deg")
        row["pointing_distance_arcmin"] = float(point.separation(centre).arcmin)
    catalogue = tap(cache, "ecdfs_sources", (
        "SELECT TOP 100 source_number,name,ra,dec,sb_flux,hb_flux,fb_flux FROM nuecdfscat "
        f"WHERE {cone(point, .5)}"
    ))
    for row in catalogue["rows"]:
        row["separation_arcsec"] = float(point.separation(SkyCoord(row["ra"], row["dec"], unit="deg")).arcsec)
    catalogue["rows"].sort(key=lambda r: r["separation_arcsec"])
    return missions, historical, catalogue


def native_events(cache, obsid, mod):
    token = f"nu{obsid}{mod}01_cl.evt.gz"
    url = f"{FTP}{obsid}/event_cl/{token}"
    path = cache.fetch(url, "nustar/" + token, survey="NuSTAR / HEASARC",
                       version="archive cleaned mode 01", kind="observed_event_list")
    with fits.open(path, memmap=False) as hdus:
        events, intervals = hdus["EVENTS"], hdus["GTI"].data
        h = events.header
        if (h["OBS_ID"], h["INSTRUME"], h["TELESCOP"]) != (obsid, "FPM" + mod, "NuSTAR"):
            raise ValueError("NuSTAR event identity disagrees with the archive")
        xcol = events.columns.names.index("X") + 1
        ycol = events.columns.names.index("Y") + 1
        sky_wcs = WCS(h, keysel=["pixel"], colsel=[xcol, ycol])
        x, y = np.asarray(events.data["X"], float), np.asarray(events.data["Y"], float)
        inside = (x >= h[f"TLMIN{xcol}"]) & (x <= h[f"TLMAX{xcol}"])
        inside &= (y >= h[f"TLMIN{ycol}"]) & (y <= h[f"TLMAX{ycol}"])
        pos = sky_wcs.pixel_to_world(x[inside] - 1, y[inside] - 1).icrs
        channels = np.array(events.data["PI"][inside])
        starts, ends = np.array(intervals["START"]), np.array(intervals["STOP"])
        reference = Time(h["MJDREFI"], h["MJDREFF"], format="mjd", scale=h["TIMESYS"].lower())
        times = (reference + np.column_stack((starts, ends)) * u.s).utc.isot.tolist()
        livetime = float(h["LIVETIME"])
        if not 0 < livetime <= np.sum(ends - starts):
            raise ValueError("NuSTAR GTIs and live time are inconsistent")
        info = dict(obsid=obsid, module=mod, product=receipt(path, url), valid_sky_rows=int(inside.sum()),
                    mode01_livetime_s=livetime, mode01_gti_utc=times, first_gti_utc=times[0][0],
                    last_gti_utc=times[-1][1], optical_axis_keyword_degrees=[h["RA_PNT"], h["DEC_PNT"]])
    return pos, channels, info


def control_positions(point, catalogue):
    # The inner ring of controls stays within 1.7 arcmin of the target.
    p = point.directional_offset_by(np.arange(0, 360, 30) * u.deg, 100 * u.arcsec)
    listed = SkyCoord([r["ra"] for r in catalogue], [r["dec"] for r in catalogue], unit="deg")
    if len(listed):
        p = p[np.min(p[:, None].separation(listed).arcsec, axis=1) >= 60]
    if len(p) < 6:
        raise ValueError("Too few local control apertures clear the catalogue sources")
    return p


def counts(pos, channels, point, controls, info):
    distance = point.separation(pos).arcsec
    counts_target, results, maps = distance < APERTURE, {}, {}
    control_masks = controls[:, None].separation(pos).arcsec < APERTURE
    east, north = point.spherical_offsets_to(pos)
    for lo, hi in BANDS:
        band = (channels >= round((lo - 1.6) / .04)) & (channels < round((hi - 1.6) / .04))
        inner = int(np.sum(band & counts_target))
        controls_here = np.sum(control_masks & band, axis=1)
        expected = float(np.median(controls_here))
        error = max(np.sqrt(inner + expected), 1.4826 * np.median(abs(controls_here - expected)))
        key = f"{lo}-{hi}"
        results[key] = dict(aperture_counts=inner, control_counts=controls_here.tolist(),
                            control_median_counts=expected, signed_counts=inner - expected, count_scatter=float(error))
        x, y = east.arcsec[band], north.arcsec[band]
        maps[key] = np.histogram2d(y, x, bins=np.arange(-145, 150, 5))[0]
    # Event occupancy is a coverage diagnostic, not an exposure map or a PSF aperture correction.
    occupancy = np.histogram2d(north.arcsec, east.arcsec, bins=np.arange(-35, 42, 7))[0]
    info["central_7arcsec_cells_with_events"] = int((occupancy > 0).sum())
    info["central_7arcsec_cells_total"] = int(occupancy.size)
    return results, maps


def visit_photometry(products, bands):
    out = {}
    live = sum(p["mode01_livetime_s"] for p in products)
    for band in bands:
        values = [p["bands"][band] for p in products]
        n = sum(a["aperture_counts"] for a in values)
        off = np.sum([a["control_counts"] for a in values], axis=0)
        background = float(np.median(off))
        scatter = float(max(np.sqrt(n + background), 1.4826 * np.median(abs(off - background))))
        out[band] = dict(aperture_counts=n, control_counts=off.tolist(), background_median_counts=background,
                         signed_counts=n - background, aperture_count_scatter=scatter,
                         signed_detected_counts_per_ks=(n - background) * 1000 / live,
                         scatter_detected_counts_per_ks=scatter * 1000 / live,
                         all_events_poisson_cap95_counts=float(chi2.ppf(.95, 2 * (n + 1)) / 2))
    return out


def render(maps, visits, agn_offset):
    fig = Figure(figsize=(11.7, 6.6), layout="constrained")
    axs = fig.subplots(2, 3)
    chronological = sorted(visits, key=lambda item: item["first_gti_utc"])
    for i, band in enumerate(("3-8", "8-24")):
        largest = np.percentile(np.concatenate([maps[(r["obsid"], band)].ravel() for r in visits]), 99)
        for j, r in enumerate(chronological):
            ax = axs[i, j]
            panel = ax.imshow(maps[(r["obsid"], band)], origin="lower", extent=(-145, 145, -145, 145),
                              cmap="magma", vmin=0, vmax=largest)
            ax.add_patch(Circle((0, 0), APERTURE, fill=False, ec="#31d9cf", lw=1.5))
            ax.plot(*agn_offset, marker="x", color="#b6eaff", ms=7, mew=1.4)
            ax.set(xlabel="East offset (arcsec)", ylabel="North offset (arcsec)" if j == 0 else None,
                   title=f"{r['first_gti_utc'][:10]} · {band} keV")
        fig.colorbar(panel, ax=list(axs[i]), shrink=.8, label="Observed counts per 5″ pixel")
    fig.suptitle("NuSTAR FPMA + FPMB · 25″ aperture at JADES 103607 and Chandra AGN 818", fontsize=14)
    save_figure(fig, FIGURES / STEM)


def main():
    point = SkyCoord(*json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"], unit="deg")
    agn = json.loads(CHANDRA.read_text(encoding="utf-8"))["closest_main_catalog_source"]
    sky_agn = SkyCoord(agn["ra_deg"], agn["dec_deg"], unit="deg")
    cache = DownloadCache(ROOT, 64000 * 1024**2)
    missions, historic, catalogue = inventory(cache, point)
    if len(historic["rows"]) >= 100:
        raise ValueError("Truncated historical NuSTAR pointing table")
    very_close = sorted(
        (r for r in historic["rows"] if r["public_date"] is not None and r["public_date"] < Time.now().mjd
         and r["exposure_a"] > 0 and r["exposure_b"] > 0 and r["time"] < Time(WINDOW[0]).mjd),
        key=lambda row: row["pointing_distance_arcmin"],
    )[:3]
    if len(very_close) != 3:
        raise ValueError("Expected three public, paired historical pointings")
    controls = control_positions(point, catalogue["rows"])
    combined, summaries = {}, []
    for item in very_close:
        spectra = []
        obsid = item["obsid"]
        for module in ("A", "B"):
            sky, pi, info = native_events(cache, obsid, module)
            info["bands"], maps = counts(sky, pi, point, controls, info)
            for band, image in maps.items():
                combined[(obsid, band)] = combined.get((obsid, band), 0) + image
            spectra.append(info)
        summary = visit_photometry(spectra, maps)
        summaries.append(dict(obsid=obsid, first_gti_utc=min(r["first_gti_utc"] for r in spectra),
                              bands=summary, modules=spectra))
        print(obsid, summary, flush=True)
    render(combined, summaries, [v.arcsec for v in point.spherical_offsets_to(sky_agn)])
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__), position_source_sha256=text_digest(SOURCE),
        chandra_reference_sha256=text_digest(CHANDRA), chandra_agn=agn, utc_search_window=WINDOW,
        search_radius_deg=.75, missions=missions, historical_log=historic, nustar_source_catalogue=catalogue,
        position_icrs_deg=[point.ra.deg, point.dec.deg], aperture_radius_arcsec=APERTURE,
        control_coordinates_icrs_deg=list(zip(controls.ra.deg.tolist(), controls.dec.deg.tolist(), strict=True)),
        historical_apertures=summaries,
        scope="Time-resolved detected counts in a blended aperture using cleaned archival mode 01 events. "
        "The rate denominator is module livetime. The aperture and controls do not incorporate a target-specific "
        "exposure map, PSF throughput, or energy response. The conservative Poisson cap bounds detected counts "
        "in the aperture and cannot be converted here to a bound on source energy flux.",
    ))


if __name__ == "__main__":
    main()
