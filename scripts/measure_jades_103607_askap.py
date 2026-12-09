"""Measure historical ASKAP images and verify public 2026 product access."""

import json
from collections import Counter
from itertools import combinations
from urllib.parse import urlencode, urlsplit
from xml.etree import ElementTree

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from bs4 import BeautifulSoup
from check_jades_103607_askap_initial import assess
from download_jades_103607_vla import CADC
from download_jades_103607_vlt_nir import SOURCE, STORAGE_MIB
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_alma import CONTEXT, sample
from measure_jades_103607_vla import measure, verified
from requests import RequestException
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_askap"
CASDA = "https://casda.csiro.au/casda_vo_tools"
PORTAL = "https://apps.datacentral.org.au/askap-rubin-ddf/"
WINDOW = ("2026-10-01", "2026-12-01")
JWST_WINDOWS = OUT / "module_b_001_maxi_2026.json"


def get(cache, url, filename, survey, kind):
    path = cache.fetch(
        url, filename, survey=survey, version="public archive query", kind=kind,
    )
    return path, receipt(path, url)


def read_listing(path, maximum):
    root = ElementTree.parse(path).getroot()
    status = [i.get("value") for i in root.findall(".//{*}INFO") if i.get("name") == "QUERY_STATUS"]
    table = Table.read(path, format="votable", use_names_over_ids=True)
    if status != ["OK"] or len(table) >= maximum:
        raise ValueError(f"Incomplete ASKAP coverage inventory in {path.name}: {status}")
    return table


def historical(cache, target, neighbor, radio_catalogue):
    coordinates = f"{target.ra.deg:.9f} {target.dec.deg:.9f}"
    url = f"{CADC}/sia/v2query?" + urlencode(dict(POS=f"CIRCLE {coordinates} 0.04",
                                                  COLLECTION="RACS", MAXREC=100))
    path, listing = get(cache, url, f"metadata/{TAG}_racs.vot", "CADC / RACS", "footprint_listing")
    inventory = read_listing(path, 100)
    measured = []
    for row in sorted(inventory, key=lambda row: row["obs_id"]):
        name = str(row["obs_id"])
        identifier = f"casda:RACS/{name}.fits"
        url = f"{CADC}/caom2ops/sync?" + urlencode(dict(ID=identifier, CIRCLE=f"{coordinates} 0.11"))
        _, science = get(cache, url, f"cross_detector/askap/{name}.fits",
                         "CADC / RACS", "observed_stokes_i_cutout")
        header = fits.getheader(verified(science))
        if header.get("TELESCOP") != "ASKAP":
            raise ValueError(f"Unexpected RACS telescope for {name}")
        result, image = measure(science, target, neighbor, radio_catalogue, name, 320, 105)
        result.update(
            archive_mjd_range=[None if str(row[k]) == "--" else float(row[k]) for k in ("t_min", "t_max")],
            fits_creation_date=header.get("DATE"), footprint=str(row["s_region"]),
        )
        measured.append((result, image))
        print(f"CADC {name} measured", flush=True)
    if not measured:
        raise ValueError("No measured public RACS cutout")
    return listing, measured


def product_access(cache, product_id):
    url = f"{CASDA}/datalink/links?" + urlencode(dict(ID=product_id))
    path, datalink = get(cache, url, f"metadata/{TAG}_{product_id}.vot", "CSIRO CASDA", "public_datalink")
    links = Table.read(path, format="votable", use_names_over_ids=True)
    matches = [r for r in links if str(r["description"]) == "Authenticated Data Link"]
    if len(matches) != 1:
        raise ValueError(f"Unexpected public DataLink for {product_id}")
    protected = str(matches[0]["access_url"])
    if urlsplit(protected).hostname != "data.csiro.au":
        raise ValueError(f"Unexpected CASDA authentication host for {product_id}")
    try:
        with cache.session.get(protected, timeout=(15, 30), stream=True) as response:
            status = response.status_code
    except RequestException as error:
        return dict(public_datalink=datalink, authenticated_datalink=protected,
                    anonymous_http_status=None, access_error=type(error).__name__)
    return dict(public_datalink=datalink, authenticated_datalink=protected, anonymous_http_status=status)


def recent(cache, target):
    start, end = Time(WINDOW, scale="utc").mjd
    params = dict(POS=f"CIRCLE {target.ra.deg} {target.dec.deg} 0.0003",
                  TIME=f"{start} {end}", MAXREC=500)
    url = f"{CASDA}/sia2/query?" + urlencode(params)
    path, listing = get(cache, url, f"metadata/{TAG}_event.vot", "CSIRO CASDA", "footprint_listing")
    table = read_listing(path, 500)
    observation_windows = json.loads(JWST_WINDOWS.read_text(encoding="utf-8"))["windows"]
    oct_end = max(row["stop_mjd"] for row in observation_windows["October"]["jwst_integrations"])
    nov_start = min(row["start_mjd"] for row in observation_windows["November"]["jwst_integrations"])
    science = [
        r for r in table if str(r["pol_states"]) == "/I/" and
        str(r["dataproduct_subtype"]) == "cont.restored.t0" and
        str(r["filename"]).endswith(".restored.conv.fits") and int(r["calib_level"]) >= 2
    ]
    images = []
    for row in sorted(science, key=lambda row: (row["t_min"], row["obs_publisher_did"])):
        id_ = str(row["obs_publisher_did"])
        footprint = str(row["s_region"]).split()
        if footprint[:2] != ["POLYGON", "ICRS"]:
            raise ValueError(f"Unexpected CASDA footprint for {id_}")
        coordinates = [float(v) for v in footprint[2:]]
        corners = SkyCoord(coordinates[::2], coordinates[1::2], unit="deg")
        east, north = target.spherical_offsets_to(corners)
        x, y = east.deg, north.deg
        # All convex polygon edges must have the target on the same side.
        cross = [x[i - 1] * y[i] - y[i - 1] * x[i] for i in range(len(x))]
        if not (all(v >= 0 for v in cross) or all(v <= 0 for v in cross)):
            continue
        finish = Time([float(row["t_min"]), float(row["t_max"])], format="mjd", scale="utc")
        frequency = (float(row["em_min"]) * u.m).to_value(u.MHz, equivalencies=u.spectral())
        images.append(dict(
            product_id=id_, observation_id=str(row["obs_id"]), survey=str(row["obs_collection"]),
            filename=str(row["filename"]), archive_utc_range=finish.isot.tolist(),
            published_release=str(row["obs_release_date"]), nominal_resolution_arcsec=float(row["s_resolution"]),
            archive_reference_frequency_mhz=frequency, footprint=str(row["s_region"]),
            days_after_last_october_jwst_integration=float(finish[0].mjd - oct_end),
            days_before_first_november_jwst_integration=float(nov_start - finish[1].mjd),
            pixel_value=None, point_source_limit_ujy=None, access=product_access(cache, id_),
        ))
        print(f"CASDA {id_} DataLink checked", flush=True)
    if not images:
        raise ValueError("No released restored Stokes I footprint was verified")
    site, portal = get(cache, PORTAL, f"metadata/{TAG}_data_central.html", "AAO Data Central",
                       "survey_publication_page")
    page = BeautifulSoup(site.read_bytes(), "html.parser")
    return dict(
        archive_listing=listing, window_utc=WINDOW, jwst_windows_sha256=text_digest(JWST_WINDOWS),
        rows_per_collection=dict(Counter(
            str(row["obs_collection"]) for row in table
        )),
        calibrated_restored_stokes_i_products=images,
        live_portal=dict(receipt=portal, title=page.title.get_text(strip=True)),
    )


def plot(measured, target):
    figure = Figure(figsize=(11, 3.8), layout="constrained")
    axes = figure.subplots(1, len(measured), squeeze=False)[0]
    positions = u.Quantity(range(-105, 106), u.arcsec)
    east = positions[None, :]
    north = positions[:, None]
    grid = target.spherical_offsets_by(east, north)
    pixel_stamps = []
    for axis, (result, (pixels, wcs, radius)) in zip(axes, measured, strict=True):
        data = sample(pixels, wcs.world_to_pixel(grid))
        pixel_stamps.append((result["name"], data.ravel()))
        scale = result["local_error_ujy"]
        image = axis.imshow(data / scale, origin="lower", extent=(-radius, radius, -radius, radius),
                            cmap="RdBu_r", vmin=-4, vmax=4)
        axis.scatter(0, 0, marker="+", color="#161616")
        axis.add_patch(Circle((77, -77), result["restoring_beam_arcsec"][0] / 2,
                              edgecolor="#262626", facecolor="none"))
        axis.set(xlim=(radius, -radius), xlabel="East offset (arcsec)",
                 title=f"{result['name']}\n{result['target_signed_flux_ujy']:+.0f} ± {scale:.0f} µJy")
    figure.colorbar(image, ax=axes, label="Brightness / local fit scatter", shrink=.79)
    figure.supylabel("North offset (arcsec)")
    figure.suptitle("Historical ASKAP RACS-low Stokes I images at JADES 103607")
    save_figure(figure, FIGURES / TAG)
    correlation = []
    for (first, a), (second, b) in combinations(pixel_stamps, 2):
        finite = np.isfinite(a) & np.isfinite(b)
        if finite.sum() < 100:
            raise ValueError("Insufficient common RACS pixels")
        correlation.append(dict(first=first, second=second, common_pixels=int(finite.sum()),
                                pearson_r=float(np.corrcoef(a[finite], b[finite])[0, 1])))
    return correlation


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    target = SkyCoord(*position, unit="deg")
    context = json.loads(CONTEXT.read_text(encoding="utf-8"))
    other = next(row for row in context["simbad"]["closest"] if row["main_id"].endswith("103483"))
    neighbor = SkyCoord(other["ra"], other["dec"], unit="deg")
    # Use the deeper VLA catalogue to mask known radio sources around the target.
    path = OUT / "module_b_001_vla_inventory.json"
    vla = json.loads(path.read_text(encoding="utf-8"))
    file = vla["w_cdfs"]["products"]["Adams_CDFS_StokesI.fits"]
    sources = Table.read(verified(file), format="fits")
    catalogue = SkyCoord(sources["RA"], sources["DEC"])
    catalogue = catalogue[catalogue.separation(target).arcsec < 650]
    cache = DownloadCache(ROOT, STORAGE_MIB * 1024**2)
    listing, images = historical(cache, target, neighbor, catalogue)
    event = recent(cache, target)
    initial = assess(cache, target)
    correlations = plot(images, target)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        source_sha256=text_digest(SOURCE), vla_inventory_sha256=text_digest(path),
        position_icrs_deg=position, neighboring_position_separation_arcsec=target.separation(neighbor).arcsec,
        historical_listing=listing, historical_measurements=[r for r, _ in images],
        historical_stamp_correlations=correlations, initial_as331_catalogue=initial, event_archive=event,
        scope="RACS-low DR1 coadds can share observations. The local dates are absent from the "
        "released cutouts. The target and its near neighbor are unresolved. Flux errors are "
        "estimated from local control positions and the measured amplitudes describe compact "
        "emission in the coadds. CASDA archive geometry and access status describe the 2026 "
        "products. No radio flux or sensitivity is assigned to the 2026 products.",
    ))


if __name__ == "__main__":
    main()
