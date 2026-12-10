"""Inventory nearby ATCA observations and published radio components."""

import csv
import io
import json
from urllib.parse import urlencode

from astropy.coordinates import SkyCoord
from astropy.time import Time
from download_jades_103607_vlt_nir import SOURCE
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

TAG = "module_b_001_atca"
ATOA = "https://atoavo.atnf.csiro.au/tap/sync"
CASDA = "https://casda.csiro.au/casda_vo_tools/tap/sync"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
EVENT = ("2026-10-01", "2026-12-01")
RADIUS_DEG = 0.055
CATALOGUES = {
    "ATLAS_1p4": ("J/MNRAS/453/4020/atlasdr3", "ATLAS3", "Sp", 1000),
    "ATLAS_5p5": ("J/MNRAS/454/952/table2", "ATCDFS5", "Speak", 1),
}


def fetch(cache, endpoint, params, label, survey):
    url = endpoint + "?" + urlencode(params)
    path = cache.fetch(url, f"metadata/{TAG}_{label}.txt", survey=survey,
                       version="public metadata", kind="archive_query")
    return path.read_text(encoding="utf-8-sig"), receipt(path, url)


def tap(cache, endpoint, query, label, columns):
    body, artifact = fetch(cache, endpoint, dict(REQUEST="doQuery", LANG="ADQL",
                                               FORMAT="csv", QUERY=query), label, "CSIRO ATCA")
    reader = csv.DictReader(io.StringIO(body))
    if tuple(reader.fieldnames or []) != tuple(columns.split(",")):
        raise ValueError(f"Unexpected or unsuccessful ATCA TAP response for {label}")
    return dict(query=query, archive=artifact, rows=list(reader))


def utc(mjd):
    return Time(float(mjd), format="mjd", scale="utc").isot


def inventory(cache, target):
    start, end = Time(EVENT, scale="utc").mjd
    event = f"t_min<{end} AND (t_min>={start} OR t_max>={start})"
    fields = "obs_id,obs_collection,t_min,t_max,s_ra,s_dec,instrument_name"
    time_controls = {}
    for label, endpoint, subsystem in (
        ("atoa", ATOA, "instrument_name='ATCA'"),
        ("casda", CASDA, "facility_name='ATCA'"),
    ):
        latest = tap(cache, endpoint, f"SELECT TOP 5 {fields} FROM ivoa.obscore "
                     f"WHERE {subsystem} ORDER BY t_min DESC", label + "_latest", fields)
        if not latest["rows"]:
            raise ValueError(f"{label} product control returned no ATCA records")
        bounds = tap(cache, endpoint, f"SELECT COUNT(*) AS records FROM ivoa.obscore WHERE "
                     f"{subsystem} AND {event}", label + "_event", "records")
        time_controls[label] = dict(latest=latest, latest_start_utc=utc(latest["rows"][0]["t_min"]),
                                  event_product_count=int(bounds["rows"][0]["records"]),
                                  event_count_evidence=bounds)
    ra, dec = target.ra.deg, target.dec.deg
    center = (f"s_ra BETWEEN {ra-.065} AND {ra+.065} AND "
              f"s_dec BETWEEN {dec-RADIUS_DEG} AND {dec+RADIUS_DEG}")
    distance = f"DISTANCE(POINT('ICRS',s_ra,s_dec),POINT('ICRS',{ra},{dec}))"
    predicate = f"instrument_name='ATCA' AND {center} AND {distance}<={RADIUS_DEG}"
    groups = tap(cache, ATOA, "SELECT obs_collection,COUNT(*) AS product_rows,"
                 "MIN(t_min) AS earliest,MAX(t_max) AS latest,"
                 f"MIN({distance}) AS closest_deg FROM ivoa.obscore WHERE {predicate} "
                 "GROUP BY obs_collection ORDER BY obs_collection", "historical_programmes",
                 "obs_collection,product_rows,earliest,latest,closest_deg")
    program = tap(cache, ATOA, "SELECT DISTINCT TOP 300 obs_id,t_min,t_max FROM ivoa.obscore "
                  f"WHERE {predicate} AND obs_collection='C3171' ORDER BY t_min", "c3171_blocks",
                  "obs_id,t_min,t_max")
    if not groups["rows"] or not 0 < len(program["rows"]) < 300:
        raise ValueError("Missing or truncated historical ATCA coverage")
    return dict(
        event_utc_start_end=EVENT, archive_date_controls=time_controls,
        historical_pointing_radius_arcmin=RADIUS_DEG * 60, historical_programmes=groups,
        c3171_candidate_files=program,
        historical_summary=[
            dict(project=row["obs_collection"], raw_product_rows=int(row["product_rows"]),
                 min_separation_arcsec=float(row["closest_deg"]) * 3600,
                 first_last_file_utc=[utc(row[k]) for k in ("earliest", "latest")])
            for row in groups["rows"]
        ],
    )


def catalogue_context(cache, target):
    found = {}
    for key, (table, name, column, factor) in CATALOGUES.items():
        params = {"-source": table, "-c": f"{target.ra.deg} {target.dec.deg}",
                  "-c.rs": 300, "-out.max": 100, "-out.add": "_r,_RAJ2000,_DEJ2000",
                  "-sort": "_r", "-oc.form": "d"}
        body, artifact = fetch(cache, VIZIER, params, key, "CDS / ATCA")
        lines = [line for line in body.splitlines() if line.strip() and not line.startswith("#")]
        rows = list(csv.DictReader([lines[0], *lines[3:]], delimiter="\t"))
        if f"#Name: {table}" not in body or not 0 < len(rows) < 100:
            raise ValueError(f"Empty, truncated or wrong ATCA catalogue for {key}")
        components = []
        for row in rows:
            pos = SkyCoord(float(row["_RAJ2000"]), float(row["_DEJ2000"]), unit="deg")
            components.append(dict(
                source_name=row[name].strip(), position_icrs_deg=[pos.ra.deg, pos.dec.deg],
                separation_arcsec=float(pos.separation(target).arcsec),
                peak_ujy=float(row[column]) * factor, local_rms_ujy_at_component=float(row["rms"]) * factor,
            ))
        components.sort(key=lambda row: row["separation_arcsec"])
        found[key] = dict(archive=artifact, search_radius_arcsec=300, components=components)
    positions = [SkyCoord(*row["components"][0]["position_icrs_deg"], unit="deg")
                 for row in found.values()]
    askap_path = OUT / "module_b_001_askap.json"
    askap = json.loads(askap_path.read_text(encoding="utf-8"))
    radio_neighbor = askap["initial_as331_catalogue"]["closest_sources"][0]
    askap_pos = SkyCoord(*radio_neighbor["position_icrs_deg"], unit="deg")
    return dict(
        catalogues=found,
        nearest_components_separation_arcsec=float(positions[0].separation(positions[1]).arcsec),
        askap_nearest_source=dict(
            source=radio_neighbor, result_sha256=text_digest(askap_path),
            nearest_atlas_component_offsets_arcsec={
                key: float(askap_pos.separation(pos).arcsec)
                for key, pos in zip(found, positions, strict=True)
            },
        ),
        target_forced_flux_ujy=None, target_local_rms_ujy=None,
    )


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    target = SkyCoord(*position, unit="deg")
    cache = DownloadCache(ROOT, 42_000 * 1024**2)
    records = inventory(cache, target)
    published = catalogue_context(cache, target)
    write_json(OUT / f"{TAG}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_source_sha256=text_digest(SOURCE), position_icrs_deg=position,
        archive=records, catalogue_context=published,
        scope="ATOA rows and nominal pointing centers describe potential observing coverage. "
        "File start and end times do not specify exposure at the target. Imaging and "
        "primary-beam response are unmeasured. Catalogue fluxes and noise describe the "
        "reported positions. The archive date controls identify limitations of the 2026 search.",
    ))


if __name__ == "__main__":
    main()
