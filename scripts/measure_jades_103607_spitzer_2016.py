"""Check Spitzer's late IRAC coverage and reconstruct the March 2016 campaign."""

import json

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from measure_jades_103607_spitzer_aors import GRID, OUT, ROOT, SCALE, SOURCE, query, reference
from measure_jades_103607_spitzer_cbcd import (
    MIN_FRAMES,
    collect_frames,
    plot,
    read_frames,
    split_results,
)

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json

STEM = "module_b_001_spitzer_2016"
WINDOW = ("2016-03-20", "2016-04-01")
MISSION_WINDOW = ("2016-01-01", "2020-02-01")
MIN_EDGE = 5


def main():
    position = json.loads(SOURCE.read_text(encoding="utf-8"))["icrs_deg"]
    sky = SkyCoord(*position, unit="deg")
    east, north = np.meshgrid(-GRID * SCALE, GRID * SCALE)
    grid = sky.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    cache = DownloadCache(ROOT, 46_000 * 1024**2)

    mosaics, mosaic_queries = query(cache, sky, MISSION_WINDOW, min_fov_deg=.09)
    science_mosaics = list({row["url"]: row for row in mosaics if row["kind"] == "maic"}.values())
    _, frame_queries = query(cache, sky, WINDOW)
    frames = collect_frames(sky, frame_queries)
    bands = {}
    for channel in ("1", "2"):
        candidates = [frame for frame in frames if frame["channel"] == channel]
        eligible = [
            frame for frame in candidates
            if frame["inside"] and frame["edge_arcsec"] >= MIN_EDGE
            and set(frame["products"]) == {"cbcd", "bimsk"}
        ]
        print(f"Channel {channel}: {len(eligible)} of {len(candidates)} eligible pairs", flush=True)
        band = dict(candidate_frames=candidates, eligible_count=len(eligible),
                    frame_attempts=[], reference=[], measurements={})
        bands[channel] = band
        if len(eligible) < 2 * MIN_FRAMES:
            band["status"] = "too few eligible frames for the split test"
            continue

        band["frame_attempts"], images = read_frames(cache, eligible, grid)
        baseline, band["reference"] = reference(cache, channel, grid)
        try:
            band["measurements"], panels = split_results(baseline, images)
        except ValueError as error:
            band["status"] = str(error)
            continue
        if not band["measurements"]:
            band["status"] = "too few usable frames or incomplete stack aperture and annulus"
            continue

        band["status"] = "measured"
        day = [frame["utc_start"][:10] for frame in band["frame_attempts"] if frame["status"] == "used"]
        band["used_dates_utc"] = sorted(set(day))
        aors = {frame["aor"] for frame in band["frame_attempts"] if frame["status"] == "used"}
        plot(f"{STEM}_ch{channel}", f"{min(day)} to {max(day)}", f"{len(aors)} visits",
             channel, band["measurements"], panels)

    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(), script_sha256=text_digest(__file__),
        position_icrs_deg=position, position_source_sha256=text_digest(SOURCE),
        mosaic_queries=mosaic_queries, candidate_mosaics=science_mosaics,
        last_candidate_mosaic_utc=Time(max(row["mjd"][0] for row in science_mosaics), format="mjd").isot,
        frame_queries=frame_queries, minimum_edge_arcsec=MIN_EDGE,
        minimum_contributors_per_stack_pixel=MIN_FRAMES, channels=bands,
        scope="The mission-end metadata query requires a field of view of at least 0.09 degrees "
        "and lists candidate mosaic footprints. The March query includes individual frames "
        "and uses their archive footprints as a prescreen before calibrated WCS and mask checks. "
        "The campaign stack averages observations at distinct times and cannot resolve activity "
        "in individual visits. Odd and even usable exposures share the August 2004 reference.",
    ))


if __name__ == "__main__":
    main()
