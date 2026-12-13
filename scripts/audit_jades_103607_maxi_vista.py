"""Audit native MAXI event timing around the January 2011 VISTA residual."""

import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time, TimeDelta
from astropy_healpix import HEALPix
from download_jwst_cross_detector import OUT, ROOT
from inspect_jades_cosmic_evolution import receipt
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, digest, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

TAG = "module_b_001_maxi_vista_2011"
VISTA = OUT / "module_b_001_video_h_products.json"
WISE = OUT / "module_b_001_wise_vista_2011.json"
ARCHIVE = "https://heasarc.gsfc.nasa.gov/FTP/maxi/data/obs"
TELEMETRY = ("gsc_low", "gsc_med")
SOURCE_RADIUS = 1.5
BACKGROUND = (1.6, 3.0)
PI_RANGES = {"40–119": (40, 120), "120–399": (120, 400)}
EXCLUDED_CAMERAS = (3, 6, 9, 10, 11)
GAP_S = 600
EVENT_DTYPE = np.dtype(
    [
        ("time", "f8"),
        ("camera", "u1"),
        ("pi", "i2"),
        ("east", "f8"),
        ("north", "f8"),
        ("radius", "f8"),
        ("counter", "i4"),
    ]
)


def input_windows(vista, wise, day):
    date = wise["date_utc"]
    pawprints = [r for r in vista["products"] if r["start_utc"][:10] == date]
    first, second = sorted(pawprints, key=lambda r: r["start_utc"])
    near_id = wise["band_results"]["1"]["closest_frame"]
    (frame,) = [r for r in wise["frame_audits"] if r["frame_band_id"] == near_id]
    midpoint = Time(frame["midpoint_utc"], scale="utc")
    half_live = TimeDelta(frame["exposure_s"] / 2, format="sec")
    intervals = [
        (row["product_id"], label, Time(row["start_utc"]), Time(row["stop_utc"]))
        for row, label in ((first, "First VISTA pawprint"), (second, "Second VISTA pawprint"))
    ]
    intervals.append(
        (near_id.rsplit("-", 1)[0], "WISE frameset", midpoint - half_live, midpoint + half_live)
    )
    return [
        dict(
            id=id_,
            label=label,
            begin_utc=lo.isot,
            end_utc=hi.isot,
            seconds_from_day_start=[float((lo - day).sec), float((hi - day).sec)],
        )
        for id_, label, lo, hi in intervals
    ]


def load_events(cache, day, tiles, point, stream, cell_grid):
    mjd = int(day.mjd)
    prefix = f"{ARCHIVE}/MJD{mjd // 1000 * 1000}/MJD{mjd}/events/{stream}"
    blocks, provenance = [], []
    for tile in tiles:
        filename = f"mx_mjd{mjd}_{stream}_{tile:03}.evt.gz"
        url = f"{prefix}/{filename}"
        path = cache.fetch(
            url,
            f"maxi_2011/{filename}",
            survey="MAXI/GSC",
            version="HEASARC daily region event files",
            kind="observed_events",
        )
        with fits.open(path) as hdus:
            h = hdus["EVENTS"]
            header, data = h.header, h.data
            if (
                header["TELESCOP"],
                header["INSTRUME"],
                header["TIMESYS"],
                header["TIMEUNIT"],
                header["TIMEREF"],
                header["TIMEZERO"],
            ) != ("MAXI", "GSC", "TT", "s", "LOCAL", 0.0):
                raise ValueError(f"Unexpected MAXI identity or time convention in {filename}")
            center = cell_grid.healpix_to_skycoord(tile)
            if (
                center.separation(
                    SkyCoord(header["RA_NOM"], header["DEC_NOM"], unit="deg", frame="fk5")
                ).arcsec
                > 0.1
            ):
                raise ValueError(
                    f"MAXI tile header disagrees with the RING pixel centre in {filename}"
                )
            if not np.all(data["HPXIDX"] == tile) or h.columns["PI"].unit != "chan":
                raise ValueError(f"Unexpected HEALPix membership or PI unit in {filename}")
            epoch = Time(header["MJDREFI"], header["MJDREFF"], format="mjd", scale="tt")
            seconds = data["TIME"] + (epoch - day).sec
            coords = SkyCoord(data["RA"], data["DEC"], unit="deg", frame="fk5").icrs
            dist = point.separation(coords).deg
            keep = (
                (dist <= BACKGROUND[-1])
                & (seconds >= 0)
                & (seconds < 86400)
                & (data["PI"] >= 40)
                & (data["PI"] < 400)
                & (data["QUAL_POS"] == 0)
                & (data["QUAL_PI"] == 0)
                & ~np.isin(data["CAMERAID"], EXCLUDED_CAMERAS)
            )
            east, north = point.spherical_offsets_to(coords[keep])
            chosen = np.empty(np.count_nonzero(keep), dtype=EVENT_DTYPE)
            for key, values in dict(
                time=seconds[keep],
                camera=data["CAMERAID"][keep],
                pi=data["PI"][keep],
                east=east.deg,
                north=north.deg,
                radius=dist[keep],
                counter=data["DPTC"][keep],
            ).items():
                chosen[key] = values
            blocks.append(chosen)
            provenance.append(
                dict(
                    product=receipt(path, url),
                    tile=tile,
                    rows=len(data),
                    accepted_rows=len(chosen),
                    creator=header["CREATOR"],
                    quality_event_codes=np.unique(data["QUAL_EVT"]).tolist(),
                )
            )
    merged = np.sort(np.concatenate(blocks), order="time")
    if not len(merged):
        raise ValueError(f"No nearby recorded events in {stream} on {day.isot}")
    return merged, provenance


def counts(events):
    source = events["radius"] <= SOURCE_RADIUS
    side = events["radius"] >= BACKGROUND[0]
    summary = {}
    for key, (lo, hi) in PI_RANGES.items():
        band = (events["pi"] >= lo) & (events["pi"] < hi)
        summary[key] = dict(source=int(np.sum(band & source)), annulus=int(np.sum(band & side)))
    return summary


def inspect_stream(events, day, windows):
    time = events["time"]
    groups = np.split(events, np.where(np.diff(time) > GAP_S)[0] + 1)
    clusters = []
    for group in groups:
        lo, hi = map(float, group["time"][[0, -1]])
        stamps = (day + TimeDelta([lo, hi], format="sec")).isot.tolist()
        clusters.append(
            dict(
                begin_utc=stamps[0],
                end_utc=stamps[1],
                first_to_last_event_s=hi - lo,
                seconds_from_day_start=[lo, hi],
                nearby_events=len(group),
                cameras=np.unique(group["camera"]).tolist(),
                counts_by_pi=counts(group),
            )
        )
    timing = []
    for window in windows:
        begin, end = window["seconds_from_day_start"]
        hits = (time >= begin) & (time < end)
        prior = time[time < begin][-1:]
        after = time[time >= end][:1]
        timing.append(
            dict(
                id=window["id"],
                nearby_events=int(np.count_nonzero(hits)),
                counts_by_pi=counts(events[hits]),
                seconds_since_previous_recorded_nearby_event=float(begin - prior[0])
                if prior.size
                else None,
                seconds_to_next_recorded_nearby_event=float(after[0] - end) if after.size else None,
            )
        )
    return clusters, timing


def coincidence(low, medium):
    # Match both telemetry modes using the camera, unrounded event time and detector counter.
    key = ("time", "camera", "counter")
    a, b = low[list(key)], medium[list(key)]
    overlaps = np.intersect1d(a, b)
    return dict(
        shared_event_keys=len(overlaps), low_keys=len(np.unique(a)), medium_keys=len(np.unique(b))
    )


def plot(events, clusters, windows):
    # The optical windows all fall within the first four UTC hours.
    figure = Figure(figsize=(11.2, 4.3), layout="constrained")
    time_ax, map_ax = figure.subplots(1, 2, gridspec_kw={"width_ratios": (1.45, 1)})
    clock = events["time"] / 3600
    radius = events["radius"]
    for present, color, label in (
        (radius <= SOURCE_RADIUS, "#1d4ed8", "Within 1.5°"),
        (radius >= BACKGROUND[0], "#78716c", "1.6°–3.0° annulus"),
    ):
        time_ax.scatter(clock[present], radius[present], s=4, alpha=0.6, color=color, label=label)
    for window, color in zip(windows, ("#658c62", "#95ac87", "#8e3cc4"), strict=True):
        a, b = np.asarray(window["seconds_from_day_start"]) / 3600
        time_ax.axvspan(a, b, color=color, alpha=0.25)
        time_ax.axvline((a + b) / 2, color=color, lw=0.9, label=window["label"])
    time_ax.set(
        xlim=(0.55, 4.1),
        ylim=(0, 3.1),
        xlabel="27 January 2011 UTC hour",
        ylabel="Event separation from target (degrees)",
        title="Recorded nearby low-rate events",
    )
    time_ax.legend(loc="upper center", ncols=2, fontsize=7)
    wise_span = next(r["seconds_from_day_start"] for r in windows if r["label"] == "WISE frameset")
    close = min(
        clusters,
        key=lambda c: min(abs(x - np.mean(wise_span)) for x in c["seconds_from_day_start"]),
    )
    low, high = close["seconds_from_day_start"]
    rows = events[(events["time"] >= low) & (events["time"] <= high)]
    map_ax.scatter(rows["east"], rows["north"], s=8, color="#2f638a", alpha=0.65)
    for rad, color in (
        (SOURCE_RADIUS, "#2563eb"),
        (BACKGROUND[0], "#64748b"),
        (BACKGROUND[1], "#64748b"),
    ):
        map_ax.add_patch(Circle((0, 0), rad, fill=False, ec=color, lw=0.9))
    map_ax.plot(0, 0, marker="+", color="#44258a")
    map_ax.set(
        aspect="equal",
        xlim=(-3.1, 3.1),
        ylim=(-3.1, 3.1),
        xlabel="East offset (degrees)",
        ylabel="North offset (degrees)",
        title=f"Closest recorded group · {close['begin_utc'][11:19]} UTC",
    )
    figure.suptitle(
        "MAXI/GSC detector events around the January 2011 VISTA sequence near JADES 103607"
    )
    return figure


def main():
    vista, wise = (json.loads(p.read_text(encoding="utf-8")) for p in (VISTA, WISE))
    if vista["position_icrs_deg"] != wise["target_icrs_deg"]:
        raise ValueError("VISTA and WISE inputs use different target coordinates")
    point = SkyCoord(*wise["target_icrs_deg"], unit="deg")
    day = Time(wise["date_utc"], scale="utc")
    windows = input_windows(vista, wise, day)
    grid = HEALPix(nside=8, order="ring", frame="fk5")
    tiles = sorted(grid.cone_search_skycoord(point, (BACKGROUND[-1] + 0.2) * u.deg).tolist())
    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    streams, results = {}, {}
    for stream in TELEMETRY:
        events, receipts = load_events(cache, day, tiles, point, stream, grid)
        groups, intersections = inspect_stream(events, day, windows)
        streams[stream] = events
        results[stream] = dict(
            receipts=receipts,
            events=len(events),
            clusters=groups,
            event_counts_in_infrared_windows=intersections,
        )
    overlap = coincidence(*streams.values())
    fig = FIGURES / f"{TAG}.png"
    save_figure(plot(streams["gsc_low"], results["gsc_low"]["clusters"], windows), fig)
    write_json(
        OUT / f"{TAG}.json",
        dict(
            executed_utc=utcnow(),
            script_sha256=text_digest(Path(__file__)),
            input_sha256={p.name: digest(p) for p in (VISTA, WISE)},
            utc_date=wise["date_utc"],
            target_icrs_deg=wise["target_icrs_deg"],
            healpix_nside=8,
            healpix_order="ring",
            tiles=tiles,
            source_radius_deg=SOURCE_RADIUS,
            annulus_radii_deg=BACKGROUND,
            excluded_cameras=EXCLUDED_CAMERAS,
            pi_channels_half_open=PI_RANGES,
            infrared_windows=windows,
            stream_results=results,
            telemetry_overlap=overlap,
            figure=dict(path=fig.relative_to(ROOT).as_posix(), sha256=digest(fig)),
            scope="Counts and timestamps from archived GSC event lists. Groups contain recorded events within three "
            "degrees and consecutive gaps of at most ten minutes. The first and last recorded counts do not "
            "define live exposure at the target. The low and medium streams overlap. No source-specific exposure "
            "or count-to-flux conversion is inferred here.",
        ),
    )


if __name__ == "__main__":
    main()
