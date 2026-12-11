"""Compare the measured VISTA and Spitzer visits of 11 February 2011."""

import json

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from measure_jades_103607_spitzer_aors import (
    GRID,
    OUT,
    RADIUS,
    ROOT,
    SCALE,
    WINDOWS,
    group_products,
    measure,
    query,
    reference,
)
from measure_jades_103607_video_h import TAG as VIDEO_TAG
from vet_jwst_field_b_candidate import FIGURES

from cosmic_anomaly_lab.provenance import DownloadCache, text_digest, utcnow, write_json
from cosmic_anomaly_lab.visual_evidence import save_figure

DAY = "2011-02-11"
STEM = "module_b_001_vista_spitzer_20110211"


def plot(vista, spitzer, panels):
    midnight = Time(DAY, scale="utc")
    pawprint_hours = (Time([row["utc_start"] for row in vista["pawprints"]]) - midnight).to_value("hour")
    usable = [row for row in spitzer if row["status"] == "measured"]
    deepest = min(usable, key=lambda row: row["nominal"]["control_scatter_njy"])
    fig = Figure(figsize=(9.4, 6), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.3, 1))
    vista_ax, irac_ax = top.subplots(2, 1, sharex=True)
    vista_ax.errorbar(pawprint_hours[0], vista["differential_njy"] / 1000,
                      yerr=vista["scatter_njy"] / 1000, fmt="o", capsize=4, color="#0072b2")
    for row in usable:
        hours = (np.asarray(row["mjd"]) - midnight.mjd) * 24
        m = row["nominal"]
        irac_ax.errorbar(np.mean(hours), m["point_amplitude_njy"] / 1000,
                        xerr=np.ptp(hours) / 2, yerr=m["control_scatter_njy"] / 1000,
                        fmt="o", capsize=3, color="#d55e00")
    for axis, label in ((vista_ax, "VISTA H · ΔF (µJy)"), (irac_ax, "IRAC 4.5 µm · ΔF (µJy)")):
        axis.axhline(0, color=".55", lw=.8)
        axis.set(xlim=(0, 24), xticks=np.arange(0, 25, 3), ylabel=label)
    irac_ax.set_xlabel("Hour UTC on 11 February 2011 · horizontal bars span Spitzer requests")
    center = len(GRID) // 2
    crop = np.s_[center - 15:center + 16, center - 15:center + 16]
    edge = 15.5 * SCALE
    images = panels[(deepest["aor"], deepest["channel"])]
    labels = ("Observed single visit", "Minus August 2004", "After matching")
    for index, (axis, image, label) in enumerate(zip(bottom.subplots(1, 3), images, labels, strict=True)):
        stamp = image[crop]
        limit = np.nanpercentile(np.abs(stamp), 98)
        axis.imshow(stamp, origin="lower", extent=(-edge, edge, -edge, edge),
                    cmap="magma" if index == 0 else "RdBu_r", vmin=-limit, vmax=limit)
        axis.add_patch(Circle((0, 0), RADIUS, fill=False, color="#00cad5" if index == 0 else "#244957"))
        axis.set(title=label, xticks=[], yticks=[])
    bottom.suptitle(f"Spitzer observation request {deepest['aor']} · 4.5 µm")
    fig.suptitle("VISTA and Spitzer on the same UTC date near JADES 103607")
    save_figure(fig, FIGURES / STEM)


def main():
    video_path = OUT / f"{VIDEO_TAG}.json"
    video = json.loads(video_path.read_text(encoding="utf-8"))
    sky = SkyCoord(*video["position_icrs_deg"], unit="deg")
    east, north = np.meshgrid(-GRID * SCALE, GRID * SCALE)
    grid = sky.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    night = next(row for row in video["nightly"] if row["date_utc"] == DAY and row["status"] == "measured")
    vista = dict(
        pawprints=[
            dict(product_id=row["product_id"], utc_start=row["start_utc"], integration_s=row["exposure_s"])
            for row in video["exposures"] if row["product_id"] in night["product_ids"]
        ],
        differential_njy=night["difference"]["signed_njy"],
        scatter_njy=night["difference"]["local_scatter_njy"],
    )
    if len(vista["pawprints"]) != len(night["product_ids"]):
        raise ValueError("VISTA night is missing input start times")

    cache = DownloadCache(ROOT, 46_000 * 1024**2)
    window = next(window for window in WINDOWS if window[0] <= DAY < window[1])
    candidates, query_records = query(cache, sky, window)
    spitzer, panels = [], {}
    reference_receipts = {}
    for rows in group_products(candidates):
        start = Time(rows[0]["mjd"][0], format="mjd", scale="utc")
        if start.isot[:10] != DAY:
            continue
        channel = rows[0]["channel"]
        if channel not in reference_receipts:
            reference_receipts[channel] = reference(cache, channel, grid)
        record, stamps = measure(cache, rows, grid, reference_receipts[channel][0])
        record["observation_request_utc"] = Time(record["mjd"], format="mjd", scale="utc").isot.tolist()
        spitzer.append(record)
        if stamps is not None:
            panels[(record["aor"], channel)] = stamps
        print(record["aor"], record["channel"], record["status"], flush=True)
    if {row["channel"] for row in spitzer if row["status"] == "measured"} == {"2"}:
        plot(vista, spitzer, panels)
    write_json(OUT / f"{STEM}.json", dict(
        executed_utc=utcnow(),
        script_sha256=text_digest(__file__),
        spitzer_measurement_script_sha256=text_digest(ROOT / "scripts/measure_jades_103607_spitzer_aors.py"),
        vista_result_sha256=text_digest(video_path),
        position_icrs_deg=video["position_icrs_deg"],
        utc_day=DAY,
        vista=vista,
        spitzer=spitzer,
        spitzer_queries=query_records,
        spitzer_reference_receipts={key: value[1] for key, value in reference_receipts.items()},
        scope="UTC calendar-day comparison in unequal passbands, using measured apertures. "
              "VISTA timestamps refer to the pawprint starts. Spitzer time ranges bound entire requests.",
    ))


if __name__ == "__main__":
    main()
