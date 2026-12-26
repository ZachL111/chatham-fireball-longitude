#!/usr/bin/env python3
"""Recompute the numbers in "The longitude of the 28 November 2014 fireball from infrasound".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figure
"""

import argparse
import csv
import json
import sys
import textwrap
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import obspy
from obspy.geodetics import gps2dist_azimuth
from obspy.taup import TauPyModel
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

FLASH = datetime(2014, 11, 28, 11, 47, 18)
FORMER = (-45.8, -172.7)  # CNEOS list until June 2025
PRESENT = (-46.1, 172.7)  # CNEOS list since June 2025
REVERSED = (-46.1, -172.7)  # present entry with W in place of E
CTZ = (-43.7355, -176.6172)  # GeoNet seismometer on the Chatham Islands
SOUTH_ISLAND = {  # GeoNet seismometers
    "opz": (-45.8840, 170.5974),
    "odz": (-45.0440, 170.6446),
    "tuz": (-45.9540, 169.6310),
    "mqz": (-43.7061, 172.6538),
    "syz": (-46.5369, 169.1388),
}
EREBUS = (-77.53, 167.17)  # volcano near Windless Bight
STATIONS = {  # infrasound arrays; positions from the distances and azimuths in the ISC bulletin
    "I36NZ": ("Chatham Islands", -43.9166, -176.4834),
    "I05AU": ("Hobart", -42.4908, 147.6806),
    "I22FR": ("New Caledonia", -22.1845, 166.8459),
    "I55US": ("Windless Bight", -77.7315, 167.5874),
    "I07AU": ("Warramunga", -19.9348, 134.3295),
}

SQUASH = 0.00669438  # squared eccentricity of the WGS84 ellipsoid
results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def geodesic(a, b):
    """Distance in km and initial bearing in degrees from a to b on the WGS84 ellipsoid."""
    metres, bearing, _ = gps2dist_azimuth(a[0], a[1], b[0], b[1])
    return metres / 1000, bearing


def earth_fixed(lat, lon, height):
    """Earth-fixed coordinates in km of a point given on the WGS84 ellipsoid."""
    lat, lon = np.radians([lat, lon])
    n = 6378.137 / np.sqrt(1 - SQUASH * np.sin(lat) ** 2)
    level = (n + height) * np.cos(lat)
    return np.array([level * np.cos(lon), level * np.sin(lon), (n * (1 - SQUASH) + height) * np.sin(lat)])


def geodetic(x):
    """Latitude and longitude in degrees and height in km of Earth-fixed coordinates."""
    r, height, n = np.hypot(x[0], x[1]), 0, 6378.137
    for _ in range(6):
        lat = np.arctan2(x[2], r * (1 - SQUASH * n / (n + height)))
        n = 6378.137 / np.sqrt(1 - SQUASH * np.sin(lat) ** 2)
        height = r / np.cos(lat) - n
    return np.degrees(lat), np.degrees(np.arctan2(x[1], x[0])), height


def angle(a, b):
    """Signed difference a - b between two bearings, in degrees."""
    return (np.asarray(a) - b + 180) % 360 - 180


def near(bearing, width):
    """Mask for the whole degrees of bearing that lie within width of a given one."""
    return np.abs(angle(np.arange(360), bearing)) <= width


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


# ------------------------------------------------------------------ Section 2


def cneos(copy):
    """Entries of one copy of the list that give a position."""
    table = json.loads((DATA / f"cneos_{copy}.json").read_text())
    entries = {}
    for row in table["data"]:
        e = dict(zip(table["fields"], row))
        if e["lat"] is not None:
            lat = float(e["lat"]) * (1 if e["lat-dir"] == "N" else -1)
            lon = float(e["lon"]) * (1 if e["lon-dir"] == "E" else -1)
            entries[datetime.fromisoformat(e["date"])] = (lat, lon, float(e["energy"]), float(e["impact-e"]))
    return entries


def seconds(clock):
    hours, minutes, rest = clock.split(":")
    return 3600 * int(hours) + 60 * int(minutes) + float(rest)


def section_entry():
    print("Section 2. The entry in four copies of the list")
    copies = {c: cneos(c) for c in ("2017-01-15", "2025-05-28", "2025-06-29", "2026-12-24")}
    for c, entries in copies.items():
        print("    %s   %.1f  %.1f  %.1f x 10^10 J  %.1f kt" % ((c,) + entries[FLASH]))
    check(
        "45.8 S 172.7 W in the copies of 2017 and May 2025",
        all(copies[c][FLASH][:2] == FORMER for c in ("2017-01-15", "2025-05-28")),
    )
    check(
        "46.1 S 172.7 E in the copies of June 2025 and December 2026",
        all(copies[c][FLASH][:2] == PRESENT for c in ("2025-06-29", "2026-12-24")),
    )
    report = (DATA / "cneos_report_2014-332.txt").read_text()
    check("the report says 46.1S, 172.7E", "Lat 46.1S, Lon 172.7E" in " ".join(report.split()))
    d = geodesic(FORMER, PRESENT)[0]
    check(f"the two positions are {d:.0f} km apart", round(d) == 1131)

    latest = json.loads((DATA / "cneos_2026-12-24.json").read_text())["data"]
    count = sum(float(row[2]) >= 1.7 for row in latest)
    check(
        f"{count} of {len(latest)} entries have an impact energy of 1.7 kt or more",
        (count, len(latest)) == (72, 1074),
    )

    old, new = copies["2025-05-28"], copies["2025-06-29"]
    moved = [next(e[:2] for t, e in c.items() if t.date().isoformat() == "2014-01-08") for c in (old, new)]
    check(
        "8 January 2014: moved from 1.3 S 147.6 E to 1.2 S 147.1 E",
        moved == [(-1.3, 147.6), (-1.2, 147.1)],
    )
    flipped = {}
    for t, a in old.items():
        b = next((b for u, b in new.items() if abs((u - t).total_seconds()) <= 15), None)
        if b and (a[0] * b[0] < 0 or a[1] * b[1] < 0):
            flipped[t.date().isoformat()] = (a[:2], b[:2])
    check(
        "the update changed the hemisphere of three entries: " + ", ".join(sorted(flipped)),
        sorted(flipped) == ["2004-12-29", "2014-11-28", "2023-03-20"],
    )
    closer, agree = {}, True
    for r in rows("revised_entries.csv"):
        time = r["quantity"] == "time_ut"
        listed = [
            {
                t.strftime("%H:%M:%S") if time else f"{e[1]:g}"
                for t, e in c.items()
                if str(t.date()) == r["fireball"]
            }
            for c in (old, new)
        ]
        agree &= r["until_may_2025"] in listed[0] and r["since_june_2025"] in listed[1]
        former, present, record = (
            seconds(r[k]) if time else float(r[k])
            for k in ("until_may_2025", "since_june_2025", "independent")
        )
        off = [abs(x - record) if time else abs((x - record + 180) % 360 - 180) for x in (former, present)]
        closer[r["fireball"]] = off
    worse = sorted(k for k, off in closer.items() if off[1] > off[0])
    check(
        f"of {len(closer)} revisions compared with independent records {len(worse)} made the entry worse,"
        " those of "
        + " and ".join(worse),
        agree and len(closer) == 6 and worse == ["2014-11-28", "2023-01-17"],
    )
    late = closer["2023-01-17"][1]
    check(f"17 January 2023: the flash comes {late:.0f} s before the new time", round(late) == 18)
    row = next(
        r
        for r in rows("infrasound_gi_brown.csv")
        if r["fireball_ut"].startswith("2004-12-29") and r["station"] == "I22FR"
    )
    paths = [geodesic(STATIONS["I22FR"][1:], p) for p in flipped["2004-12-29"]]
    values = [round(d / float(row["delay_s"]), 2) for d, _ in paths] + [round(b) for _, b in paths]
    check(
        "29 December 2004: sound at New Caledonia needs %.2f km/s before and %.2f km/s after the change;"
        " expected bearing %d and %d degrees"
        % tuple(values)
        + f", observed {row['observed_bearing']}",
        values + [int(row["observed_bearing"])] == [0.19, 0.32, 20, 60, 58],
    )
    return copies


# ------------------------------------------------------------------ Section 3


def readings():
    """Delay in seconds and observed bearing at each station, from the two published analyses."""
    idc = {
        r["station"]: (
            (datetime.fromisoformat(r["arrival_ut"]) - FLASH).total_seconds(),
            float(r["bearing_deg"]),
        )
        for r in rows("infrasound_idc.csv")
    }
    paper = {
        r["station"]: (float(r["delay_s"]), float(r["observed_bearing"]))
        for r in rows("infrasound_gi_brown.csv")
        if r["fireball_ut"] == str(FLASH)
    }
    return idc, paper


def idc_solution():
    return json.loads((DATA / "idc_solution.json").read_text())


TABLE_2 = """
I36NZ IDC  1112 110.9  365 126.3 0.328  886 250.3 0.797
I36NZ GB   1184 130.0  365 126.3 0.308  886 250.3 0.748
I05AU IDC  9877 111.4 3158 110.4 0.320 2028 110.0 0.205
I05AU GB  10010 112.0 3158 110.4 0.316 2028 110.0 0.203
I22FR IDC 10812 151.4 3210 149.6 0.297 2705 170.1 0.250
I22FR GB  10900 150.0 3210 149.6 0.294 2705 170.1 0.248
I55US IDC 11862  26.5 3662  25.7 0.309 3532   6.8 0.298
I55US GB  11959 337.0 3662  25.7 0.306 3532   6.8 0.295
I07AU IDC 18902 134.5 5595 133.5 0.296 4540 138.7 0.240
I07AU GB  18904 133.0 5595 133.5 0.296 4540 138.7 0.240
"""


def section_published():
    print(
        "\nSection 3.1. Published infrasound (delay, bearing; distance, bearing, mean speed for each"
        " position)"
    )
    idc, paper = readings()
    fit, table = {}, []
    for s, (_, *site) in STATIONS.items():
        for source, (delay, seen) in (("IDC", idc[s]), ("GB", paper[s])):
            line = f"{s} {source:3s} {delay:5.0f} {seen:5.1f}"
            for label, place in (("former", FORMER), ("present", PRESENT)):
                d, b = geodesic(site, place)
                fit[s, source, label] = (float(angle(seen, b)), d / delay)
                line += f" {d:4.0f} {b:5.1f} {d / delay:.3f}"
            table.append(line)
            print("    " + line)
    check("all entries of Table 2", table == TABLE_2.strip().splitlines())
    gaps = []
    for s in ("I55US", "I07AU"):
        place = sensors(s.lower())
        gaps.append(geodesic(STATIONS[s][1:], np.mean(list(place.values()), axis=0))[0])
    check(
        "station positions from the bulletin lie %.1f km (I55US) and %.1f km (I07AU) from the centres of the"
        " open arrays"
        % tuple(gaps),
        [round(g, 1) for g in gaps] == [1.0, 0.1],
    )
    others = rows("comparison_detections.csv")
    speeds = np.array([float(r["mean_speed_km_s"]) for r in others])
    errors = np.array([abs(float(r["bearing_error_deg"])) for r in others])
    check(
        f"{len(speeds)} detections of other fireballs at these stations: mean speed {speeds.min():.2f} to"
        f" {speeds.max():.2f} km/s, median {np.median(speeds):.2f} km/s",
        [len(speeds)] + [round(v, 2) for v in (speeds.min(), speeds.max(), np.median(speeds))]
        == [36, 0.22, 0.33, 0.29],
    )
    check(
        f"their bearings miss the expected ones by {np.median(errors):.1f} degrees in the median and by"
        f" {errors.max():.0f} at most",
        (np.median(errors), errors.max()) == (3.5, 15),
    )
    inside = [v for (s, q, label), (_, v) in fit.items() if label == "former"]
    check(
        f"former position: all ten readings give {min(inside):.2f} to {max(inside):.2f} km/s, inside that"
        " range",
        len(inside) == 10 and speeds.min() < min(inside) and max(inside) < speeds.max(),
    )
    four = [fit[s, "IDC", "former"] for s in STATIONS if s != "I36NZ"]
    off, v = max(abs(q[0]) for q in four), [q[1] for q in four]
    check(
        f"former position: four IDC bearings agree within {off:.1f} degrees at {min(v):.2f} to {max(v):.2f}"
        f" km/s, the one at the Chatham Islands is {abs(fit['I36NZ', 'IDC', 'former'][0]):.0f} degrees off",
        off < 2 and round(abs(fit["I36NZ", "IDC", "former"][0])) == 15,
    )
    for s, printed in (
        ("I36NZ", [(139, 0.80), (120, 0.75)]),
        ("I05AU", [(1, 0.21), (2, 0.20)]),
        ("I22FR", [(19, 0.25), (20, 0.25)]),
    ):
        pair = [fit[s, q, "present"] for q in ("IDC", "GB")]
        check(
            "present position, %s: %.0f and %.0f degrees off, %.2f and %.2f km/s"
            % (STATIONS[s][0], abs(pair[0][0]), abs(pair[1][0]), pair[0][1], pair[1][1]),
            [(round(abs(a)), round(v, 2)) for a, v in pair] == printed,
        )
    slow = max(fit["I05AU", q, "present"][1] for q in ("IDC", "GB"))
    check(
        "Hobart: both speeds from the present position are below those of the 36 detections",
        slow < speeds.min(),
    )
    wrong = [abs(fit["I55US", "GB", p][0]) for p in ("former", "present")]
    check(
        "Windless Bight: the bearing of 337 degrees misses the former position by %.0f and the present one by"
        " %.0f degrees"
        % tuple(wrong),
        [round(w) for w in wrong] == [49, 30],
    )
    return idc, paper, speeds


def misfit(place, obs, speed):
    """The sum of Eq. (1): bearings good to 5 degrees, 12 at the nearest station, mean speeds to 0.02 km/s."""
    total = 0
    for s, (delay, seen) in obs.items():
        d, b = geodesic(STATIONS[s][1:], (place[0], (place[1] + 180) % 360 - 180))
        total += (angle(seen, b) / (12 if s == "I36NZ" else 5)) ** 2
        total += ((d / delay - speed) / 0.02) ** 2 if speed else 0
    return float(total)


def locate(obs, speed):
    """Position with the smallest misfit, and that misfit."""
    start = min(
        ((a, o) for a in range(-70, -19, 5) for o in range(150, 211, 5)), key=lambda x: misfit(x, obs, speed)
    )
    best = minimize(misfit, start, (obs, speed), "Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-6})
    return float(best.x[0]), float((best.x[1] + 180) % 360 - 180), float(best.fun)


def section_location(idc, paper):
    print("\nSection 3.2. Position from the sound alone")
    solution = idc_solution()
    place = (solution["latitude"], solution["longitude"])
    d = [geodesic(place, p)[0] for p in (FORMER, PRESENT)]
    check(
        f"IDC solution {-place[0]:.2f} S {-place[1]:.2f} W: {d[0]:.0f} km from the former and {d[1]:.0f} km"
        " from the present position",
        [round(x) for x in d] == [96, 1213],
    )

    def ellipse(p):
        dist, azi = geodesic(place, p)
        t = np.radians(azi - solution["azimuth_deg"])
        return np.hypot(
            dist * np.cos(t) / solution["semi_major_km"], dist * np.sin(t) / solution["semi_minor_km"]
        )

    size = [ellipse(p) for p in (FORMER, PRESENT, REVERSED)]
    check(
        "in units of its error ellipse the former position lies at %.2f, the present one at %.1f and"
        " 46.1 S 172.7 W at %.1f"
        % tuple(size),
        [round(size[0], 2), round(size[1], 1), round(size[2], 1)] == [0.85, 7.0, 1.2],
    )
    early = (FLASH - datetime.strptime(solution["origin_time_ut"], "%Y-%m-%dT%H:%M:%S.%f")).total_seconds()
    ahead = [paper[s][0] - idc[s][0] for s in STATIONS]
    check(
        f"its origin time is {early:.0f} s before the flash, with an uncertainty of"
        f" {solution['time_uncertainty_s']:.0f} s",
        (round(early), round(solution["time_uncertainty_s"])) == (501, 502),
    )
    check(
        f"the IDC arrivals precede those of Gi and Brown by {min(ahead):.0f} to {max(ahead):.0f} s",
        (min(ahead), max(ahead)) == (2, 133),
    )

    sets = {
        "IDC readings": idc,
        "Gi and Brown without I55US": {s: v for s, v in paper.items() if s != "I55US"},
    }

    def solutions(sets, speeds):
        found = []
        for label, obs in sets.items():
            for speed in speeds:
                *p, least = locate(obs, speed)
                found.append((geodesic(p, FORMER)[0], geodesic(p, PRESENT)[0], least))
                how = f"{speed:.3f} km/s" if speed else "bearings only"
                print(
                    f"    {label:29s} {how:13s} {-p[0]:.1f} S {-p[1]:.1f} W, {found[-1][0]:.0f} km from the"
                    f" former, {found[-1][1]:.0f} km from the present position, misfit {least:.1f}"
                )
        a, b, least = np.array(found).T
        return [round(float(v)) for v in (a.min(), a.max(), b.min(), b.max(), least.max())]

    six = solutions(sets, (0.285, 0.300, 0.315))[:4]
    check(
        "the six solutions lie %d to %d km from the former and %d to %d km from the present position"
        % tuple(six),
        six == [27, 63, 1076, 1159],
    )
    sums = [misfit(p, obs, 0.300) for p in (FORMER, PRESENT) for obs in sets.values()]
    check(
        "for 0.300 km/s the misfit is %.1f and %.1f at the former and %.0f and %.0f at the present position"
        % tuple(sums),
        [round(sums[0], 1), round(sums[1], 1), round(sums[2]), round(sums[3])] == [5.1, 1.1, 819, 660],
    )
    alone = solutions(sets, (None,))[:4]
    check(
        "the bearings alone put the source %d and %d km from the former and %d and %d km from the present"
        " position"
        % tuple(alone),
        alone == [65, 75, 1160, 1186],
    )
    worst = solutions({"Gi and Brown with 337 degrees": paper}, (0.300,))[4]
    check(f"with the bearing of 337 degrees no position fits, the smallest misfit is {worst}", worst == 92)


def sensors(name):
    """Latitude and longitude of each sensor of an array."""
    lines = (DATA / f"{name}_sensors.txt").read_text().splitlines()[1:]
    return {q[1]: (float(q[4]), float(q[5])) for q in (line.split("|") for line in lines)}


class Array:
    """Recording of an infrasound array, searched in windows of 100 s between 0.1 and 0.5 Hz."""

    rate, window, step = 4, 100, 25
    speeds = np.array([0.30, 0.31, 0.32, 0.325, 0.33, 0.34, 0.35, 0.36, 0.38, 0.40, 0.43])

    def __init__(self, name, start, end, skip=()):
        stream = obspy.read(str(DATA / f"{name}_2014-11-28.mseed")).merge(method=1)
        t0, n = obspy.UTCDateTime(FLASH) + 60 * start, (end - start) * 60 * self.rate
        self.names, waves = [], []
        for trace in stream:
            if np.ma.is_masked(trace.data) or trace.stats.station in skip:
                continue
            trace.data = np.asarray(trace.data, float) - np.mean(trace.data)
            trace.filter("bandpass", freqmin=0.05, freqmax=1.5, corners=4, zerophase=True)
            times = trace.times() + float(trace.stats.starttime - t0)
            waves.append(np.interp(np.arange(n) / self.rate, times, trace.data))
            self.names.append(trace.stats.station)
        self.waves = np.array(waves)
        place = np.array([sensors(name)[s] for s in self.names])
        centre = place.mean(0)
        self.east = (place[:, 1] - centre[1]) * 111.32 * np.cos(np.radians(centre[0]))
        self.north = (place[:, 0] - centre[0]) * 110.57
        freq = np.fft.rfftfreq(self.window * self.rate, 1 / self.rate)
        self.band = (freq >= 0.1) & (freq <= 0.5)
        self.freq = freq[self.band]
        self.after = np.arange(60 * start, 60 * end - self.window + 1, self.step) + self.window / 2

    def lead(self, bearing, speed):
        """Seconds by which a wave from this bearing reaches each sensor before the centre of the array."""
        a = np.radians(bearing)
        return (self.east * np.sin(a) + self.north * np.cos(a)) / speed

    def spectra(self, k):
        """Spectrum of each sensor in window k, all with the same power."""
        length = self.window * self.rate
        part = self.waves[:, k * self.step * self.rate :][:, :length]
        s = np.fft.rfft((part - part.mean(1, keepdims=True)) * np.hanning(length), axis=1)[:, self.band]
        return s / np.sqrt((np.abs(s) ** 2).sum(1, keepdims=True))

    def ratios(self):
        """F ratio of the best beam for every window and every whole degree of bearing."""
        lead = np.array([[self.lead(b, v) for v in self.speeds] for b in range(360)])
        shift = np.exp(-2j * np.pi * lead[..., None] * self.freq)
        count, out = len(self.names), []
        for k in range(len(self.after)):
            s = self.spectra(k)
            share = (np.abs((shift * s).sum(2)) ** 2).sum(2) / (count * (np.abs(s) ** 2).sum())
            out.append(((count - 1) * share / (1 - share)).max(1))
        return np.array(out)


def interval(station):
    """Start and end of the signal of 28 November 2014 in the table of Gi and Brown, s after the flash."""
    row = next(
        r
        for r in rows("infrasound_gi_brown.csv")
        if r["station"] == station and r["fireball_ut"] == str(FLASH)
    )
    return float(row["delay_s"]), float(row["delay_s"]) + float(row["duration_s"])


def health():
    """What is wrong with two sensors at Windless Bight."""
    skip = ("I55H4", "I55H6")
    every, good = Array("i55us", 150, 260), Array("i55us", 150, 260, skip)
    level = every.waves.std(1)
    level = dict(zip(every.names, level / np.median(level)))
    ratio = good.ratios()
    k, bearing = np.unravel_index(ratio.argmax(), ratio.shape)
    spectra, lead = every.spectra(k), every.lead(bearing, 0.325)
    spectra = spectra * np.exp(-2j * np.pi * np.outer(lead, every.freq))
    shifts, late = np.arange(-3, 3.001, 0.01), {}
    for i, name in enumerate(every.names):
        rest = [j for j, n in enumerate(every.names) if n not in skip and n != name]
        match = np.dot(
            np.exp(2j * np.pi * np.outer(shifts, every.freq)), spectra[i] * spectra[rest].sum(0).conj()
        )
        late[name] = shifts[match.real.argmax()]
    return level, late, float(ratio[k, bearing]), int(bearing)


def section_raw():
    print("\nSection 3.3. Raw recordings at two stations, all directions searched")
    level, late, clean, bearing = health()
    others = [abs(v) for s, v in late.items() if s not in ("I55H4", "I55H6")]
    check(
        f"I55US: sensor I55H6 records {level['I55H6']:.2f} of the usual level, I55H4 is"
        f" {-late['I55H4']:.1f} s ahead of the wave front, the other six fit it to {max(others):.1f} s",
        level["I55H6"] < 0.1 and round(-late["I55H4"], 1) == 1.0 and max(others) < 0.25,
    )
    check(
        f"I55US: {bearing} degrees and F = {clean:.1f} without these two",
        (bearing, round(clean, 1)) == (24, 19.1),
    )
    for name, start, end, printed in (
        ("i55us", 150, 260, (22, 8.1, 202, 26, 7, 9, 51, 125)),
        ("i07au", 200, 375, (135, 14.5, 317, 134, 139, 13, 30, 105)),
    ):
        s = name.upper()
        array = Array(name, start, end)
        table = array.ratios()
        k, bearing = np.unravel_index(table.argmax(), table.shape)
        ratio, after = table[k, bearing], array.after[k] / 60
        due = [round(geodesic(STATIONS[s][1:], p)[1]) for p in (FORMER, PRESENT)]
        check(
            f"{s}: strongest beam from {bearing} degrees, F = {ratio:.1f}, {after:.0f} minutes after the"
            f" flash; former position at {due[0]}, present at {due[1]} degrees",
            (bearing, round(ratio, 1), round(after), *due) == printed[:5],
        )
        usual = float(np.median(table.max(1)))
        check(
            f"{s}: median ratio of the strongest beam over all windows {usual:.1f}",
            round(usual, 1) == {"I55US": 2.4, "I07AU": 2.1}[s],
        )
        days = [r for r in rows("array_control_days.csv") if r["station"] == s]
        source = sum(float(r["f_ratio_within_5_deg_of_source"]) >= ratio for r in days)
        anywhere = sum(float(r["best_f_ratio"]) >= ratio for r in days)
        check(
            f"{s}: a beam as strong from within 5 degrees of the source on {source} of {len(days)} other"
            f" days, from any direction on {anywhere}",
            (source, anywhere, len(days)) == printed[5:],
        )
        if s == "I55US":
            false = table[:, near(337, 10)].max(1)
            first, last = interval(s)
            during = (array.after >= first) & (array.after <= last)
            check(
                f"I55US: within 10 degrees of 337 the ratio stays at or below {false.max():.1f}, and at or"
                f" below {false[during].max():.1f} in the interval given by Gi and Brown",
                [round(false.max(), 1), round(false[during].max(), 1)] == [2.6, 2.0],
            )
            centre = np.mean(list(sensors(name).values()), axis=0)
            d, b = geodesic(centre, EREBUS)
            check(
                f"Mount Erebus lies {d:.0f} km from the array at {b:.0f} degrees, within 4 degrees of 337",
                round(d) == 25 and abs(angle(337, b)) < 4,
            )
        else:
            d = geodesic(STATIONS[s][1:], PRESENT)[0]
            silent = (array.after >= d / 0.33) & (array.after <= 300 * 60)
            quiet = table[silent][:, near(due[1], 5)].max()
            check(
                f"I07AU: from {d / 0.33 / 60:.0f} to 300 minutes the ratio within 5 degrees of the present"
                f" position stays at or below {quiet:.1f}",
                (round(d / 0.33 / 60), round(quiet, 1)) == (229, 3.7),
            )


# ------------------------------------------------------------------ Section 4


def envelope(station, low, high):
    """Seconds after the flash and 5 s root mean square of the ground motion, in units of its median."""
    trace = obspy.read(str(DATA / f"{station}_2014-11-28.mseed")).merge(fill_value="interpolate")[0]
    trace.detrend("demean").filter("bandpass", freqmin=low, freqmax=high, corners=4, zerophase=True)
    second = int(round(trace.stats.sampling_rate))
    level = np.sqrt(np.convolve(trace.data.astype(float) ** 2, np.ones(5 * second) / (5 * second), "same"))
    n = len(level) // second
    level = level[: n * second].reshape(n, second).max(1)
    return trace.stats.starttime - obspy.UTCDateTime(FLASH) + np.arange(n), level / np.median(level)


def section_south_island():
    """Five seismometers nearer to the present position: its sound, and earthquakes for the signals at CTZ."""
    far, low, high, late = {}, {}, {}, {}
    for name, place in SOUTH_ISLAND.items():
        far[name] = geodesic(place, PRESENT)[0]
        for band, store in (((2, 8), low), ((8, 40), high)):
            seconds, level = envelope(name, *band)
            store[name] = level[(seconds >= far[name] / 0.33) & (seconds <= far[name] / 0.22)].max()
            if band == (2, 8):
                late[name] = level[(seconds >= 20 * 60) & (seconds <= 30 * 60)].max()
                quake = level[(seconds >= 69 * 60) & (seconds <= 71 * 60)].max() if name == "mqz" else None
        print(
            f"    {name.upper()} {far[name]:.0f} km from the present position, highest level when its sound"
            f" was due: {low[name]:.1f} (2 to 8 Hz), {high[name]:.1f} (8 to 40 Hz); from 20 to 30 minutes"
            f" {late[name]:.1f}"
        )
        if quake:
            check(
                f"MQZ: {quake:.1f} times the usual level in the earthquake at 69 to 70 minutes, but at most"
                f" {late[name]:.1f} times from 20 to 30 minutes",
                [round(float(quake), 1), round(float(late[name]), 1)] == [6.3, 1.4],
            )
    check(
        f"five seismometers {min(far.values()):.0f} to {max(far.values()):.0f} km from the present position"
        f" stay at or below {max(low.values()):.1f} times the usual level when its sound was due",
        [round(min(far.values())), round(max(far.values())), round(float(max(low.values())), 1)]
        == [165, 279, 2.6],
    )
    bursts = sorted(name for name in high if high[name] > 3)
    check(
        "bursts above 8 Hz in that interval at " + ", ".join(bursts).upper(), bursts == ["mqz", "odz", "syz"]
    )


def section_seismometer():
    print("\nSection 4. Ground motion at CTZ, Chatham Islands")
    seconds, whole = envelope("ctz", 2, 8)
    window = (seconds >= 18.9 * 60) & (seconds <= 24.5 * 60)  # as for the other nights
    t, level = seconds[window], whole[window]
    second = level.argmax()
    first = np.where(np.abs(t - t[second]) > 45, level, 0).argmax()
    (t1, a1), (t2, a2) = sorted([(t[first], level[first]), (t[second], level[second])])
    clock = [(FLASH + timedelta(seconds=float(x))).strftime("%H:%M:%S") for x in (t1, t2)]
    check(
        f"two signals, {a1:.0f} and {a2:.0f} times the usual level, {t1 / 60:.1f} and {t2 / 60:.1f} minutes"
        f" after the flash ({clock[0]}, {clock[1]})",
        [round(a1), round(a2), round(t1 / 60, 1), round(t2 / 60, 1)] == [11, 16, 22.4, 24.3],
    )
    d = [geodesic(CTZ, p)[0] for p in (FORMER, PRESENT, STATIONS["I36NZ"][1:])]
    check(
        f"CTZ stands {d[2]:.0f} km from the infrasound station and {d[0]:.0f} km from the former position",
        (round(d[2]), round(d[0])) == (23, 386),
    )
    speeds = [d[0] / t1, d[0] / t2, d[1] / t1, d[1] / t2]
    check(
        "mean speed %.2f and %.2f km/s from the former, %.2f and %.2f km/s from the present position"
        % tuple(speeds),
        [round(v, 2) for v in speeds] == [0.29, 0.26, 0.66, 0.61],
    )
    first, last = interval("I36NZ")
    check(
        f"both signals fall between {first / 60:.1f} and {last / 60:.1f} minutes, when the sound passed the"
        " infrasound station",
        [round(first / 60, 1), round(last / 60, 1)] == [19.7, 25.6] and first < t1 < t2 < last,
    )
    due = (seconds >= d[1] / 0.33) & (seconds <= d[1] / 0.22)
    check(
        f"from {d[1] / 0.33 / 60:.0f} to {d[1] / 0.22 / 60:.0f} minutes, when sound from the present position"
        f" was due, at most {whole[due].max():.1f} times the usual level",
        [round(d[1] / v / 60) for v in (0.33, 0.22)] == [45, 67] and round(whole[due].max(), 1) == 2.4,
    )
    section_south_island()
    nights = [float(r["loudest_over_background"]) for r in rows("ctz_control_nights.csv")]
    count = sum(v >= a2 for v in nights)
    check(
        f"as loud in the same minutes of {count} of {len(nights)} other nights",
        (count, len(nights)) == (4, 599),
    )

    model, quakes, gaps = TauPyModel("iasp91"), rows("earthquakes.csv"), []
    for q in quakes:
        origin = (datetime.fromisoformat(q["time_ut"]) - FLASH).total_seconds()
        d = geodesic(CTZ, (float(q["latitude"]), float(q["longitude"])))[0]
        waves = model.get_travel_times(
            max(float(q["depth_km"]), 0), d / 111.19, ["P", "p", "S", "s", "PP", "SS", "PKP", "PKIKP", "SKS"]
        )
        gaps.append(
            (min(abs(origin + w.time - x) for w in waves for x in (t1, t2)), q["magnitude"], d, q["place"])
        )
    gap, magnitude, d, place = min(gaps)
    print(f"    closest: {gap:.0f} s, magnitude {magnitude}, {d:,.0f} km away, {place}")
    check(
        f"none of {len(quakes)} earthquakes listed from 08:30 to 12:20 UT had a wave due within 25 s of"
        " either signal",
        len(quakes) == 15 and min(gaps)[0] > 25,
    )


# ------------------------------------------------------------------ Section 5


def section_limits(idc, paper, speeds):
    print("\nSection 5. Limits")
    solution = idc_solution()
    d = geodesic(REVERSED, FORMER)[0], geodesic(REVERSED, (solution["latitude"], solution["longitude"]))[0]
    check(
        f"46.1 S 172.7 W lies {d[0]:.0f} km from the former position and {d[1]:.0f} km from the IDC solution",
        [round(x) for x in d] == [33, 120],
    )
    path, b = geodesic(STATIONS["I36NZ"][1:], REVERSED)
    delay, seen = idc["I36NZ"]
    check(
        f"46.1 S 172.7 W: the IDC reading at the Chatham Islands is {abs(angle(seen, b)):.0f} degrees off and"
        f" needs {path / delay:.2f} km/s, more than any of the 36 detections",
        (round(abs(float(angle(seen, b)))), round(path / delay, 2)) == (20, 0.35)
        and path / delay > speeds.max(),
    )
    noise = {r["station"]: float(r["signal_to_noise"]) for r in rows("infrasound_idc.csv")}
    early = paper["I36NZ"][0] - delay
    check(
        f"this reading has a signal-to-noise ratio of {noise['I36NZ']}, the lowest of the five, and was taken"
        f" {early:.0f} s before that of Gi and Brown",
        noise["I36NZ"] == 1.0 and min(noise, key=noise.get) == "I36NZ" and early == 72,
    )
    rest = [
        geodesic(STATIONS[s][1:], REVERSED)[0] / obs[s][0]
        for obs in (idc, paper)
        for s in STATIONS
        if obs is paper or s != "I36NZ"
    ]
    check(
        f"46.1 S 172.7 W: the other nine readings need {min(rest):.2f} to {max(rest):.2f} km/s",
        len(rest) == 9 and [round(min(rest), 2), round(max(rest), 2)] == [0.30, 0.32],
    )

    table = json.loads((DATA / "cneos_2025-06-29.json").read_text())
    e = next(e for e in (dict(zip(table["fields"], r)) for r in table["data"]) if e["date"] == str(FLASH))
    start = earth_fixed(*FORMER, float(e["alt"]))
    velocity = np.array([float(e[k]) for k in ("vx", "vy", "vz")])
    path, span = [geodetic(start + velocity * s) for s in np.arange(-15, 15, 0.01)], []
    for height in (100, 20):
        point = min(path, key=lambda p: abs(p[2] - height))[:2]
        span.append(round(geodesic(STATIONS["I36NZ"][1:], point)[1]))
    check(
        f"seen from the Chatham Islands the path between 20 and 100 km altitude spans {span[1]} to {span[0]}"
        " degrees",
        span == [135, 125],
    )

    shift = np.arange(-1800, 1801, 5.0)  # trial time of the source, seconds after the flash
    limits = []
    for obs in (idc, paper):
        cost = 0
        for s, (delay, _) in obs.items():
            v = geodesic(STATIONS[s][1:], FORMER)[0] / (delay - shift)
            cost = cost + ((v - speeds.mean()) / speeds.std(ddof=1)) ** 2
        inside = shift[cost <= cost.min() + 2.71]
        limits += [int(inside[0]), int(inside[-1])]
    check(
        "for the former position the arrival times date the source to %d to %d s (IDC) and %d to %+d s"
        " (Gi and Brown) from the flash, in nine of ten cases"
        % tuple(limits),
        limits == [-320, -20, -245, 55],
    )
    y = [earth_fixed(*p, 26.1)[1] for p in (PRESENT, REVERSED)]
    check(
        f"second Earth-fixed coordinate: {y[0]:+.0f} km for 172.7 E, {y[1]:+.0f} km for 172.7 W",
        [round(v) for v in y] == [565, -565],
    )


# ------------------------------------------------------------------ Figure


def figure(idc, paper):
    import logging
    import matplotlib

    matplotlib.use("Agg")
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    import matplotlib.pyplot as plt

    ink, warm, grey, land = "#173757", "#c8501e", "#6b6b6b", "#e6e6e6"
    plt.rcParams.update(
        {
            "font.family": "cmr10",
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "font.size": 9.5,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
        }
    )
    centre = np.radians([-49, 170])

    def project(lat, lon):
        """Lambert azimuthal equal-area projection, in units of 1000 km."""
        lat, lon = np.radians(lat), np.radians(lon) - centre[1]
        k = (
            np.sqrt(
                2
                / np.maximum(
                    1 + np.sin(centre[0]) * np.sin(lat) + np.cos(centre[0]) * np.cos(lat) * np.cos(lon), 0.02
                )
            )
            * 6.371
        )
        return k * np.cos(lat) * np.sin(lon), k * (
            np.cos(centre[0]) * np.sin(lat) - np.sin(centre[0]) * np.cos(lat) * np.cos(lon)
        )

    fig, (a, b) = plt.subplots(
        1, 2, figsize=(6.26, 3.1), gridspec_kw={"width_ratios": [1.12, 1], "wspace": 0.24}
    )
    fig.subplots_adjust(0, 0, 1, 1)
    coast = np.load(DATA / "coastline.npz")
    edges = np.r_[0, np.cumsum(coast["n"])]
    for i, j in zip(edges, edges[1:]):
        a.fill(
            *project(coast["xy"][i:j, 1].astype(float), coast["xy"][i:j, 0].astype(float)), color=land, lw=0
        )
    offset = {
        "I07AU": (0.15, 0.15, "left"),
        "I05AU": (-0.2, -0.12, "right"),
        "I22FR": (0.15, 0.1, "left"),
        "I36NZ": (0.14, 0.42, "left"),
        "I55US": (0.2, -0.05, "left"),
    }
    for s, (name, lat, lon) in STATIONS.items():
        far = np.linspace(0, geodesic((lat, lon), FORMER)[0] + 330, 200) / 6371
        for bearing, style in ((idc[s][1], "-"), (paper[s][1], (0, (4, 2.5)))):
            if bearing == 337:  # discussed in Section 3.3
                continue
            p, z = np.radians(lat), np.radians(bearing)
            y = np.arcsin(np.sin(p) * np.cos(far) + np.cos(p) * np.sin(far) * np.cos(z))
            x = np.radians(lon) + np.arctan2(
                np.sin(z) * np.sin(far) * np.cos(p), np.cos(far) - np.sin(p) * np.sin(y)
            )
            a.plot(*project(np.degrees(y), np.degrees(x)), color=ink, lw=0.8, ls=style)
        px, py = project(lat, lon)
        a.plot(px, py, "^", ms=5, color=ink)
        dx, dy, side = offset[s]
        a.text(
            px + dx,
            py + dy,
            name.replace("Chatham ", "Chatham\n"),
            ha=side,
            va="center",
            fontsize=8.5,
            linespacing=1.1,
        )
    px, py = project(*FORMER)
    a.plot(px, py, "o", ms=7, color=warm, zorder=5)
    a.text(
        px + 0.27,
        py - 0.33,
        "former\nposition",
        ha="left",
        va="top",
        color=warm,
        fontsize=8.5,
        linespacing=1.1,
    )
    px, py = project(*PRESENT)
    a.plot(px, py, "o", ms=6.5, mfc="white", mec=warm, mew=1.4, zorder=5)
    a.text(
        px - 0.18,
        py - 0.2,
        "present\nposition",
        ha="right",
        va="top",
        color=warm,
        fontsize=8.5,
        linespacing=1.1,
    )
    a.set(aspect="equal", xlim=(-4.35, 3.65), ylim=(-3.55, 3.3), xticks=[], yticks=[])
    a.set_title("(a) Direction of the sound", loc="left", fontsize=9.5)

    t, level = envelope("ctz", 2, 8)
    for place, colour, alpha, tone, label in (
        (FORMER, warm, 0.22, warm, "former\nposition"),
        (PRESENT, grey, 0.22, "#4a4a4a", "present\nposition"),
    ):
        d = geodesic(CTZ, place)[0]
        b.axvspan(d / 0.33 / 60, d / 0.22 / 60, color=colour, alpha=alpha, lw=0)
        x, side = (
            (d / 0.22 / 60 + 0.8, "left") if place is FORMER else ((d / 0.33 + d / 0.22) / 120, "center")
        )
        b.text(x, 23.6, label, ha=side, va="top", color=tone, fontsize=8.5, linespacing=1.1)
    b.text(77.5, 4.9, "earthquake", ha="right", va="bottom", color=ink, fontsize=8.5)
    b.plot(t / 60, level, color=ink, lw=0.8)
    b.set(
        xlim=(0, 78),
        ylim=(0, 24),
        xticks=range(0, 71, 10),
        yticks=range(0, 21, 5),
        xlabel="minutes after the flash",
        ylabel="ground motion / usual level",
    )
    b.spines[["top", "right"]].set_visible(False)
    b.set_title("(b) Seismometer on the Chatham Islands", loc="left", fontsize=9.5)
    fig.canvas.draw()
    box = a.get_position()
    b.set_position([b.get_position().x0, box.y0, b.get_position().width, box.height])
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(
        HERE / "figures" / "sound.pdf",
        bbox_inches="tight",
        pad_inches=0.03,
        metadata={"CreationDate": None, "Creator": None, "Producer": None},
    )
    print("\nfigures/sound.pdf written")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figure")
    arguments = parser.parse_args()
    section_entry()
    idc, paper, speeds = section_published()
    section_location(idc, paper)
    section_raw()
    section_seismometer()
    section_limits(idc, paper, speeds)
    if arguments.figures:
        figure(idc, paper)
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
