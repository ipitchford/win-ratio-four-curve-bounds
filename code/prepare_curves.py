"""Rebuild exact Kaplan–Meier and graph-derived plug-in curves used in the two examples.

Run `python code/fetch_winkm_inputs.py` first: the WinKM graph coordinates and
risk tables are downloaded from the pinned upstream commit, not redistributed.
Every rebuilt curve file is compared with its recorded SHA-256 digest.
"""
import csv
import hashlib
import sys
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
FIELDS = ["case", "arm", "time", "os", "efs"]
CASES = {"colon": ("rfs", 7), "hfaction": ("hfs", 4)}
EXPECTED = {
    "raw_km.csv": "d74feeaa122e404ef1a15a61b62da39ca4bc2fb9e6a09765b49c35c0264a00a1",
    "digitised_unadjusted.csv": "eb9fb8f1bb086387dc77c966b928b18ac7e91ee20007bd93fb2440b722df4c8d",
    "digitised_efs_down.csv": "dd20004c0a13b95f5f04e3df90415e992dcb1f6294e7c61468aa96b64366a026",
    "digitised_os_up.csv": "53f575b5d9b1ca1c8932dc4de401f4a3ff97c9923c707fcd62b3975d64b4a375",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def output(name, rows):
    with (DATA / name).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(FIELDS)
        w.writerows(rows)


def km_curves():
    with (DATA / "risk_sets.csv").open() as src:
        counts = list(csv.DictReader(src))
    for case, (_, last) in CASES.items():
        with (DATA / "coordinates" / (case + "_risk_table.csv")).open() as src:
            published = list(csv.DictReader(src))
        for arm in (0, 1):
            arm_rows = [r for r in counts if r["case"] == case and int(r["arm"]) == arm]
            exits = {Q(4 * int(r["day"]), 1461): r for r in arm_rows}
            sizes = {}
            for r in published:
                endpoint = {"os": "os", "pfs": "efs"}[r["endpoint"]]
                observed = sum(int(row[endpoint + "_events"]) + int(row[endpoint + "_censored"])
                               for t, row in exits.items() if t >= Q(r["time"]))
                require(observed == int(r[("ctr", "trt")[arm]]), "Published risk table differs")
            survival = {"os": Q(1), "efs": Q(1)}
            for t in sorted(set(exits) | {Q(i) for i in range(last + 1)}):
                if t > last:
                    break
                if t in exits:
                    r = exits[t]
                    for e in survival:
                        n, d, c = (int(r[e + "_" + key]) for key in ("risk", "events", "censored"))
                        require(d >= 0 and c >= 0 and d + c <= n, "invalid counts")
                        if e in sizes:
                            require(n == sizes[e], "risk set does not chain")
                        sizes[e] = n - d - c
                        if d:
                            survival[e] *= Q(n - d, n)
                require(survival["efs"] <= survival["os"], (case, arm, t))
                yield case, arm, str(t), survival["os"], survival["efs"]


def cleaned_coordinates(path, arm):
    tag = ("ctr", "trt")[arm]
    points = []
    with path.open() as src:
        for r in csv.DictReader(src):
            x, y = (r[k + "_" + tag] for k in ("time", "surv"))
            if not x and not y:
                continue
            if not x or not y:
                raise ValueError("Incomplete digitised coordinate")
            points.append((Q(x), Q(y)))
    points.sort(key=lambda p: p[0])
    bounded = Q(1)
    values = defaultdict(list)
    values[Q(0)].append(Q(1))
    for t, y in points:
        require(t >= 0, "negative time")
        bounded = min(bounded, max(0, min(y, 1)))
        values[t].append(bounded)
    times = sorted(values)
    return times, [sum(values[t]) / len(values[t]) for t in times]


def interpolate(series, t):
    times, vals = series
    i = bisect_left(times, t)
    if i == len(times):
        return vals[-1]
    if times[i] == t or i == 0:
        return vals[i]
    return vals[i-1] + (vals[i] - vals[i-1]) * (t - times[i-1]) / (times[i] - times[i-1])


def digitised_curves():
    for case, (specific, last) in CASES.items():
        series = {(arm, ep): cleaned_coordinates(DATA / "coordinates" / (case + "_" + suffix + ".csv"), arm)
                  for arm in (0, 1) for ep, suffix in [("os", "os"), ("efs", specific)]}
        grid = sorted({Q(i) for i in range(last + 1)} |
                      {t for (xs, _) in series.values() for t in xs if t <= last})
        for arm in (0, 1):
            for t in grid:
                os = interpolate(series[arm, "os"], t)
                efs = interpolate(series[arm, "efs"], t)
                yield case, arm, t, os, efs


if __name__ == "__main__":
    output("raw_km.csv", km_curves())
    points = list(digitised_curves())
    output("digitised_unadjusted.csv", points)
    # Project only the part that violates EFS <= OS; two one-sided sensitivity analyses.
    output("digitised_efs_down.csv", [(c, a, t, o, min(o, e)) for c, a, t, o, e in points])
    output("digitised_os_up.csv", [(c, a, t, max(o, e), e) for c, a, t, o, e in points])
    for case in CASES:
        for arm in (0, 1):
            diffs = [(t, e - o) for c, a, t, o, e in points if c == case and arm == a and e > o]
            print(case, arm, len(diffs), 'positive EFS–OS differences; largest',
                  format(float(max([d for t, d in diffs], default=0)), '.10g'),
                  'probability units')
    for name, digest in EXPECTED.items():
        if hashlib.sha256((DATA / name).read_bytes()).hexdigest() != digest:
            sys.exit("FAIL: rebuilt " + name + " differs from the recorded digest")
    print("PASS: all four curve files rebuilt byte for byte.")
