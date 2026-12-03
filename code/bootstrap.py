"""Approximate sampling layer: patient bootstrap of the two sharp endpoints.

From the bundle root:  python code/bootstrap.py [--reps 4000] [--seed 20261203] [--write]

Participants are resampled with replacement within each arm (data/patient_exits.csv).
For each resample the four Kaplan-Meier curves and both sharp ratio endpoints are
recomputed at every reported horizon.  The reported interval for the identified
range is [2.5% quantile of the lower endpoint, 97.5% quantile of the upper
endpoint], a nominal 95% percentile limit for the identified range at each horizon; it
covers the range with probability about 95% or more only if the two one-sided
bootstrap endpoint limits are valid, which is not established here (the
endpoints involve running minima and positive parts).  The script also reports the bootstrap proportion of
resamples in which the lower endpoint exceeds one, and a familywise version that
requires all horizons of a study at once (95% simultaneous via the bootstrap
distribution of the largest standardised endpoint deviation on the log scale).
Finally a joint 95% sup-t bootstrap band for all four curves over the whole
window is propagated through the band-propagation proposition, giving outer
ratio limits for every horizon at once (columns band_*), nominal in the same sense.

The pseudo-random stream is Python's Mersenne Twister with a fixed seed, so the
resamples are identical on every platform; floating-point summaries are compared
with a declared relative tolerance of 1e-6.
"""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from random import Random
import csv
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bands import (CASES, DAYS, CheckFailed, check, monotone_lower, monotone_upper,  # noqa: E402
                   outer_pair, rank_cdf, strict_win, tiers)

ROOT = Path(__file__).resolve().parents[1]


def ratio(w, l):
    """W/L; positive over zero is infinite, zero over zero undefined (nan)."""
    if l > 0:
        return w / l
    return float("inf") if w > 0 else float("nan")


def km(patients, day_key, flag_key, grid):
    """Cumulative incidence 1 - S on grid days (right-continuous product limit)."""
    exits = defaultdict(lambda: [0, 0])
    for p in patients:
        exits[p[day_key]][0] += p[flag_key]
        exits[p[day_key]][1] += 1
    risk, s, out, keys, k = len(patients), 1.0, [], sorted(exits), 0
    for d in grid:
        while k < len(keys) and keys[k] <= d:
            events, leaving = exits[keys[k]]
            if events:
                s *= (risk - events) / risk
            risk -= leaving
            k += 1
        out.append(1 - s)
    return out


def endpoints(arms, years):
    taus = [round(y * DAYS) for y in years]
    grid = sorted({0, *taus, *(p[k] for arm in arms for p in arm for k in (0, 2) if p[k] <= max(taus))})
    curves = [(km(arm, 2, 3, grid), km(arm, 0, 1, grid)) for arm in arms]  # (F, G)
    out = []
    for tau in taus:
        n = grid.index(tau) + 1
        (f0, g0), (f1, g1) = [(f[:n], g[:n]) for f, g in curves]
        pair = []
        for w0, w1 in (("l", "u"), ("u", "l")):
            h0 = rank_cdf(g0, tiers(f0, g0, w0))
            h1 = rank_cdf(g1, tiers(f1, g1, w1))
            w, l = strict_win(h1, h0), strict_win(h0, h1)
            pair.append(ratio(w, l))
        out.append(pair)
    return out


def curves_on(arms, grid):
    return [(km(arm, 2, 3, grid), km(arm, 0, 1, grid)) for arm in arms]  # per arm (F, G)


def band_ratios(base_curves, reps_curves, grid, taus, level=0.95):
    """Joint sup-t bootstrap band for all four curves, propagated to every horizon."""
    flat = lambda cs: [v for f, g in cs for v in (*f, *g)]
    b0 = flat(base_curves)
    draws = [flat(c) for c in reps_curves]
    m = len(b0)
    sd = []
    for i in range(m):
        col = [d[i] for d in draws]
        mu = sum(col) / len(col)
        sd.append((sum((x - mu) ** 2 for x in col) / (len(col) - 1)) ** 0.5)
    stats = [max((abs(d[i] - b0[i]) / sd[i] for i in range(m) if sd[i] > 1e-9), default=0.0) for d in draws]
    q = quantile(stats, level)
    k = len(grid)
    lo = [max(0.0, b0[i] - q * sd[i]) for i in range(m)]
    hi = [min(1.0, b0[i] + q * sd[i]) for i in range(m)]
    arms = []
    for a in range(2):
        off = 2 * k * a
        fl, fh = lo[off:off + k], hi[off:off + k]
        gl, gh = lo[off + k:off + 2 * k], hi[off + k:off + 2 * k]
        fl, fh, gl, gh = monotone_lower(fl), monotone_upper(fh), monotone_lower(gl), monotone_upper(gh)
        fl = [max(x, y) for x, y in zip(fl, gl)]  # F >= G
        gh = [min(x, y) for x, y in zip(gh, fh)]
        arms.append((fl, fh, gl, gh))
    out = []
    for tau in taus:
        n = grid.index(tau) + 1
        c = [dict(fl=fl[:n], fh=fh[:n], gl=gl[:n], gh=gh[:n]) for fl, fh, gl, gh in arms]
        out.append([ratio(w, l) for w, l in outer_pair(c[0], c[1])])
    return q, out


def quantile(values, q):
    v = sorted(values)
    pos = q * (len(v) - 1)
    i = int(pos)
    return v[i] if i + 1 >= len(v) else v[i] + (pos - i) * (v[i + 1] - v[i])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--reps", type=int, default=4000)
    parser.add_argument("--seed", type=int, default=20261203)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with (ROOT / "data" / "patient_exits.csv").open() as src:
        rows = list(csv.DictReader(src))
    with (ROOT / "certificates" / "results.csv").open() as src:
        exact = {(r["case"], int(r["year"])): r for r in csv.DictReader(src) if r["input"] == "raw_km"}
    rng = Random(args.seed)
    lines = [["case", "year", "plugin_lower", "plugin_upper", "boot_lower_q025", "boot_upper_q975",
              "boot_share_lower_above_one", "simultaneous_lower", "simultaneous_upper",
              "band_lower", "band_upper"]]
    for case, years in CASES.items():
        arms = [[(int(r["os_day"]), int(r["death"]), int(r["efs_day"]), int(r["efs_event"]))
                 for r in rows if r["case"] == case and int(r["arm"]) == a] for a in (0, 1)]
        base = endpoints(arms, years)
        for (lo, hi), y in zip(base, years):
            ref = exact[(case, y)]
            check(abs(lo - float(ref["lower_ratio"])) < 1e-9 and abs(hi - float(ref["upper_ratio"])) < 1e-9,
                  f"plug-in mismatch {case} {y}")
        reps, rep_curves = [], []
        taus = [round(y * DAYS) for y in years]
        grid = sorted({0, *taus, *(p[k] for arm in arms for p in arm for k in (0, 2) if p[k] <= max(taus))})
        for _ in range(args.reps):
            sample = [[arm[rng.randrange(len(arm))] for _ in arm] for arm in arms]
            reps.append(endpoints(sample, years))
            rep_curves.append(curves_on(sample, grid))
        qband, banded = band_ratios(curves_on(arms, grid), rep_curves, grid, taus)
        # Simultaneous over the horizons of one study: calibrate a common number of
        # bootstrap standard deviations on the log scale for both one-sided limits.
        from math import exp, log
        sds = []
        for j in range(len(years)):
            for side in (0, 1):
                v = [log(r[j][side]) for r in reps]
                m = sum(v) / len(v)
                sds.append((sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** 0.5)
        stats = []
        for r in reps:
            z = 0.0
            for j in range(len(years)):
                z = max(z, (log(r[j][0]) - log(base[j][0])) / sds[2 * j],
                        (log(base[j][1]) - log(r[j][1])) / sds[2 * j + 1])
            stats.append(z)
        c = quantile(stats, 0.95)
        for j, y in enumerate(years):
            lows = [r[j][0] for r in reps]
            highs = [r[j][1] for r in reps]
            row = [case, y, f"{base[j][0]:.6f}", f"{base[j][1]:.6f}",
                   f"{quantile(lows, 0.025):.6f}", f"{quantile(highs, 0.975):.6f}",
                   f"{sum(x > 1 for x in lows) / len(lows):.4f}",
                   f"{exp(log(base[j][0]) - c * sds[2 * j]):.6f}",
                   f"{exp(log(base[j][1]) + c * sds[2 * j + 1]):.6f}",
                   f"{banded[j][0]:.6f}", f"{banded[j][1]:.6f}"]
            lines.append(row)
            print(" ".join(map(str, row)))
        print(f"{case}: simultaneous multiplier {c:.4f} bootstrap SDs (log scale); sup-t band multiplier {qband:.4f}")
    if args.write:
        with (ROOT / "certificates" / "bootstrap.csv").open("w", newline="") as out:
            csv.writer(out, lineterminator="\n").writerows(lines)
    else:
        with (ROOT / "certificates" / "bootstrap.csv").open() as src:
            stored = list(csv.reader(src))
        check(len(stored) == len(lines), "row count differs from certificate")
        check(stored[0] == lines[0], "header differs from certificate")
        for a, b in zip(stored[1:], lines[1:]):
            check(len(a) == len(b), "row width differs")
            check(a[:2] == [str(x) for x in b[:2]], "row labels differ")
            for x, z in zip(a[2:], b[2:]):
                check(abs(float(x) - float(z)) <= 1e-6 * max(1, abs(float(x))), f"value differs: {a[:2]}")
        print("PASS: bootstrap.csv reproduced within 1e-6.")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        sys.exit("FAIL: " + str(e))
