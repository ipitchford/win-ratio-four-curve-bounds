"""Shared rank-scale tools and comparison with the bounds in Mao (2025, Section 2.2).

From the bundle root:  python code/bands.py [--write]

1. Library: the ordered rank scale of the manuscript (deaths by tau, then
   survivor events by tau, then the event-free top rank), strict win
   probabilities between independent ranks, and the rank-distribution
   envelopes used in the band-propagation proposition (code/bootstrap.py
   applies them to bootstrap confidence bands).
2. Comparison columns for the record-based curves, in exact arithmetic:
   (a) the elementary pointwise bounds [F(t) - G(tau)]_+ <= b(t) <= min{F(t), 1 - G(tau)}
   inserted into the win formula; (b) the range when the sharp
   survivor curve is additionally capped by Mao's Proposition 2.1, which
   holds under his condition of nonnegative association (cross-ratio at least one).  Both are outer
   ranges: (a) without assumptions, (b) under that condition.
The rank-scale plug-in values are cross-checked against the exact
calculator to 1e-11.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import csv
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from winbounds import aligned, envelopes, read_curves, wins  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CASES = {"colon": (1, 2, 4, 7), "hfaction": (1, 2, 3, 4)}
DAYS = 1461 / 4  # days per year used throughout the reconstruction


class CheckFailed(Exception):
    pass


def check(condition, message):
    if not condition:
        raise CheckFailed(message)


def monotone_lower(v):  # running max from the left keeps a valid lower bound on a cdf
    out, m = [], None
    for x in v:
        m = x if m is None else max(m, x)
        out.append(m)
    return out


def monotone_upper(v):  # running min from the right keeps a valid upper bound on a cdf
    out, m = [], None
    for x in reversed(v):
        m = x if m is None else min(m, x)
        out.append(m)
    return out[::-1]


def rank_cdf(g, f_tier):
    """Rank cdf along the ordered atoms: deaths by tau (grid order), survivor events by tau, top."""
    return list(g) + list(f_tier) + [1.0]


def strict_win(hx, hy):
    """P(X > Y) for independent ranks with cdf values hx, hy on a common atom list."""
    total, prev_x, prev_y = 0.0, 0.0, 0.0
    for cx, cy in zip(hx, hy):
        total += (cx - prev_x) * prev_y
        prev_x, prev_y = cx, cy
    return total


def tiers(f, g, which):
    """Survivor tier of the rank cdf, G(tau) + b(t), for b = l or b = u."""
    gt = g[-1]
    if which == "l":
        return [max(gt, x) for x in f]
    run, out = 2.0, []
    for x, y in zip(reversed(f), reversed(g)):
        run = min(run, x - y)
        out.append(gt + max(0.0, run))
    return out[::-1]


def envelope(fl, fh, gl, gh, which, side):
    """Rank-cdf envelope for law `which` (l or u) given bands fl<=F<=fh, gl<=G<=gh.

    side='low' bounds the rank cdf from below (stochastically largest rank),
    side='high' from above.  Each tier uses only the monotonicity of the
    formula in F and G; a final running max/min keeps a valid monotone bound.
    """
    if which == "l":
        if side == "low":
            v = rank_cdf(gl, [max(gl[-1], x) for x in fl])
        else:
            v = rank_cdf(gh, [min(1.0, max(gh[-1], x)) for x in fh])
    else:
        run, mid = 2.0, []
        if side == "low":
            for x, y in zip(reversed(fl), reversed(gh)):
                run = min(run, x - y)
                mid.append(gl[-1] + max(0.0, run))
            v = rank_cdf(gl, mid[::-1])
        else:
            for x, y in zip(reversed(fh), reversed(gl)):
                run = min(run, x - y)
                mid.append(min(1.0, gh[-1] + run))
            v = rank_cdf(gh, mid[::-1])
    v = [min(1.0, max(0.0, x)) for x in v]  # probability-valued
    return monotone_lower(v) if side == "low" else monotone_upper(v)


def plugin_pair(f0, g0, f1, g1):
    """Sharp (W, L) at the lower and upper corners, computed on the rank scale."""
    out = []
    for w0, w1 in (("l", "u"), ("u", "l")):
        h0 = rank_cdf(g0, tiers(f0, g0, w0))
        h1 = rank_cdf(g1, tiers(f1, g1, w1))
        out.append((strict_win(h1, h0), strict_win(h0, h1)))
    return out


def outer_pair(c0, c1):
    """Band-propagated outer (W, L) at the lower and upper corners.

    c0, c1: dicts with fl, fh, gl, gh (cumulative incidence bands on a common grid).
    """
    out = []
    x1 = envelope(c1["fl"], c1["fh"], c1["gl"], c1["gh"], "u", "high")
    x0 = envelope(c0["fl"], c0["fh"], c0["gl"], c0["gh"], "l", "low")
    out.append((strict_win(x1, x0), strict_win(x0, x1)))
    x1 = envelope(c1["fl"], c1["fh"], c1["gl"], c1["gh"], "l", "low")
    x0 = envelope(c0["fl"], c0["fh"], c0["gl"], c0["gh"], "u", "high")
    out.append((strict_win(x1, x0), strict_win(x0, x1)))
    return out


def mao_pointwise(arms, year):
    """Ratio range when b_a ranges over Mao's elementary pointwise bounds."""
    grid, marg = aligned(arms, Q(year))
    lows, highs = [], []
    for f, g in marg:
        low, _ = envelopes(f, g)
        lows.append(low)
        highs.append([min(x, 1 - g[-1]) for x in f])  # b(t) <= P(E <= t) and b <= P(D > tau)
    (f0, g0), (f1, g1) = marg
    return [wins(g1, g0, h1, h0) / wins(g0, g1, h0, h1)
            for h0, h1 in ((lows[0], highs[1]), (highs[0], lows[1]))]


def mao_positive(arms, year):
    """Ratio range when b_a lies between the sharp lower curve and min(u, Mao's Prop. 2.1 cap)."""
    grid, marg = aligned(arms, Q(year))
    lows, highs = [], []
    for f, g in marg:
        low, high = envelopes(f, g)
        st = 1 - g[-1]
        cap = [st * (1 - (1 - x) / (1 - y)) if y < 1 else st for x, y in zip(f, g)]
        # b must be nondecreasing, so the tightest admissible upper curve is the
        # running minimum from the right of the pointwise cap.
        highs.append(monotone_upper([min(a, b) for a, b in zip(high, cap)]))
        check(all(a <= b for a, b in zip(low, highs[-1])), "positive-association set empty")
        lows.append(low)
    (f0, g0), (f1, g1) = marg
    return [wins(g1, g0, h1, h0) / wins(g0, g1, h0, h1)
            for h0, h1 in ((lows[0], highs[1]), (highs[0], lows[1]))]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with (ROOT / "certificates" / "results.csv").open() as src:
        exact = {(r["case"], int(r["year"])): r for r in csv.DictReader(src) if r["input"] == "raw_km"}
    lines = [["case", "year", "sharp_lower", "sharp_upper",
              "mao_pointwise_lower", "mao_pointwise_upper", "mao_positive_lower", "mao_positive_upper"]]
    for case, years in CASES.items():
        arms = read_curves(ROOT / "data" / "raw_km.csv", case)
        for year in years:
            grid, marg = aligned(arms, Q(year))
            (f0, g0), (f1, g1) = [([float(x) for x in f], [float(x) for x in g]) for f, g in marg]
            ref = exact[(case, year)]
            for (w, l), side in zip(plugin_pair(f0, g0, f1, g1), ("lower", "upper")):
                check(abs(w - float(ref[side + "_win"])) < 1e-11 and abs(l - float(ref[side + "_loss"])) < 1e-11,
                      f"rank-scale mismatch {case} {year} {side}")
            mp = mao_pointwise(arms, year)
            mq = mao_positive(arms, year)
            lo, hi = Q(ref["lower_ratio"]), Q(ref["upper_ratio"])
            check(mp[0] <= lo + Q(1, 10**9) and mp[1] + Q(1, 10**9) >= hi,
                  "Mao pointwise range must contain the sharp range")
            check(lo - Q(1, 10**9) <= mq[0] <= mq[1] <= hi + Q(1, 10**9),
                  "positive-association range must lie inside the sharp range")
            row = [case, str(year), f"{float(lo):.6f}", f"{float(hi):.6f}",
                   *[f"{float(x):.6f}" for x in mp], *[f"{float(x):.6f}" for x in mq]]
            lines.append(row)
            print(" ".join(row))
    target = ROOT / "certificates" / "mao_comparison.csv"
    if args.write:
        with target.open("w", newline="") as out:
            csv.writer(out, lineterminator="\n").writerows(lines)
    else:
        with target.open() as src:
            stored = list(csv.reader(src))
        check(stored == lines, "mao_comparison.csv differs")
        print("PASS: mao_comparison.csv reproduced exactly.")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        sys.exit("FAIL: " + str(e))
