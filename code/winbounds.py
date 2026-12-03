"""Sharp restricted win probabilities for two ordered pairs of event times.

Input CSV columns: case, arm (0=control, 1=treatment), time, os, efs.
Rows give right-continuous step values; decimals and numerator/denominator
strings are read exactly. In each arm include time zero and a row at or
after the target horizon (use an explicit flat extension when warranted).
"""
from argparse import ArgumentParser
from bisect import bisect_right
from csv import DictReader
from fractions import Fraction as Q
from itertools import accumulate
from pathlib import Path
import json


def read_curves(path, case):
    arms = [[], []]
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        for row in DictReader(stream):
            if row["case"] != case:
                continue
            arm = int(row["arm"])
            if arm not in (0, 1):
                raise ValueError("arm must be 0 or 1")
            arms[arm].append(tuple(Q(row[k]) for k in ("time", "os", "efs")))
    for arm in arms:
        arm.sort()
        if not arm or arm[0][0] != 0:
            raise ValueError("each arm needs a right-continuous value at time zero")
        previous_t, previous_os, previous_efs = -1, 1, 1
        for time, os, efs in arm:
            if time <= previous_t or not (0 <= efs <= os <= previous_os and efs <= previous_efs):
                raise ValueError(f"duplicate time, incoherence or nonmonotonicity at {time}")
            previous_t, previous_os, previous_efs = time, os, efs
    return arms


def aligned(arms, horizon, landmarks=()):
    if horizon < 0 or any(arm[-1][0] < horizon for arm in arms):
        raise ValueError("horizon outside supplied follow-up")
    if any(t < 0 or t > horizon for t in landmarks):
        raise ValueError("landmark outside horizon")
    grid = sorted({horizon, *landmarks, *(t for arm in arms for t, _, _ in arm if t <= horizon)})
    result = []
    for arm in arms:
        dates = [t for t, _, _ in arm]
        points = [arm[bisect_right(dates, t) - 1] for t in grid]
        result.append(([1 - efs for _, _, efs in points], [1 - os for _, os, _ in points]))
    return grid, result


def envelopes(f, g, anchors=None):
    """Cumulative early-event mass among survivors. Anchors map grid index to mass."""
    low = [max(Q(0), v - g[-1]) for v in f]
    high = list(reversed(list(accumulate(reversed([x - y for x, y in zip(f, g)]), min))))
    for j, mass in (anchors or {}).items():
        if not 0 <= j < len(f):
            raise ValueError("anchor index out of range")
        low = [max(l, mass - max(0, f[j] - x)) for l, x in zip(low, f)]
        high = [min(h, mass + max(0, x - f[j])) for h, x in zip(high, f)]
    if any(l > h for l, h in zip(low, high)):
        raise ValueError("impossible survivor landmark constraints")
    return low, high


def increments(curve):
    previous = 0
    for value in curve:
        yield value - previous
        previous = value


def wins(death_winner, death_loser, early_winner, early_loser):
    first = sum((1 - g) * d for g, d in zip(death_winner, increments(death_loser)))
    second = sum((1 - death_winner[-1] - h) * d for h, d in zip(early_winner, increments(early_loser)))
    return first + second


def endpoint_pairs(marginals, anchors=(None, None)):
    (f0, g0), (f1, g1) = marginals
    low0, high0 = envelopes(f0, g0, anchors[0])
    low1, high1 = envelopes(f1, g1, anchors[1])
    return [(wins(g1, g0, h1, h0), wins(g0, g1, h0, h1))
            for h0, h1 in ((low0, high1), (high0, low1))]


def ratio(w, l):
    if not l:
        return 'infinite' if w else 'undefined'
    return w / l


def result(arms, horizon, landmarks=(None, None)):
    dates = {t for arm in landmarks for t in arm or {}}
    grid, marginals = aligned(arms, horizon, dates)
    indices = {t: i for i, t in enumerate(grid)}
    anchors = [{indices[t]: mass for t, mass in (arm or {}).items()} for arm in landmarks]
    pairs = endpoint_pairs(marginals, anchors)
    return {name: {"win": str(w), "loss": str(l), "ratio": str(ratio(w, l)),
                   "net_benefit": str(w - l)}
            for name, (w, l) in zip(("lower", "upper"), pairs)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("case")
    parser.add_argument("horizon", type=Q)
    parser.add_argument("--anchor", nargs=3, action="append", metavar=("ARM", "TIME", "MASS"))
    args = parser.parse_args()
    landmarks = [{}, {}]
    for a, t, m in args.anchor or []:
        if a not in ("0", "1") or Q(t) in landmarks[int(a)]:
            parser.error("each landmark needs a valid arm and a distinct time within arm")
        landmarks[int(a)][Q(t)] = Q(m)
    print(json.dumps(result(read_curves(args.csv, args.case), args.horizon, landmarks), indent=2))


if __name__ == "__main__":
    main()
