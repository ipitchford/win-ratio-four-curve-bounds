"""Worked example of Section 2: four patients per arm, horizon 4.

From the bundle root:  python code/toy_example.py

Counts the 16 pairs directly for the two ways of linking the control arm's
events to its one death, and checks that the sharp bounds computed from the
four curves alone (code/bands.py) give the same two win ratios, 7/3 and 4.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bands import CheckFailed, check, plugin_pair  # noqa: E402

TAU = 4
NEVER = None  # no event, or death, by the horizon


def rank(e, d):
    if d is not NEVER and d <= TAU:
        return (0, d)  # deaths first, earlier death ranks lower
    if e is not NEVER and e <= TAU:
        return (1, e)  # horizon survivors with an event, earlier event ranks lower
    return (2, 0)  # event-free survivors share the top rank


def win_loss(treated, controls):
    n = len(treated) * len(controls)
    w = sum(rank(*a) > rank(*b) for a in treated for b in controls)
    l = sum(rank(*b) > rank(*a) for a in treated for b in controls)
    return Q(w, n), Q(l, n)


def main():
    treated = [(1.5, NEVER), (NEVER, NEVER), (NEVER, NEVER), (NEVER, NEVER)]
    linkages = {
        "event at 1 then death at 3": [(1, 3), (2, NEVER), (NEVER, NEVER), (NEVER, NEVER)],
        "event at 2 then death at 3": [(2, 3), (1, NEVER), (NEVER, NEVER), (NEVER, NEVER)],
    }
    ratios = []
    for name, controls in linkages.items():
        w, l = win_loss(treated, controls)
        ratios.append(w / l)
        print(f"control linkage '{name}': W = {w}, L = {l}, W/L = {w / l}")
    check(ratios == [Q(7, 3), Q(4)], "direct counts differ from 7/3 and 4")
    grid = [0, 1, 1.5, 2, 3, 4]
    f0 = [0, .25, .25, .5, .5, .5]   # control: first events at 1 and 2 (the death at 3 follows one of them)
    g0 = [0, 0, 0, 0, .25, .25]
    f1 = [0, 0, .25, .25, .25, .25]  # treated: one event at 1.5, no deaths
    g1 = [0] * len(grid)
    bounds = [w / l for w, l in plugin_pair(f0, g0, f1, g1)]
    check(all(abs(b - float(r)) < 1e-12 for b, r in zip(bounds, ratios)),
          "curve-only bounds differ from the two linkages")
    print("PASS: the curve-only range [7/3, 4] is attained by the two linkages.")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        sys.exit("FAIL: " + str(e))
