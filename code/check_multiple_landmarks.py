"""Independent check of simultaneous envelopes with several linked landmarks."""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from winbounds import envelopes

rng = Random(5143)
total = groups = interior = distinct = 0
for trial in range(300):
    n, h = 6, 3
    early = sorted(rng.randint(0, 5) for _ in range(n))
    deaths = sorted(rng.randint(v, 5) for v in early)
    members = defaultdict(set)
    for paired in set(permutations(deaths)):
        if any(x > y for x, y in zip(early, paired)):
            continue
        curve = tuple(Fraction(sum(x <= i and y > h for x, y in zip(early, paired)), n)
                      for i in range(h + 1))
        key = curve[0], curve[2]
        members[key].add(curve)
        total += 1
    f = [Fraction(sum(x <= i for x in early), n) for i in range(h + 1)]
    g = [Fraction(sum(y <= i for y in deaths), n) for i in range(h + 1)]
    for key, members_at_key in members.items():
        low, high = (tuple(x) for x in envelopes(f, g, {0:key[0], 2:key[1]}))
        if low != tuple(min(col) for col in zip(*members_at_key)):
            raise ArithmeticError("lower coordinatewise extreme")
        if high != tuple(max(col) for col in zip(*members_at_key)):
            raise ArithmeticError("upper coordinatewise extreme")
        if {low, high} - members_at_key:
            raise ArithmeticError("extremes simultaneously unattainable")
        groups += 1
        distinct += low != high
    for j in range(n + 1):
        for k in range(n + 1):
            key = Fraction(j,n), Fraction(k,n)
            try:
                envelopes(f, g, {0:key[0], 2:key[1]})
            except ValueError:
                accepted = False
            else:
                accepted = True
            if accepted != (key in members):
                raise ArithmeticError("landmark feasibility")
            interior += 1
print("Marginal pairs", trial + 1, "feasible matchings", total, "compatible groups", groups,
      "non-singleton envelopes", distinct, "feasibility tests", interior)
