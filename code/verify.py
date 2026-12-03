"""Independent finite checks using direct patient-pair comparisons and feasible matchings."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product

from winbounds import aligned, endpoint_pairs, result


def feasible(condition, death):
    return [p for p in sorted(set(permutations(death))) if all(e <= d for e, d in zip(condition, p))]


def compare(treated, control, horizon):
    de, dc = treated[1], control[1]
    if min(de, dc) <= horizon:
        return (de > dc) - (de < dc)
    e, c = treated[0], control[0]
    if min(e, c) <= horizon:
        return (e > c) - (e < c)
    return 0


def direct(treatment, control, horizon):
    decisions = Counter(compare(a, b, horizon) for a, b in product(treatment, control))
    total = len(treatment) * len(control)
    return Q(decisions[1], total), Q(decisions[-1], total)


def check_equal(x, y, context):
    if x != y:
        raise ArithmeticError(f"{context}: {x} != {y}")


def arm_catalog():
    grid = [0, 1, 3]
    catalog = []
    triples = list(combinations_with_replacement(grid, 3))
    for e, d in product(triples, repeat=2):
        matches = [tuple(zip(e, p)) for p in feasible(e, d)]
        if not matches:
            continue
        rows = [(t, Q(sum(y > t for y in d), 3), Q(sum(x > t for x in e), 3)) for t in grid]
        catalog.append((rows, matches))
    return catalog


def exhaustive():
    cases = anchored = worlds = 0
    for horizon in [0, 1, 2, 3]:
        catalog = arm_catalog()
        for (arm0, matches0), (arm1, matches1) in product(catalog, repeat=2):
            grid, marginals = aligned([arm0, arm1], horizon)
            groups = {}
            all_pairs = set()
            for m0, m1 in product(matches0, matches1):
                pair = direct(m1, m0, horizon)
                keys = tuple(Q(sum(e == 0 and d > horizon for e, d in m), 3) for m in (m0, m1))
                groups.setdefault(keys, set()).add(pair)
                all_pairs.add(pair)
                worlds += 1

            def actual(pairs):
                w, l = zip(*pairs)
                corners = [(min(w), max(l)), (max(w), min(l))]
                if not all(corner in pairs for corner in corners):
                    raise ArithmeticError("extremes not jointly attained")
                return corners

            check_equal(endpoint_pairs(marginals), actual(all_pairs), "unrestricted")
            cases += 1
            for (b0, b1), pairs in groups.items():
                check_equal(endpoint_pairs(marginals, [{grid.index(0): b0}, {grid.index(0): b1}]),
                            actual(pairs), "landmark")
                anchored += 1
    print(f"PASS: {cases} arm-pair/horizon cases, {worlds} matched worlds, {anchored} landmark groups.")


def sparse_coupling(f, g, newest_first):
    """Forward transport on complete ordered finite support, including terminal category."""
    pending = deque()
    cells = []
    for j, (x, y) in enumerate(zip(f, g)):
        new_mass = x - (f[j-1] if j else 0)
        demand = y - (g[j-1] if j else 0)
        if new_mass:
            pending.append((j, new_mass))
        while demand:
            i, mass = pending.pop() if newest_first else pending.popleft()
            take = min(mass, demand)
            cells.append((i, j, take))
            demand -= take
            if mass > take:
                if newest_first:
                    pending.append((i, mass - take))
                else:
                    pending.appendleft((i, mass - take))
    if pending:
        raise ArithmeticError("unallocated supply")
    return cells


def projected_pair(arms, horizon):
    """One pair of joint measures per arm, constructed on the full input support."""
    grid, marginals = aligned(arms, min(a[-1][0] for a in arms))
    # horizon may be between support knots. Terminal atom follows all dates.
    grid.append(grid[-1] + 1)
    arm_parts = []
    for f, g in marginals:
        f, g = f + [Q(1)], g + [Q(1)]
        parts = []
        for newest in [False, True]:
            cells = sparse_coupling(f, g, newest)
            os, cond = Counter(), Counter()
            ef = Counter()
            for i, j, mass in cells:
                if not (i <= j and mass > 0):
                    raise ArithmeticError("invalid joint mass")
                ef[i] += mass
                os[j] += mass
                if grid[j] > horizon:
                    event_rank = grid[i] if grid[i] <= horizon else horizon + 1
                    cond[event_rank] += mass
            for k in range(len(grid)):
                check_equal(ef[k], f[k] - (f[k-1] if k else 0), "E marginal")
                check_equal(os[k], g[k] - (g[k-1] if k else 0), "D marginal")
            parts.append(({grid[k]: mass for k, mass in os.items()}, cond))
        arm_parts.append(parts)

    def outranks(winner, loser):
        # Direct strict comparisons, evaluated by accumulating upper-tail mass.
        total = sum(winner.values())
        score = 0
        for t in sorted(set(winner) | set(loser)):
            total -= winner.get(t, 0)
            if t <= horizon:
                score += total * loser.get(t, 0)
        return score

    pairs = []
    for a0, a1 in [(0, 1), (1, 0)]:
        d0, e0 = arm_parts[0][a0]
        d1, e1 = arm_parts[1][a1]
        w = outranks(d1, d0) + outranks(e1, e0)
        l = outranks(d0, d1) + outranks(e0, e1)
        tied_deaths = sum(dm * d1.get(t, 0) for t, dm in d0.items() if t <= horizon)
        tied_events = sum(em * e1.get(t, 0) for t, em in e0.items())
        check_equal(w + l + tied_deaths + tied_events, 1, "tie identity")
        pairs.append((w, l))
    return pairs


if __name__ == "__main__":
    exhaustive()
