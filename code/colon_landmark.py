"""Verify a six-month landmark for the completely observed one-year colon cohort.

Optional rebuild uses the public rmt colon_lev patient CSV, columns id, time
(years), status and rx, with encoding as in data/PROVENANCE.md.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from collections import Counter, defaultdict
from csv import DictReader, writer
from fractions import Fraction as Q
from pathlib import Path
import sys
from winbounds import read_curves, result

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT / 'data' / 'colon_one_year_linked.csv'


def extract(source):
    subjects = defaultdict(list)
    with open(source, newline='') as stream:
        for row in DictReader(stream):
            day = round(float(row['time']) * 365.25)
            if abs(day - float(row['time']) * 365.25) > 1e-6:
                raise ValueError("time is not a day on the published year scale")
            subjects[row['id']].append((day, int(row['status']), row['rx']))
    counts = Counter()
    for history in subjects.values():
        if any(status == 0 and day <= 365 for day, status, _ in history):
            raise ValueError('one-year status censored')
        arms = {label for _, _, label in history}
        if len(arms) != 1 or not arms <= {'Control', 'Lev+5FU'}:
            raise ValueError("treatment group")
        death = min([day for day, status, _ in history if status == 2] + [366])
        event = min([day for day, status, _ in history if status in (1, 2)] + [366])
        counts[(int('Lev+5FU' in arms), death, event)] += 1
    with FILE.open('w', newline='') as out:
        w = writer(out, lineterminator='\n')
        w.writerow(('arm', 'death_day_or_366', 'efs_day_or_366', 'frequency'))
        w.writerows((*key, value) for key, value in sorted(counts.items()))


def calculate():
    with FILE.open() as source:
        rows = [tuple(map(int, r.values())) for r in DictReader(source)]
    grouped = [[(d, e, n) for a, d, e, n in rows if a == arm] for arm in (0, 1)]
    sizes = [sum(n for d, e, n in arm) for arm in grouped]
    anchors = [sum(n for d, e, n in arm if d == 366 and e <= 182) for arm in grouped]
    curves = read_curves(ROOT / 'data' / 'raw_km.csv', 'colon')
    for arm, (records, empirical) in enumerate(zip(grouped, curves)):
        for t, os, efs in empirical:
            if t <= 1:
                day = t * Q(1461, 4)
                pair = tuple(Q(sum(n for d,e,n in records if (d,e)[j] > day), sizes[arm]) for j in range(2))
                if pair != (os, efs):
                    raise ArithmeticError("linked and marginal data disagree")
    landmark = tuple({Q(1, 2): Q(b, n)} for b, n in zip(anchors, sizes))
    bounds = result(curves, Q(1), landmark)
    wins = losses = 0
    for d1, e1, n1 in grouped[1]:
        for d0, e0, n0 in grouped[0]:
            a, b = (e1, e0) if d1 == d0 == 366 else (d1, d0)
            wins += (a > b) * n0 * n1
            losses += (a < b) * n0 * n1
    wr = Q(wins, losses)
    if not Q(bounds['lower']['ratio']) <= wr <= Q(bounds['upper']['ratio']):
        raise ArithmeticError('linked estimate outside landmark bounds')
    print('sizes', sizes, 'anchors', anchors, 'bounds', [(k,float(Q(v['ratio']))) for k,v in bounds.items()],
          'paired wins and losses', wins, losses, 'ratio', wr, float(wr))


if __name__ == '__main__':
    if len(sys.argv) == 2:
        extract(sys.argv[1])
    calculate()
