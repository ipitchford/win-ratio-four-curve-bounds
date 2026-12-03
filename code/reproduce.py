"""Recalculate the study tables and test the exact compatible-law certificates."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from pathlib import Path
from fractions import Fraction as Q
import csv
import json
import sys

from winbounds import read_curves, result
from verify import projected_pair, check_equal

ROOT = Path(__file__).resolve().parents[1]
CASES = {'colon': (1, 2, 4, 7), 'hfaction': (1, 2, 3, 4)}
FILES = ('raw_km', 'digitised_efs_down', 'digitised_os_up')


def full_study():
    records = []
    for kind in FILES:
        for case, years in CASES.items():
            arms = read_curves(ROOT / 'data' / (kind + '.csv'), case)
            for year in years:
                corners = result(arms, Q(year))
                pair = [(Q(v['win']), Q(v['loss'])) for v in corners.values()]
                check_equal(pair, projected_pair(arms, Q(year)), (kind, case, year))
                for w, l in pair:
                    if min(w, l) < 0 or w + l > 1:
                        raise ArithmeticError('win/loss simplex')
                records.append(dict(input=kind, case=case, year=year, **corners))
    return records


def save(records):
    dest = ROOT / 'certificates'
    with (dest / 'endpoints.json').open('w') as f:
        json.dump(records, f, indent=1)
        f.write('\n')
    with (dest / 'results.csv').open('w', newline='') as f:
        names = ['input','case','year'] + [corner + '_' + k for corner in ['lower','upper']
                                            for k in ['win','loss','ratio','net_benefit']]
        out = csv.DictWriter(f, fieldnames=names, lineterminator='\n')
        out.writeheader()
        for item in records:
            row = {k: item[k] for k in ['input','case','year']}
            for corner in ['lower','upper']:
                row.update({corner+'_'+k: f'{float(Q(v)):.12f}' for k,v in item[corner].items()})
            out.writerow(row)


if __name__ == '__main__':
    values = full_study()
    if sys.argv[1:] == ['--write']:
        save(values)
    elif sys.argv[1:]:
        raise SystemExit("optional argument: --write")
    else:
        with (ROOT / 'certificates' / 'endpoints.json').open() as f:
            check_equal(values, json.load(f), 'archived fractions differ')
    print(f"PASS: both independent calculations agree exactly for {len(values)} analysis rows.")
