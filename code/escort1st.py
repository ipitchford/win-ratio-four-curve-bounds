"""Reproduce the secondary ESCORT-1st analysis from published curve coordinates.

Run `python code/fetch_winkm_inputs.py` first (the digitised coordinates are\ndownloaded from the pinned WinKM commit). Run without arguments to verify all\ninputs and exact outputs. Pass
--write to generate them. No dependencies outside the Python standard library.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare_curves import FIELDS, cleaned_coordinates, interpolate
from verify import check_equal, projected_pair
from winbounds import read_curves, result

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'escort1st'
HORIZONS = [6, 12, 18]
SOURCE_HASHES = {
    'camrelizumab_os.csv': '21a05b5011c47663df5246db186c143c67db4c9e4b6a9ebd7b995fd97dc51874',
    'camrelizumab_pfs.csv': 'd7e55ec1c806fce64854363e69eb4e7d7f7e49f6fada925deb90d3909ddd1250',
    'risk_table.csv': '8d611915f79e0e0637137288497a08b6d22658f28201f5a6a48f1e8af6282b85',
}


def source_series():
    for name, expected in SOURCE_HASHES.items():
        check_equal(hashlib.sha256((DATA / name).read_bytes()).hexdigest(), expected, name)
    series = {}
    with TemporaryDirectory() as temp:
        # Translate WebPlotDigitizer's two-row header for the shared cleaning routine.
        for endpoint in ('os', 'pfs'):
            with (DATA / f'camrelizumab_{endpoint}.csv').open(newline='') as src:
                rows = csv.reader(src)
                check_equal(next(rows), ['placebo_chemo', '', 'camr_chemo', ''], endpoint)
                check_equal(next(rows), ['X', 'Y', 'X', 'Y'], endpoint)
                cleaned_header = Path(temp) / (endpoint + '.csv')
                with cleaned_header.open('w', newline='') as dest:
                    writer = csv.writer(dest)
                    writer.writerow(['time_ctr','surv_ctr','time_trt','surv_trt'])
                    writer.writerows(rows)
            for arm in (0, 1):
                series[arm, endpoint] = cleaned_coordinates(cleaned_header, arm)
    return series


DERIVED_HASHES = {
    'pfs_down.csv': '3ff3e38f63bd14535b5f7dc29d0560e3086953a827ee45297f39d547b0c85399',
    'os_up.csv': 'defb219882ed4cee427e234f3864752b66036059420ddaa3a1f53e0b194e25e8',
}


def validate_archive(path, generated, write):
    if path.name in DERIVED_HASHES:
        # Repaired curves derive from upstream coordinates that are not
        # redistributed; regenerate them and check the recorded digest.
        path.write_text(generated, encoding='utf-8')
        check_equal(hashlib.sha256(path.read_bytes()).hexdigest(), DERIVED_HASHES[path.name], path.name)
    elif write:
        path.write_text(generated, encoding='utf-8')
    else:
        check_equal(path.read_text(encoding='utf-8'), generated, path.name)


def analyse(write):
    series = source_series()
    grid = sorted({t for times, _ in series.values() for t in times})
    check_equal(len(grid), 199, 'tutorial-native grid size')
    # The tutorial reports the last grid observation at or before each month.
    # Append only a copy of the terminal plateau at month 18, never a new event.
    check_equal(max(grid) < max(HORIZONS), True, 'explicit terminal extension required')
    extended_grid = grid + [Q(max(HORIZONS))]
    rows = [(arm, t, interpolate(series[arm, 'os'], t), interpolate(series[arm, 'pfs'], t))
            for arm in (0, 1) for t in extended_grid]
    crossing_rows = [(arm, t, e-o) for arm, t, o, e in rows if e > o]
    crossings = {str(a): {'count': sum(a == arm for arm, _, _ in crossing_rows),
                           'max_excess': str(max((d for arm, _, d in crossing_rows if arm == a), default=Q(0)))}
                 for a in (0, 1)}
    certificate = {'native_grid_size': len(grid), 'last_native_grid_month': str(grid[-1]),
                   'last_observed_coordinate': {f'{arm}_{ep}': str(s[0][-1]) for (arm, ep), s in series.items()},
                   'crossings': crossings, 'horizons': []}
    for repair in ('pfs_down', 'os_up'):
        buf = io.StringIO(newline='')
        output = csv.writer(buf, lineterminator='\n')
        output.writerow(FIELDS)
        for arm, t, o, e in rows:
            o, e = (o, min(e, o)) if repair == 'pfs_down' else (max(e, o), e)
            output.writerow(('escort1st', arm, t, o, e))
        path = DATA / (repair + '.csv')
        validate_archive(path, buf.getvalue(), write)
        arms = read_curves(path, 'escort1st')
        for month in HORIZONS:
            corners = result(arms, Q(month))
            pair = [(Q(corners[c]['win']), Q(corners[c]['loss'])) for c in ('lower','upper')]
            check_equal(pair, projected_pair(arms, Q(month)), (repair, month, 'joint-law check'))
            if any(min(w,l) < 0 or w+l > 1 for w,l in pair):
                raise ArithmeticError('Win and loss masses outside the probability simplex')
            cutoff = max(t for t in grid if t <= month)
            certificate['horizons'].append({'repair':repair, 'month':month, 'native_cutoff':str(cutoff), **corners})
            print(repair, month, *(f'{float(Q(corners[c]["ratio"])):.6f}' for c in ('lower','upper')))
    validate_archive(ROOT / 'certificates' / 'escort1st.json', json.dumps(certificate, indent=2) + '\n', write)
    print('PASS: explicit ordered joint laws agree with all six pairs of exact endpoints.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the curves and certificate')
    analyse(parser.parse_args().write)
