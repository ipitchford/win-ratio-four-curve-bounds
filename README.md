# What two survival curves per trial arm determine about a win ratio

Start with **manuscript.pdf**. A win ratio compares a randomly chosen treated patient with a randomly chosen control patient, first on survival to a fixed horizon and then, if both survive, on time to a first nonfatal event such as relapse or hospitalisation. Trial reports often publish only the overall-survival and event-free-survival curves for each arm. Those four curves fix the survival comparison but not the second one. This package gives the exact range of death-first win ratios, win and loss probabilities and net benefit that the four curves allow, a sharper range when a trial also reports linked counts, a comparison with the bounds in Mao (2025), a nominal patient bootstrap, and an observation about the WinKM software.

Author: Anonymous. The research, computation and drafting were carried out with AI assistance. The manuscript has not been peer reviewed.

DOI: [10.5281/zenodo.24788083](https://doi.org/10.5281/zenodo.24788083) (version 0.1.0-candidate; all versions: [10.5281/zenodo.24788082](https://doi.org/10.5281/zenodo.24788082)).

## Use the calculator

Run from this directory with Python 3.10 or later. The calculator and the exact checks use only the standard library.

~~~sh
python code/winbounds.py data/raw_km.csv hfaction 4
python code/winbounds.py data/raw_km.csv colon 1 --anchor 0 1/2 24/315 --anchor 1 1/2 7/304
~~~

The lower corner gives the fewest treatment wins and the most control wins; the upper corner reverses these choices. A ratio above one favours arm 1 (treatment). Probabilities and ratios are printed as exact fractions; a zero denominator is flagged (positive over zero is infinite, zero over zero undefined).

For your own step curves, write a CSV with columns **case, arm, time, os, efs**. Arm 0 is control and arm 1 is treatment. Give right-continuous survival values, include time zero, and supply values through the chosen horizon. One row describes both curves of an arm at a time; carry a value forward when only one curve jumps. Decimal and rational strings are accepted. The calculator rejects nonmonotone curves, event-free survival above overall survival and duplicate times. **--anchor ARM TIME MASS** gives the fraction of the whole arm with an event by TIME who are alive after the horizon; several anchors may be given.

## Reproduce every result

`code/replay.sh` runs all checks in order. Each Python check exits with an error message if any result differs from its stored certificate. Set `PYTHON` to choose the interpreter, for example `PYTHON="uv run --python 3.12 --with matplotlib python3"`.

~~~sh
sh code/replay.sh          # Python checks
sh code/replay.sh --with-r # also the R audits of the WinKM code (R, dplyr, tidyr, purrr, tibble, survival)
~~~

The steps are:

1. `code/fetch_winkm_inputs.py` downloads the WinKM graph coordinates and risk tables from the pinned commit and checks each file (network needed once).
2. `code/prepare_curves.py` rebuilds the record-based and digitised curves and checks their digests.
3. `code/reproduce.py`, `code/verify.py`, `code/colon_landmark.py`, `code/check_multiple_landmarks.py`, `code/toy_example.py` and `code/escort1st.py` check the theorem, the linked-count proposition, the worked example and the three trial applications against exact certificates and explicit joint laws.
4. `code/bands.py` checks the comparison with Mao's bounds (`certificates/mao_comparison.csv`); `code/bootstrap.py` reruns the 4,000-resample patient bootstrap (`certificates/bootstrap.csv`, a few minutes).
5. With `--with-r`: `code/audit_winkm.R`, `code/test_winkm_patch.R`, `code/escort1st_tutorial.R`, `code/audit_ipcw.R`, `code/audit_censor_ties.R` and `code/audit_ipcw_grids.R` download the pinned WinKM source, check its digest and regenerate the software certificates. Values can differ from the stored ones in the last floating-point digits across R versions.

`code/plot_ranges.py` redraws **figure.pdf** (needs Matplotlib). `code/extract_risk_sets.py` optionally rebuilds `data/risk_sets.csv` and `data/patient_exits.csv` from the original `rmt` data files (needs the Python package rdata). To rebuild the manuscript, run `tectonic manuscript.tex`.

## Contents

- **manuscript.tex**, **stability.tex**, **software-results.tex**, **figure.pdf** and **manuscript.pdf**: the paper.
- **code/**: calculator (`winbounds.py`), rank-scale tools and the Mao comparison (`bands.py`), bootstrap, checks, the WinKM input fetcher, the R audits and `winkm_patch.R`, a function that applies the change discussed in Section 7 to a local copy of the pinned WinKM source after checking its digest and the four affected lines. The change has not been offered upstream.
- **data/**: curves and risk sets derived from the `rmt` records, per-patient exit times for the bootstrap, the linked one-year colon table, provenance (**data/PROVENANCE.md**) and the ESCORT-1st protocol and audit.
- **certificates/**: exact and numerical outputs that the checks compare against.
- **SHA256SUMS**: digests of every other file in this package.

## Licences

Text, figures and certificates: CC0 1.0. Code: CC0 1.0, or MIT if preferred. The four data files derived from the `rmt` R package (`data/risk_sets.csv`, `data/patient_exits.csv`, `data/raw_km.csv`, `data/colon_one_year_linked.csv`) are redistributed under that package's licence, GPL-2.0-or-later. The WinKM repository carries no licence, so its coordinates, risk tables and source code are not included; the scripts download them from the pinned commit and check them. See **LICENSE.md**.

## Scope

The bounds hold for the stated two-tier, death-first rule and for patients drawn independently from the two arms. Ranges computed from estimated curves are plug-in ranges; the bootstrap limits are nominal, and their coverage for the identified range has not been established. Sources: Mao, L. (2025), *Statistics & Probability Letters* 226, 110478, <https://doi.org/10.1016/j.spl.2025.110478>; the full reference list is in the manuscript.
