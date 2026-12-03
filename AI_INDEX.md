# AI index: What two survival curves per trial arm determine about a win ratio (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) and the paper
[manuscript.pdf](manuscript.pdf). Source [manuscript.tex](manuscript.tex) holds Sections 1-8, the AI-use statement "Data, code and
authorship" and the bibliography; it inputs [stability.tex](stability.tex) (Appendix A: sensitivity to errors in the four curves) and
[software-results.tex](software-results.tex) (Appendix B: reproducing the published benchmarks). Figure: [figure.pdf](figure.pdf).
DOI 10.5281/zenodo.24788083 (concept 10.5281/zenodo.24788082).
Status: unrefereed candidate; internal AI-assisted review (Claude panel and re-review; Codex adversarial review and proof audit) and
replayed checks only.

## Setting and notation

Two arms a = 0 (control), 1 (treatment). Per patient: E = time to death or first nonfatal event, D = time to death, E <= D.
F_a, G_a = distribution functions of E and D (1 - G overall survival, 1 - F event-free survival). Horizon tau. Death-first two-tier
rule: if either patient dies by tau the longer survivor wins; if both survive tau, the later first nonfatal event wins; equal times tie.
W, L = win and loss probabilities for treatment; win ratio W/L; net benefit W - L. The open quantity is
b_a(t) = P(E_a <= t, D_a > tau), bounded by l_a(t) = [F_a(t) - G_a(tau)]_+ and u_a(t) = inf over s in [t, tau] of (F_a(s) - G_a(s)).

## Claims and where they are proved

| ID | Claim | Location | Evidence |
|---|---|---|---|
| SHARP | Sharp range of W, L, W - L and (when the smallest L is positive) W/L given four curves, with ties and atoms; the same two pairs of joint laws attain both ends at every horizon; every interior value attained | Theorem 1, Section 3 | written proof (combines Arnold-Molchanov-Ziegel Theorem 6 with Mao 2025 Section 2.2); [code/reproduce.py](code/reproduce.py), [code/verify.py](code/verify.py) |
| RANDTIME | Sharp range for an independent random comparison time | Section 3.1 | written proof |
| TOY | Four patients per arm, tau = 4: W, L = 7/16, 3/16 (ratio 7/3) and 1/2, 1/8 (ratio 4) | Section 2 | [code/toy_example.py](code/toy_example.py) (exact) |
| LINKED | Sharp interval with linked landmark counts, exact compatibility test, explicit construction; colon 1 year [1.576, 1.721] -> [1.603, 1.692] | Proposition 2, Section 4.1 | written proof; [code/colon_landmark.py](code/colon_landmark.py), [code/check_multiple_landmarks.py](code/check_multiple_landmarks.py), [data/colon_one_year_linked.csv](data/colon_one_year_linked.csv) |
| TRIALS | Colon ranges 1.576-1.721, 1.355-1.543, 1.491-1.552, 1.470-1.478 at 1, 2, 4, 7 years; HF-ACTION 1.173-1.399, 1.066-1.747, 0.922-1.906, 0.874-2.010 at 1-4 years | Table 1, Figure 1, Section 5.1 | [certificates/results.csv](certificates/results.csv), [certificates/endpoints.json](certificates/endpoints.json) |
| MAO | Mao's elementary and nonnegative-association outer ranges; association range above one at all HF-ACTION horizons; colon 7 y count-adjusted 1.4795 exceeds the association upper end 1.4776 | Table 2, Section 5.2 | [code/bands.py](code/bands.py), [certificates/mao_comparison.csv](certificates/mao_comparison.csv) |
| DIGIT | Digitised-curve sensitivity: same eight classifications; HF 4 y [0.872, 2.018], colon 7 y [1.471, 1.483] | Section 5.3 | [code/prepare_curves.py](code/prepare_curves.py) (rebuilds locally from fetched WinKM coordinates) |
| ESCORT | ESCORT-1st: [1.357, 1.615] at 6 months, [1.171, 2.178] at 12 months, [1.285, 1.648] at 18 months (flat tail) | Section 5.4 | [code/escort1st.py](code/escort1st.py), [certificates/escort1st.json](certificates/escort1st.json), [data/escort1st/AUDIT.md](data/escort1st/AUDIT.md) |
| BANDS | Simultaneous bands for the curves propagate to the ratio; colon 1 y [0.41, 7.01]; every horizon straddles one | Proposition 3, Section 6.1 | written proof; [certificates/bootstrap.csv](certificates/bootstrap.csv) |
| BOOT | Nominal patient bootstrap (4,000 resamples, seed 20261203): colon lower limits 1.143, 1.056, 1.175, 1.174; no HF-ACTION direction retained | Table 2, Section 6.2 | [code/bootstrap.py](code/bootstrap.py), certificates/bootstrap.csv |
| WINKM | WinKM's running maximum leaves totals unchanged only when both are nondecreasing over the grid; example q = 3/4: ratio 3 returned as 0.75; published examples change little (HF 2 y 1.2664 -> 1.2835; colon 7 y 1.4795 -> 1.4781), no direction changes | Section 7 | [code/audit_winkm.R](code/audit_winkm.R), [code/test_winkm_patch.R](code/test_winkm_patch.R), [code/winkm_patch.R](code/winkm_patch.R), [certificates/winkm_counterexample.csv](certificates/winkm_counterexample.csv), [certificates/winkm_landmarks.csv](certificates/winkm_landmarks.csv) |
| STAB | Deterministic tolerance: each endpoint moves by at most p + h (Appendix A thresholds in percentage points) | Appendix A | written proof |
| IPCW | IPCW benchmark: 7 of 8 published values reproduced on a 0.1-year grid; HF-ACTION 4-year 1.26 matched by none of twelve variants (open) | Appendix B | [code/audit_ipcw.R](code/audit_ipcw.R), [code/audit_censor_ties.R](code/audit_censor_ties.R), [code/audit_ipcw_grids.R](code/audit_ipcw_grids.R), certificates/ipcw_*.csv |

The calculator is [code/winbounds.py](code/winbounds.py) (standard library, exact fractions). Numerical results are plug-in values
from estimated curves; the general statements rest on the written proofs.

## Evidence and replay

- [code/replay.sh](code/replay.sh) runs every check in order (Python checks; `--with-r` adds the R audits). Each Python check exits
  nonzero with a message if a result differs from its certificate, also under python -O.
- [code/fetch_winkm_inputs.py](code/fetch_winkm_inputs.py) downloads the WinKM inputs from the pinned commit and checks each git blob
  identifier; nothing from WinKM is shipped.
- Data provenance: [data/PROVENANCE.md](data/PROVENANCE.md); rebuild from the rmt package: [code/extract_risk_sets.py](code/extract_risk_sets.py).
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md):
  internal review; [RESEARCH_GATES.json](RESEARCH_GATES.json): contribution map, sources and limitation records.

## Credit and limits

- Credit: Arnold, Molchanov and Ziegel (extremal joint laws with ordered marginals); Mao (2024, 2025, 2026; the curve-based approximation, its bounds and case studies, WinKM and the rmt data); Pocock et al., Finkelstein and Schoenfeld, Buyse (win ratio and pairwise comparisons); Guyot et al. (curve reconstruction); Imbens and Manski, Fang and Santos (inference for partially identified and directionally differentiable parameters); Nutz and Wang (directional transport).
- Scope: two-tier death-first rule; patients drawn independently from the two arms. Ranges from estimated curves are plug-in ranges; the bootstrap limits are nominal and their coverage is not established. The published HF-ACTION four-year IPCW value (1.26) was matched by none of the tested grids and its computation remains open; the sharp set conditional on WinKM's extra counts is open. The WinKM change has not been offered upstream. Unrefereed candidate.
- No human referee, independent reproduction or proof-assistant formalisation. Literature check of limited scope (December 2026).

## Records

CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes: [SHA256SUMS](SHA256SUMS). Licences: [LICENSE.md](LICENSE.md)
(CC0-1.0; code also MIT; four rmt-derived data files GPL-2.0-or-later); citation: [CITATION.cff](CITATION.cff); deposit metadata:
[.zenodo.json](.zenodo.json).
