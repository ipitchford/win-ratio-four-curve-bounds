# Review summary (internal, AI-assisted)

This summary records the internal review of version 0.1.0-candidate. It is not peer review. The reviewers were AI systems working
from the manuscript, its code, its data and the cited sources.

## What was done (3 December 2026)

1. A Claude review panel covering five roles (editor, methodology, domain, perspective, devil's advocate).
2. A Codex adversarial review of the original manuscript, asked for the strongest counterexample or gap. It found no mathematical
   error and one wording item (the abstract needed the positivity qualification for the ratio), which was actioned. It also checked
   36,750 two-landmark configurations against Proposition 2.
3. A clean replay of every shipped check from a fresh copy.
4. One revision round (below), then a Claude re-review of everything that changed and a Codex audit of the new and rewritten proofs
   (band propagation corners on 10,000 random atomic pairs, the Section 5.2 integration by parts, the Section 7 example). Every
   round-2 item was actioned. No open correctness issue remains.

## Main objections and responses

- Originality: the paper now says plainly that Theorem 1 combines Arnold, Molchanov and Ziegel's extremal laws with Mao's ordering
  of the survivor comparison, and lists what is new: joint attainment across arms and horizons stated for the clinical estimand with
  ties and atoms, the linked-count proposition, the comparison with Mao's bounds, the sampling layer and the software observation.
- Sampling error: identification width is smaller than sampling error at these sample sizes. A new Section 6 adds a band-propagation
  proposition and a nominal patient bootstrap; ranges are called plug-in ranges and bootstrap limits nominal throughout, with
  coverage stated as not established (Fang and Santos cited).
- Mao's bounds: Section 5.2 and Table 2 compare the sharp ranges with Mao's elementary bounds and with the range under his
  nonnegative-association assumption; the claim that Mao's estimate lies inside that range was removed, and the colon 7-year case
  where it does not (1.4795 against 1.4776) is stated.
- Tone on WinKM: Section 7 describes what the code does, when it leaves values unchanged and an example, quoting Mao (2024) exactly;
  the change is supplied as a checked R function and has not been offered upstream.
- HF-ACTION four-year IPCW value: twelve grid and convention variants were tried; none gives the published 1.26, which equals the
  3.8 and 3.9-year value (1.255). Stated as open.
- Licensing: rmt-derived data are shipped under GPL-2.0-or-later with attribution; WinKM files are fetched and checked, never shipped.
- Readability: context-first abstract and introduction, a four-patient worked example, and a purpose sentence for each section.
- Code: checks raise explicit errors (no assert) and run under python -I -O; replay.sh added.

## Not done

The sharp set conditional on WinKM's additional event counts; a multi-tier extension; valid coverage for the bootstrap endpoint
limits; a register of published win-ratio trials that report only curves.
