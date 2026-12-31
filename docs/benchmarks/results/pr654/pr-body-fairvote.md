# Pull request body: rank the DIA vote cut by a candidate's matched share

This file is the text to paste. Written in ASD-STE100: short sentences, active voice, one idea in each
sentence. The working record is in `fairvote-pr-draft.md` and in the README of this directory.

Branch: `exp/dia-fair-vote-default` (`bc05ebe3`), off `main` at `f196dc33`. 1201 andes tests and the
full search suite pass; clippy is clean on both crates. One file changes:
`crates/search/src/fragments/index.rs`.

**Withdrawn, 2026-12-31 05:06 UTC. Do not open.** The rule was that this change ships only if it does
not lose on any set. On CI-exploris (Orbitrap Exploris, six runs, one binary) it gives 47,242 to
46,823 at alpha 0.005 (-0.9 %) and 50,661 to 50,532 at alpha 0.01 (-0.3 %), with a lower FDP; matched
at the baseline's 0.518 % that is **-0.2 %**, for +5.9 % wall time. It does not beat `main` there. The
remaining arms still run, and their rows are filled below as a record of where the ranking helps.

---

## What this changes

The fragment index gives the DIA search a fixed number of candidate precursors for each spectrum. It
ranks the candidates by the number of fragment ions that each one matches. A short peptide has fewer
ions than a long peptide, so it cannot reach the same count. The cut therefore discards short peptides
that matched nearly every ion they have.

After this change a DIA search ranks each candidate by the matched count divided by the number of b and
y ions that the candidate can have. The divisor is the candidate's own length, which the index already
stores. The change adds no parameter and no constant. A DDA search keeps the raw count, because we did
not measure DDA data.

## Why

We measured the cut. At the default depth 99.8 % of the spectra fill it, and almost every cut falls
inside a tie. But the ties are only 0.1 % of what the cut discards. The candidates below the cut are
weaker on the raw count, as a length bias predicts. A deeper pool reaches them, but at about 1.5 times
the wall time and up to 1.8 times the memory. This change reaches them by ranking, not by depth.

## Measured effect against `main`

Each pair of arms comes from one binary and differs only in this ranking. Every count is precursors for
each run, at a fixed alpha with the measured paired entrapment proportion beside it.

| Data | Instrument | Slices | Change | Measure |
|---|---|---|---|---|
| D8a, seed 42 | timsTOF diaPASEF | 8 | +3.7 % | alpha 0.005, FDP 0.439 % to 0.424 % |
| D8a, seed 7 | timsTOF diaPASEF | 8 | +3.2 % | alpha 0.005, FDP 0.463 % to 0.454 % |
| D6 | timsTOF Pro | 8 | +2.8 % | alpha 0.005, FDP 0.556 % to 0.498 %; run 3 of 4 moves backwards |
| CI-exploris | Orbitrap Exploris | n/a | **-0.2 %** | matched at FDP 0.518 %; -0.9 % at alpha 0.005 and -0.3 % at 0.01, FDP lower |
| CI-astral | Orbitrap Astral | n/a | pending (job 63542712) | |
| PXD002952 | SCIEX TripleTOF 6600 | n/a | pending (job 63542707) | |
| D1 | timsTOF Pro | 8 | +1.4 % | matched at FDP 0.484 %; at alpha 0.005 the count is flat (+0.0 %) while FDP falls 0.484 % to 0.403 % |
| CI-diapasef | timsTOF diaPASEF | 8 | pending (job 63542719) | |

On D8a the gain falls as the mobility slice count rises: +7.3 % at four slices, +3.7 % at eight and
+3.0 % at fourteen. A thinner slice puts fewer candidates in front of the cut.

## Cost

On D8a the wall time rises 5 % to 13 % and the memory rises 3 % to 5 % across two seeds. On D1 the
wall time rises 7.3 % (134.8 min to 144.7) and the memory 6.3 % (107.1 GB to 113.8). The remaining
pending arms record the cost on the other sets.

## Credit

The entrapment method and the paired false discovery proportion follow the FDRBench approach. The
rescoring approach follows mProphet, PyProphet and OpenSWATH. The benchmark harness and the DIA
comparison follow OpenDIA.
