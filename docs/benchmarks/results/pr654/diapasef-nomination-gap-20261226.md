# Where the diaPASEF gap is: andes scores DIA-NN's precursors and ranks them badly

Date 2026-12-26. Set D8a of the PR 654 benchmark, a single diaPASEF run
(`20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d`, 400 ng HeLa). andes
`main` at `71c614be` with `--dia-mobility-slices 8`, DIA-NN 2.7.0, identical search space, 96
threads, 400 GB.

## Why this run

D8a is the worst case by far. At eight mobility slices and a matched paired entrapment FDP of 1 %,
andes reaches 67,579 precursors per run against DIA-NN's 112,128, a factor of 1.66. On the
multi-run diaPASEF sets the same build is much closer: D6 18,676 against 23,895 (1.28) and D1
65,165 against 69,267 (1.06). D8a is the only single-run diaPASEF set.

DIA-NN's own log says **MBR was turned off** on D8a ("at least two files are required"), so the
single-run second pass is not what DIA-NN used to win here. That rules out the obvious hypothesis.

## What the overlap says

Keyed on (stripped sequence, charge), at each tool's own 1 % precursor q:

| | Count |
|---|---|
| DIA-NN precursors | 101,598 |
| andes precursors | 70,955 |
| shared | 58,094 |
| DIA-NN only | 43,504 |

Of the 43,504 DIA-NN-only precursors, andes scores 31,733 somewhere in its output and never scores
the other **11,771** at all: those keys have no row in the run's PSM table at any q. So three in
four of the precursors andes misses are ones it did look at and rank badly, and only one in four
never reached the scorer.

## Correction: the first version of this page said 27,466 were never scored

That number was wrong, and so was the headline it produced. The diagnostic keyed andes's peptides
with a regex that removed bracket modification tags, but andes writes a modification as
`C+57.02146`. The mass stayed inside the sequence, so every modified peptide failed to match
DIA-NN's stripped sequence and was counted as never scored. Carbamidomethyl (C) is a fixed
modification here, so that silently moved every cysteine peptide, and every oxidised methionine
peptide, into the never-scored group.

With the keying fixed (commit in `docs/.../scripts/d8a_*.py`, re-run as jobs 61925439 to 61925441),
the never-scored group at eight slices falls from 27,466 to 11,771 and the shared group rises from
46,657 to 58,094. A second, earlier bug in the same reader (a row naming two proteins carries one tab
more than the header, which shifted every later column) was fixed first and did not change the
eight-slice counts.

The conclusion changes with the numbers. This is mostly **not** a nomination hole. It is a ranking
problem: andes sees most of what DIA-NN reports and does not score it well enough to keep.

## What is left of the nomination hole

The 11,771 that andes never scores are still a real population and they still have a shape: 58.5 %
are nine residues or shorter against 13.7 % of the shared set, and their median DIA-NN quantity is
the lowest of the three groups. A short peptide has few fragments, so it ranks low on matched-ion
count in a crowded diaPASEF window. Retrieval depth moves exactly this group: at depth 300 it falls
from 11,771 to 3,708 while the shared set rises from 58,094 to 63,206 (see
`retrieval-depth-20261226.md`).

That leaves the 34,684 precursors that andes scores at depth 300 and does not identify as the whole
remaining gap, which is a scoring and FDR question rather than a retrieval one.

## And it is not a calibration problem either

For those precursors, andes's best q over the whole PSM table (job 61943025):

| andes best q | Depth 100 | Depth 300 | Share at depth 300 |
|---|---|---|---|
| 0.01 to 0.02 | 1,311 | 1,840 | 5.3 % |
| 0.02 to 0.05 | 1,682 | 2,214 | 6.4 % |
| 0.05 to 0.1 | 1,213 | 1,558 | 4.5 % |
| 0.1 to 0.2 | 1,337 | 1,714 | 4.9 % |
| 0.2 to 0.5 | 2,589 | 2,948 | 8.5 % |
| 0.5 to 0.8 | 4,115 | 3,600 | 10.4 % |
| 0.8 to 1.0 | 19,486 | 20,810 | 60.0 % |
| median best q | 0.898 | 0.912 | |

Six in ten sit at q >= 0.8 and the median is 0.91. Only one in twenty sits in the band just above the
cut where a better FDR calibration or a slightly stronger rescoring model would win them. So andes
does not nearly identify these precursors: for most of them its score treats the correct answer like
a decoy.

The group is also faint. Its median DIA-NN quantity is log10 4.56 against 5.03 for the shared set,
about 3x lower, so part of this is a real sensitivity limit at the faint end.

## The dropped precursors have no fragment evidence at all

Taking andes's best-scoring PSM for each DIA-NN precursor and reading its PIN features, split by
whether andes keeps it (job 61976601, 97,890 PSMs matched):

| Feature | Kept (median) | Dropped (median) | Gap in IQRs |
|---|---|---|---|
| `p1_dia_n_frag` | 14 | **1** | 1.30 |
| `p1_NumMatchedMainIons` | 14 | **1** | 1.30 |
| `p1_dia_ion_frac` | 1.00 | 0.17 | 5.00 |
| `p1_andesms2_dia_sum3_explained` | 0.99 | 0.14 | 5.06 |
| `p1_andesms2_pred_explained` | 0.99 | 0.12 | 2.87 |
| `p1_FragTopKObserved` | 0.83 | 0.00 | 1.67 |
| `p1_dia_apex_frac` | 0.91 | 0.21 | 1.24 |

The dropped group's best PSM matches **one** fragment. Its predicted spectrum explains 12 % of the
signal against 99 % for the kept group, and its top predicted fragments are not observed at all.

That changes what the remaining gap is. andes is not weighing good fragment evidence badly: for these
34,684 precursors it holds no row anywhere in the table with real fragment evidence, since a row with
14 matched ions would have scored better and been the best-q row instead. A stronger discriminant or
a better FDR model cannot rescue a PSM with one matched ion. Either the right retention time was
never scored for that precursor, or the fragments were not extracted where it was scored.

So the honest statement of the residual is: about 38,000 of DIA-NN's 101,598 D8a precursors (3,708
never scored plus 34,684 scored with no fragment evidence) have no usable evidence in andes's output
at all. The next hypothesis has to be about DIA extraction and which scans get scored, not about
scoring or calibration. That is a different investigation from this one, and it is where the gap now
lives.

## The cause: a fixed 5 ppm MS1 gate against a 9 ppm MS1 error

`--dia` scores a candidate only when its monoisotopic m/z has an MS1 survey peak within
`--dia-ms1-tol-ppm`, which defaults to 5. The gate runs inside candidate retrieval, so a candidate
it rejects is never scored and never appears in the table.

The D8a search log measures the run's own MS1 mass-error spread at **9.00 ppm** (pass 2, from
149,947 confident ions). A 5 ppm gate is about half of one robust standard deviation of that error,
so it rejects the majority of true precursors. The option's own help already says diaPASEF needs a
wider gate than the default.

The other diaPASEF sets measure much smaller MS1 spreads after recentring (D6: 1.66 to 2.95 ppm, D1:
3.14 to 3.98 ppm), which is consistent with D8a being the outlier in the gap as well.

Pass 2 does not have this problem: it sizes its own MS1 window at five robust standard deviations of
the spread it measures, capped at 20 ppm. Only pass 1 holds a fixed number.

## What is being measured

Four arms on the stored `main703b` build, no code change, so the gate is the only variable:

| Arm | Gate (ppm) | Job |
|---|---|---|
| main-ms8-p15 D8a | 15 | 61671256 |
| main-ms8-p25 D8a | 25 | 61671257 |
| main-ms8-p15 D6 | 15 | 61671258 |
| main-ms1-p15 D8a | 15 | 61671259 |

Branch `exp/dia-ms1-gate` (commit `241e47aa`) makes the gate self-calibrating: the MS1 recentring
prepass already measures the error of the run's confident PSMs and discards its spread, so it now
keeps the spread and widens the gate to five robust standard deviations, capped by the prepass
window. The measurement can only widen a gate, so `--dia-ms1-tol-ppm` stays a floor.

## The gate width is not the cause: measured, NEGATIVE

Widening the gate makes D8a monotonically worse, at the run's own 1 % q:

| Arm | Gate (ppm) | Precursors | Protein groups |
|---|---|---|---|
| main-ms8 | 5 | 64,850 | 7,179 |
| main-ms8-p15 | 15 | 61,560 | 7,237 |
| main-ms8-p25 | 25 | 59,638 | 7,177 |
| main-ms1 | 5 | 29,772 | 5,601 |
| main-ms1-p15 | 15 | 23,279 | 5,215 |

And at a matched paired entrapment FDP of 1 %, which is the number that counts:

| Set | Arm | Prec/run at matched FDP |
|---|---|---|
| D8a | main-ms8 | 67,579 |
| D8a | main-ms8-p15 | 65,608 (-2.9 %) |
| D8a | main-ms8-p25 | 64,083 (-5.2 %) |
| D8a | main-ms1 | 36,547 |
| D8a | main-ms1-p15 | 29,732 (-18.6 %) |
| D6 | main-ms8 | 18,676 |
| D6 | main-ms8-p15 | 18,077 (-3.2 %) |

The nominated rows fall as well (5,502,830 at 5 ppm against 5,337,412 at 25 ppm), which says what
went wrong with the reasoning: the gate is not only a filter on true precursors, it is also what
keeps false candidates out of the fixed 100-deep re-rank pool the fragment index holds per spectrum.
Widen it and more decoys and wrong charges compete for the same 100 slots, so true precursors are
pushed out of the pool before they are ever nominated. The 9.0 ppm "MS1 spread" pass 2 reports is
measured inside a 20 ppm window over blended timsTOF survey peaks, so it is not the accuracy the
gate sees after recentring.

Branch `exp/dia-ms1-gate` (commit `241e47aa`, lint and tests clean) is therefore parked, not merged.

## What this points at instead

The gate trading true precursors against pool slots says the pool depth binds, and retrieval depth
then confirmed it: depth 300 at eight slices takes the never-scored group from 11,771 to 3,708 and
adds 12.4 % precursors at a better FDP. See `retrieval-depth-20261226.md`. What depth does not fix is
the 34,684 precursors andes scores and ranks badly, which is where the rest of this gap lives.

## Scripts

`eval/d8a_overlap.py`, `eval/d8a_missing.py`, `eval/d8a_profile.py`, `eval/d8a_space.py` and
`eval/d8a_axes.py` under `/nfs/research/juan/singj/pr654`, with copies in
`docs/benchmarks/results/pr654/scripts/`. Every one of them keys peptides the same way, so the
modification-stripping fix applies to all five.
