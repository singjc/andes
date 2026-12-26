# Where the diaPASEF gap is: andes does not nominate half of DIA-NN's precursors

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
| shared | 46,657 |
| DIA-NN only | 54,941 |
| andes only | 24,298 |

Of the 54,941 DIA-NN-only precursors, andes scores 27,475 somewhere in its output and **never scores
the other 27,466 at all**: those keys have no row in the run's PSM table at any q. Every one of the
27,466 sequences is in the FASTA andes was given, and only 9 of them were scored at another charge,
so this is not a digestion difference.

Of the 27,475 that andes does score, only 1,100 sit at q <= 0.02 and most sit above q = 0.5, so once
a row exists it is usually scored badly rather than near the cut.

These counts were re-measured after a reader bug was found in the diagnostic (a row that names two
proteins carries one tab more than the header, which made pandas treat the first column as an index
and shift every later column). The eight-slice files hold no such rows, so the numbers here are
unchanged; the one-slice files do, and any one-slice overlap read before the fix was wrong.

## This is a nomination hole, not a sensitivity limit

Grouping DIA-NN's precursors by its own reported quantity decile, the share andes never scores falls
only from 36 % in the lowest decile to 19 % in the highest, while the share andes scores but does not
identify falls from 44 % to 9 %. The second curve is what a sensitivity limit looks like. The first
is flat enough that nearly one in five of the most abundant precursors DIA-NN reports never reaches
andes's scorer.

Short peptides are hit hardest: 34 % of the never-scored set is 9 residues or shorter against 14 %
of the shared set.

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

That the gate trades true precursors against pool slots says the **pool depth is the binding
constraint**, which is the same conclusion the never-scored set points at: a 7 to 9 residue peptide
has few fragments, so it ranks low on matched-fragment count in a crowded diaPASEF window and never
reaches the top 100. Arms 61677915 (`main-ms1-n300`) and 61677916 (`main-ms8-n200`) raise `--top-n`,
which in DIA also raises that pool, with everything else unchanged.

## Scripts

`eval/d8a_overlap.py`, `eval/d8a_missing.py`, `eval/d8a_profile.py` under
`/nfs/research/juan/singj/pr654`.
