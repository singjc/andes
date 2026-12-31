# PR draft: rank the DIA vote cut by a candidate's matched share, not by its matched count

**Status: draft. Not opened. Do not open without the maintainer's approval.**

Branch: `exp/dia-vote-length-norm-clean`, commit `cb4639e1`, stacked on `fix/dia-retrieval-depth-k`
(`539b5e41`) on `main` at `f196dc33`. 10 files, +52 and -3 lines, one flag, no new constant.

## Title

feat(dia): rank the vote cut by a candidate's matched share, not its matched count

## What this changes

When a DIA spectrum's candidate list is longer than the retrieval depth, the fragment index keeps the
candidates with the highest key, and that key is built on the raw number of matched fragment ions.
`--dia-vote-length-norm` divides the existing key by the ions the candidate could have matched at
all: two series over its own residue gaps. The candidate is then ranked by the share of its own
evidence.

The divisor is the candidate's own length, which the index already stores, so the change adds no
number of its own. The division is applied to the whole key, so the RT term keeps the weight it has in
`rt_key` rather than being rescaled against the vote.

Hidden and off while it is measured.

## Why

The depth flag exists because this ranking is unfair to short peptides. A peptide of nine residues
has sixteen possible b and y ions; one of twenty-five has forty-eight. Ranked by the raw count, the
short peptide sits below the cut even when it has matched nearly everything it could.

That is not a guess. Instrumenting the cut itself shows where the discarded candidates sit:

| depth | spectra at the depth | cuts inside a tie | ties as a share of the discards | vote at the cut | best vote |
|---|---|---|---|---|---|
| 100 | 99.8 % | 99.0 % | 0.1 % | 18.66 | 23.21 |
| 300 | 99.2 % | 99.7 % | 0.1 % | 17.60 | 23.20 |

Almost every cut lands inside a tie, yet ties are 0.1 % of what is discarded. What a deeper pool
reaches is **strictly weaker on the vote**, which is what the length bias predicts. So the fix is not
a tie rule and not a bigger pool: it is the ranking.

## Measured effect

D8a, eight slices, default depth, one run, matched paired entrapment FDP:

| alpha | raw count, N | its FDP | matched share, N | its FDP | change |
|---|---|---|---|---|---|
| 0.001 | 60,227 | 0.00080 | 61,967 | 0.00092 | +2.9 % |
| **0.005** | **66,681** | **0.00439** | **69,152** | **0.00424** | **+3.7 %** |
| 0.01 | 69,648 | 0.00827 | 72,208 | 0.00900 | +3.7 % |

The 0.005 row is the comparison that holds: more precursors at a *lower* measured FDP, so the gain is
not bought with false positives. The 0.01 row has a higher FDP, so it is not matched and is shown only
for completeness.

**It replicates at a second decoy seed.** The same pair at decoy seed 7 (jobs 63038174 and 63038175,
graded by 63055850, `r96/eval/vnorm-s7-D8a.json`):

| alpha | raw count, N | its FDP | matched share, N | its FDP | change |
|---|---|---|---|---|---|
| **0.005** | **67,645** | **0.00463** | **69,816** | **0.00454** | **+3.2 %** |
| 0.01 | 70,082 | 0.00886 | 72,529 | 0.00852 | +3.5 % |

At this seed the FDP falls at **both** alphas, so both rows are matched comparisons and both agree
with seed 42: +3.2 % against +3.7 % at 0.005. Two seeds, one direction, never at a worse FDP.

Cost, and here the second seed widens the claim rather than confirming it: 2,738 s against 2,613 s
wall (+4.8 %) and 99.6 GB against 96.6 GB (+3.1 %) at seed 42, but 2,869 s against 2,532 s wall
(+13.3 %) and 101.2 GB against 96.5 GB (+4.8 %) at seed 7. The two raw-count arms spend almost the
same (2,613 and 2,532 s, 96.6 and 96.5 GB), so the spread sits in the fair-vote arms. The honest
figure is therefore **+5 to +13 % wall and +3 to +5 % memory**, not the +4.8 % one seed suggested.
The depth flag buys a similar direction for about 1.5 times the wall time and up to 1.8 times the
memory, so the ratio argument survives the wider range, and it is the ratio and not the single
number that this flag is offered on.

Both arms share one binary, so the contrast holds, but that binary was built before an unrelated
`rustfmt` sweep was undone on this branch. Jobs 63034429 and 63034430 repeat the pair from the clean
commit and these numbers will be replaced by theirs.

## What is still open

1. **One set, one seed for the headline.** D8a and D6 at decoy seed 42; a second seed on D8a and an
   Orbitrap control are running. D1 and CI-diapasef have not been run.
   **Warning, 2026-12-31:** the Orbitrap control did not run to the end. Both arms died on
   `Disk quota exceeded` on 29 Dec, and nobody noticed until a regrade came back empty. It is rerun as
   `vn2x-ms1-v0/v1` (jobs 63548563 to 63548565), and D1, CI-diapasef, CI-astral and SCIEX pairs now run
   too (jobs 63542705 to 63542719).
2. **Run 3 of D6 moves backwards.** At both alphas, with its measured FDP falling furthest at the same
   time, which is the confound of lining arms up at a nominal alpha instead of a matched FDP. It is
   reported rather than averaged away.

## Settled: this does not replace the retrieval depth

The reason to build this was the hope that a fair ranking would make `--fragment-index-top-k`
unnecessary. All four combinations were run on D8a on one binary, and that hope is refuted:

| arm | wall | peak RSS | alpha 0.005: N (FDP) |
|---|---|---|---|
| raw count, default depth | 2,613 s | 96.6 GB | 66,681 (0.00439) |
| matched share, default depth | 2,738 s | 99.6 GB | 69,152 (0.00424) |
| raw count, depth 300 | 3,928 s | 177.3 GB | 73,921 (0.00514) |
| matched share, depth 300 | 4,010 s | 176.5 GB | 74,762 (0.00476) |

The fair vote recovers about a third of what the deeper pool recovers, and the two overlap: on top of
depth 300 it is worth +1.1 % rather than +3.7 %, because a deeper pool already reaches many of the
short peptides the unfair ranking dropped. What stands is the ratio. The depth flag costs +50 % wall
and +84 % memory for +10.9 %; this costs +5 to +13 % wall and +3 to +5 % memory over two seeds for
+3.2 to +3.7 %, and still adds +1.1 % at a lower measured FDP where the depth flag is already in
force.

### But more slices and a fair vote together do beat the depth flag

The same question asked a second way, with the slice count as the lever instead of the depth. Jobs
63034982, 63034983 and 63034984 run 4, 8 and 14 slices on D8a from the one `vln2` binary, graded by
63055848 (`r96/eval/dose-D8a.json`), all at alpha 0.005 and matched paired entrapment FDP:

| slices | vote | wall | peak RSS | N at alpha 0.005 | its FDP |
|---|---|---|---|---|---|
| 4 | raw count | 2,224 s | 79.9 GB | 52,921 | 0.00488 |
| 8 | raw count | 2,512 s | 96.6 GB | 66,681 | 0.00439 |
| 8 | matched share | 2,738 s | 97.8 GB | 69,152 | 0.00424 |
| 14 | raw count | 3,063 s | 128.9 GB | 73,204 | 0.00529 |
| **14** | **matched share** | **3,311 s** | **128.7 GB** | **75,366** | **0.00444** |
| 8, depth 300 | raw count | 3,928 s | 177.3 GB | 73,921 | 0.00514 |
| 8, depth 300 | matched share | 4,010 s | 176.5 GB | 74,762 | 0.00476 |

The last three rows are the comparison. **Fourteen slices with the fair vote beat eight slices with
depth 300 on every column at once**: 75,366 precursors against 73,921, at a lower FDP (0.00444
against 0.00514), for 84 % of the wall time and 73 % of the memory. It also beats the depth flag
combined with the fair vote, 75,366 against 74,762, again for less of both resources. On this set the
cheaper way to reach the same precursors is to cut the mobility axis finer, not to make the candidate
pool deeper.

Two further readings of the same table. The fair vote holds at every slice count, +3.7 % at eight and
+3.0 % at fourteen, and at fourteen it takes the FDP down furthest, 0.00529 to 0.00444, so the raw
count gets measurably dirtier as the slices get thinner while the matched share does not. And the
slice dose-response has not flattened: 4 to 8 slices is +26.0 % and 8 to 14 is +9.8 %, for +12.9 %
and +21.9 % more wall time. There is no plateau at fourteen to report.

Three limits. The slice count is itself a fitted number, which is the argument for
`--dia-mobility-slice-width`: fourteen is right for D8a's windows and means nothing on another
method. Slices are a diaPASEF-only lever, while the depth flag at least applies to any instrument.
And these are single-seed arms, where the eight-slice pair has two seeds.

### The fair vote's gain shrinks as the slices get thinner

The missing four-slice cell landed (job 63109247, graded by 63109274), so the dose-response is a
full 2x3 on one binary at alpha 0.005 and matched paired FDP:

| slices | raw count, N (FDP) | matched share, N (FDP) | change | wall, raw to fair | RSS, raw to fair |
|---|---|---|---|---|---|
| 4 | 52,921 (0.00488) | 56,785 (0.00528) | **+7.3 %** | 2,224 to 2,344 s | 79.9 to 88.2 GB |
| 8 | 66,681 (0.00439) | 69,152 (0.00424) | **+3.7 %** | 2,512 to 2,738 s | 96.6 to 97.8 GB |
| 14 | 73,204 (0.00529) | 75,366 (0.00444) | **+3.0 %** | 3,063 to 3,311 s | 128.9 to 128.7 GB |

The gain falls as the slice count rises, 7.3 to 3.7 to 3.0 %, which no pair of arms could have shown.
That is the behaviour the mechanism predicts: the fair vote corrects a length bias in the vote cut,
and a thinner slice holds fewer candidates, so the cut binds less often and there is less bias left
to correct. It also sets a boundary on the flag's value. On a set already sliced thin, the fair vote
is worth about 3 %, not the 7 % a coarse arm suggests.

One row needs a caveat the others do not. At four slices the FDP **rises**, 0.00488 to 0.00528, so
that +7.3 % is not an FDP-matched comparison and should be read as an upper bound; at eight and
fourteen the FDP falls, so those two are clean. The four-slice row is also the only one where memory
rises meaningfully, 79.9 to 88.2 GB, against a point or less at the other two counts.

### The rescorer's own weights say the same thing

The argument for this change is that the raw-count vote over-selects long peptides. That can be read
out of the rescorer instead of argued, because it writes its fitted weights to
`*.percolator.weights.txt`. If the vote hands the rescorer a candidate set biased towards length, the
fitted length weight has to subtract length back out. Mean normalised weight of `p1_peplen` over the
three cross-validation bins, first run of each D8a arm:

| slices | raw count | matched share | shift |
|---|---|---|---|
| 4 | **-0.302** | -0.193 | +0.109 |
| 8 | **-0.094** | **+0.030** | +0.124 |
| 14 | **-0.014** | **+0.031** | +0.045 |

Every raw-count arm gives length a negative weight, and the fair vote raises it in all three pairs,
to a positive weight at eight and fourteen slices. The rescorer stops paying to undo the nomination
bias, which is the mechanism this change claims, measured from the fitted model rather than asserted.

The two readouts also agree on the dose. The raw-count correction shrinks as the slices get thinner,
-0.302 to -0.094 to -0.014, because thinner slices reduce the same bias by holding fewer candidates
per vote; and the identification gain shrinks over the same three counts, 7.3 to 3.7 to 3.0 %. Two
independent measurements pointing the same way is better evidence for the mechanism than either alone.

Three limits on this table: one run of each arm, one dataset, and the weights are small in absolute
terms next to the leading features. It supports the direction and the ordering, not a size.

## Destination

If the gain holds across sets and seeds, this should become the behaviour and the flag should go,
because there is no case for ranking candidates by a count their length decides. Two seeds on D8a now
agree (+3.7 % and +3.2 %, both at a lower FDP) and D6 adds a third set at +2.8 %, so the seed half of
that condition is met on one set. A flag that stays hidden and off reaches nobody. Until then it is
hidden so the two rankings can be compared on one binary.

## Verification

**Merge and formatting against today's `main` (`f196dc33`).** `git merge-tree` reports 0 conflicts.
Per-file `rustfmt --check` over the 12 `.rs` files this branch touches flags 9 at the branch commit
and the same 9 at the base, so the branch adds no formatting drift. The repository has no
`rustfmt.toml` and `main` is not clean under default settings, so the equality with the base is the
result rather than the count itself.

`cargo check` and `cargo clippy` clean with the benchmark features and with default features. The
build slot reports 383 input tests and 1,401 andes tests passing at the commit above. `select_top_k_by`
had to lose its `#[cfg(test)]` gate, since the fair ranking is its first use outside tests.

Formatting touches only the lines this change adds. An earlier version of this branch was rebuilt from
scratch for exactly that reason: `cargo fmt -p` reformatted 159 files and broke the file-size ratchet.

## Credit

The vote cut and the fragment index are andes's own. The benchmark design, the paired entrapment FDP
and the harness follow OpenDIA; the rescoring lineage is mProphet, PyProphet and OpenSWATH.
