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

Cost: 2,738 s against 2,613 s wall (+4.8 %), 99.6 GB against 96.6 GB peak resident size (+3.1 %), the
same 0.52 CPU efficiency. The depth flag buys a similar direction for about 1.5 times the wall time
and up to 1.8 times the memory.

Both arms share one binary, so the contrast holds, but that binary was built before an unrelated
`rustfmt` sweep was undone on this branch. Jobs 63034429 and 63034430 repeat the pair from the clean
commit and these numbers will be replaced by theirs.

## What is still open

1. **One set, one seed for the headline.** D8a and D6 at decoy seed 42; a second seed on D8a and an
   Orbitrap control are running. D1 and CI-diapasef have not been run.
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
and +84 % memory for +10.9 %; this costs +4.8 % and +3.1 % for +3.7 %, and still adds +1.1 % at a
lower measured FDP where the depth flag is already in force.

## Destination

If the gain holds across sets and seeds, this should become the behaviour and the flag should go,
because there is no case for ranking candidates by a count their length decides. A flag that stays
hidden and off reaches nobody. Until then it is hidden so the two rankings can be compared on one
binary.

## Verification

`cargo check` and `cargo clippy` clean with the benchmark features and with default features. The
build slot reports 383 input tests and 1,401 andes tests passing at the commit above. `select_top_k_by`
had to lose its `#[cfg(test)]` gate, since the fair ranking is its first use outside tests.

Formatting touches only the lines this change adds. An earlier version of this branch was rebuilt from
scratch for exactly that reason: `cargo fmt -p` reformatted 159 files and broke the file-size ratchet.

## Credit

The vote cut and the fragment index are andes's own. The benchmark design, the paired entrapment FDP
and the harness follow OpenDIA; the rescoring lineage is mProphet, PyProphet and OpenSWATH.
