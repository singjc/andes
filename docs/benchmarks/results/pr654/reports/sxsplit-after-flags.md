# Did the flags close the hole they were predicted to close on SCIEX?

Job 63321468 (`kodsx-ms1-q1-k300`), 63322393 (`kodsx-ms1-q0`), 63322394 (`kodsx-ms1-q0-k300`).
Script `scripts/sxsplit2.sbatch`, derived from `sxsplit.sbatch`.

## Why this measurement exists

The retrieval-depth prediction for SCIEX was made from a column, not from a count. `sxsplit` broke the
SCIEX gap into four exclusive states and found **25.7 % of DIA-NN's sequences never scored at all**,
5.2 times the CI-diapasef figure. The claim built on that was specific: depth adds candidates, so it
acts on the never-scored column, so it should pay most on this vendor.

The count agreed, +13.2 %, the largest depth gain of any set outside D8a. But a count can rise for
many reasons. A rescorer that ranks better would also raise the count while leaving the never-scored
column untouched. So the count alone does not confirm the account; only the column does.

## Prediction, written before the numbers

Recorded in the script header before submission: never scored falls to between 10 and 18 %, accepted
rises from 44.0 % to between 55 and 62 %. The stated failure mode was never scored staying near 25 %
while accepted rises, which would mean the gain came from ranking and my account of this vendor was
wrong.

## Result, depth 300 with the keep

| state | baseline | depth 300 with keep | change |
|---|---|---|---|
| accepted | 44.0 % | **58.4 %** | +14.4 points |
| near the cut (q <= 0.1) | 6.0 % | 8.1 % | +2.1 |
| far from it (q > 0.1) | 24.3 % | 21.9 % | -2.4 |
| **never scored** | **25.7 %** | **11.5 %** | **-14.2** |

Both predictions held. Never scored fell to 11.5 %, inside the 10 to 18 % written in advance, and
accepted rose to 58.4 %, inside the 55 to 62 % written in advance.

The four states are exclusive and sum to 100 % by construction, so no choice of input file can move
work between them. That is the property that makes this decomposition worth more than a count.

### The reading I first took from this table was wrong

I wrote that the accepted share rose 14.4 points while never scored fell 14.2, so every precursor the
flags gained came out of the column the prediction named. The arithmetic is right and the conclusion is
wrong. This arm changes three things at once, and the chain below shows the two numbers sum from **two
different mechanisms** that happen to cancel into one tidy figure. Summing a joint arm is how a
mechanism claim gets made without evidence, which is the fault this whole measurement exists to avoid.

## The chain, one change at a time

All four arms are scored against the same 424,699 DIA-NN sequences.

| arm | accepted | near | far | never scored |
|---|---|---|---|---|
| baseline: old binary, depth 100, keep off | 44.0 % | 6.0 % | 24.3 % | 25.7 % |
| new binary, depth 100, keep off | 48.2 % | 6.7 % | 19.1 % | 26.0 % |
| new binary, **depth 300**, keep off | 55.2 % | 8.7 % | 24.6 % | **11.5 %** |
| new binary, depth 300, **keep on** | 58.4 % | 8.1 % | 21.9 % | **11.5 %** |

Each step moves a different column:

| step | accepted | never scored | what it did |
|---|---|---|---|
| binary | +4.2 | **+0.3**, flat | ranking: the far column falls 5.2 points |
| **depth** | +7.0 | **-14.5** | retrieval, and nothing else |
| keep | +3.2 | **0.0**, exact | ranking: the far column falls 2.7 points |

The depth prediction holds more exactly isolated than joint. Inside one binary, with the keep off,
depth 300 takes never scored from 26.0 % to 11.5 %, a fall of **14.5 points**, and that column is the
only one it empties. The far column rises 5.5 points at the same time, which is what a deeper pool
should do: a precursor that was never a candidate becomes a candidate that is scored, and not all of
them are scored well.

The two flanking steps prove the contrast rather than weaken it. The newer binary leaves never scored
flat at 26.0 % while taking 5.2 points out of the far column, so the binary ranks better and retrieves
nothing more. The keep leaves never scored **identical to the decimal**, 11.5 % with it off and 11.5 %
with it on, which is the result a flag that reranks retained peptidoforms must give if the account of
it is right. Neither flag does the other's work.

## What one arm could not attribute

The joint arm differs from the baseline in three ways at once: a newer binary, depth 300 instead of
100, and the keep on. The count-level work already showed the binary alone is worth +16.0 % here, so
attributing the whole column move to depth would repeat exactly the error the count-level caveat was
written to avoid. Jobs 63322393 and 63322394 added the two intermediate arms, which is what makes the
chain above an attribution and not a guess.

## The residual gap changed shape

After the flags the largest remaining column is no longer retrieval. It is **21.9 % far from the cut**,
against 11.5 % never scored. The SCIEX residual now looks like the CI-diapasef residual, which sits at
about 25 % far and 4.9 % never scored.

That is a convergence worth naming. Two vendors that began with different problems now have the same
one: andes finds the precursor and ranks it badly. A deeper pool cannot fix that column, and neither
flag in these two pull requests addresses it. It is the far-quarter problem, and the thing it needs is
the `pass2.rs` change recorded in the README as declined work, which would record which row won a
contested peak.

## Instrument

The first submission reported "no runs matched" against a directory that plainly held the run. The arms
are not all on one filesystem: the baseline arms are under `/nfs/research/juan/singj/pr654/r96` and the
build-slot arms are on `/hps/nobackup/.../pr654-r96`, while DIA-NN's report stays under `/nfs`. Reading
one root for both was the fault. The script now takes the arm root and the reference root as separate
variables, with the reason recorded at the variable, and the output name is a parameter so one arm's
report cannot overwrite another's.
