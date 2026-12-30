# Pull request body: `--dia-keep-per-peptide`

This file is the text to paste. It holds no working notes and no correction history. The working
record, with every arm, job identifier and binary hash, is in `pkeep-pr-draft.md`. Written in
ASD-STE100: short sentences, active voice, one idea in each sentence.

Branch: `exp/dia-peptide-keep-main` (`ccb8fcee`). It merges into `main` at `f196dc33` with no
conflicts.

**Read the last section before you approve this.** The evidence does not support one default for all
data. It supports a different decision for each instrument class we measured, and the sizes differ by
more than a factor of twenty between them.

---

## What this changes

The DIA search cuts the candidate rows for each scan. The cut keeps a number of the best rows. If one
peptidoform holds two of those rows, the cut can discard the better row of a different peptidoform.

This change adds `--dia-keep-per-peptide`. The parameter keeps the best row of each peptidoform
before the cut. The parameter has no default value. If you do not give the parameter, the search does
what it did before.

## Measured effect

Each pair of arms uses the same machine, the same resources and the same parameters. Every row
compares two arms at one threshold, and never a nominal 1 % q value alone. Some rows are counts at a
matched paired entrapment false discovery proportion. The others are counts at a fixed alpha with the
measured proportion printed beside them. The last column of the table names which, for each row.

Read each row against itself. The two arms in a row always share a threshold and a measure. The rows
do not all share one measure. The last column names it. "Matched FDP" means the count where the two
arms sit at the same entrapment proportion. "Alpha" means the count at that fixed threshold, with the
measured proportion beside it. Compare the two arms inside a row. Do not compare a count in one row
with a count in another row.

| Data | Instrument | Slices | Baseline | With the flag | Change | Measure |
|---|---|---|---|---|---|---|
| CI-exploris, seed 42 | Orbitrap Exploris | n/a | 48,305 | 54,937 | +13.7 % | matched FDP |
| CI-exploris, seed 7 | Orbitrap Exploris | n/a | 47,365 | 52,540 | +10.9 % | matched FDP |
| CI-astral | Orbitrap Astral | n/a | 205,815 | 209,428 | +1.8 % | alpha 0.01, FDP 0.92 % both arms |
| CI-astral, seed 7, one binary | Orbitrap Astral | n/a | 196,524 | 200,314 | +1.9 % | alpha 0.005, FDP 0.488 % to 0.502 %, an upper bound |
| SCIEX PXD002952, one binary | SCIEX TripleTOF 6600 | n/a | 50,279 | 53,548 | **+6.5 %** | alpha 0.005, FDP 0.517 % to 0.444 %, lower |
| D6, default seed | timsTOF Pro | 8 | 20,628 | 22,051 | +6.9 % | matched FDP |
| D6, seed 7 | timsTOF Pro | 8 | 20,103 | 21,844 | +8.7 % | matched FDP |
| D6, one binary | timsTOF Pro | 8 | 16,964 | 17,897 | +5.5 % | alpha 0.005, FDP 0.556 % to 0.517 % |
| D1 | timsTOF Pro | 8 | 72,932 | 73,927 | +1.4 % | matched FDP |
| D1, seed 7, one binary | timsTOF Pro | 8 | 69,138 | 69,976 | +1.2 % | alpha 0.005, FDP 0.434 % to 0.435 % |
| D8a | timsTOF diaPASEF | 8 | 75,947 | 76,356 | +0.5 % | matched FDP |
| CI-diapasef | timsTOF diaPASEF | 1 | 33,802 | 35,194 | +4.1 % | matched FDP |
| CI-diapasef | timsTOF diaPASEF | 4 | 55,182 | 55,901 | +1.3 % | alpha 0.005, FDP 0.460 % to 0.485 % |
| CI-diapasef | timsTOF diaPASEF | 8 | 67,588 | 68,009 | +0.6 % | alpha 0.005, FDP 0.473 % to 0.463 % |
| CI-diapasef, seed 7, one binary | timsTOF diaPASEF | 8 | 65,914 | 66,237 | +0.5 % | alpha 0.005, FDP 0.451 % to 0.435 % |

Every count is precursors for each run, not a total. The eight alpha rows were read back out of the
graders' own files to confirm them.

Seven data sets and five instrument classes move in the same direction. No count goes down. Two decoy
seeds agree on CI-exploris, two agree on D6, two agree on D1, two agree on CI-astral and two agree on
CI-diapasef at eight slices. Three rows are upper bounds, because the arm with the flag sits at a
higher entrapment proportion than its baseline: the CI-diapasef rows at one slice and at four slices,
and the CI-astral second seed, where the proportion goes from 0.488 % to 0.502 %. The first CI-astral
seed did not do that, so treat the Astral gain as about +1.8 % and not better.

The SCIEX row is the strongest clean result after CI-exploris. That set is a SCIEX TripleTOF 6600 read
from mzML rather than from vendor files, and the flag gives +6.5 % there while the entrapment
proportion **falls**, from 0.517 % to 0.444 %. It repeats at the other threshold: +6.9 % with the
proportion falling from 1.015 % to 0.939 %. Both arms came from one binary.

## The size depends on the instrument and on the slice count

Read the three CI-diapasef rows together. The same flag on the same data gives +4.1 % at one mobility
slice, +1.3 % at four slices and +0.6 % at eight slices.

The reason is the cut. The flag rescues rows that the per-scan cut discards. A thinner mobility slice
puts fewer candidates in front of that cut. Therefore the cut discards less, and the flag rescues
less.

Two of the three CI-diapasef rows are also upper bounds. At one slice and at four slices the arm with
the flag sits at a **higher** entrapment false discovery proportion than its baseline. Only the
eight-slice row has an equal or better proportion. That row gives +0.6 %, and a second decoy seed
agrees with it: +0.5 % with the proportion falling from 0.451 % to 0.435 %. The smallest gain in the
table is therefore also one of the best supported.

Mobility slices exist only for diaPASEF data. The Orbitrap rows have no slice count, and this effect
does not change them.

The slice count is not the only cause. At eight slices the flag still gives +5.5 % on D6, +1.4 % on D1
and +0.5 % on D8a. The properties of each data set are at least as important as the slice count.

## Where the extra rows come from

A search can accept a row because the run itself scored it, or because the cross-run step moved an
identification from another run onto it. On one run of each of two sets the second kind is less
accurate: the transferred rows carried 1.8 and 2.9 times the entrapment rate of the rows the run found
for itself. On the four runs of the sparse D6 series the ratio was 0.75, 1.22, 0.75 and 0.85 times, so
there the two kinds are about equally accurate. The penalty is therefore real on some data and absent
on other data. A flag that gives more rows must still say which kind it gives.

This flag does not change the mix. We read three matched pairs on the same diaPASEF run, all at depth
300, at one, four and eight slices:

| Slices | Transferred share, flag off | Flag on | Change |
|---|---|---|---|
| 1 | 27.1 % | 26.9 % | -0.2 points |
| 4 | 8.3 % | 8.7 % | +0.4 points |
| 8 | 13.8 % | 14.0 % | +0.2 points |

The share does not move. The flag does not lean on cross-run transfer for its gain.

The share itself depends on the data. On one run of this diaPASEF set it is 8 % to 14 %, and on one
run of a SCIEX set 25 %. On the D6 series it depends on the load in each run: 43.7 % at 0.75 ng,
33.3 % at 1.5 ng, 28.1 % at 3 ng and 13.1 % at 15 ng. A run with little material borrows more.

The same measurement gives a figure that goes the other way, and we report it here. The entrapment
share of that one run went up a little with the flag at four and eight slices, from 0.499 % to 0.534 %
and from 0.443 % to 0.472 %. That figure is a lower estimate on a single run. The paired entrapment
proportion for the full set, which is the number in the tables above, stayed clean at eight slices. A
maintainer must use the paired number for a decision and must know that this other number exists.

## The flag reranks, it does not retrieve

On the SCIEX set we put every sequence DIA-NN accepts into one of four exclusive states for andes:
accepted, scored near the cut, scored far from it, or never scored at all. The states sum to 100 % by
construction, so no choice of input file can move work between them.

The never-scored share with this flag off is 11.5 %. With it on it is **11.5 %**, the same to the
decimal. The accepted share rises 3.2 points, and the far-from-the-cut share falls 2.7 points. The flag
takes its gain from rows the search already scored and ranked badly, and it reaches no precursor the
search never considered.

That is the behaviour the design implies, so the value of the measurement is that it could have come
out otherwise. A diaPASEF set at eight mobility slices gives the same answer: the never-scored share is
1.6 % with the flag off and **1.6 % with it on**, while the accepted share rises 0.7 points and the
far-from-the-cut share falls 1.0 point. Two vendors, one reading.

The other flag in this series, which widens the candidate pool, moves the same column by 14.5 points on
SCIEX and by 3.0 to 10.8 points on diaPASEF, and leaves the ranking columns almost alone. The two flags
act on different columns, and neither does the other's work.

## Cost

| Quantity | Measurement |
|---|---|
| Total wall time | +8.5 % on CI-diapasef and +8.6 % on D6 |
| Search step alone | +11 % to +32 % across six sets and configurations |
| Memory | flat on CI-diapasef, about +2 % on D6 |
| Output file size | 1.8 to 9.7 times longer, and 375 GB on CI-astral |

The total and the search step are different numbers. The cross-run step after the search does not
change, and that step is more than half of the time on a six-run set. Give the total to a user. Give
the search figure to a person who profiles the search.

The file size is the largest practical cost. The flag writes every peptidoform's best row.

## Why the parameter has no default

A new improvement gets a parameter and not a new constant. The correct behaviour depends on the data,
as the tables above show. Therefore this change adds one parameter with no default value.

## What this evidence cannot tell you

Nobody has measured this flag on an Orbitrap set at more than one mobility slice. Mobility slices do
not exist for Orbitrap data. Therefore this benchmark cannot separate two explanations:

1. Fine slicing does the same work as the flag.
2. diaPASEF data does not need the flag.

The SCIEX result adds to the first explanation without proving it. That data has no mobility slices
either, and the flag gives +6.5 % there. Every set without slices gains: +13.7 % and +10.9 % on
Exploris, +6.5 % on SCIEX, +1.8 % and +1.9 % on Astral. Every diaPASEF gain falls as the slice count
rises. The Astral figure is the problem for a clean rule, because it is small and the data has no
slices, so the slice count is not the only cause.

## The decision this needs

The evidence does not support one default for all data:

- For Orbitrap Exploris data the flag gives +13.7 % and +10.9 % on two seeds. A default is correct.
- For SCIEX TripleTOF data the flag gives +6.5 % and the entrapment proportion falls. A default looks
  correct there also.
- For Orbitrap Astral data the flag gives +1.8 % and +1.9 %, and the second seed sits at a worse
  proportion. The case is weak.
- For diaPASEF data with eight slices the flag gives +0.5 % to +5.5 % for the same +8.5 % of wall
  time, and the two CI-diapasef seeds at that slice count agree at +0.6 % and +0.5 %. A default is not
  correct.

A hidden flag that stays off gives no user the gain. A default for all data charges the diaPASEF user
for almost nothing. The third option is a default that depends on the instrument class. The search
already knows the instrument class, and the slice count is already a parameter. That option needs no
new constant.

We ask the maintainers to choose between these three. We do not propose a default in this pull
request.

## Credit

The entrapment method and the paired false discovery proportion follow the FDRBench approach. The
rescoring approach follows mProphet, PyProphet and OpenSWATH. The benchmark harness and the DIA
comparison follow OpenDIA.
