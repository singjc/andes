# Draft pull request body: `--dia-keep-per-peptide`

Branches: `exp/dia-keep-switch-stack` (`14b86b0b`) for the stacked route, and
`exp/dia-peptide-keep-main` (`ccb8fcee`) for the standalone route. Written in ASD-STE100. The
numbers come from `docs/benchmarks/results/pr654/diapasef-contest-gap-20261227.md`, which holds the
arms, the job identifiers and the binary hashes.

## How to propose it, and what main cannot do

The arms were measured on a stack of retrieval-depth commits that are not upstream: current `main`
has no `--fragment-index-top-k`. That matters for the numbers, because every `-k300` arm needs a
flag `main` does not have. Two routes:

1. **Standalone.** The three keep commits replay onto current `main` with two trivial conflicts,
   both in the lists that register a hidden flag (the `HIDDEN` list of the help layout test, and
   the `params.rs` row), because the branch's hunks carry the neighbouring depth rows. Resolved by
   keeping the `dia_keep_per_peptide` line alone. Then the only arm that measures the flag at
   `main`'s own defaults is CI-exploris at depth 100: 48,578 against 51,992, +7.0 %. Do not repeat
   the "at no extra time or memory" line that stood here: the clean single-binary D6 pair spends
   8.6 % more total wall time, and CI-diapasef agrees at 8.5 %, while the per-run search phase costs
   +11 to +32 % across six sets, so the cost reads **+8.5 % on total wall** and +11 to +32 % on the
   search phase. That arm should
   lead the body. Note plainly that this arm is an Orbitrap set:
   at depth 100 the two diaPASEF sets give +2.6 % (D8a) and +2.8 % (D6), so the large diaPASEF
   gains in the table below need the depth flag with them.
   The rebase is pushed as `exp/dia-peptide-keep-main` (`ccb8fcee`). It merges into `main` at
   `f196dc33`, today's head, with no conflict, checked with `git merge-tree`; it also merged
   cleanly into the earlier `232dd79a`. The slot build checks it the way CI does (job 62496123,
   slot `pkm`,
   binary sha `5553335654d28657...`, taken at the parent commit `4b295b39`): build with no
   warnings, clippy clean with the benchmark features and with the default ones, 382 `input` tests
   and 1,399 `andes` tests passed, 0 failed. The standalone route needs no further code work.
2. **Stacked on the retrieval-depth pull request** (`fix/dia-retrieval-depth-clean`, four commits,
   drafted in `depth-pr-draft.md`), with the retarget note the template asks for. Then every number
   below applies as measured. The branch for this route is `exp/dia-keep-on-depth` (`28e7ff37`):
   the three keep commits on the clean depth branch, with the same two registration conflicts
   resolved the same way. The slot build checks it the way CI does (job 62776443, slot `kod`, binary
   sha `db14543d718834a7...`): build with no warnings, clippy clean with the benchmark features and
   with the default ones, 360 `input` tests and 1,298 `andes` tests passed, 0 failed. Job 62778119
   then reran one D6 file at depth 300 on this branch and compared its PIN with the stored
   `pkeep-ms8-q1-k300` run: 3,918,221 rows and the same sha256 (`e93073fe89b567c5`). So the branch
   that goes upstream, and not only the branch the arms ran on, holds the measured behaviour.
   `exp/dia-keep-switch-stack` (`14b86b0b`) is the keep on the *old* stack, the one the arms were
   measured on. It was the first branch to pass that PIN comparison, and it is kept only for the
   record.

The body below is written for route 2. For route 1, keep the depth-100 row and move the rest into a
note that says which flag they used.

---

## The parameter question, settled before proposing

The flag was an integer `K`. It is now a switch. `K = 1` was never a tuned optimum: it is the
structural minimum, keep each peptidoform's best row, and no arm ever tested `K > 1`. An integer
advertises a tuning surface that has no evidence behind it, and a number chosen on one benchmark is
the kind of constant that does not carry to other data. The switch turns the question from "what is
the right K" into "is this the right behaviour", which a benchmark can answer honestly. The intent
is to make it the default and delete the switch once one dataset outside this harness agrees.

The switch is the count at `K = 1`, and two reruns show it. Jobs 62772080 and 62778119 searched one
D6 run with the switch on the old stack (`14b86b0b`, slot `pks`) and on the clean depth branch
(`28e7ff37`, slot `kod`), on the same command line, the same decoy seed and the same 96 threads as
the stored `pkeep-ms8-q1-k300` run. All three PIN files hold 3,918,221 rows and have the same
sha256 (`e93073fe89b567c5`), so the collapse changed the interface and not one output row.

## What and why

A DIA search keeps the best rows of each spectrum. The cut is per spectrum, so it keeps a peptide
where the peptide has no competition, and it drops the peptide where the peptide gives the best
evidence of its own elution. This change adds a hidden `--dia-keep-per-peptide`. After the
per-scan cut, it ranks the same rows a second time by peptidoform, and it keeps the best row of
each peptidoform.

The rows it adds are bounded by the search space and not by the count of spectra: one row for each
peptidoform, charge and run. Job 62779706 measured what that comes to.

| Quantity | D6 (4 runs) | CI-exploris (6 runs) | CI-astral (6 runs) | D8a (1 run) |
|---|---|---|---|---|
| rows without the flag | 2,010,688 | 2,956,356 | 17,075,991 | 11,099,962 |
| rows with the flag | 19,582,242 | 27,051,781 | 82,278,761 | 19,876,278 |
| rows the flag adds | 17,571,554 | 24,095,425 | 65,202,770 | 8,776,316 |
| rows the flag removes | 0 | 0 | 0 | 0 |
| shared rows whose score moved | 0 | 0 | 0 | 0 |
| added rows for each peptidoform, median | 2 | 4 | 6 | 1 |
| added rows for each peptidoform, largest | 12 | 18 | 18 | 3 |

So the PIN gets 9.7 times longer on D6, 9.1 times on CI-exploris, 4.8 times on CI-astral and 1.8
times on the dense D8a. On disk the CI-astral arm is 375 GB against the baseline's 237 GB. The
largest count for a peptidoform is three times the number of runs, which is the one row for each
charge from 2 to 4. State this cost plainly: the flag writes a much longer PIN, and the run time and
the memory above show that the rescoring absorbs it.

The flag is purely additive. It removes no row, and no row that both arms hold changes its score.

### Do the added rows earn the gain?

A longer precursor list moves the FDR boundary, so a count can rise for the wrong reason. Jobs
62782219 and 62782955 asked where the gain comes from. They take the precursors each arm accepts at
a nominal 1 % q from the rescored target tables, and then ask how many of the keep arm's new
precursors had no target row at all in the baseline PIN, so no q value could ever have accepted
them there.

| Quantity | CI-exploris | D6 | D1 | D8a |
|---|---|---|---|---|
| accepted without the flag | 301,168 | 88,489 | 220,861 | 76,944 |
| accepted with the flag | 343,951 | 91,724 | 223,645 | 77,427 |
| gained with the flag | 52,953 | 7,655 | 7,790 | 2,456 |
| lost with the flag | 10,170 | 4,420 | 5,006 | 1,973 |
| **gained precursors absent from the baseline PIN** | **49,054 (92.6 %)** | **5,806 (75.8 %)** | **4,499 (57.8 %)** | **1,043 (42.5 %)** |
| gain at a matched FDP, for reference | +13.7 % | +6.9 % | +1.4 % | +0.5 % |

CI-astral, measured later, sits beside them:

| Set | accepted without | accepted with | gained | lost | absent from the baseline PIN | gain at matched FDP |
|---|---|---|---|---|---|---|
| CI-astral | 1,238,236 | 1,259,635 | 48,566 | 27,167 | **36,197 (74.5 %)** | +1.8 % |

A high share says the gain is real evidence and not a moved boundary. It does not say how large the
gain will be: CI-astral and D6 have the same share, 74.5 % and 75.8 %, and gain 1.8 % and 6.9 %. The
size follows how much the flag adds against what the search already accepted. The losses are the
boundary moving under a longer list, which is the same effect behind the per-run protein-group drop.
These counts are at a nominal 1 % q and pooled over the runs, so they locate the gain and they do
not size it.

This is a peptide-centric net below a spectrum-centric search. A trace-based tool does the same
thing by construction. Credit OpenSWATH, mProphet and PyProphet for that model, and OpenDIA for the
fragment-index search this builds on.

### It is not a bigger per-scan cut

A reviewer will ask whether `--top-n` does the same thing more simply. It does not. Arms
`retr-ms8-n25-k300` raise the DIA per-scan cut from its default 10 to 25 at the same retrieval
depth, on the same data and the same resources:

| Arm | D6 prec/run | D8a prec/run |
|---|---|---|
| cut 10, depth 300 | 20,720 | 76,332 |
| cut 25, depth 300 | 19,951 (**-3.7 %**) | 75,142 (**-1.6 %**) |
| cut 10, depth 300, keep rule | 22,155 (**+6.9 %**) | 76,746 (+0.5 %) |

A bigger cut fills the extra places by the same ranking that chose the first ten, so it adds the
11th to 25th candidate of each spectrum, which the rescorer has already seen reason to reject. The
keep rule fills places by a different criterion. The criterion is the change, not the count.

The commit before it moves the PIN cut into its own module and divides the cut into steps. That
commit does not change any result.

## Results changed?

Yes, when the flag is on. The flag is hidden and off, so a default run gives the same results.

All counts are precursors for each run at the same paired entrapment false discovery proportion,
not at a nominal 1 % q. Each pair of arms uses the same machine, the same resources and the same
parameters.

| Set | Instrument | Baseline | With `--dia-keep-per-peptide` | Change |
|---|---|---|---|---|
| CI-exploris, depth 300, seed 42 | Orbitrap Exploris | 48,305 | 54,937 | +13.7 % |
| CI-exploris, depth 300, seed 7 | Orbitrap Exploris | 47,365 | 52,540 | +10.9 % |
| CI-exploris, depth 100 | Orbitrap Exploris | 48,578 | 51,992 | +7.0 % |
| D6, default decoy seed | diaPASEF, sparse | 20,628 | 22,051 | +6.9 % |
| D6, decoy seed 7 | diaPASEF, sparse | 20,103 | 21,844 | +8.7 % |
| **CI-astral, depth 300** | **Orbitrap Astral** | **205,815** | **209,428** | **+1.8 %** |
| **CI-diapasef, depth 300, one slice** | **diaPASEF, 6 runs** | **33,802** | **35,194** | **+4.1 %** |
| CI-diapasef, depth 300, four slices | diaPASEF, 6 runs | 55,182 | 55,901 | **+1.3 %** |
| CI-diapasef, depth 300, **eight slices** | diaPASEF, 6 runs | 67,588 | 68,009 | **+0.6 %** |
| D1, eight slices | diaPASEF | 72,932 | 73,927 | +1.4 % |
| D8a | diaPASEF, dense | 75,947 | 76,356 | +0.5 % |

The Astral row is the one that bounds the claim. Two Orbitrap sets do not agree on the size: the
Exploris set gains 13.7 % and the Astral set gains 1.8 % at the same depth and the same measured FDP
(0.92 % in both arms). So the flag is not "worth 10 % on Orbitrap data".

The size follows the headroom. On CI-astral the flag gains 48,566 precursors at a nominal 1 % q,
almost as many as the 52,953 it gains on CI-exploris, and it reads as 1.8 % because the Astral
baseline already accepts 1.24 million against the Exploris 301,168. Read the percentages as "what
this adds to what the search already found on this data", and expect a few per cent where a search
already reports a million precursors for each run.

On CI-exploris the arm with the flag reaches the precursor count of DIA-NN 2.7.0 on the same search
space (54,937 against 53,520 at one decoy seed, 52,540 against 53,520 at the other).

Two decoy seeds on D6 and two on CI-exploris agree on the direction and the order of size, so the
gain is not an artefact of one seed. Five datasets and four instrument classes all move the same
way, and none moves backward. What they do not agree on is the size, and the slice count is one
reason: on CI-diapasef the same flag gives +4.1 % at one slice and +0.6 % at eight, measured below.

On CI-diapasef the two arms do not sit at exactly the same FDP (0.88 % against 0.78 %, both under the
bound). At a nominal 1 % q, where their FDPs are within 0.02 points, that set reads +2.9 %, so take
2.9 to 4.1 % for it.

### The clean D6 pair, and a cost claim it corrects

Every D6 row above compares arms built from different binaries. Jobs 63109246 and 63109247, graded by
63109273, repeat the D6 comparison with **both arms from one binary** (slot `kod2`, commit
`760c3fc6`), eight slices, no depth flag, same machine and resources:

| arm | alpha 0.005 | FDP | alpha 0.01 | FDP | wall | peak RSS |
|---|---|---|---|---|---|---|
| `pkeep-ms8-q0`, keep off | 16,964 | 0.00556 | 20,056 | 0.01038 | 2,877 s | 50.2 GB |
| `kod2-ms8-q1`, keep on | **17,897** | **0.00517** | **21,051** | **0.01011** | 3,123 s | 51.3 GB |
| change | **+5.5 %** | lower | **+5.0 %** | lower | **+8.6 %** | +2.2 % |

The gain holds at a lower FDP at both thresholds, which is the result that matters, and it is smaller
than the +6.9 % and +8.7 % the cross-binary D6 pairs reported. Prefer this number for D6.

**The cost claim below needs correcting.** This pair spends 8.6 % more wall time, where the earlier
pairs showed none, and this is the pair where nothing but the flag differs. One pair cannot separate
an 8.6 % systematic from node variance, so the honest range is **0 to +9 % wall and about +2 %
memory** until a second seed decides it, and the phrase "no extra time or memory" should not be used
for this flag again.

**Six paired runs then settled it.** Jobs 63109940 and 63109941 ran `retr-ms8-k300` and
`pkeep-ms8-q1-k300` on the six CI-diapasef runs, differing only by the keep, both at depth 300 and
eight slices with 96 CPUs and 400 GB. Per-run search time from the logs:

| run | keep off | keep on |
|---|---|---|
| A-01 | 2,602.0 s | 2,915.6 s |
| A-02 | 2,608.8 s | 2,952.8 s |
| A-03 | 2,615.0 s | 2,933.9 s |
| B-01 | 2,617.5 s | 2,932.4 s |
| B-02 | 2,582.5 s | 2,903.7 s |
| B-03 | 2,559.3 s | 2,917.7 s |
| mean | **2,597.5 s** | **2,926.0 s** |

That is **+12.6 %**, and the two ranges do not overlap: 2,559 to 2,618 against 2,904 to 2,953, where
the spread inside each arm is under 2.4 %. Six paired runs rule out node variance as the explanation,
so the keep's time cost is real. The one caveat is that each arm held one node, so a constant offset
between two nodes of the same model cannot be fully excluded.

**Correction to how I stated that, within the hour.** The 2,597 and 2,926 figures are the mean of the
**per-run search phase**, not whole-pipeline wall time, and I wrote them as if they were the same
thing. They are not, because the cross-run phase that follows is unaffected by the keep, which
dilutes the difference a user sees. On D6 the same arms read +16.6 % on the search phase and +8.6 %
on total wall. Quote the two separately.

Every keep pair with search logs on disk, mean per-run search time, no new compute:

| set | slices, depth | keep off | keep on | change |
|---|---|---|---|---|
| D6 | 8, no depth | 169 s | 197 s | **+16.6 %** |
| D6 | 8, depth 300 | 265 s | 350 s | **+32.1 %** |
| CI-exploris | 1, depth 300 | 320 s | 408 s | **+27.5 %** |
| D1 | 8, depth 300 | 2,374 s | 2,627 s | **+10.7 %** |
| D8a | 8, depth 300 | 2,947 s | 3,274 s | **+11.1 %** |
| CI-diapasef | 8, depth 300 | 2,344 s | 2,650 s | **+13.1 %** |
| CI-diapasef | 8, depth 300, rerun | 2,597 s | 2,926 s | **+12.6 %** |

Six sets and configurations, every one positive, so **the search phase costs +11 to +32 %**. The
largest relative costs land on the fastest runs, D6 at 265 s and CI-exploris at 320 s, which is what a
per-row cost looks like when the denominator is small. The two CI-diapasef rows are the same arms
before and after the fileset filled, and they agree to half a point.

For whole-pipeline wall the only clean measurement so far is D6 at **+8.6 %**; the CI-diapasef total
is chained behind job 63109942. Until it lands, state the cost as **about +9 % on total wall time and
+11 to +32 % on the search phase, with about +2 % memory**, and do not quote a search-phase figure as
if a user would feel all of it.

**The CI-diapasef total landed and agrees with D6 to a tenth of a point.** Both arms ran to
completion on the same resources:

| arm | total wall | peak RSS (Slurm cgroup) |
|---|---|---|
| `retr-ms8-k300`, keep off | 7 h 21 m 12 s (26,472 s) | 242.6 GB |
| `pkeep-ms8-q1-k300`, keep on | 7 h 58 m 40 s (28,720 s) | 242.6 GB |
| change | **+8.5 %** | **+0.02 %** |

Two sets, D6 at +8.6 % and CI-diapasef at +8.5 %, so the whole-pipeline cost of the keep is **about
+8.5 % wall time**. Memory is flat on this set rather than +2 %: 254,380,376 K against 254,424,404 K,
a difference of 0.02 %. The gap between +8.5 % total and +12.6 % on the search phase is the cross-run
phase, which the keep does not touch and which is over half the run time on a six-run set.

### What those arms bought, and it is close to nothing

Job 63109942 graded the same pair. Six runs, one binary, matched paired entrapment FDP:

| alpha | keep off | FDP | keep on | FDP | change |
|---|---|---|---|---|---|
| 0.005 | 67,588 | 0.00473 | 68,009 | 0.00463 | **+0.62 %** |
| 0.01 | 71,344 | 0.00919 | 72,118 | 0.00907 | **+1.08 %** |

The FDP is lower in both arms with the keep on, so the direction is right, but **+0.6 % for +8.5 % of
wall time is a bad trade** and should be stated as one.

The number also undercuts the +4.1 % in the table above, which is the same set at **one** slice.
At eight slices the same flag on the same data is worth +0.6 %. Job 63246932 then graded the
four-slice arms, which were already on disk, so the curve has three points:

| slices | keep off | keep on | change | FDP, off to on | wall cost |
|---|---|---|---|---|---|
| 1 | 33,802 | 35,194 | +4.1 % | 0.0078 to 0.0088, **worse** | not matched |
| 4 | 55,182 | 55,901 | +1.3 % | 0.00460 to 0.00485, **worse** | +4.5 % wall, +6.0 % RSS |
| 8 | 67,588 | 68,009 | **+0.6 %** | 0.00473 to 0.00463, better | +8.5 % wall, flat RSS |

The decay is monotone, 4.1 to 1.3 to 0.6 %, and the two coarse points are worse than they look: at
one and at four slices the keep arm sits at a **higher** entrapment FDP than its baseline, so those
two gains are upper bounds and the true FDP-matched values are smaller. **The only point in this
column measured at an equal-or-better FDP is the eight-slice +0.6 %.** On this set, with slicing in
use, the keep buys almost nothing.

That is the same shape the fair vote shows, where the gain falls from 7.3 % at four slices to 3.0 % at
fourteen, and it has the same explanation. The keep rescues rows that the per-scan cut discards, and
a thinner slice puts fewer candidates in front of that cut, so there is less for the keep to rescue.
Two independent flags both decay as slicing rises, which means **neither should be quoted without the
slice count beside it**, and a reader comparing them against a well-sliced baseline will see less than
these tables promise.

**This decay does not touch the Orbitrap rows, and saying so is part of reporting it honestly.**
Mobility slices exist only on diaPASEF data, so there is no slice count to raise on CI-exploris or
CI-astral, and the +13.7 % and +1.8 % there are unaffected by any of this. What the curve does say is
that the diaPASEF rows of the table above, every one of which was measured at one or four slices,
overstate what the flag gives on a diaPASEF run that is sliced properly. The case for the keep now
rests on the Orbitrap sets, where it is strongest and where the cost is a per-run search phase rather
than a long cross-run phase.

**The slice count is not the whole story, and the table says so.** Read the rows that already sit at
eight slices: D6 gives +5.5 % on the clean single-binary pair, D1 gives +1.4 %, D8a +0.5 % and
CI-diapasef +0.6 %. At one fixed slice count the flag still ranges from half a point to five and a
half, so set properties matter at least as much as slicing, and the dose curve above is measured on
CI-diapasef alone. What the two findings share is only this: a diaPASEF number quoted without its
slice count cannot be interpreted, and D6 is the one diaPASEF set where the flag holds up with slicing
in use.

I wrote "four slices" for the +4.1 % when first recording this, which was wrong: the arms are
`pkeep-ms1-q1-k300` and `retr-ms1-k300`, one slice each. Corrected the same hour.

The rule pays where rows are lost at the per-scan cut, and it does nothing where they are lost at
the vote that nominates the candidates. It does not replace retrieval depth: on D8a at depth 100 it
is worth only 2.6 %.

### Cost

Run time and memory on CI-exploris at depth 100 are the same: 131.0 against 130.5 minutes, and
52.3 against 54.1 GB.

Protein groups for each run fall by about 10 % on D6. The union of the groups over the four runs
falls by 1.2 % (3,513 against 3,557), and 92 to 97 % of the groups that only one arm holds rest on
two peptides or fewer. So the drop for each run is the protein FDR boundary that moves under a
longer precursor list, not evidence that disappears. On CI-exploris the same comparison is a gain
of 460 groups, and a quarter of the new groups rest on three peptides or more. Protein groups for
each run rise on CI-exploris at both seeds, by 4.6 % and 3.3 %.

Ratio accuracy on the cells that both arms share (289,268 run and precursor cells, 44,013 against
44,108 precursors) is the same, and marginally better with the flag: 0.4885 against 0.4932 absolute
ratio error, with a CV of 0.1970 against 0.1968. The higher error of the whole arm (0.555 against
0.497) is the composition of the extra 13.7 % of precursors, which are dimmer, and not a loss of
quality for the precursors that both arms report.

## What the evidence covers, and what it does not

**Merge and formatting against today's `main` (`f196dc33`).** `git merge-tree` reports 0 conflicts for
`exp/dia-peptide-keep-main` (`ccb8fcee`) and for `exp/dia-keep-on-depth-k` (`760c3fc6`), the binary
that produced the clean D6 pair. Per-file `rustfmt --check` flags 6 of the 11 touched `.rs` files on
the first branch and the same 6 at the base, and 6 of 8 on the second against the same 6 at its base,
so neither branch adds formatting drift. The repository has no `rustfmt.toml` and `main` is not clean
under default settings, so matching the base is the result rather than the count.

Covered: five datasets and four instrument classes (Orbitrap Exploris, Orbitrap Astral, timsTOF Pro,
and timsTOF diaPASEF at two loads), two decoy seeds on two of them, paired entrapment FDP on every
arm, runtime and memory on every arm, row-level checks of what the flag writes and where its gains
come from, and one refuted alternative, a bigger per-scan cut.

**A third seed replicate is running.** CI-astral carried one decoy seed, and its two arms came from
**different binaries** (`06bf126f` for the baseline, `28e7ff37` for the keep), so its +1.8 % is a
cross-binary comparison like the old D6 rows were. Jobs 63248350 and 63248351 repeat CI-astral at
seed 7 with **both arms from one binary** (slot `kod2`, `760c3fc602fbb1dcebea42a1f620addb74501944`),
one slice, depth 300. Grading is chained as 63248352. CI-astral is the arm that matters most now,
because the slice-count decay moved the case for this flag onto the Orbitrap sets, and Exploris is
the only Orbitrap set with two seeds.

D1 is the second of the three, as jobs 63250444 and 63250445 from the same binary at eight slices and
depth 300, graded by 63250446. That leaves CI-diapasef as the only set still on one seed. It is left
for last on purpose: each of its arms takes about 7.5 hours, and the flag is worth +0.6 % there, so a
replicate of that cell buys the least for the most machine time.

Not covered: no set outside this harness, no replicate seed on the three sets measured once, and no
SCIEX data. The flag stays hidden and off for those reasons.

**The SCIEX gap is now being closed too.** `PXD002952` is the HYE124 LFQBench set on a TripleTOF
6600. It sits in the harness root with a finished baseline, and `grade96.sbatch` already knows its
entrapment design, so no new staging was needed. Jobs 63248805 and 63248806 run it with the keep off
and on, both from slot `kod2` at `760c3fc602fbb1dcebea42a1f620addb74501944`, one slice, depth 300.
Grading is chained as 63248807.

That arm answers two of the three gaps at once: a fifth vendor, and a set that none of these flags was
shaped on. Say plainly what it does not answer. It is one decoy seed, and it is a 2015 instrument, so
a weak result there does not transfer to a current TripleTOF.

Read the result against the reference already stored for that set, at alpha 0.005 and matched paired
entrapment FDP, six runs:

| tool | precursors for each run | FDP | wall |
|---|---|---|---|
| andes, default depth | 38,316 | 0.00457 | 9,714 s |
| OpenDIA | 64,781 | 0.00486 | 4,745 s |
| DIA-NN 2.7.0 | 81,218 | 0.00115 | 4,342 s |

andes sits at **47 % of DIA-NN** on this set and at **59 % of OpenDIA**, for 2.2 times DIA-NN's wall
time. OpenDIA leads andes by 69 % on the same input. Whatever the keep adds here, it starts from that
position, so a few per cent will not change the standing of this set. The honest use of the arm is as
a vendor check on the flag, not as progress on SCIEX.

Not claimed: this does not close the diaPASEF gap. On CI-diapasef, where the gap is the widest in
the benchmark, the flag moves andes from 36.1 % to 37.6 % of DIA-NN. It is a real gain on a problem
that is not the main one.

## The path from a hidden flag to a user

A hidden flag that is off gives no user the gain. So the switch is a step, not the destination, and
this is what the destination needs.

The bar for a default here is multi-seed, cross-species and entrapment validation. The arms meet
part of it already: five datasets, four instrument classes, paired entrapment FDP on every arm, two
decoy seeds on two sets, and none of the five moving backward. The cost is **+8.5 % on total wall
time**, measured on D6 and CI-diapasef and agreeing to a tenth of a point, with +11 to +32 % on the
per-run search phase alone and memory between flat and +2 %, which retires the earlier "no extra time
or memory". What is
missing is a second seed on the three sets measured once, one dataset outside this harness, and a
decision about the PIN size, which is 1.8 to 9.7 times longer and 375 GB on CI-astral. Jobs 62889728
and 62889729 start the first of those with a second seed on D8a.

**The recommendation changed when the slice curve landed, and this section now says something
different from what it said this morning.** "Make the keep the default everywhere and delete the
switch" no longer follows from the arms. The measured picture splits by instrument:

| data | gain | cost | reading |
|---|---|---|---|
| Orbitrap Exploris | +13.7 % and +10.9 %, two seeds | +8.5 % wall | worth a default |
| Orbitrap Astral | +1.8 %, one seed | +8.5 % wall | worth it only because the absolute gain is 48,566 precursors |
| diaPASEF, sliced (8) | +0.5 to +5.5 % by set | +8.5 % wall | **not worth a blanket default** |
| diaPASEF, one or four slices | +1.3 to +6.9 % | +4.5 to +8.5 % wall | upper bounds; the keep arm sits at a worse FDP in both CI-diapasef cells |

So the honest destination is **not** one default for every run. Either the keep becomes the default
and a diaPASEF user who slices finely pays 8.5 % for about half a point, or it stays a switch and the
Orbitrap user who would gain 13.7 % never finds it. Neither is good. The third option is the one the
evidence actually supports: decide the default per instrument class, which this project can do
because the slice count is already a parameter and diaPASEF data is already distinguished in the code
path. That needs no new constant and no new flag; it needs the default of an existing parameter to
depend on something the search already knows.

State the open question plainly rather than hiding it: **nobody has measured the keep on an Orbitrap
set at more than one slice**, because mobility slices do not exist there, so the comparison that
would separate "slicing substitutes for the keep" from "diaPASEF data does not need the keep" cannot
be run on this harness at all.

## Checklist notes

- Goldens are unchanged, because the flag is off by default.
- No ratchet baseline was raised. The refactor commit divides the cut into a module, and the
  structure tests pass with the counts carried, not raised.
- The new parameter has its doc, its default and its unit on the CLI option.
- The full workspace test suite passes: 30 binaries, 0 failures. Clippy passes with the benchmark
  features and with the default features.
