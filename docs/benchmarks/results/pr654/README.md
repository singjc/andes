# PR 654 benchmark: andes vs DIA-NN 2.7.0 vs OpenDIA 0.1.0-alpha.3

> **Direction change, 2026-12-31 02:20 UTC: no new flags.** The maintainer's rule: a method that beats
> the baseline becomes the behavior, with no parameter; a method that does not, does not ship. A
> default-off flag reaches nobody. Both PR bodies below were written as default-off flags and are
> **superseded**; neither will be opened in that form.
>
> | change | beats `main` everywhere measured? | decision |
> |---|---|---|
> | peptidoform keep | **yes on all six one-binary sets** at `main`'s depth: CI-exploris +8.3 %, D6 +5.5 %, PXD002952 +2.7 %, CI-diapasef +0.6 %, D1 +0.4 %, CI-astral +0.4 %; wall +1.6 to +9.2 % | **becomes unconditional**; flag removed on `exp/dia-peptide-keep-main`; body complete, unopened. **Warning: at 14 slices the keep is a wash on D1 (seeds -1.3 % and +0.5 % at the strict match) and +0.3 % on CI-diapasef; D6 +6.2 %. At 20 slices D6 is +1.9 % at the alpha-0.01 match; at the strict match the two seeds disagree (about -8 % and +1.9 %); D1 +0.1 % and CI-diapasef +0.1 % at the strict match, for +7 to +9 % wall. Passes the stacking rule; near neutral on diaPASEF at 20 slices** |
> | retrieval depth 300 | no: Orbitrap -0.6 %, D6 at one slice -1.8 %, 1.5x wall, 1.8x memory, and 300 is a fitted number | **does not ship** |
> | length-fair vote | **no**: CI-exploris -0.2 % at matched FDP for +5.9 % wall; D1 +1.4 %, D6 +2.8 %, D8a +3.2 to +3.7 %, CI-astral +0.0 %, CI-diapasef (8 slices) +1.5 %, PXD002952 +4.2 % at matched FDP for +43 % wall | **does not ship**; branch `exp/dia-fair-vote-default` kept as a record; all its arms have now landed |
> | peak-winner columns | no separation on either diaPASEF set | **closed**, diagnostic only |
> | mobility slices default 1 -> 20 (diaPASEF only) | **yes on all three sets**, each step matched at the previous arm's FDP: 1 -> 8 is +52 to +144 %, 8 -> 14 is +12 to +18 %, 14 -> 20 is +1.3 to +7.8 % | branch `exp/dia-slices-default`, default 20; body `pr-body-slices.md`; ships if the PR is approved |
>
> **Slicing default, predictions written 2026-12-31 05:32 UTC, before any result.** This is the largest
> lever measured (1.9 to 2.4x precursors in the 2026-12-10 sweep below) and it already exists behind
> `--dia-mobility-slices`, default 1. A data-derived count was refuted (`slicewidth-pr-draft.md`,
> -10.1 % on D8a), so the default is one count. One binary (slot `pkb`, `ccb8fcee`, keep off, which is
> `main` behavior), arms at 1, 8 and 14 slices on D1, D6 and CI-diapasef (jobs 63563500 to 63563506,
> graders 63563525 to 63563527; the 8-slice D1 and CI-diapasef arms are the keep pairs' q0).
>
> | prediction | would be wrong if |
> |---|---|
> | 8 slices beats 1 by +60 % or more on every set, at matched paired FDP | any set gains under +30 % |
> | 14 adds 0 to +8 % over 8 on D6 | 14 loses to 8 on D6 |
> | 14 runs out of memory (400 GB) on D1 or CI-diapasef, as N=16 did | both finish |
> | 8 slices costs 1.3 to 1.8x wall and 1.8 to 3x peak memory over 1 | outside either range |
>
> Decision rule, fixed now: the default is the largest of 8 and 14 that finishes and wins on all three
> sets. If 8 does not beat 1 on every set, nothing ships. Memory is the cost to report plainly: 8 slices
> peaked at 166 GB on CI-diapasef in the keep pairs.
>
> **D6 result, 07:07 UTC** (`r96/eval-sl/slice-D6.json`, grader 63563526):
>
> | slices | N at matched FDP 0.980 % | change | N at alpha 0.005 (FDP) | wall min | peak GB |
> |---|---|---|---|---|---|
> | 1 (`main`) | 11,469 | | 10,194 (0.446 %) | 27.1 | 16.9 |
> | 8 | 19,683 | +71.6 % | 16,964 (0.556 %) | 48.3 | 49.8 |
> | 14 | 22,324 | +94.6 % | 18,610 (0.501 %) | 63.8 | 68.5 |
>
> Against the predictions: 8 over 1 is inside (+60 % or more). Cost at 8 is inside (1.78x wall, 2.95x
> memory). **14 over 8 is outside**: I predicted 0 to +8 %, and it is +13.4 % at matched FDP (+9.7 %
> at alpha 0.005, with a lower FDP). My range came from the old N=16 row (+7 % over 8 at nominal q),
> which I read as if it were matched FDP. 14 has not yet faced D1 or CI-diapasef, where memory decides.
>
> **D1 result, 08:09 UTC** (`r96/eval-sl/slice-D1.json`, grader 63563525). Neither sliced arm reaches
> the 1-slice FDP of 0.990 % at alpha 0.01, so the matched read is "outside"; alpha 0.005 is the clean
> comparison, with all three FDPs within 0.013 points:
>
> | slices | N at alpha 0.005 (FDP) | change | N at alpha 0.01 (FDP) | wall min | peak GB |
> |---|---|---|---|---|---|
> | 1 (`main`) | 27,599 (0.485 %) | | 29,797 (0.990 %) | 148.4 | 62.4 |
> | 8 | 67,331 (0.484 %) | +144.0 % | 71,744 (0.953 %) | 137.9 | 105.8 |
> | 14 | 78,972 (0.472 %) | +186.1 % | 84,588 (0.982 %) | 161.2 | 128.9 |
>
> Against the predictions: 8 over 1 is inside. **Two cost predictions are outside, both in the good
> direction**: 8 slices is 0.93x the wall time of 1 (I predicted 1.3 to 1.8x) and 1.70x the memory (I
> predicted 1.8 to 3x). **"14 runs out of memory on D1" is wrong**: it peaked at 128.9 GB. The N=16
> failures at 400 GB came from the 43f29f52 binary, which held 245 GB at 8 slices where this one holds
> 106 GB; I carried the old memory figures over to a binary that no longer has them. 14 over 8 is
> +17.3 % at alpha 0.005 with a lower FDP, again above my 0 to +8 % range.
>
> **20 slices added, 08:10 UTC**, because 14 still wins on both sets and stopping there would be a fitted
> cutoff. Same binary, D6 and D1 (arms 63575436 and 63575437, graders 63588551 and 63588552). The first
> graders, 63575438 and 63575439, were submitted wrong: I copied the submit line from `sacct`, which drops
> the quotes around the tool list, so 63575438 graded only the 1-slice arm and wrote it to
> `r96/eval/pkb-ms8-q0.json` (a stray file, not a result). 63575439 was cancelled before it ran. Predictions:
> 20 adds 0 to +10 % over 14 on both sets at comparable FDP (a gain that keeps shrinking: D6 went +71.6 %
> then +13.4 %); D1 peaks under 200 GB. Wrong if 20 loses to 14 on either set, or adds more than +15 %.
>
> **D6 at 20 slices, 10:18 UTC** (`r96/eval-sl/slice20-D6.json`, grader 63588551; the 1, 8 and 14 rows
> reproduce the first grading exactly): 22,611 at matched FDP 0.980 %, **+1.3 % over 14** (22,324), and
> 18,840 at alpha 0.005 with FDP 0.427 % against 18,610 at 0.501 %. Wall 72.3 min, peak 76.3 GB (+13 %
> and +11 % over 14). Inside the prediction. On D6 the gain per step is +71.6 %, +13.4 %, +1.3 %: the
> curve is flat between 14 and 20.
>
> **D1 at 20 slices, 11:20 UTC** (`r96/eval-sl/slice20-D1.json`, grader 63588552): 85,316 at alpha 0.005
> with FDP 0.476 % against 78,972 at 0.472 % for 14, **+8.0 %**; at alpha 0.01 +8.1 % with a lower FDP
> (0.937 % against 0.982 %). Wall 182.4 min, peak 154.9 GB (+13 % and +20 % over 14). Inside both
> predictions. D1 per step: +144 %, +17.3 %, +8.0 %. Shrinking, but not yet flat as on D6.
>
> So 20 is a candidate too, and it must face CI-diapasef: arm 63609288, grader 63609289 (all four
> counts). Predictions, written before it runs: 14 beats 8 on CI-diapasef; 20 adds 0 to +8 % over 14;
> 20 peaks between 230 and 320 GB (14 is at 215 GB while still running). The decision rule extends
> to 20 unchanged: the largest count that finishes and wins on all three sets, with its memory reported.
>
> **CI-diapasef result, 11:48 UTC** (`r96/eval-sl/slice-CI-diapasef.json`, grader 63563527):
>
> | slices | N at alpha 0.005 (FDP) | N at alpha 0.01 (FDP) | wall min | peak GB |
> |---|---|---|---|---|
> | 1 (`main`) | 26,698 (0.503 %) | 28,924 (1.036 %) | 308.4 | 87.2 |
> | 8 | 63,490 (0.449 %) | 66,787 (0.913 %) | 314.1 | 110.2 |
> | 14 | 74,293 (0.464 %) | 78,082 (0.962 %) | 377.9 | 129.2 |
>
> **Every step matched to the step before it**, at that arm's own paired FDP (`curve` and `at_fdp`
> from `scripts/nfread.py`), on all three sets:
>
> | step | D6 | D1 | CI-diapasef |
> |---|---|---|---|
> | 1 -> 8 | +71.6 % at 0.980 %; +51.8 % at 0.446 % | +144.0 % at 0.485 % | +139.2 % at 0.503 % |
> | 8 -> 14 | +12.2 % at 0.556 % | +17.5 % at 0.484 % and at 0.953 % | +16.4 % at 0.449 %; +16.3 % at 0.913 % |
> | 14 -> 20 | +4.0 % at 0.501 %; +1.3 % at 0.980 % | +7.8 % at 0.472 % | pending (arm 63609288) |
>
> **Decision by the fixed rule: 14 beats 8 on all three sets, so the default is at least 14.** Branch
> `exp/dia-slices-default` moves to 14. 20 is decided by its CI-diapasef arm.
>
> Against the predictions: "+60 % or more for 8 over 1 on every set" holds on D1 and CI-diapasef at
> the alpha-0.005 match (their alpha-0.01 match falls outside the curve) and on D6 at the alpha-0.01 match (+71.6 %), but **fails on D6 at the alpha-0.005
> match (+51.8 %)**. The prediction did not name an alpha, so it is half wrong on D6. It stays above the
> +30 % "wrong if" line everywhere. Cost at 8 over 1 on CI-diapasef: 1.02x wall, 1.26x memory, again cheaper than predicted.
> **A memory figure to correct:** I wrote that 14 was "at 215 GB" on CI-diapasef while it ran. That
> was `sstat` MaxRSS, which is not the measure in these tables; the harness's own peak for the same
> arm is 129.2 GB. So the 230 to 320 GB range I predicted for 20 is on the wrong measure. On the
> harness measure the prediction becomes 140 to 175 GB (14 to 20 added +11 % and +20 % on D6 and D1).
>
> **Do the two shipping changes stack? Keep at 14 slices, 12:36 UTC.** The keep was measured at 8
> slices, and its gain falls as slices thin (CI-diapasef +4.1 %, +1.3 %, +0.6 % at 1, 4, 8). If both
> ship, the keep must not lose at 14. Arms `pkb-ms14-q1` on D6, D1 and CI-diapasef (63635067, 63635069,
> 63635071) against the existing `pkb-ms14-q0`; graders 63635068, 63635070, 63635072. Predictions: the
> keep gives 0 to +1 % on D1 and CI-diapasef and +1 to +5 % on D6 at matched FDP. Wrong if any set
> goes negative beyond -0.3 %, which would mean the keep must become conditional on the slice count
> or be dropped, since a conditional rule is a new constant.
>
> **D6, 13:47 UTC** (`r96/eval-nf/k14-D6.json`, grader 63635068): 18,610 -> 19,119 at alpha 0.005
> (**+2.7 %**) with FDP falling 0.501 % -> 0.419 %, so a lower bound; matched at 0.501 % it is
> **+6.2 %** (19,755). Wall 66.3 against 63.8 min, peak 71.3 against 68.5 GB. Inside the prediction at
> fixed alpha, above it when matched. The keep stacks with 14 slices on D6.
>
> **D1, 15:33 UTC** (`r96/eval-nf/k14-D1.json`, grader 63635070): **mixed, and over my "wrong if"
> line.** At alpha 0.005 78,972 -> 79,642 (+0.8 %), but FDP rises 0.472 % -> 0.512 %; matched at
> 0.472 % it is **-1.3 %** (77,957). At alpha 0.01 +0.8 % with FDP 0.982 % -> 1.022 %; matched at
> 0.982 % it is +0.3 % (84,845). Wall 171.7 against 161.2 min (+6.5 %), memory flat at 129 GB. My
> prediction (0 to +1 %, wrong below -0.3 %) is wrong at the strict match. One seed, on a set where
> the keep gave only +0.4 to +0.6 % at 8 slices, so this can be noise or a real loss. A second seed
> decides it: `pkb-ms14-q0-s7` and `pkb-ms14-q1-s7` on D1 (63661307, 63661308, grader 63661309). If
> the seed-7 pair also loses at the strict match, the keep does not stack with 14 slices on D1, and by
> the no-constant rule it cannot ship unconditionally next to the slicing default.
>
> **Seed 7 and CI-diapasef, 20:17 UTC** (late: the EBI VPN was down from about 18:30 to 20:15 UTC).
>
> | set | keep at 14 slices, matched at the strict FDP | matched at the alpha-0.01 FDP | wall |
> |---|---|---|---|
> | D6 | +6.2 % at 0.501 % | outside | +3.9 % |
> | D1, seed 42 | **-1.3 %** at 0.472 % | +0.3 % at 0.982 % | +6.5 % |
> | D1, seed 7 (`k14s7-D1.json`) | +0.5 % at 0.450 % | +0.6 % at 0.925 % | +9.0 % |
> | CI-diapasef (`k14-CI-diapasef.json`) | +0.3 % at 0.464 % | outside; +0.5 % at alpha 0.01 with FDP 0.962 % -> 0.931 % | +8.6 % |
>
> The seed-7 pair does not lose, so by the rule I wrote at 15:33 the keep stacks with 14 slices. Said
> plainly: on D1 the keep is a wash at 14 slices. The two seeds average -0.4 % at the strict match and
> +0.45 % at the looser one, and the seed-to-seed spread (1.8 points) is larger than either. On
> CI-diapasef it is +0.3 %. Its real gains are on D6 and on Orbitrap and SCIEX data.
>
> **CI-diapasef at 20 slices** (`r96/eval-sl/slice20-CI-diapasef.json`, grader 63609289): 79,425 at alpha
> 0.005 (FDP 0.482 %), 83,481 at alpha 0.01 (0.987 %); wall 421.4 min, peak 155.9 GB. Matched at 14's
> FDP: **+6.3 %** at 0.464 % and **+6.7 %** at 0.962 %. Inside both predictions (0 to +8 %; memory
> 140 to 175 GB on the harness measure).
>
> | step | D6 | D1 | CI-diapasef |
> |---|---|---|---|
> | 14 -> 20 | +4.0 % at 0.501 %; +1.3 % at 0.980 % | +7.8 % at 0.472 % | +6.3 % at 0.464 %; +6.7 % at 0.962 % |
> | cost of 20 over 14 | wall +13 %, memory +11 % | wall +13 %, memory +20 % | wall +12 %, memory +21 % |
>
> **Decision by the fixed rule: 20 wins on all three sets, so the default is 20.** Branch moves to 20.
> The keep must now be checked at 20 as well: arms `pkb-ms20-q1` on D6, D1, CI-diapasef (63727189,
> 63727191, 63727193; graders 63727190, 63727192, 63727194). Prediction: within +-1 % on D1 and
> CI-diapasef, +1 to +6 % on D6; wrong if any set loses beyond -0.3 % at the strict match, the same
> rule as at 14, with a second seed to decide such a set. The gain per
> step is still positive at 20 (+1.3 to +7.8 %) but fell by half or more at each step on every set; 26 is
> not measured, and memory (156 GB on a six-run set) is now the binding cost.
>
> **D6 keep at 20 slices, 21:44 UTC** (`r96/eval-nf/k20-D6.json`, grader 63727190): **over the line.**
> Matched at the alpha-0.01 FDP (0.998 %) it is +1.9 % (22,740 -> 23,165). Matched at the strict FDP
> (0.427 %) it is **-7.9 %** (18,840 -> 17,351). That size is rough: it comes from a straight-line
> interpolation between the treated arm's alpha-0.001 point (FDP 0.049 %) and its alpha-0.005 point
> (0.537 %). The direction is not an interpolation artefact: at alpha 0.005 the keep raises the FDP in
> all four runs (0.44 -> 0.45, 0.44 -> 0.63, 0.39 -> 0.50, 0.44 -> 0.58 %). At alpha 0.001 it gives
> 8.8 % fewer precursors (12,456 -> 11,363), but at a lower FDP (0.111 % -> 0.049 %), so that point is
> not a clean loss by itself. Wall 78.5 against 72.3 min. My prediction (+1 to +6 % on
> D6) is wrong at the strict end. By the rule, a second seed decides: `pkb-ms20-q0-s7` and
> `pkb-ms20-q1-s7` on D6 (63791814, 63791815, grader 63791816). At 14 slices the same set gave +6.2 %,
> so the keep's benefit on diaPASEF shrinks, and may turn, as slices thin.
>
> **D6 seed 7 at 20 slices, 23:05 UTC** (`r96/eval-nf/k20s7-D6.json`, grader 63791816): **does not
> lose.** Matched at the strict FDP (0.425 %) +1.9 % (18,555 -> 18,912); at alpha 0.01 +2.5 % with
> FDP falling 0.911 % -> 0.883 %; at alpha 0.001 +19.7 % (10,298 -> 12,327) with FDP also lower. Wall
> 76.1 against 73.2 min. By the rule, the keep stacks with 20 slices on D6. Said plainly: the two D6
> seeds disagree at the strict end (about -8 % and +1.9 %) and agree at the alpha-0.01 match (+1.9 %
> and +2.5 %). The strict end of a four-run set rests on about 80 entrapment hits at alpha 0.005, so
> one seed there swings by several points. The "may turn" above is not confirmed.
>
> **D1 keep at 20 slices, 23:45 UTC** (`r96/eval-nf/k20-D1.json`, grader 63727192): **+0.1 %** matched at
> 0.476 % (85,316 -> 85,426) and **+0.1 %** matched at 0.937 % (91,431 -> 91,529). At fixed alpha +0.8 %
> and +0.7 %, with FDP slightly up (0.476 -> 0.490 %, 0.937 -> 0.978 %). Wall 199.6 against 182.4 min
> (+9.4 %), memory flat at 155 GB. Inside the prediction, and it does not cross the -0.3 % line. Said
> plainly: on D1 the keep buys nothing at 20 slices and costs 9 % more wall time.
>
> **CI-diapasef keep at 20 slices, 03:52 UTC** (`r96/eval-nf/k20-CI-diapasef.json`, grader 63727194):
> **+0.1 %** matched at 0.482 % (79,425 -> 79,474); at alpha 0.01 +0.2 % with FDP falling 0.987 % ->
> 0.961 %. Wall 449.6 against 421.4 min (+6.7 %), memory flat at 156 GB.
>
> **Verdict on stacking:** the keep does not lose beyond -0.3 % on any diaPASEF set at 20 slices
> (D6 seed 7 +1.9 %, D1 +0.1 %, CI-diapasef +0.1 % at the strict match), so by the rule both changes
> ship together and the keep stays unconditional. Said plainly: at the 20-slice default the keep is
> close to neutral on diaPASEF and costs 4 to 9 % wall. Its measured gains are on Orbitrap and SCIEX
> (+0.4 to +8.3 %), where slicing does not apply.
>
> **Can the count come from the data?** I checked the one mobility width the run already learns, the MS1
> gate's margin (0.9 quantile of the anchors' MS1 peak distance from their slice). On D6 its median over
> four runs is 0.0000, 0.0053, 0.0071 and 0.0084 1/K0 at 1, 8, 14 and 20 slices. It keeps rising with
> the count and has no knee where the identifications flatten, so it cannot set the count. Not pursued.
>
> **One fault this exposed in the keep table.** Most of its rows were measured **on top of depth 300**,
> which `main` does not run. Measured against `main`'s own depth, the keep has three pairs: D6 +5.5 %
> (one binary), D8a +2.6 % and CI-exploris +7.0 % (two binaries each). So ten single-binary arms now
> run at default depth on SCIEX, CI-astral, CI-exploris, D1 and CI-diapasef (jobs 63541428 to 63541445).
> D8a could not be added: its raw data was deleted from the cluster between 30 and 31 Dec, and both of
> its arms died on a missing input.
>
> The fair vote runs on the four sets it never saw: SCIEX, CI-astral, D1 and CI-diapasef (jobs
> 63542705 to 63542719). The Orbitrap control is rerun too (jobs 63548563 to 63548565): its arms
> `vnorm2-ms1-v0/v1` died on `Disk quota exceeded` in the 29 Dec fill-up, so both gradings of them
> (63055849 and 63542577) were rightly empty. I first wrote here that both arms had finished; they had
> not, and the fair-vote draft called that control "running" for two days after it died.
>
> **A determinism check that came for free.** Two baselines on D6 from different binaries and different
> jobs, `pkeep-ms8-q0` (slot `kod2`, `760c3fc6`, 2,877 s) and `vnorm-ms8-v0` (slot `vln`, `b641eaab`,
> 2,940 s), each with its own change switched off, give **16,964 precursors at 0.556 % and 20,056 at
> 1.038 %, identical to the last precursor at both alphas.** The search is deterministic at 96 threads,
> and both off paths reproduce the same behavior. That is what makes a one-binary pair a clean
> contrast: the only thing that moves a count is the change.

> **State at 2026-12-30 18:46 UTC, superseded by the note above.** Both pull request bodies are written, checked and **unopened**,
> waiting on the maintainers' approval: `pr-body-depth.md` and `pr-body-keep.md`, with the exact
> commands in `pr-open-commands.md`. Both are now ready: the keep body was held for the CI-diapasef
> second seed, which has landed and confirms its weakest row.
>
> **Seven arms finished and five gradings landed.** D1 at seed 7 gives **+1.2 %** at a proportion that
> moves by one part in a hundred thousand, 0.434 % to 0.435 %; CI-astral at seed 7 gives **+1.9 %** but
> at a worse proportion, so an upper bound; SCIEX
> gives **+6.5 %** for the keep at a **lower** proportion and **+13.2 %** for depth 300 at a worse one.
> A single-binary depth control separated the flags from the binary, which alone is +16.0 % on that
> set. **The last multi-seed gap is closed**: CI-diapasef at seed 7 and eight slices gives **+0.5 %**
> (65,914 to 66,237) with the proportion falling from 0.451 % to 0.435 %, against +0.6 % at seed 42, so
> the weakest row in the keep table is confirmed by a second seed and remains clean. Cost on that pair:
> +7.3 % wall, memory flat at 166 GB.
>
> **Both pull requests are ready.** The keep body carries every arm it was waiting for.
>
> **Read the corrections index** in `diapasef-contest-gap-20261227.md` before quoting anything from the
> older sections. Twelve claims have been withdrawn there, each left in place with the measurement that
> refuted it beside it. **Eight more were corrected today in this file:** the depth flag's slice decay,
> the causal reading of the cross-run weight shift, the FDP cap, "no set moves backward" in the keep
> body, the mechanism read from a joint arm that changed three things at once, the "depth 300" label on
> a comparison column whose arm runs at the default depth, the per-run and pooled denominators set side
> by side in that same table, and **the equal far quarter, withdrawn outright** because it compared one
> slice against eight.

andes PR 654 head 43f29f52 (binary sha256 5fd808c719361edc...), DIA-NN 2.7.0 Academia, OpenDIA 0.1.0-alpha.3.
14 datasets: the OpenDIA benchmark sets D1-D7 and D8a, the OpenDIA CI sets (diaPASEF, Exploris, Astral) and three
SCIEX TripleTOF 6600 sets (PXD015912 ProCan HEK/tumour, PXD002952 LFQbench HYE124, PXD030304 HEK). Full table:
[`r96/report.md`](r96/report.md); per-run grades in `r96/<dataset>.json`; Slurm accounting in `r96/sacct.txt`.

## Setup

- **Resources, identical for every job:** 96 CPUs and 96 threads in every step, 400 GB, AMD EPYC 9555 nodes
  (`--constraint=amd&local_3500g`). Wall time, peak RSS and user+sys CPU from GNU `time -v` on the whole job.
  CPU efficiency = (user + sys) / (wall x 96). Checked from each arm's `metadata.txt`: all 42 graded arms ran on
  AMD EPYC 9555 with 96 CPUs and 409600 MB allocated.
- **Search space, identical where the tool exposes it:** FDRBench protein-level entrapment FASTA (r = 1), trypsin
  cleaving before P, 1 missed cleavage, length 7-30, charge 2-4, Carbamidomethyl (C) fixed, Oxidation (M) variable,
  at most 1 variable modification, N-terminal Met excision, cross-run transfer on. DIA-NN and OpenDIA precursor m/z
  400-1200, fragment m/z 200-1800; andes has no m/z range flag.
- **Library route:** DIA-NN and OpenDIA predict a library from the FASTA; andes searches the FASTA with predicted RT
  and MS2 features (`--predict rt,ms2 --rescore`), then `quant extract` and `quant finalize` (seed 42).
- **Per-tool settings:** OpenDIA ThermoTOF on Astral sets and timsTOF+IM on D8a, as in its own benchmark; DIA-NN
  MS1/MS2 mass accuracy 15 ppm on timsTOF, as DIA-NN advises. DIA-NN on Linux cannot read `.wiff`, so it reads
  vendor-centroided mzML (msconvert) on the SCIEX sets. On PXD002952 all three tools read mzML: the andes and OpenDIA
  `.wiff` readers both reject its 6.6-7.1 GB `.wiff.scan` files (32-bit block offsets wrap past 4 GiB).
- **Grading:** `docs/benchmarks/dia/pr654/eval_bench.py` (FDRBench paired and combined entrapment FDP estimates,
  Wen et al., Nat Methods 2025), at each tool's own run-level q <= 0.01. Ratio accuracy is the median |log2 error|
  of A/B precursor ratios on the mixed-species sets with at least two runs per condition (D3, CI-diapasef,
  CI-exploris, CI-astral, PXD002952). One search per tool and dataset, no seed replicates.

## Main results

Precursors per run at each tool's own 1% q (measured paired entrapment FDP in brackets):

| Dataset | andes | DIA-NN | OpenDIA |
|---|---|---|---|
| D1 diaPASEF | 28.3k (0.96%) | 65.7k (0.31%) | 49.4k (0.69%) |
| D2 Orbitrap AIF | 79.5k (1.03%) | 54.8k (0.20%) | 50.5k (0.99%) |
| D3 Exploris | 49.6k (1.09%) | 53.1k (0.28%) | 45.2k (1.05%) |
| D4 Astral HEK | 157k (0.99%) | 147k (0.21%) | 151k (0.71%) |
| D5 Astral mouse | 80.0k (0.95%) | 80.0k (0.25%) | 83.2k (0.92%) |
| D6 timsTOF low load | 10.6k (1.16%) | 19.6k (0.34%) | 16.7k (1.11%) |
| D7 Astral | 108k (1.00%) | 110k (0.28%) | 119k (1.01%) |
| D8a diaPASEF HeLa | 34.0k (0.87%) | 112k (0.87%) | 94.8k (0.64%) |
| CI-diapasef | 27.9k (0.97%) | 89.7k (0.45%) | 66.6k (0.64%) |
| CI-exploris | 49.8k (1.05%) | 48.1k (0.28%) | 39.6k (1.19%) |
| CI-astral | 197k (0.98%) | 187k (0.24%) | 187k (0.73%) |
| PXD015912 SCIEX | 34.4k (1.01%) | 25.5k (0.15%) | 25.7k (0.94%), 1 of 6 runs |
| PXD002952 SCIEX (mzML) | 41.4k (1.03%) | 87.1k (0.22%) | 70.6k (1.00%) |
| PXD030304 SCIEX | 35.0k (1.00%) | 30.7k (0.18%) | 17.1k (1.22%), 2 of 3 runs |

DIA-NN reports at 0.15-0.45% measured FDP where the other two sit near 1%, so its 1% counts understate it. At the
largest q cut whose measured paired FDP stays <= 1% (column "Prec/run at paired FDP <= 1%"), DIA-NN has the most
precursors on 11 of 14 sets; andes leads on D2 (78.2k vs 58.1k) and PXD015912 (33.9k vs 30.0k), and OpenDIA and
DIA-NN tie on D7 (117.0k vs 116.9k).

Ratio accuracy, median |log2 error|:

| Dataset | andes | DIA-NN | OpenDIA |
|---|---|---|---|
| D3 | 0.268 | 0.199 | 0.286 |
| CI-diapasef | 0.462 | 0.194 | 0.184 |
| CI-exploris | 0.464 | 0.221 | 0.278 |
| CI-astral | 0.329 | 0.228 | 0.228 |
| PXD002952 | 0.267 | 0.147 | 0.141 |

Resources over the 14 sets. All jobs had 96 CPUs and 400 GB. Peak RSS is the largest single process (GNU time).
CPU efficiency = (user + sys) / (wall x 96).

| Tool | Wall time, median (range) | Peak RSS, median (range) | CPU efficiency, median (range) |
|---|---|---|---|
| andes | 62 min (18-203) | 58 GB (19-149) | 37% (32-50) |
| DIA-NN | 20 min (11-162) | 35 GB (23-58) | 52% (46-86) |
| OpenDIA | 59 min (34-253) | 70 GB (42-385) | 39% (34-65) |

Per dataset (wall time in minutes / peak RSS in GB / CPU efficiency):

| Dataset | andes | DIA-NN | OpenDIA |
|---|---|---|---|
| D1 | 84 / 69 / 47% | 79 / 45 / 84% | 129 / 385 / 45% |
| D2 | 58 / 44 / 35% | 19 / 29 / 52% | 49 / 71 / 34% |
| D3 | 44 / 40 / 35% | 14 / 26 / 49% | 44 / 58 / 34% |
| D4 | 102 / 149 / 32% | 20 / 48 / 50% | 70 / 57 / 44% |
| D5 | 40 / 36 / 37% | 11 / 29 / 46% | 55 / 55 / 36% |
| D6 | 18 / 19 / 38% | 20 / 25 / 49% | 62 / 73 / 36% |
| D7 | 52 / 48 / 37% | 13 / 31 / 46% | 51 / 46 / 34% |
| D8a | 24 / 68 / 42% | 22 / 49 / 82% | 74 / 69 / 65% |
| CI-diapasef | 203 / 89 / 48% | 162 / 46 / 86% | 253 / 285 / 42% |
| CI-exploris | 66 / 52 / 36% | 19 / 26 / 51% | 49 / 70 / 40% |
| CI-astral | 194 / 117 / 37% | 39 / 43 / 53% | 115 / 109 / 60% |
| PXD015912 | 98 / 77 / 36% | 33 / 38 / 67% | 44 / 58 / 38% |
| PXD002952 | 162 / 63 / 50% | 72 / 58 / 80% | 79 / 167 / 41% |
| PXD030304 | 43 / 51 / 37% | 12 / 23 / 59% | 34 / 42 / 38% |

OpenDIA runs several runs in parallel within `-memory_limit 400`. Its D1 arm peaked at 385 GB, close to the
400 GB allocation. OpenDIA times on PXD015912 and PXD030304 include the runs that failed there.

## Findings

1. **FDP control:** all three tools stay at or under 1.22% measured precursor FDP on every set. andes and OpenDIA are
   close to the nominal 1%; DIA-NN is conservative (0.15-0.45%) except on D8a (0.87%).
   That sentence covers the three baseline tools only. The flag arms added since then push a little
   higher, and the bound over **all 312 arm readings in the graders' files** is **1.239 % at alpha 0.01**
   (`retr-ms1-k300`, followed by OpenDIA at 1.124 % and `main-ms8` at 1.092 %) and **0.635 % at alpha
   0.005** (OpenDIA). So no arm in this benchmark, baseline or flag, exceeds 1.24 %.
2. **andes is weak on timsTOF:** about 30-43% of DIA-NN's precursors on D1, D8a and CI-diapasef, and 54% on D6.
   On D8a the finalize log reports a learned classifier below its quality gate (held-out AUC 0.51). Outside
   timsTOF, andes is also at 47% of DIA-NN on PXD002952 read from mzML.
3. **andes quantification is the least accurate:** ratio error 0.27-0.46 vs 0.15-0.23 for DIA-NN. The bias is ratio
   compression: E. coli +1.86 (CI-exploris) and +2.19 (CI-astral) against +3.17, -1.29 on CI-diapasef and -1.28 on
   PXD002952 against -2.
4. **andes is where it gains:** Orbitrap AIF (D2, +45% over DIA-NN at matched measured FDP) and the native-`.wiff`
   SCIEX sets PXD015912 and PXD030304, where it is level with or above DIA-NN on mzML.
5. **andes run time is dominated by `quant finalize`:** e.g. D3 finalize 1606 s of 2670 s wall, CI-astral 6395 s of
   11664 s, CI-diapasef 4123 s of 12175 s.
6. **OpenDIA alpha.3 dropped runs on SCIEX:** 5 of 6 PXD015912 runs and 1 of 3 PXD030304 runs failed with
   "CrossFitScorer: too few training or validation rows" (listed in its `failed_runs.tsv`).

## Caveats

- One search per tool and dataset; no seed replicates, so small differences are within noise.
- PXD015912 condition design (tumour/yeast/HEK) was not graded for ratios.
- PXD030304 uses the three HEK runs of `190614.zip`, not necessarily the HeLa runs of the PR's own table.
- First attempt (11:00-13:10) failed for reasons unrelated to the tools: wrong `quant finalize` flags, then the
  `/hps/nobackup` fileset filled. Every andes arm, OpenDIA D1, CI-astral and PXD002952, and all PXD002952 arms were
  rerun cleanly (job IDs in `docs/benchmarks/dia/pr654/jobs96.txt`). No andes number above sums two jobs.

## diaPASEF mobility-slice sweep (2026-12-10)

The main results ran andes with the default `--dia-mobility-slices 1`: each diaPASEF window's whole mobility range
(median 0.31-0.37 1/K0) is summed into one spectrum. This sweep reruns the same binary (43f29f52), resources
(96 CPUs, 400 GB, AMD EPYC 9555) and search space with N = 4, 8 and 16 (`submit96ms.sh`, jobs in `jobs96.txt`).
One seed. Full table in `ms/report.md`, per-dataset grades in `ms/<DS>.json`.

Precursors per run at the tool's own 1% q, with the precursor paired entrapment FDP (highest run) in brackets:

| Set | andes N=1 | N=4 | N=8 | N=16 | DIA-NN |
|---|---|---|---|---|---|
| D1 | 28,330 (0.96%) | 54,549 (0.91%) | 66,861 (1.00%) | out of memory | 65,726 (0.31%) |
| D6 | 10,586 (1.16%) | 16,510 (1.16%) | 20,458 (1.17%) | 21,936 (0.99%) | 19,558 (0.34%) |
| D8a | 33,978 (0.87%) | 51,207 (0.89%) | 68,076 (0.93%) | out of memory | 112,128 (0.87%) |
| CI-diapasef | 27,909 (0.97%) | 50,550 (0.90%) | 64,677 (0.93%) | out of memory | 89,652 (0.45%) |

Cost and quantification:

| Set | Peak RSS N=1 / 4 / 8 (GB) | Wall N=1 / 4 / 8 (min) | Ratio median abs error N=1 / 4 / 8 (DIA-NN) |
|---|---|---|---|
| D1 | 69 / 150 / 245 | 84 / 118 / 145 | not graded |
| D6 | 19 / 28 / 45 (N=16: 62) | 18 / 30 / 41 (N=16: 59) | not graded |
| D8a | 68 / 177 / 282 | 24 / 36 / 45 | single run |
| CI-diapasef | 89 / 151 / 247 | 203 / 270 / 324 | 0.462 / 0.309 / 0.319 (0.194) |

Findings:

1. **Most of the timsTOF gap was unused mobility.** N = 8 roughly doubles andes precursors (1.9-2.4x) with the
   paired entrapment FDP unchanged near 1%. At the tool's own 1% q, andes at N = 8 is level with DIA-NN on D1 and
   above it on D6, but DIA-NN keeps a lower measured FDP (0.3-0.45%); at matched paired FDP <= 1% andes N = 8 is at
   94% (D1), 80% (D6), 61% (D8a) and 69% (CI-diapasef) of DIA-NN.
2. **Quantification improves too:** CI-diapasef ratio error falls from 0.46 to 0.31, still above DIA-NN's 0.19.
3. **Memory scales with N and blocks N = 16:** the search held every slice in memory and exceeded 400 GB on D1, D8a
   and CI-diapasef (exit 137). N = 16 only completed on the low-load D6, where it adds 7% over N = 8.
4. **Use for the ionmob work:** N = 8 is the slicing baseline. A predicted 1/K0 could restrict each precursor to
   the slices near its predicted mobility, which would cut the memory and time cost of slicing as well as add a
   mobility-error score.

### Later work on this sweep

Three later pages carry the work that came out of this sweep, each with its own arms, seeds and costs:

- [`diapasef-contest-gap-20261227.md`](diapasef-contest-gap-20261227.md), the arm-by-arm record, including the
  2x2 that shows `--fragment-index-top-k` and the peptide keep interacting with opposite signs by set.
- [`fairvote-pr-draft.md`](fairvote-pr-draft.md), where the slice count is pushed to 14 on D8a. Fourteen slices
  with a length-fair vote cut reach more precursors than eight slices with a three-fold candidate pool, at a lower
  measured FDP and for 84 % of the wall time and 73 % of the memory. The N = 16 memory wall above was the search
  holding every slice at once; the 14-slice arm fits in 129 GB on D8a.
- [`slicewidth-pr-draft.md`](slicewidth-pr-draft.md), which measures why a slice *count* cannot carry between
  methods: the single-ion 1/K0 width is nearly the same on D1, D6 and D8a (0.0011 to 0.0016 as a standard
  deviation) while the window it has to divide is not, so a median window holds 144, 33 and 88 ion widths.

### Analysis scripts under `scripts/`

The sbatch files beside this page each carry their question, their prediction and their fault history in the
header. The ones that examine the gap rather than run an arm:

| script | question | outcome |
|---|---|---|
| `pinsource.sbatch` | which PIN is the one that gets rescored | the merged `study.*.pin`; the per-run file misses 18.2 % of accepted sequences, which invalidated the earlier nomination figures |
| `rejsplit.sbatch` | how the gap splits into never scored, near the cut and far from it | withdrew three conclusions published hours earlier; the recoverable ranking headroom is a near-constant 5 to 6 % in every arm |
| `rejdepth.sbatch` | how far from the cut the rejected sequences sit | 76.2 % beyond q = 0.1, 53.3 % beyond 0.5 |
| `rejfeat.sbatch` | which feature separates accepted rows from rows beyond q = 0.1 | peak competition first, strong-ion coverage second, length third; refuted its own prediction that the gate features would lead |
| `rejlen.sbatch` | is the length gap only the matched ion count | no; the trend survives in full at every fixed count, refuting a second prediction |
| `shareaud.sbatch` | does the competition penalty separate targets from decoys | **broken**: a median over 7.9 M target rows reads 0.00 for every feature, `p2_llr` included |
| `shareauc.sbatch` | the same by ROC area | 0.499 to 0.504 for everything, which is dilution arithmetic at 0.6 % positives, not information |
| `windensity.sbatch` | do wide windows hold more precursors | no, correlation -0.07; v1 had a sign error that read +0.86 |
| `sxsplit.sbatch` | the same three-way split on SCIEX | 25.7 % is never scored, 5.2 times diaPASEF's; the far shares look equal only at mismatched slice counts, see `sxsplit2.sbatch` |
| `sxsplit2.sbatch` | the same split on the arms that were supposed to move it, one change at a time | depth empties the never-scored column, 26.0 % to 11.5 %, and the keep leaves it identical to the decimal |
| `figcheck.sh` | does every figure in a PR body trace to a file here | yes now, 45 of 45 and 46 of 46, after one real miss was fixed and two false-alarm modes were handled |
| `pkwin.sbatch` | who wins the peaks the far rows lose | decoys win exactly their 49.7 % share, and the winner's margin is the same for accepted and far rows, 3.9 against 4.1, so the winner's identity does not separate them |
| `sxfeat.sbatch` | is the matching far share one population or two | **two**: `xfer` leads on SCIEX at 2.06 sd where peak competition leads on diaPASEF, refuting my one-problem reading |
| `xferfdp.sbatch` | do accepted transferred rows carry more entrapment | yes, 1.8x on SCIEX and 2.9x on diaPASEF, with overall FDP still at half of nominal |
| `xferdepth.sbatch` | does depth buy its rows from transfer | refuted its own prediction, then proved to confound depth with slice count |
| `xfergrid.sbatch` | depth or slices, in a full 2x2 | **slices**: -23.5 points against depth's -0.2 at 4 slices; refuted a third prediction of mine and withdrew the claim `xferdepth` had just produced |

The answer `shareaud` and `shareauc` were reaching for was already on disk in `*.percolator.weights.txt`, the
rescorer's own fitted weights. Look for a model's own output before measuring a proxy for it.

A third instrument failed the same way today, outside the benchmark. A progress waiter polled the
cluster every ten minutes for forty minutes and reported nothing, because its output was
block-buffered through a pipe and four short lines never reached the 4 KB threshold. It was working
and invisible, which is worse than broken. The replacement appends each poll to a file and was checked
against that file on its first poll. **Make an instrument prove it emits before trusting its silence.**

### Where the three levers stand

Read the drafts for the arms and the job identifiers. The short version, all at matched paired
entrapment FDP unless a row says otherwise:

| lever | best case | worst case | cost |
|---|---|---|---|
| retrieval depth 300 | +27.0 % on D8a at one slice | -0.6 % on CI-exploris | about +50 % total wall, +48 to +84 % on the search phase, up to 1.8x memory |
| peptide keep | +13.7 % on CI-exploris, two seeds | +0.5 % on D8a and +0.6 % on CI-diapasef, both at eight slices | +8.5 % total wall, +11 to +32 % on the search phase |
| length-fair vote | +7.3 % at four slices on D8a | +3.0 % at fourteen slices | +5 to +13 % wall, +3 to +5 % memory |

**All three decay as the mobility slice count rises**, measured rather than assumed: the keep goes
4.1 to 1.3 to 0.6 % on CI-diapasef at 1, 4 and 8 slices, the fair vote 7.3 to 3.7 to 3.0 % on D8a at
4, 8 and 14, and the depth flag 27.0 to 12.4 % on D8a at 1 and 8. Each acts on a cut that binds less
often when a slice holds fewer candidates. **A diaPASEF number from any of these flags cannot be read
without its slice count.**

> **Correction.** This paragraph said "two of the three decay" and called the depth flag "the one that
> does not decay". My own table above contradicts that: 27.0 % at one slice against 12.4 % at eight is
> a halving. The depth flag decays the least of the three, but it does decay.
>
> It also said the fitted weights "say why", because the depth flag moves the cross-run feature block
> from 2-4 % of the weight to 12-27 %. That block shift is measured and still holds. The causal claim
> does not: a 2x2 over depth and slice count (job 63256210) shows the accepted rows do **not** move onto
> cross-run evidence when depth rises, so the weight shift is about how rows are ranked and not about
> where they come from. The slice count is what moves that, by -23.5 points against depth's -0.2.

The remaining gap on CI-diapasef after eight slices at the default depth is 64.5 % accepted, 4.9 % never
scored, about 5 % within reach of better ranking, and about 25 % holding a row beyond q = 0.1. That last
quarter has no accepted row in any of the six runs, so neither cross-run transfer nor a deeper pool
reaches it.

### The same decomposition on SCIEX, and a quarter that does not move

`scripts/sxsplit.sbatch` (job 63250581) applied that decomposition to `PXD002952`, the HYE124
LFQBench set on a TripleTOF 6600, using the stored default-depth arm. Every DIA-NN sequence falls
into one of four exclusive states that sum to 100 % by construction, over six runs and 424,699
sequences:

| state | SCIEX, one slice, default depth | CI-diapasef, eight slices, default depth |
|---|---|---|
| accepted by andes | 44.0 % | 64.5 % |
| scored, near the cut (q <= 0.1) | 6.0 % | about 5 % |
| scored, far from it (q > 0.1) | **24.3 %** | **about 25 %** |
| never scored at all | **25.7 %** | **4.9 %** |

> **Two corrections to this table, found by measuring the same cells with one script.**
>
> **The depth label was wrong.** This column said "depth 300". The figures come from `rejsplit`, whose
> eight-slice arm is `andes-ms8`, which runs at the default depth of 100. No eight-slice depth-300 arm
> exists on that root: `retr-ms8-k300` holds no merged tables, so that cell was never measured. The
> header now says default depth.
>
> **The two columns are not one measure.** The SCIEX column counts per-run states over 470,676 run-level
> rows, and the CI-diapasef column counts states for sequences pooled over six runs. A reader comparing
> rows would assume one denominator. Read against each other, these columns give the right shape and
> not the right arithmetic.

The prediction in the script's header was that the never-scored share would be clearly larger than
diaPASEF's 4.9 %, because a TripleTOF has wide isolation windows and no ion mobility to separate
co-eluting precursors, and that the accepted share would land near 45 to 50 %. **Both held**: 25.7 %
never scored, 5.2 times the diaPASEF figure, and 44.0 % accepted, a little below the range I gave.

The column worth staring at is the third one. **The far share is 24.3 % on SCIEX and about 25 % on
diaPASEF**, and the near-the-cut share is about 6 % on both, on different vendors, different window
schemes, different slice counts and different retrieval depths. The SCIEX gap looks like the diaPASEF
gap plus a large retrieval hole, not like a different problem. That quarter has now resisted three
flags on diaPASEF and appears at the same size on a vendor none of those flags touched.

> **Correction, half an hour later and by my own follow-up.** I wrote above that the equal size means
> "one problem rather than a per-instrument quirk". `scripts/sxfeat.sbatch` (job 63251162) tested that
> and **refuted it**. Equal size, different population.
>
> | rank | CI-diapasef | SCIEX |
> |---|---|---|
> | 1 | `p2_lone_gap`, peak competition, 0.92 | **`xfer`, a transferred row, 2.06** |
> | 2 | `p2_any6`, top-six coverage, 0.79 | `p2_ms1_iso`, MS1 isotopes found, 0.95 |
> | 3 | `pep_len`, 0.71 | `p2_gap`, 0.69 |
>
> On SCIEX the far rows are **cross-run transferred identifications**: the accepted median of `xfer`
> is 0 and the far median is 1, at 2.06 pooled sd, more than twice the strongest diaPASEF separator.
> They carry one fewer MS1 isotope (3 against 4), a worse MS1 mass error and little cross-run
> agreement (`xr_max` 1.1 against 4.8). Peak competition, which led on diaPASEF, does not reach the
> top fourteen here, and peptide length does not either.
>
> The comparison is fair on the point that matters: `xfer` is present in both PIN files and splits
> about evenly on diaPASEF (8.1 M zeros against 7.6 M ones), so its absence from the diaPASEF ranking
> is a weak separation there, not a missing column. What stays unfair is the configuration: the SCIEX
> arm is default depth and one slice against depth 300 and four slices, so vendor and settings both
> differ and only a matched arm could split them.
>
> My prediction in the script header was the opposite of this, and said competition should separate at
> least as strongly on a TripleTOF because it has no ion mobility. That was wrong. The two vendors
> need different work: diaPASEF needs the peaks assigned to the right precursor, SCIEX needs its
> transferred rows to carry real MS1 support.

> **Second correction to the same paragraph, and it removes the observation rather than explaining it.**
> The equal far share compared **SCIEX at one slice against diaPASEF at eight**. Read at a matched one
> slice and matched default depth, with one script and one denominator, the shares are not close:
>
> | state | SCIEX, 1 slice | CI-diapasef, 1 slice |
> |---|---|---|
> | far from the cut | 24.3 % | **49.2 %** |
> | never scored | **25.7 %** | 16.7 % |
>
> Matched, SCIEX is the retrieval-limited vendor and diaPASEF is the ranking-limited one, by a factor of
> two in both columns and in opposite directions. The "same size" that started this thread was a product
> of the slice counts I happened to have, so **the coincidence never existed**. `sxfeat` had already
> shown the two populations differ; this shows the sizes differ too, which is the stronger statement and
> the one that should have been made first. The practical reading is unchanged: these vendors need
> different work.

### The same split after the flags, one change at a time

`scripts/sxsplit2.sbatch` (jobs 63321468, 63322393, 63322394) re-read the split on the arms that were
supposed to move it. Four arms, the same 424,699 sequences, one change between neighbours:

| arm | accepted | near | far | never scored |
|---|---|---|---|---|
| old binary, depth 100, keep off | 44.0 % | 6.0 % | 24.3 % | 25.7 % |
| new binary, depth 100, keep off | 48.2 % | 6.7 % | 19.1 % | 26.0 % |
| new binary, **depth 300**, keep off | 55.2 % | 8.7 % | 24.6 % | **11.5 %** |
| new binary, depth 300, **keep on** | 58.4 % | 8.1 % | 21.9 % | **11.5 %** |

**The depth prediction held at the level it was made.** It was a claim about a column, not a count:
depth adds candidates, so it should empty the never-scored column. Inside one binary it falls 14.5
points, 26.0 % to 11.5 %, and the far column rises 5.5 points, which is what a deeper pool should do
when a new candidate is scored but not scored well. The keep leaves the column **identical to the
decimal**, and the newer binary leaves it flat too, both taking their gain out of the ranking column
instead. The two flags act on different columns and neither does the other's work.

> **Correction, caught by the chain above against my own first reading.** From the joint arm alone I
> wrote that accepted rose 14.4 points while never scored fell 14.2, so every precursor the flags
> gained came out of the predicted column. The arithmetic is right and the conclusion is wrong. That
> arm changes three things at once, and the chain shows the two figures sum from **two different
> mechanisms** that cancel into one tidy number: depth empties the retrieval column, while the binary
> and the keep work on the ranking column. Summing a joint arm is how a mechanism claim gets made
> without evidence, which is the fault this measurement exists to avoid. Report:
> `reports/sxsplit-after-flags.md`.

The residual gap also changed shape. After both flags the largest column on SCIEX is no longer
retrieval at 11.5 % but **ranking at 21.9 %**. Read with the same script at eight slices, CI-diapasef
sits at 29.8 % far and 4.6 % never scored, so both vendors now carry a ranking-shaped residual, and it
is the far quarter that no flag in either pull request addresses. The two sets still differ in the
retrieval column, 11.5 % against 4.6 %, so SCIEX keeps headroom that diaPASEF has already spent.

### Does the decay have the cause both bodies claim?

Both PR bodies explain the decay of the depth gain with slice count by saying a thinner slice puts
fewer candidates in front of the cut. At column level that is testable, and jobs 63329844 to 63329847
tested it on a six-cell grid, one script, one denominator:

| slices | depth 100: accepted / far / never | depth 300: accepted / far / never | never-scored fall |
|---|---|---|---|
| 1 | 29.7 % / 49.2 % / **16.7 %** | 36.3 % / 52.0 % / **5.9 %** | **-10.8 points** |
| 4 | 49.8 % / 36.7 % / **8.5 %** | 56.7 % / 34.8 % / **2.6 %** | **-5.9 points** |
| 8 | 61.0 % / 29.8 % / **4.6 %** | 65.1 % / 28.3 % / **1.6 %** (seed 7) | **-3.0 points** |

**The published explanation holds.** The never-scored column at depth 100 falls 16.7 to 8.5 to 4.6 % as
slices rise, against the 8 to 11 % and 6 to 9 % written in the script header before the run, so the
flag's own target shrinks by a factor of 3.6 before the flag is even set. The work it does falls with
it, and now on all three slice counts: **10.8 points recovered at one slice, 5.9 at four, 3.0 at eight**.
The count-level decay and the column-level decay agree.

The grid also shows what the slice count is really for. At depth 100 it moves accepted from 29.7 % to
61.0 % while the far column falls 49.2 to 36.7 to 29.8 %. **Slicing is a ranking fix and depth is a
retrieval fix.** They decay against each other because the better the slicing, the less there is left
to retrieve.

The eight-slice depth-300 cell came from the second-seed arm, `kodcidp-ms8-q0-k300-s7`, which is eight
slices at depth 300 and therefore exactly the missing cell. Its seed is 7 where the other cells are
seed 42, and the row says so. A column share is a property of the search and not of the decoy draw, so
the comparison is fair, and the decay it completes is monotone across all three slice counts.

The keep arm beside it, `kodcidp-ms8-q1-k300-s7`, repeats the SCIEX reading on diaPASEF. With the keep
on, the never-scored share is **1.6 %, identical to the decimal**, while the accepted share rises 0.7
points and the far column falls 1.0 point. **The keep reranks and does not retrieve on a second vendor**,
which is the claim the keep body makes from SCIEX alone.

### The same reading on a second dataset

Jobs 63323759 and 63323760 repeated it on a CI-diapasef pair from one binary at one slice, because one
dataset is not a general claim. **The signature repeats:**

| state | depth 100 | depth 300 | change |
|---|---|---|---|
| accepted | 29.7 % | 36.3 % | +6.6 points |
| near the cut | 4.4 % | 5.9 % | +1.5 |
| far from it | 49.2 % | 52.0 % | +2.8 |
| **never scored** | **16.7 %** | **5.9 %** | **-10.8** |

Never scored falls 10.8 points against the 5 predicted, and it is again the only column that falls. The
accepted column takes 6.6 of those points and the scored-but-rejected columns take the other 4.2, which
is the shape a retrieval flag should give. The starting figure behaves too: 16.7 % at one slice and
depth 100 against 4.9 % at eight slices and the default depth, so the column is largest exactly where
the flag pays most.

The same pair carries a figure that belongs to neither flag. At one slice **49.2 % of what DIA-NN
accepts is scored by andes and ranked far from the cut**, which depth moves to 52.0 %. The far quarter
at eight slices is a far half at one, and most of the gap in that configuration is a ranking problem.

### Transferred rows are a disproportionate source of false positives

That correction pointed at a question worth more than the vendor comparison. `xfer` separated the
abandoned rows, but the rows that matter are the ones andes **accepts**. If a transferred row gets
through at 1 % q, is it as likely to be right as a row the run found for itself?

`scripts/xferfdp.sbatch` (job 63252399) split accepted rows by `xfer` and counted entrapment with the
grader's own `_p_target` rule. Join coverage was 100 % on both sets, so the key matches.

| run | rows found in this run | transferred | ratio |
|---|---|---|---|
| SCIEX, `HYE124_TTOF6600_32fix_lgillet_I150211_002` | 0.415 % entrapment (30,840 rows) | **0.766 %** (10,581 rows) | **1.84x** |
| diaPASEF, `Condition_A_Sample_Alpha_01`, depth 300 | 0.431 % entrapment (53,838 rows) | **1.251 %** (4,877 rows) | **2.90x** |

**Each row is one run, named, not a set average.** That labelling is deliberate here because the same
sloppiness bit me further down this page: I reported a single D6 run as if it were the D6 series, and
only caught it when a load split disagreed with itself. Every figure in this section comes from the
run named beside it.

My prediction said higher for transferred rows but modestly, near 1.5 to 2 times. It **held on SCIEX
and understated diaPASEF**, which came in at 2.90x.

**Nothing here is broken, and the headline is not an alarm.** Overall FDP is 0.505 % on SCIEX and
0.499 % on diaPASEF, about half the nominal 1 %, so both arms are well inside their stated error
rate. What the split shows is that the error is **not spread evenly across the two sources**.
Transferred rows are 25.5 % of accepted rows on SCIEX but 38.8 % of its entrapment hits, and 8.3 % of
accepted rows on diaPASEF against 20.8 % of its entrapment hits.

That asymmetry makes a prediction, and the retrieval-depth flag is the thing that tests it. The
fitted weights show the flag lifts the cross-run block from 2-4 % of the rescorer's weight to 12-27 %,
so it makes the search lean harder on exactly the evidence that carries the higher error rate. If the
flag also moves the accepted mix toward transfer, part of its gain is bought at a cost no q value
reports.

`scripts/xferdepth.sbatch` (job 63253327) read the same split on the deeper configuration of the same
CI-diapasef run. **My prediction was wrong, in the direction I had called better news and less
likely.**

| arm | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | overall FDP |
|---|---|---|---|---|---|---|
| flag off, 1 slice | 28,235 | 9,040 | **32.0 %** | 0.427 % | 0.642 % | **0.496 %** |
| depth 300, 4 slices | 58,715 | 4,877 | **8.3 %** | 0.431 % | 1.251 % | **0.499 %** |

The deeper arm accepts **more than twice as many rows while transferring fewer of them**, in absolute
count as well as share: 9,040 transferred rows become 4,877, and the transferred share falls 23.7
points. Overall FDP does not move, 0.496 % against 0.499 %.

**The honest limit, against my own script header.** I called this "a matched pair ... flag off against
depth 300". It is not. The search logs give 100 candidates per spectrum against 300, and the deeper
arm also runs 4 mobility slices against 1. Both settings changed.

> **That caveat was the whole story.** Four arms of the same run were on disk and form a complete 2x2,
> so `scripts/xfergrid.sbatch` (job 63256210) resolved it instead of leaving it. Every depth was read
> from the arm's own search log. **Slicing owns the effect and depth does almost nothing**, which
> refutes the prediction in that script's header too, where I said depth would own most of it.
>
> Transferred share of accepted rows:
>
> | | depth 100 | depth 300 | depth effect |
> |---|---|---|---|
> | 1 slice | 32.0 % | 27.1 % | **-4.9** |
> | 4 slices | 8.5 % | 8.3 % | **-0.2** |
> | slice effect | **-23.5** | **-18.8** | |
>
> At four slices depth adds 7,854 accepted rows and leaves the mix alone, 8.5 % to 8.3 %. At one
> slice the transferred **count rises**, 9,040 to 9,342, so depth never takes rows off transfer; it
> adds rows at the mix the run already had. Slicing halves the count, 9,040 to 4,335 at fixed depth.
> FDP holds across all four arms, 0.487 % to 0.499 %.
>
> So the sentence above, that the deeper arm converts borrowed rows into direct ones, is **withdrawn**.
> The two-variable arm did that, and the variable responsible is the slice count. One thing survives
> and is worth keeping: the entrapment rate inside the transferred group is about twice as high at 4
> slices (1.25-1.27 %) as at 1 slice (0.51-0.64 %), which fits slicing converting the easy transfers
> into direct identifications and leaving a harder, dirtier residue behind.

### The keep does not touch this axis, and the slice curve is not monotone

`scripts/xferkeep.sbatch` (job 63257801) read three matched keep pairs on the same run, all at depth
300, at 1, 4 and 8 slices. Join coverage 100 % on all six arms.

| slices | transferred share, keep off | keep on | change |
|---|---|---|---|
| 1 | 27.1 % | 26.9 % | **-0.2 points** |
| 4 | 8.3 % | 8.7 % | **+0.4 points** |
| 8 | 13.8 % | 14.0 % | **+0.2 points** |

**The keep is flat here**, and that is the useful answer. Its identification gain is not bought from
the rows that carry 1.8 to 2.9 times the entrapment rate; the keep earns its own rows. My prediction
was half right and I will score it honestly: I said a small fall at every slice count, and the
magnitude call held while the **direction was wrong at two of the three**. The result is best read as
no effect rather than as a small rise.

**The 8-slice row also breaks the clean story I published one section earlier.** The transferred share
runs 27.1 % at one slice, 8.3 % at four, and back up to 13.8 % at eight, so "more slices means less
borrowing" is wrong as a general claim. The honest limit is that the eight-slice pair comes from a
different output root and a different day, and the search logs record no commit, so I cannot confirm
it shares a binary with the one- and four-slice arms. What is safe to say is the matched
within-root comparison: at fixed depth, one slice borrows far more than four.

One more thing the table shows, and it belongs to the keep rather than to transfer: the lower
entrapment estimate on this single run rises slightly with the keep at 4 and 8 slices, 0.499 % to
0.534 % and 0.443 % to 0.472 %. That is a different measure from the graded paired FDP the headline
keep numbers use, on one run rather than the set, so it does not overturn the graded reading where the
eight-slice point was clean. It is recorded here because it points the same way as the weaker points
of the keep's dose curve.

### The fair vote is flat too, and D6 reverses the entrapment penalty

`scripts/xfervote.sbatch` (job 63259628) read the fourth and last lever, `vnorm-ms8-v0` against
`vnorm-ms8-v1` on D6 at eight slices, the set where the fair vote gives +2.8 %. D8a could not answer
it, because D8a is one run and the cross-run block holds exactly 0.0 % of the weight there.

The transferred share runs **43.7 % against 43.8 %, a change of +0.1 points**. Flat. **This is the
first of my four predictions on this axis to hold.** The scorecard for the axis: slicing moves it,
and depth, the keep and the fair vote do not.

Two things in that run matter more than the lever.

**The borrowed share is a property of the data, not a constant.** D6 sits at 43.7 % where CI-diapasef
sits at 8 to 14 % and SCIEX at 25.5 %. D6 is the 0.75 to 15 ng load series, so the runs with least
material borrow most, which is what you would expect and had not been measured.

**D6 reverses the entrapment penalty.** Transferred rows there carry **0.464 %** against 0.582 % for
rows found in the run, a ratio of **0.80x**, where SCIEX gave 1.84x and CI-diapasef 2.90x. So the
penalty on transferred rows is **not universal**. On the set that borrows most, the borrowed rows are
the safer ones. That is consistent with the residue reading: where transfer is doing routine work it
is reliable, and where it is a last resort it is not.

> **Two corrections, from testing that last sentence.** `scripts/d6load.sbatch` (job 63268788) split
> D6 by load to test the explanation. It found something about the measurement first.
>
> | load, ng | accepted | transferred share | entrapment found | transferred | ratio |
> |---|---|---|---|---|---|
> | 0.75 | 19,242 | **43.7 %** | 0.582 % | 0.464 % | 0.80x |
> | 1.5 | 19,557 | **33.3 %** | 0.453 % | 0.552 % | **1.22x** |
> | 3.0 | 19,114 | **28.1 %** | 0.618 % | 0.466 % | 0.75x |
> | 15.0 | 22,729 | **13.1 %** | 0.552 % | 0.471 % | 0.85x |
>
> **First: the 43.7 % and the 0.80x above are one run, not the set.** `xfervote` globbed the arm's PIN
> files and read `pins[0]`, which is the 0.75 ng run; its 19,242 accepted and 8,409 transferred rows
> match that row exactly. Across the four loads the borrowed share runs **13.1 % to 43.7 %** and the
> ratio **0.75x to 1.22x**. So "D6 sits at 43.7 %" should read "D6's lightest run sits at 43.7 % and its
> heaviest at 13.1 %", and the reversal is three runs out of four, not the set.
>
> **Second: the load story holds and my explanation does not.** The borrowed share falls monotonically
> with load, 43.7 to 33.3 to 28.1 to 13.1 %, which is the first prediction in that script's header and
> it held cleanly: the runs with least material borrow most. The second prediction failed. If borrowed
> rows were safe because they come from a stronger neighbour, the ratio would shrink or reverse as the
> load rises. It does not move with load at all, 0.80, 1.22, 0.75, 0.85. **Whatever makes these rows
> safe, it is not the strength of the run they were borrowed from.** The sentence above about routine
> work is withdrawn as an explanation; the fact it tried to explain still stands.

Limits on both scripts: one run per set, and the lower entrapment estimate rather than the paired one
the headline numbers use.

### What the far quarter needs next, and why I stopped measuring it

The quarter of DIA-NN sequences that andes scores but leaves beyond q = 0.1 is the largest remaining
gap on a well-sliced diaPASEF run, about 25 % to 29.8 % at eight slices, and it is the largest column
left on SCIEX after both flags at 21.9 %. Read at a matched one slice the two vendors are not alike at
all, 49.2 % on diaPASEF against 24.3 % on SCIEX, so the sizes converge only after slicing. Four flags
have failed to move it and the separating features differ by vendor, peak competition on diaPASEF and
cross-run transfer on SCIEX.

The next question is specific and I cannot answer it from the files on disk. `p2_lone_gap` sums, for
each ion, the evidence that **another row claims that peak more strongly**, but the PIN does not record
**which** row won. That identity decides whether there is a fix at all:

| if the winner is usually | then |
|---|---|
| a decoy, or a target of a different peptide at a worse score | the ranking is wrong and the fix is in the scorer |
| a target that is genuinely better supported | the peaks are honestly ambiguous and no reweighting recovers them |

Answering it needs the search to emit the winning competitor for each lost peak, which is a change to
`pass2.rs` and not a change any of these three branches makes. **I am not measuring a proxy for it.**
This session already spent two scripts, `shareaud` and `shareauc`, on proxies for that same question,
and both were uninformative by construction. The honest state is that the question is well posed, the
instrument does not exist yet, and building it is a separate piece of work.

> **Built.** Branch `exp/dia-peak-winner` (`7d90c52d`), off `origin/main`, pushed to the fork. The
> answer was already inside `share_peaks`, which holds the winning row and the winning score for every
> contested peak and then discards both. Two columns come out of data the function already has:
> `p2_lose_decoy`, the share of a row's lost peaks whose winner is a decoy, and `p2_lose_margin`, the
> mean amount by which the winner outscores this row. Tests: 1202 passed, 0 failed, with two new cases
> covering a target winner six points better and a decoy winner half a point better.
>
> **The caveat decides how any arm from it reads.** Two new columns change the feature vector, so the
> rescorer fits a different model. An arm from this branch is a diagnostic and **no count from it
> belongs in either PR table**.
>
> The prediction is written before the run, in `reports/peak-winner-branch.md`: the far rows lose to
> targets rather than decoys, and `p2_lose_margin` on them is small, under about 2 points, which is the
> ranking-fault case and has a fix. If the margin is large instead, the quarter is honest ambiguity and
> the right move is to stop spending flags on it.
>
> **First result, and it splits.** `reports/pkwin-d8a.md` reads the columns on D8a. The decoy half held
> exactly: the PIN is 49.7 % decoy rows and decoys take half the contested peaks in both groups, so they
> win at the rate their presence predicts. **The margin half failed**: 4.05 points on the far rows
> against the under-2 I predicted, with a 90th percentile of 10.04. The figure I did not predict matters
> more than either, because the margin is the **same in both groups**, 3.917 accepted against 4.053 far.
> Whatever sends a row into the far quarter, it is not the quality of the row that beat it on a peak.
>
> **D8a was also the wrong set, and its own numbers say so.** `p2_lone_gap` leads on CI-diapasef at
> 0.92 sd; on D8a it separates by **0.00**. D8a's far rows are a different population again: every
> leading separator is a pass-1 feature at median 0, and `p1_present` at median 0 says more than half of
> them never appeared in pass 1. Three sets, three populations. The arm is therefore running on
> CI-diapasef, where the separator that raised the question actually separates.
>
> **Warning, corrected by the CI-diapasef arm (`reports/pkwin-cidp.md`).** It does not separate there
> either: `p2_lone_gap` reads **0.00** sd at eight slices and default depth. The 0.92 came from
> `retr-ms4-k300`, four slices at depth 300 and one run, so the sentence above compared across
> configurations. The winner's margin is again the same in both groups (median 3.25 accepted, 3.475
> far) and decoys again win their 0.5 share. **The thread is closed: the peak winner separates the far
> rows on neither diaPASEF set, and the branch yields no method.** At eight slices the far rows on
> CI-diapasef are led by `xfer` at 2.03 sd, the SCIEX picture.

### What the grader's own files said about the keep table

`scripts/keeptable.sbatch` (job 63260859) rebuilt the keep arms from every eval JSON under both roots,
4,740 cells in all, to put a threshold and an FDP beside each of the body's eleven rows. **It took
three wrong guesses to read the file at all**, each recorded in the script header: wrong container and
field names, then the right fields at the wrong path, then one directory out of several. The numbers
sit at `runs/<run>/precursor_paired`. The naming also bites: newer files carry `label`, older ones
leave it null and set `arm` to the data set name, so `tool` is what tells two arms apart there.

The result was worth the trouble. **Only 8 of the body's 22 figures appear in the grader files, and
the other 14 are a different quantity.** They are matched-FDP counts, the count where both arms sit at
the same entrapment proportion, which is interpolated and so appears in no file as a literal. The
CI-exploris pair proves it: the grader has 46,905 at alpha 0.005 and 49,848 at 0.01, and the published
48,305 sits between them; the keep arm's 54,937 sits between 53,581 and 55,754 the same way.

Nothing here is wrong, and no figure changed. Each was checked against a recorded document before.
What was missing is that **a reader comparing rows would assume one measure**, and the table held two.
The body now names the measure in every row: matched FDP for seven rows, alpha 0.005 with its measured
proportion for three, alpha 0.01 for CI-astral. It also says the counts are per run and not totals.

**The depth body came out of the same check clean.** All ten of its figures are matched-FDP, one
measure throughout, and each sits between its own arm's counts at alpha 0.005 and 0.01: `main-ms1`
35,213 to 36,734 around the published 36,547, `retr-ms1-k300` 44,394 to 46,668 around 46,425,
`main-ms8` 18,024 to 20,755 around 18,676, `retr-ms8-k300` 18,779 to 21,545 around 20,628. That body
now states its measure in one line and needed no other change. It is the one I would open first.

**The fair vote's dose curve reproduces exactly**, which is the strongest confirmation of the three.
Straight from the grader at alpha 0.005 on D8a:

| slices | fair vote off | on | change | FDP off to on |
|---|---|---|---|---|
| 4 | 52,921 | 56,785 | **+7.3 %** | 0.00488 to 0.00528, **worse** |
| 8 | 66,681 | 69,152 | **+3.7 %** | 0.00439 to 0.00424, better |
| 14 | 73,204 | 75,366 | **+3.0 %** | 0.00529 to 0.00444, better |

Those are the published figures to the decimal, and the FDP column confirms the caveat published with
them: the four-slice point is an upper bound because its proportion rises, and the eight- and
fourteen-slice points fall. The shape also survives the threshold: at alpha 0.01 the curve reads
+6.6 %, +3.7 % and +2.8 %, so the dose effect is not an artefact of where the cut sits.

It also says where each lever should pay. SCIEX has 25.7 % of headroom in the column the depth flag
acts on, five times what CI-diapasef has left at eight slices, and no depth arm has ever been run on
that vendor. One is running now by accident: the keep-off arm of the SCIEX pair (job 63248805) uses
depth 300, so comparing it with this default-depth baseline gives a first reading, with the usual
caveat that the two come from different binaries.

**That caveat is now being removed rather than written around.** Job 63263214 runs `kodsx-ms1-q0`,
the same SCIEX data at default depth from the same binary as the pair already in flight (slot `kod2`,
`760c3fc602fbb1dcebea42a1f620addb74501944`, checked against the slot's own `COMMIT` file). It differs
from job 63248805 in the retrieval depth and in nothing else, so the fifth vendor gets a single-binary
depth pair instead of a cross-binary hint. Grading 63263253 is chained behind all three arms and
reads the two depths, the keep arm, DIA-NN and OpenDIA together into `sxdepth.json`.

### Both SCIEX results, and the largest single step in this benchmark

All four gradings finished. Everything below is six runs, slot `kod2`, matched paired entrapment FDP.

| change | from | to | gain | FDP |
|---|---|---|---|---|
| retrieval depth 100 to 300, keep off | 44,433 | 50,279 | **+13.2 %** | 0.435 % to 0.517 %, **worse** |
| keep off to on, at depth 300 | 50,279 | 53,548 | **+6.5 %** | 0.517 % to 0.444 %, **better** |
| binary only, same settings | 38,316 | 44,433 | +16.0 % | 0.457 % to 0.435 %, better |

**The depth prediction held and this is the vendor it was made for.** SCIEX had 25.7 % of its
headroom in the never-scored column, five times what CI-diapasef has left, and depth 300 gives +13.2 %
here against +7.5 % on CI-diapasef. The proportion rises with it, so that row is an upper bound.

**The keep is clean on SCIEX and it is the second-best keep result on any set.** +6.5 % with the
proportion falling from 0.517 % to 0.444 %, repeated at the other threshold at +6.9 % with the
proportion falling again. A fifth instrument class, read from mzML rather than vendor files.

**The gap to DIA-NN on this set closes from 47 % to 66 %:**

| arm | precursors for each run | share of DIA-NN | share of OpenDIA |
|---|---|---|---|
| the reference frame recorded before these arms | 38,316 | 47.2 % | 59.1 % |
| same settings, newer binary | 44,433 | 54.7 % | 68.6 % |
| depth 300 | 50,279 | 61.9 % | 77.6 % |
| depth 300 and the keep | **53,548** | **65.9 %** | **82.7 %** |

**The third row of the first table is the one to be careful about.** `andes` and `kodsx-ms1-q0` run
the same settings at the same depth and differ only in the binary, and that alone is +16.0 %. So most
of the move from 47 % to 66 % is not these two flags: it is the fork's newer commit, which carries
other changes. The flags account for the step from 54.7 % to 65.9 %. Quoting the whole 47-to-66 move
as a result of this work would be wrong.
