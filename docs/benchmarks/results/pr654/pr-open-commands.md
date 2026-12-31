# The two commands, ready to run when the maintainer approves

> **Superseded, 2026-12-31. Do not run either command.** The depth PR is withdrawn, and the keep PR
> is now an unconditional change whose body (`pr-body-keep.md`) is a draft waiting on five arms. A new
> command will be written when that body is complete.

Nothing in this file has been run. Opening a pull request on `bigbio/andes` needs explicit approval,
and that approval has not been given.

Checked on 2026-12-30 05:37 UTC, immediately before writing this file:

| check | result |
|---|---|
| `gh auth status` | logged in as `singjc` |
| `origin/main` | `f196dc33526011386366e641a8c1ffa1458f6ba4`, unchanged since the merge check |
| `fix/dia-retrieval-depth-k` on the fork | `539b5e41`, the sha the depth body quotes |
| `exp/dia-peptide-keep-main` on the fork | `ccb8fcee`, the sha the keep body quotes |
| `git merge-tree` against that main | 0 conflicts for both branches |
| existing PRs from either head | none, so there is no duplicate to collide with |
| formatting, depth branch | 3 of 4 changed Rust files unclean under default `rustfmt` at the tip and the same 3 of 4 at the base, so no drift is added |
| tests, depth branch | `cargo test -p andes --bin andes` at `539b5e41`: **1201 passed, 0 failed**, 2 ignored, in 382 s |
| tests, keep branch | the same command at `ccb8fcee`: **1199 passed, 0 failed**, 2 ignored, in 378 s. The depth branch carries two more because it adds a CLI help case and a params case |
| CI-diapasef seed 7, keep | graded as `cidpkeeps7.json`: +0.5 % at alpha 0.005 with the proportion falling, so the keep body needs no further arm |
| clippy, both branches | `cargo clippy -p andes --bin andes -- -D warnings`: **clean, 0 warnings** on each |
| clippy with `--all-features` | **not run here.** That build needs a .NET shim in `crates/input` and this machine has no `dotnet`, so the feature-gated readers are untested locally and CI must cover them |

## Depth, the one I recommend opening first

```
cd /home/singjc/Documents/github/andes-pr654bench
gh pr create --repo bigbio/andes \
  --base main \
  --head singjc:fix/dia-retrieval-depth-k \
  --title "feat(dia): make the fragment index candidate count a parameter" \
  --body-file docs/benchmarks/results/pr654/pr-body-depth.md
```

The `cd` is part of the command. The body file lives in this bench repository, not in `andes`, and
`gh` reads it from the working directory, so the command fails with a missing file if it is run from
the code checkout.

Its body is checked end to end. Every figure traces to a file in this repository, which
`scripts/figcheck.sh` now tests on demand at 45 of 45, all ten counts use one measure, and the body
states the slice decay with the column evidence behind it, the costs, and the sets where the flag does
nothing or costs a little.

## Keep, which I recommend holding

```
cd /home/singjc/Documents/github/andes-pr654bench
gh pr create --repo bigbio/andes \
  --base main \
  --head singjc:exp/dia-peptide-keep-main \
  --title "feat(dia): keep the best row of each peptidoform before the per-scan cut" \
  --body-file docs/benchmarks/results/pr654/pr-body-keep.md
```

**The hold is lifted.** The CI-diapasef second seed has landed and confirms the weakest row in the
table: +0.5 % (65,914 to 66,237) with the entrapment proportion falling from 0.451 % to 0.435 %, against
+0.6 % at seed 42. The three arms this file first named are also in the table: SCIEX at +6.5 % with the
proportion falling, CI-astral at +1.9 % as an upper bound, and D1 at +1.2 %. The body now carries every
arm it was waiting for.

The body asks the maintainers to choose the default rather than proposing one, and it now has the
evidence for that choice on five instrument classes.

## Note on the title lines

The two titles above are the only text in this plan that no maintainer has seen and no measurement
supports. They are a summary of what each branch does. Change them freely.
