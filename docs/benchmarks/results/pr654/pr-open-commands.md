# The two commands, ready to run when the maintainer approves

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

## Depth, the one I recommend opening first

```
gh pr create --repo bigbio/andes \
  --base main \
  --head singjc:fix/dia-retrieval-depth-k \
  --title "feat(dia): make the fragment index candidate count a parameter" \
  --body-file docs/benchmarks/results/pr654/pr-body-depth.md
```

Its body is checked end to end. Every figure traces to a grader file, all ten counts use one measure,
and the body states the slice decay, the costs and the sets where the flag does nothing or costs a
little.

## Keep, which I recommend holding

```
gh pr create --repo bigbio/andes \
  --base main \
  --head singjc:exp/dia-peptide-keep-main \
  --title "feat(dia): keep the best row of each peptidoform before the per-scan cut" \
  --body-file docs/benchmarks/results/pr654/pr-body-keep.md
```

Hold this one until the arms in flight land. Three of them change its table: the SCIEX pair, the
CI-astral second seed and the D1 second seed. The body also asks the maintainers to choose the default
rather than proposing one, so it should carry the full evidence when it arrives.

## Note on the title lines

The two titles above are the only text in this plan that no maintainer has seen and no measurement
supports. They are a summary of what each branch does. Change them freely.
