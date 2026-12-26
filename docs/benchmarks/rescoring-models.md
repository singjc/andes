# Rescoring models

`--rescore-model` picks the model that scores each PSM before target-decoy competition. The
default, `percolator`, is Percolator's semi-supervised linear SVM; `svm`, `lda`, `gbdt` and `mlp`
come from redeem-learners and share its folds, selection FDR, target-decoy competition and PEP fit.
Data: [`results/rescoring_models.json`](results/rescoring_models.json); commands:
[reproduce.md](reproduce.md#rescoring-models-tested-script).

The default reproduces the build before the engine moved to redeem-scoring byte for byte (the
Percolator result files and the filtered TSV on all three sets). No learner beats it at a matched
entrapment FDP by more than 1.5%, and every learner's nominal 1% list has a higher entrapment FDP
than Percolator's (1.06-1.36% against 0.97-1.05% on Astral), so `percolator` stays the default.
`lda` loses 14-30% of the PSMs; `gbdt` starts from the LDA direction and keeps most of that loss.

Ranges over seeds 42, 1 and 2; PSMs and peptides at q <= 0.01 of the Percolator result; one Codon
node (AMD EPYC 9555, 8 cores, RHEL 9.8), `--threads 8`. Wall, CPU and RSS are the whole andes run;
the rescoring column is the main rescoring pass. UPS1's entrapment FDP is about 3% for every model,
as it was with Percolator 3.7.1 on this database, so only its differences between models count.
## Astral (HYE, entrapment)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 48563–48700 | 30010–30039 | +0.0% | 0.97%–1.05% | 48523–48830 | 1.7–1.8 | 39.4–40.2 | 250–255 | 5.26–5.27 |
| svm | 49141–49236 | 30329–30379 | +1.1% | 1.06%–1.08% | 48764–48881 | 1.1–1.2 | 38.5–39.1 | 242–251 | 5.25–5.29 |
| lda | 34057–34479 | 22944–23170 | -29.6% | 1.33%–1.36% | 29085–29518 | 1.2–1.2 | 38.1–40.7 | 244–252 | 5.26–5.27 |
| gbdt | 46139–46381 | 28989–29133 | -5.0% | 1.28%–1.31% | 42944–43131 | 3.4–5.3 | 41.4–43.1 | 257–262 | 5.27–5.28 |
| mlp | 50166–50626 | 30686–30993 | +3.7% | 1.25%–1.32% | 49321–49473 | 2.7–4.5 | 40.7–44.9 | 256–258 | 5.29–5.33 |

## TMT

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 13796–13845 | 11528–11576 | +0.0% | – | – | 1.6–3.3 | 15.2–17.6 | 85–86 | 1.64–1.66 |
| svm | 13858–13882 | 11580–11603 | +0.4% | – | – | 1.3–1.4 | 14.8–15.5 | 80 | 1.91–2.07 |
| lda | 11781–11889 | 10056–10144 | -14.3% | – | – | 1.7–2.0 | 15.0–16.7 | 81–82 | 1.58–1.62 |
| gbdt | 11777–11902 | 10054–10158 | -14.4% | – | – | 4.2–4.7 | 18.5–19.7 | 92–95 | 1.63–1.79 |
| mlp | 13937–14030 | 11578–11658 | +1.2% | – | – | 3.8–3.9 | 17.1–17.4 | 92 | 1.59–1.68 |

## UPS1 (yeast, entrapment)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 16385–16584 | 4378–4465 | +0.0% | 2.97%–3.22% | 9141–10231 | – | 12.1–13.5 | 64–65 | 1.18–1.45 |
| svm | 16585–16729 | 4435–4480 | +0.9% | 3.05%–3.23% | 8778–9193 | – | 11.4–12.2 | 57–58 | 1.60–1.92 |
| lda | 13398–13439 | 3759–3762 | -18.7% | 3.26%–3.33% | 8804–9223 | – | 11.6–12.1 | 59 | 1.27–1.35 |
| gbdt | 13399–13429 | 3759–3764 | -18.7% | 3.28%–3.34% | 8819–9188 | – | 14.5–16.5 | 72–73 | 1.47–1.61 |
| mlp | 17288–17483 | 4595–4652 | +5.2% | 3.72%–3.98% | 3900–8759 | – | 14.1–15.6 | 69–75 | 1.33–1.44 |
