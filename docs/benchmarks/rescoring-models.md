# Rescoring models

`--rescore-model` picks the model that scores each PSM before target-decoy competition. The
default, `percolator`, is Percolator's semi-supervised linear SVM; `svm`, `lda`, `gbdt` and `mlp`
come from redeem-learners and share its folds, selection FDR, target-decoy competition and PEP fit.
Data: [`results/rescoring_models.json`](results/rescoring_models.json); commands:
[reproduce.md](reproduce.md#rescoring-models-tested-script).

The default reproduces the build before the engine moved to redeem-scoring byte for byte (the
Percolator result files and the filtered TSV on all four sets). The calibration reading is Astral
against a peptide-level shuffle (first table): `percolator` and `svm` hold 1% (0.95-1.03%), `lda`
and `gbdt` are conservative (0.77-0.84%) and lose 12-23% of the PSMs at a true FDP of 1%, and `mlp`
runs slightly over (1.07-1.11%) while keeping the most PSMs at a true FDP of 1% (+2.7%). `svm` gains
0.5-1.7% at a matched FDP on every set. No learner gains enough to replace the default, so
`percolator` stays the default. `gbdt` now starts from the SVM direction by default. The table
below records earlier benchmark runs measured with the LDA start, so those gbdt numbers should not
be read as measurements of the current default. Its yield also varies most with the seed.

Ranges over seeds 42, 1 and 2; PSMs and peptides at q <= 0.01 of the Percolator result; one Codon
node (AMD EPYC 9555, 8 cores, RHEL 9.8), `--threads 8`. Wall, CPU and RSS are the whole andes run;
the rescoring column is the main rescoring pass. Entrapment hits follow `entrap_common.py` (every
protein `ENTRAP_`, I/L-folded peptide in no sample protein), as in [identification.md](identification.md).
The other two entrapment readings are context only. Astral against `hye_entrap.fasta` is a
whole-protein shuffle, which reads the FDP low ([methods.md](methods.md)). UPS1 against natural
*E. coli* entrapment reads 1.8-2.7%, as andes did before (1.95-2.07% in identification.md, where
host proteins may really be in the sample). Only their differences between models count.

## Astral (HYE, peptide-level shuffle entrapment, T/E 1.057)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 48356–48516 | 29942–30019 | +0.0% | 0.95%–0.99% | 48578–48689 | 1.1–1.3 | 35.6–35.8 | 237–240 | 5.20–5.25 |
| svm | 48809–49002 | 30195–30275 | +1.0% | 0.99%–1.03% | 48736–49036 | 0.9–1.0 | 34.6–36.9 | 232–239 | 5.23–5.24 |
| lda | 34136–34508 | 23032–23227 | -29.0% | 0.80%–0.82% | 37501–37760 | 1.1–1.1 | 35.3–36.0 | 235–236 | 5.22–5.23 |
| gbdt | 36441–44246 | 24208–28104 | -16.9% | 0.77%–0.84% | 39461–45630 | 2.8–2.9 | 37.0–38.2 | 245–246 | 5.22–5.24 |
| mlp | 50348–50450 | 30800–30867 | +4.1% | 1.07%–1.11% | 49703–50110 | 2.0–2.1 | 36.2–36.4 | 242 | 5.22–5.23 |

## Astral (HYE, whole-protein shuffle entrapment, T/E 0.900)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 48563–48700 | 30010–30039 | +0.0% | 0.76%–0.82% | 49834–49883 | 1.7–1.8 | 39.4–40.2 | 250–255 | 5.26–5.27 |
| svm | 49141–49236 | 30329–30379 | +1.1% | 0.76%–0.78% | 50239–50367 | 1.1–1.2 | 38.5–39.1 | 242–251 | 5.25–5.29 |
| lda | 34057–34479 | 22944–23170 | -29.6% | 0.69%–0.72% | 38212–38607 | 1.2–1.2 | 38.1–40.7 | 244–252 | 5.26–5.27 |
| gbdt | 46139–46381 | 28989–29133 | -5.0% | 0.76%–0.79% | 47832–47948 | 3.4–5.3 | 41.4–43.1 | 257–262 | 5.27–5.28 |
| mlp | 50166–50626 | 30686–30993 | +3.7% | 0.98%–1.04% | 50215–50522 | 2.7–4.5 | 40.7–44.9 | 256–258 | 5.29–5.33 |

## TMT

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 13796–13845 | 11528–11576 | +0.0% | – | – | 1.6–3.3 | 15.2–17.6 | 85–86 | 1.64–1.66 |
| svm | 13858–13882 | 11580–11603 | +0.4% | – | – | 1.3–1.4 | 14.8–15.5 | 80 | 1.91–2.07 |
| lda | 11781–11889 | 10056–10144 | -14.3% | – | – | 1.7–2.0 | 15.0–16.7 | 81–82 | 1.58–1.62 |
| gbdt | 11777–11902 | 10054–10158 | -14.4% | – | – | 4.2–4.7 | 18.5–19.7 | 92–95 | 1.63–1.79 |
| mlp | 13937–14030 | 11578–11658 | +1.2% | – | – | 3.8–3.9 | 17.1–17.4 | 92 | 1.59–1.68 |

## UPS1 (yeast, natural E. coli entrapment, T/E 2.451)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 16385–16584 | 4378–4465 | +0.0% | 1.81%–2.02% | 14714–14791 | – | 12.1–13.5 | 64–65 | 1.18–1.45 |
| svm | 16585–16729 | 4435–4480 | +0.9% | 1.83%–1.98% | 14935–15037 | – | 11.4–12.2 | 57–58 | 1.60–1.92 |
| lda | 13398–13439 | 3759–3762 | -18.7% | 2.03%–2.11% | 11169–11178 | – | 11.6–12.1 | 59 | 1.27–1.35 |
| gbdt | 13399–13429 | 3759–3764 | -18.7% | 2.06%–2.14% | 11163–11175 | – | 14.5–16.5 | 72–73 | 1.47–1.61 |
| mlp | 17288–17483 | 4595–4652 | +5.2% | 2.42%–2.66% | 13469–14309 | – | 14.1–15.6 | 69–75 | 1.33–1.44 |
