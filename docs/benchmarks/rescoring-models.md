# Rescoring models

`--rescore-model` picks the model that scores each PSM before target-decoy competition. The
default, `percolator`, is Percolator's semi-supervised linear SVM; `svm`, `lda`, `gbdt` and `mlp`
come from redeem-learners and share its folds, selection FDR, target-decoy competition and PEP fit.
Data: [`results/rescoring_models.json`](results/rescoring_models.json); commands:
[reproduce.md](reproduce.md#rescoring-models-tested-script).

The default reproduces the build before the engine moved to redeem-scoring byte for byte (the
Percolator result files and the filtered TSV on all four sets). The calibration reading is Astral
against a peptide-level shuffle (first table): `percolator`, `svm`, `gbdt` and `mlp` hold 1%
(0.95-1.06%), and `lda` is conservative (0.78-0.82%) and loses 23% of the PSMs at a true FDP of 1%.
`mlp` keeps the most PSMs at a true FDP of 1% (+2.8% over `percolator`), then `gbdt` (+1.9%) and
`svm` (+0.4%). On UPS1, `mlp` reads 1.99-2.04% against 1.81-2.02% for `percolator`, and it
keeps 1.7% fewer PSMs at a true FDP of 1%. No learner gains enough on every set to replace the
default, so `percolator` stays the default.

The learners use cross-validation folds that keep all spectra whose best match is one peptide in
one fold, as Percolator does. Earlier runs split by spectrum, which let `mlp` learn peptides across
folds: it read 1.07-1.11% on the peptide shuffle and 2.42-2.66% on UPS1. Its defaults are now a
linear SVM margin plus one hidden layer of 16, trained 10 epochs at learning rate 3e-4. `gbdt` starts
from the SVM direction. Neither change touches the default `percolator` path.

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
| percolator | 48356–48516 | 29942–30019 | +0.0% | 0.95%–0.99% | 48578–48689 | 1.4–1.5 | 42.1–42.6 | 289–290 | 5.21–5.24 |
| svm | 48910–49061 | 30268–30321 | +1.1% | 1.02%–1.03% | 48803–48840 | 1.1–1.3 | 42.0–42.6 | 284–285 | 5.23 |
| lda | 33890–34033 | 22894–22969 | -29.8% | 0.78%–0.82% | 37142–37490 | 1.3–1.4 | 41.9–42.6 | 285–286 | 5.23–5.24 |
| gbdt | 49351–49359 | 30362–30394 | +1.9% | 0.95%–0.98% | 49425–49613 | 3.5–3.6 | 43.7–44.5 | 295–298 | 5.22–5.23 |
| mlp | 50079–50207 | 30693–30744 | +3.6% | 1.01%–1.06% | 49797–50159 | 2.7–2.9 | 43.1–43.5 | 291–294 | 5.21–5.23 |

## Astral (HYE, whole-protein shuffle entrapment, T/E 0.900)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 48563–48700 | 30010–30039 | +0.0% | 0.76%–0.82% | 49834–49883 | 1.1–1.6 | 34.1–43.2 | 233–298 | 5.27–5.28 |
| svm | 49144–49209 | 30338–30376 | +1.1% | 0.77%–0.78% | 50228–50414 | 0.9–1.3 | 36.3–42.0 | 236–283 | 5.26–5.27 |
| lda | 34516–34702 | 23202–23290 | -28.9% | 0.70%–0.73% | 38172–38784 | 1.3–1.4 | 40.9–45.9 | 276–310 | 5.25–5.35 |
| gbdt | 49651–49700 | 30526–30564 | +2.1% | 0.86%–0.88% | 50193–50290 | 3.5–3.6 | 44.3–44.8 | 297–301 | 5.26–5.29 |
| mlp | 50447–50556 | 30863–30945 | +3.9% | 0.89%–0.95% | 50715–50905 | 2.7–2.8 | 43.5–43.8 | 293–296 | 5.28–5.29 |

## TMT

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 13796–13845 | 11528–11576 | +0.0% | – | – | 1.4 | 13.0–14.5 | 80–81 | 1.61–1.72 |
| svm | 13847–13874 | 11573–11595 | +0.4% | – | – | 1.1–1.2 | 12.8–13.1 | 75 | 1.86–2.00 |
| lda | 11720–11870 | 10004–10136 | -14.5% | – | – | 1.5 | 13.4–13.5 | 76 | 1.62–1.79 |
| gbdt | 13934–13965 | 11650–11668 | +1.0% | – | – | 3.9 | 15.7–15.9 | 92 | 1.92–2.19 |
| mlp | 13845–13876 | 11560–11567 | +0.3% | – | – | 2.9 | 14.6–14.9 | 86 | 2.01–2.16 |

## UPS1 (yeast, natural E. coli entrapment, T/E 2.451)

| model | PSMs at 1% | peptides at 1% | vs percolator | entrapment FDP at 1% | PSMs at 1% entrapment FDP | rescoring s | wall s | CPU s | RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| percolator | 16385–16584 | 4378–4465 | +0.0% | 1.81%–2.02% | 14714–14791 | 1.5–1.6 | 9.8–10.8 | 58–59 | 1.21–1.47 |
| svm | 16670–16738 | 4466–4489 | +1.2% | 1.86%–1.92% | 14993–15091 | 1.3 | 9.6–10.3 | 53 | 1.74–1.83 |
| lda | 13367–13411 | 3745–3750 | -18.9% | 2.09%–2.19% | 10927–11238 | 1.6–1.7 | 10.0–10.3 | 54 | 1.23–1.37 |
| gbdt | 16656–16745 | 4469–4499 | +1.2% | 1.82%–1.94% | 14755–14940 | 4.1 | 12.4–13.2 | 70 | 1.88–1.98 |
| mlp | 16666–16819 | 4458–4493 | +1.4% | 1.99%–2.04% | 14382–14597 | 3.2 | 11.7–11.8 | 65–66 | 1.70–1.86 |
