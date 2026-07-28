# Model card

## Intended use

Test whether a male-trained, tissue-specific longevity-intervention regressor
transfers to female metabolomics in the direction and relative magnitude of
published female lifespan effects.

This model is for retrospective scientific falsification. It is not intended
for clinical, veterinary, individual-animal, causal, or intervention-selection
use.

## Training and evaluation

- Model: XGBoost regressor, one per tissue
- Inputs: log2-transformed MSI≤3 metabolite intensities
- Training: male animals only
- Targets: published male median-lifespan percentage effects assigned at the
  intervention-group level
- Tuning: 10-fold inner CV over 100, 200, 300, 500, 750, and 1,000 trees
- Seed: `20260729`
- Transfer: frozen model applied to female animals; predictions anchored to
  female control only after model application
- Unit: animal sample

## Frozen model selections

| Tissue | Features | Trees |
|---|---:|---:|
| Gonadal | 608 | 750 |
| Inguinal | 762 | 100 |
| Kidney | 946 | 500 |
| Liver | 577 | 500 |
| Muscle | 1,048 | 200 |
| Plasma | 1,038 | 200 |

Feature-order hashes and control references are in
`results/transfer/frozen_model_manifest.json`. Binary models are intentionally
not committed; deterministic refitting is supported.

## Performance and failure mode

Gate 1 passed qualitatively (29/30 held-out male tissue/intervention deltas were
positive). The frozen female transfer failed the specificity gate:
`rho = 0.205`, exact `p = 0.736`, with all weak/null interventions predicted
positive in all tissues. Strong control-sex separability and transferable
treatment detection show that domain/sex structure and treatment exposure can
explain much of the signal.

## Limitations

There are five intervention-level targets, targets come from external cohorts,
and only six tissues are open. Samples from the same intervention share a
target, so apparent animal-level prediction volume does not increase the
lifespan outcome sample size. This model must not be represented as a validated
female longevity biomarker.

