# Frozen male-to-female transfer report

## Outcome

Gate 2: **LIMITATION_OR_FALSIFICATION**

| Intervention | Observed female lifespan effect (%) | Frozen-model prediction (pp) | Positive tissues | Locked role |
|---|---:|---:|---:|---|
| 17α-estradiol | 1 | 5.23 | 6/6 | weak/null |
| Canagliflozin | 1 | 7.51 | 6/6 | weak/null |
| Acarbose | 5 | 5.71 | 6/6 | weak/null |
| Rapamycin | 21 | 2.87 | 5/6 | positive |
| Caloric restriction | 40 | 11.88 | 6/6 | positive |

Across the five interventions, Spearman `rho = 0.205` and the exact
intervention-label permutation `p = 0.736`. Positive controls exceed weak/null
cases by 1.67 prediction percentage points at the median, but the directional
falsification is decisive: every weak/null intervention is positive in every
tissue, while rapamycin is the weakest aggregate prediction and negative in
one tissue.

## Required alternative explanations

- Male trained treatment detector: median female treated/control AUC `0.777`;
  intervention-level score versus female lifespan `rho = -0.667`.
- Control-only sex classifier: median cross-validated AUC `0.981`, range
  `0.908–1.000`.
- Random male group-label refits: two-sided Monte Carlo `p = 0.72`,
  49 permutations.
- Shuffled features destroying within-animal covariance: two-sided Monte Carlo
  `p = 0.76`, 99 permutations.
- Leave-one-intervention transfer correlations range from `-0.632` to `0.632`.
- Positive controls beat weak/null cases in four of six tissues, but this does
  not rescue the all-weak/null-positive failure.

## Interpretation

The data support transferable metabolic responses to intervention and strong
baseline sex structure. They do not show that the frozen male score tracks the
sex-specific longevity ordering in females. This is a specificity limitation,
not evidence that an individual drug lacks benefit and not causal evidence
about metabolites.

