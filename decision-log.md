# Decision log

## 2026-07-29 — project boundary

Created this as a standalone Git project under
`GeroScout/initiatives/03-longevity-sex-transfer`. Phase 1 was treated as
read-only context and not modified.

## 2026-07-29 — Gate 0 GO with six tissues

The official CC BY Appendix S2 workbook contains male and female samples with
usable metadata for six tissues. The registered ELITE route was geographically
blocked, but the publisher-deposited workbook is sufficient for the defined
analysis. Brain is absent and excluded rather than reconstructed.

## 2026-07-29 — independent implementation

The audited upstream code repository has no declared software license. No code
or figures were copied. The public implementation was written independently
from the article's described model and preprocessing.

## 2026-07-29 — targets locked

`data/lifespan_targets.csv` and female expected roles were fixed from primary
lifespan publications before female predictions were inspected:

- positive female controls: rapamycin, caloric restriction;
- weak/null female effects: 17α-estradiol, canagliflozin, acarbose.

The target table is version-controlled and tested.

## 2026-07-29 — Gate 1 criterion clarified before transfer

An initial male-only diagnostic considered adding intervention-rank correlation
to Gate 1. That was rejected before any female transfer was run because the
paper and brief's reproduced claim is the qualitative treated-versus-control
direction in held-out interventions, not recovery of a five-point rank order.

The final Gate 1 criterion was therefore fixed as:

- at least 80% positive tissue × intervention held-out deltas; and
- every intervention positive in at least four of six tissues.

The result was 29/30 positive, and every intervention met the tissue criterion.
The male intervention-rank Spearman value (`0.0`) remains reported rather than
hidden.

## 2026-07-29 — frozen transfer

After Gate 1 passed, one XGBoost model per tissue was tuned and fitted using
male samples only. Female labels were not used in preprocessing, tuning, model
selection, or fitting. Model binaries remain local and ignored; the public
manifest records deterministic refit parameters, seeds, feature counts, and
feature-order hashes.

## 2026-07-29 — Gate 2 limitation/falsification

The strong specificity claim failed:

- transfer Spearman `rho = 0.205`, exact permutation `p = 0.736`;
- all weak/null female cases were positive in every tissue;
- rapamycin was the weakest aggregate prediction and negative in one tissue;
- control-only sex prediction had median AUC `0.981`;
- treatment detection transferred with median female AUC `0.777`;
- male-label and feature-covariance null tests did not make the observed
  correlation unusual (`p = 0.72` and `0.76`);
- leave-one-intervention Spearman values ranged from `-0.632` to `0.632`.

The result is reported as a limitation/falsification test, not as proof that the
authors' broader biology is wrong and not as validation of a female biomarker.

## 2026-07-29 — publication boundary

Only code, manifests, citations, derived outputs, and project-generated figures
are eligible for publication. Raw workbook data, local model binaries,
unlicensed upstream material, and secrets are excluded. External author review
is requested before any preprint or stronger dissemination decision.

