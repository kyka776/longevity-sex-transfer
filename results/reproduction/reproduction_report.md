# Male baseline reproduction report

## Outcome

Gate 1: **GO**

The clean-room nested leave-one-intervention-out implementation produced a
positive held-out treatment-minus-control prediction in 29 of 30
tissue/intervention combinations. Every intervention was positive in at least
five of six tissues:

| Intervention | Positive tissues |
|---|---:|
| 17α-estradiol | 6/6 |
| Acarbose | 5/6 |
| Caloric restriction | 6/6 |
| Canagliflozin | 6/6 |
| Rapamycin | 6/6 |

This meets the gate fixed before female transfer: ≥80% positive combinations
and each intervention positive in ≥4/6 tissues.

## What was reproduced

The qualitative result is that a model trained without one intervention still
assigns that intervention a higher predicted effect than out-of-fold male
controls across most tissues. The held-out intervention is excluded from both
the outer training set and the inner tree-count tuning.

The five-point rank correlation of median predictions with male targets is
`0.0`; it is reported as a discrepancy/limitation and was not made a Gate 1
criterion after seeing female results. The reproduction supports the
treated-versus-control direction, not exact intervention ordering.

## Reproduction boundary

This is an independent implementation over the publisher-deposited six-tissue
workbook, not execution of unlicensed upstream code. The open workbook lacks
brain, so the published seven-tissue analysis cannot be reproduced literally.
Exact numbers are in `male_reproduction.csv`, and every inner-CV candidate is
in `nested_tuning.csv`.

