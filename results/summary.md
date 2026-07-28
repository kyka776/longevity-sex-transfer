# Results summary

## Русский

**Вывод:** Не все заранее заданные условия сильного specificity claim выполнены; результат следует трактовать как limitation/falsification, а не как валидацию female longevity biomarker.

Мы независимо разобрали официальный CC BY supplementary workbook Greenfield
et al. (2025), воспроизвели качественный male leave-one-intervention-out
baseline на шести доступных тканях и только после Gate 1 заморозили по одной
male-only XGBoost-модели на ткань. Женские lifespan labels не использовались ни
в preprocessing, ни в tuning, ни в fitting. Предсказания были центрированы по
female control внутри ткани после применения замороженной модели.

На уровне пяти вмешательств Spearman ρ = 0.205
(точный permutation p = 0.736);
разница median prediction между заранее определёнными positive controls и
weak/null cases = 1.666
процентных пункта. Gate 1: **GO**.
Gate 2: **LIMITATION_OR_FALSIFICATION**.

Randomized male group-label refits дали two-sided Monte Carlo p =
0.720; разрушение
within-sample covariance перестановкой признаков дало p =
0.760. Простой male
treated-vs-control detector имел median female AUC =
0.777; его group-score correlation с
female lifespan составила ρ = -0.667.
Даже среди control animals пол хорошо разделялся: median cross-validated AUC =
0.981. Это сильное ограничение
переноса, а не post-hoc объяснение отдельного вмешательства.

## English

**Conclusion:** The preregistered conditions for a strong specificity claim were not all met; the result is a limitation/falsification test, not validation of a female longevity biomarker.

We independently parsed the official CC BY supplementary workbook from
Greenfield et al. (2025), qualitatively reproduced the male
leave-one-intervention-out baseline in the six available tissues, and only
after Gate 1 froze one male-only XGBoost model per tissue. Female lifespan
labels were not used in preprocessing, tuning, or fitting. Predictions were
anchored to female controls within tissue only after frozen-model application.

Across the five intervention-level estimates, Spearman ρ =
0.205 (exact permutation p =
0.736). The predeclared positive
female controls minus weak/null cases had a median prediction separation of
1.666 percentage points.
Gate 1: **GO**. Gate 2:
**LIMITATION_OR_FALSIFICATION**.

Male group-label refits produced a two-sided Monte Carlo p =
0.720; destroying within-sample
feature covariance produced p =
0.760. A simple male
treated-vs-control detector reached a median female AUC of
0.777; its group-score correlation with
female lifespan was ρ = -0.667.
Sex was readily separable even among control animals (median cross-validated
AUC = 0.981), a major transfer
limitation rather than a post-hoc explanation for any single intervention.

## Intervention table

| Intervention | Observed female effect (%) | Frozen-model prediction (pp) | Positive tissues | Preregistered role |
|---|---:|---:|---:|---|
| 17aE2 | 1 | 5.23 | 6/6 | weak/null female effect |
| Aca | 5 | 5.71 | 6/6 | weak/null female effect |
| CR | 40 | 11.88 | 6/6 | positive female control |
| Cana | 1 | 7.51 | 6/6 | weak/null female effect |
| Rapa | 21 | 2.87 | 5/6 | positive female control |

## Interpretation limits

- There are only five interventions, so correlation is descriptive and is
  accompanied by exact permutation testing and directional falsification cases.
- The open workbook contains six tissues; brain is not present and was not
  reconstructed.
- Lifespan targets come from separate cohorts and, for CR and rapamycin, are
  imperfect design matches. Sensitivity to target choice remains important.
- Male and female samples share the same workbook and assay families, but
  baseline sex differences and injection order can still confound transfer.
- This is computational evidence about model specificity, not evidence that
  any metabolite causes longevity.
