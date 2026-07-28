# Author note draft

Subject: Independent frozen male-to-female transfer test of the longevity-metabolomics model

Hello Bretton, Professor Fiehn, and Professor Miller,

I performed an independent, clean-room frozen male-to-female transfer test of
the longevity-intervention metabolomics model, using the CC BY supplementary
workbook from Greenfield et al. (2025). I first reproduced the qualitative male
leave-one-intervention-out direction in the six open tissues (29/30
tissue/intervention effects positive), then froze one male-only XGBoost model
per tissue. Female lifespan labels were not used in preprocessing, tuning, or
fitting.

The cross-sex specificity result was negative/limiting rather than validating:
across five interventions, predicted versus published female lifespan effects
had Spearman rho 0.205 (exact permutation p 0.736). All predeclared weak/null
female interventions were predicted positive in all six tissues, while
rapamycin was the weakest aggregate prediction and negative in one tissue.
Control-only sex classification was also very strong (median cross-validated
AUC 0.981), and a simple male trained treatment detector transferred to females
(median AUC 0.777).

I have published the reproducible code, derived outputs, source manifest, and
figure here:

- Repository: https://github.com/kyka776/longevity-sex-transfer
- Release: https://github.com/kyka776/longevity-sex-transfer/releases/tag/v0.1.0
- Methodological-review issue: https://github.com/kyka776/longevity-sex-transfer/issues/1

I would value your methodological review, particularly on the lifespan target
mapping, preprocessing parity with your current pipeline, and whether a
legally shareable brain or registered ELITE matrix could support a direct
sensitivity comparison. I am treating this as a limitation/falsification test,
not as a claim that the broader biological conclusions are disproven.

Best,
Kyka

