# Longevity metabolomics: frozen male-to-female transfer

An independent, leakage-aware test of whether a metabolomics model trained on
male longevity interventions transfers to female mice in proportion to
sex-specific lifespan effects.

## Result

The male baseline passed its qualitative reproduction gate, but the frozen
male-to-female transfer did **not** pass the predeclared specificity gate:

- male leave-one-intervention-out: 29/30 tissue × intervention effects were
  positive, satisfying Gate 1;
- female predicted versus observed lifespan effect: Spearman `rho = 0.205`,
  exact permutation `p = 0.736`, `n = 5` interventions;
- all three predeclared weak/null female interventions had positive predictions
  in all six tissues;
- rapamycin, a positive female control, had the weakest aggregate prediction
  and was negative in one tissue;
- a male trained treatment detector transferred to female samples
  (`median AUC = 0.777`);
- sex itself was readily separable among untreated controls
  (`median cross-validated AUC = 0.981`).

The supported interpretation is therefore a useful
**limitation/falsification result**: on this open six-tissue panel, the model
detects a broadly transferable treatment response but does not validate a
female longevity-specific biomarker.

![Main result](results/figures/main_figure.png)

The bilingual manuscript-style summary is in
[`results/summary.md`](results/summary.md). See
[`feasibility.md`](feasibility.md), [`DATA.md`](DATA.md), and
[`decision-log.md`](decision-log.md) for the gates, source audit, and analysis
decisions.

## Reproduce

Python 3.12 is required. The raw CC BY workbook is downloaded locally and is
never committed.

```bash
python3.12 -m venv .venv
.venv/bin/pip install --upgrade pip
.venv/bin/pip install -e '.[dev]'
.venv/bin/python scripts/fetch_data.py
.venv/bin/python scripts/run_all.py \
  --workbook data/raw/ACEL-24-e14465-s003.xlsx
.venv/bin/pytest
```

The complete reported run uses six nested-tuning candidates, 2,000 bootstrap
resamples, 49 male-label refits, and 99 feature-covariance permutations. It is
CPU intensive. For a fast code-path check:

```bash
.venv/bin/python scripts/run_all.py \
  --workbook data/raw/ACEL-24-e14465-s003.xlsx \
  --grid 100 --bootstrap 20 \
  --label-permutations 1 --feature-permutations 1
```

The fast command is a smoke test only and must not replace the reported
inference. To regenerate the figure and summary from completed tables without
refitting models:

```bash
.venv/bin/python scripts/render_results.py
```

Conda users can use `environment.yml`.

## Analysis contract

1. Parse the official Greenfield et al. supplementary workbook and verify its
   SHA-256.
2. Use the lifespan targets and expected female roles locked in
   `data/lifespan_targets.csv`.
3. Reproduce the male leave-one-intervention-out direction without allowing a
   held-out intervention into inner tuning.
4. Stop at Gate 1 if the male result does not meet the documented qualitative
   threshold.
5. Tune and fit one final model per tissue on male animals only.
6. Apply the frozen models to female samples, then anchor predictions to female
   controls within each tissue.
7. Evaluate predeclared directional cases, exact intervention permutation,
   treatment detection, control-sex separability, randomized labels/features,
   and leave-one-intervention sensitivity.

Female lifespan labels are not used in preprocessing, model selection, or
fitting. The model manifest records feature-order hashes and
`female_labels_seen: false`.

## Repository map

- `src/longevity_transfer/`: parser, gated models, diagnostics, reporting
- `scripts/`: data retrieval, full run, and report-only rendering
- `tests/`: parser, target-lock, and model invariants
- `notebooks/01_results_audit.ipynb`: read-only audit of committed outputs
- `data/source_manifest.json`: source, license, checksum, and tissue list
- `results/reproduction/`: Gate 1 evidence
- `results/transfer/`: frozen transfer and falsification evidence
- `results/figures/`: publication-ready PNG and PDF
- `outreach/author_note_draft.md`: neutral author-contact draft

## Scope and limitations

Only six tissues are available in the open workbook; brain is absent and was
not reconstructed. Lifespan effects come from primary lifespan publications,
not the metabolomics animals themselves. CR and rapamycin are imperfect design
matches. With only five interventions, the correlation is descriptive and one
intervention can materially change it. The analysis tests prediction
specificity; it does not establish causal metabolites.

## Data and licenses

Project code is MIT licensed. The source workbook is CC BY 4.0 and is retrieved
from the official Europe PMC supplementary-file endpoint. It is deliberately
excluded from Git. The upstream authors' repository has no declared software
license, so its code and figures were not copied. See
[`THIRD_PARTY.md`](THIRD_PARTY.md).

## Citation

The biological data source is Greenfield et al., *Aging Cell* (2025),
DOI [`10.1111/acel.14465`](https://doi.org/10.1111/acel.14465). The model study
tested here is Bretton et al. (2026), DOI
[`10.64898/2026.06.24.734388`](https://doi.org/10.64898/2026.06.24.734388).
Machine-readable citation metadata is in [`CITATION.cff`](CITATION.cff).

