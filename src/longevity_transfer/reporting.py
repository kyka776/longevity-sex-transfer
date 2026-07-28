"""Static scientific figures and bilingual result summary."""

from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR", "/tmp/longevity-sex-transfer-matplotlib"
)
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from .io import INTERVENTIONS, TISSUES


COLORS = {
    "17aE2": "#7A5195",
    "Cana": "#2F4B7C",
    "Aca": "#FFA600",
    "Rapa": "#EF5675",
    "CR": "#00A087",
}


def make_main_figure(
    male_summary: pd.DataFrame,
    female_predictions: pd.DataFrame,
    tissue_summary: pd.DataFrame,
    aggregate: pd.DataFrame,
    metrics: dict[str, object],
    gate2: dict[str, object],
    output_png: str | Path,
    output_pdf: str | Path,
) -> None:
    """Create the predeclared A--E figure without decorative chart chrome."""

    sns.set_theme(style="whitegrid", context="paper")
    fig = plt.figure(figsize=(15, 10), constrained_layout=True)
    grid = fig.add_gridspec(2, 3, width_ratios=(1.05, 1.25, 1.15))
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[0, 2])
    ax_d = fig.add_subplot(grid[1, 0])
    ax_e = fig.add_subplot(grid[1, 1:])

    # A. Frozen design.
    ax_a.axis("off")
    ax_a.text(0.02, 0.96, "A  Frozen transfer design", weight="bold", va="top")
    boxes = [
        (0.04, 0.72, "Male only\n6 tissues"),
        (0.39, 0.72, "Nested tuning\n+ fit"),
        (0.73, 0.72, "Frozen\nXGBoost"),
        (0.39, 0.30, "Female data\nlabels hidden"),
        (0.73, 0.30, "Prediction\nthen compare"),
    ]
    for x, y, text in boxes:
        ax_a.text(
            x,
            y,
            text,
            ha="center",
            va="center",
            fontsize=9,
            bbox={
                "boxstyle": "round,pad=0.45",
                "facecolor": "#F4F7FA",
                "edgecolor": "#5B6770",
            },
        )
    arrows = [
        ((0.16, 0.72), (0.30, 0.72)),
        ((0.51, 0.72), (0.64, 0.72)),
        ((0.51, 0.38), (0.68, 0.38)),
        ((0.79, 0.64), (0.79, 0.44)),
    ]
    for start, end in arrows:
        ax_a.annotate("", xy=end, xytext=start, arrowprops={"arrowstyle": "->"})
    ax_a.text(
        0.03,
        0.05,
        f"Gate 2: {gate2['classification']}\n"
        f"ρ={metrics['spearman_rho']:.2f}; exact p="
        f"{metrics['spearman_exact_permutation_p']:.3f}\n"
        f"Control-sex AUC={gate2['median_control_sex_auc']:.2f}",
        fontsize=9,
        va="bottom",
    )

    # B. Male qualitative reproduction.
    male_matrix = (
        male_summary.pivot(
            index="tissue", columns="intervention", values="predicted_effect"
        )
        .reindex(index=TISSUES, columns=INTERVENTIONS)
    )
    sns.heatmap(
        male_matrix,
        ax=ax_b,
        cmap="vlag",
        center=0,
        annot=True,
        fmt=".1f",
        cbar_kws={"label": "Predicted effect (pp)"},
    )
    ax_b.set_title("B  Male leave-one-intervention-out")
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    ax_b.tick_params(axis="x", rotation=30)

    # C. Female predicted effects with animal×tissue points.
    order = list(INTERVENTIONS)
    plot_data = female_predictions[
        female_predictions["intervention"].isin(order)
    ].copy()
    sns.stripplot(
        data=plot_data,
        x="intervention",
        y="predicted_effect",
        order=order,
        hue="intervention",
        palette=COLORS,
        alpha=0.28,
        size=2.3,
        jitter=0.25,
        legend=False,
        ax=ax_c,
    )
    aggregate_indexed = aggregate.set_index("intervention")
    for index, intervention in enumerate(order):
        row = aggregate_indexed.loc[intervention]
        ax_c.scatter(
            index,
            row["predicted_effect"],
            color=COLORS[intervention],
            edgecolor="black",
            s=70,
            zorder=5,
        )
    ax_c.axhline(0, color="black", linewidth=0.8)
    ax_c.set_title("C  Frozen male model → female")
    ax_c.set_xlabel("")
    ax_c.set_ylabel("Female-control-anchored prediction (pp)")
    ax_c.tick_params(axis="x", rotation=30)
    ax_c.text(
        0.02,
        0.02,
        "small dots: animal×tissue; large dots: median across tissues",
        transform=ax_c.transAxes,
        fontsize=7,
    )

    # D. Five group-level observations; no overclaim from n=5.
    for _, row in aggregate.iterrows():
        ax_d.scatter(
            row["observed_female_effect"],
            row["predicted_effect"],
            color=COLORS[row["intervention"]],
            s=75,
            label=row["intervention"],
        )
        ax_d.annotate(
            row["intervention"],
            (row["observed_female_effect"], row["predicted_effect"]),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=8,
        )
    if aggregate["observed_female_effect"].nunique() > 1:
        coefficient = np.polyfit(
            aggregate["observed_female_effect"],
            aggregate["predicted_effect"],
            1,
        )
        x_line = np.linspace(0, 42, 100)
        ax_d.plot(x_line, np.polyval(coefficient, x_line), color="#666666")
    ax_d.axhline(0, color="black", linewidth=0.8)
    ax_d.set_title("D  Predicted vs observed female effect")
    ax_d.set_xlabel("Observed median lifespan effect (%)")
    ax_d.set_ylabel("Predicted effect (pp)")
    ax_d.text(
        0.03,
        0.96,
        f"Spearman ρ={metrics['spearman_rho']:.2f}\n"
        f"exact p={metrics['spearman_exact_permutation_p']:.3f}; n=5",
        transform=ax_d.transAxes,
        va="top",
        fontsize=8,
    )

    # E. Tissue consistency/falsification cases.
    female_matrix = (
        tissue_summary[tissue_summary["intervention"].isin(order)]
        .pivot(
            index="tissue",
            columns="intervention",
            values="median_predicted_effect",
        )
        .reindex(index=TISSUES, columns=order)
    )
    sns.heatmap(
        female_matrix,
        ax=ax_e,
        cmap="vlag",
        center=0,
        annot=True,
        fmt=".1f",
        cbar_kws={"label": "Predicted effect (pp)"},
    )
    ax_e.set_title("E  Tissue consistency and weak/null falsification cases")
    ax_e.set_xlabel("")
    ax_e.set_ylabel("")
    ax_e.tick_params(axis="x", rotation=0)
    role_lookup = aggregate.set_index("intervention")["expected_role"]
    for index, intervention in enumerate(order):
        role = "positive" if "positive" in role_lookup.loc[intervention] else "weak/null"
        ax_e.text(
            index + 0.5,
            -0.42,
            role,
            ha="center",
            va="bottom",
            fontsize=7,
            clip_on=False,
        )

    fig.suptitle(
        "Male-to-female transfer tests specificity of a longevity-metabolomics model",
        fontsize=15,
        weight="bold",
    )
    output_png = Path(output_png)
    output_pdf = Path(output_pdf)
    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=300, bbox_inches="tight")
    fig.savefig(output_pdf, bbox_inches="tight")
    plt.close(fig)


def _fmt(value: object, digits: int = 3) -> str:
    if isinstance(value, (float, np.floating)):
        return f"{value:.{digits}f}"
    return str(value)


def write_bilingual_summary(
    output_path: str | Path,
    gate1: dict[str, object],
    gate2: dict[str, object],
    metrics: dict[str, object],
    detector_metrics: dict[str, object],
    label_permutation: dict[str, object],
    feature_shuffle: dict[str, object],
    sex_separability: dict[str, object],
    aggregate: pd.DataFrame,
) -> None:
    """Write the manuscript-like abstract required by the brief."""

    rows = "\n".join(
        f"| {row.intervention} | {row.observed_female_effect:g} | "
        f"{row.predicted_effect:.2f} | {int(row.positive_tissues)}/6 | "
        f"{row.expected_role} |"
        for row in aggregate.itertuples()
    )
    conclusion_en = gate2["conclusion_en"]
    conclusion_ru = gate2["conclusion_ru"]
    content = f"""# Results summary

## Русский

**Вывод:** {conclusion_ru}

Мы независимо разобрали официальный CC BY supplementary workbook Greenfield
et al. (2025), воспроизвели качественный male leave-one-intervention-out
baseline на шести доступных тканях и только после Gate 1 заморозили по одной
male-only XGBoost-модели на ткань. Женские lifespan labels не использовались ни
в preprocessing, ни в tuning, ни в fitting. Предсказания были центрированы по
female control внутри ткани после применения замороженной модели.

На уровне пяти вмешательств Spearman ρ = {_fmt(metrics['spearman_rho'])}
(точный permutation p = {_fmt(metrics['spearman_exact_permutation_p'])});
разница median prediction между заранее определёнными positive controls и
weak/null cases = {_fmt(metrics['positive_vs_weak_null_median_separation'])}
процентных пункта. Gate 1: **{'GO' if gate1['passed'] else 'NO-GO'}**.
Gate 2: **{gate2['classification']}**.

Randomized male group-label refits дали two-sided Monte Carlo p =
{_fmt(label_permutation['two_sided_monte_carlo_p'])}; разрушение
within-sample covariance перестановкой признаков дало p =
{_fmt(feature_shuffle['two_sided_monte_carlo_p'])}. Простой male
treated-vs-control detector имел median female AUC =
{_fmt(detector_metrics['median_female_auc'])}; его group-score correlation с
female lifespan составила ρ = {_fmt(detector_metrics['group_spearman_rho'])}.
Даже среди control animals пол хорошо разделялся: median cross-validated AUC =
{_fmt(sex_separability['median_control_sex_auc'])}. Это сильное ограничение
переноса, а не post-hoc объяснение отдельного вмешательства.

## English

**Conclusion:** {conclusion_en}

We independently parsed the official CC BY supplementary workbook from
Greenfield et al. (2025), qualitatively reproduced the male
leave-one-intervention-out baseline in the six available tissues, and only
after Gate 1 froze one male-only XGBoost model per tissue. Female lifespan
labels were not used in preprocessing, tuning, or fitting. Predictions were
anchored to female controls within tissue only after frozen-model application.

Across the five intervention-level estimates, Spearman ρ =
{_fmt(metrics['spearman_rho'])} (exact permutation p =
{_fmt(metrics['spearman_exact_permutation_p'])}). The predeclared positive
female controls minus weak/null cases had a median prediction separation of
{_fmt(metrics['positive_vs_weak_null_median_separation'])} percentage points.
Gate 1: **{'GO' if gate1['passed'] else 'NO-GO'}**. Gate 2:
**{gate2['classification']}**.

Male group-label refits produced a two-sided Monte Carlo p =
{_fmt(label_permutation['two_sided_monte_carlo_p'])}; destroying within-sample
feature covariance produced p =
{_fmt(feature_shuffle['two_sided_monte_carlo_p'])}. A simple male
treated-vs-control detector reached a median female AUC of
{_fmt(detector_metrics['median_female_auc'])}; its group-score correlation with
female lifespan was ρ = {_fmt(detector_metrics['group_spearman_rho'])}.
Sex was readily separable even among control animals (median cross-validated
AUC = {_fmt(sex_separability['median_control_sex_auc'])}), a major transfer
limitation rather than a post-hoc explanation for any single intervention.

## Intervention table

| Intervention | Observed female effect (%) | Frozen-model prediction (pp) | Positive tissues | Preregistered role |
|---|---:|---:|---:|---|
{rows}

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
"""
    Path(output_path).write_text(content, encoding="utf-8")


def write_json(path: str | Path, value: object) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
