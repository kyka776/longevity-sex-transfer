"""Command-line orchestration for the complete gated analysis."""

from __future__ import annotations

import argparse
import json
import platform
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from . import __version__
from .io import (
    INTERVENTIONS,
    TISSUES,
    data_quality_table,
    file_sha256,
    load_workbook_tissues,
)
from .model import (
    N_ESTIMATORS_GRID,
    SEED,
    apply_frozen_models,
    baseline_sex_separability,
    evaluate_gate1,
    fit_frozen_models,
    fit_treatment_detectors,
    leave_one_intervention_sensitivity,
    load_targets,
    permuted_training_label_test,
    reproduce_male_baseline,
    shuffled_feature_test,
    summarise_transfer,
)
from .reporting import make_main_figure, write_bilingual_summary, write_json


def _save_csv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, float_format="%.10g")


def _feature_digest(columns: tuple[str, ...]) -> str:
    return sha256("\n".join(columns).encode("utf-8")).hexdigest()


def _python_versions() -> dict[str, str]:
    import matplotlib
    import openpyxl
    import scipy
    import sklearn
    import xgboost

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "scikit_learn": sklearn.__version__,
        "xgboost": xgboost.__version__,
        "matplotlib": matplotlib.__version__,
        "openpyxl": openpyxl.__version__,
    }


def run(args: argparse.Namespace) -> int:
    root = Path(args.project_root).resolve()
    workbook_path = Path(args.workbook).resolve()
    targets_path = Path(args.targets).resolve()
    reproduction_dir = root / "results" / "reproduction"
    transfer_dir = root / "results" / "transfer"
    figures_dir = root / "results" / "figures"

    grid = tuple(int(value) for value in args.grid.split(","))
    if not grid:
        raise ValueError("Empty n_estimators grid")

    tissues = load_workbook_tissues(workbook_path)
    targets = load_targets(targets_path)
    quality = data_quality_table(tissues)
    _save_csv(quality, reproduction_dir / "data_quality.csv")
    sample_counts = pd.concat(
        [
            data.samples.groupby(["tissue", "sex", "intervention"], as_index=False)
            .size()
            .rename(columns={"size": "n"})
            for data in tissues.values()
        ],
        ignore_index=True,
    )
    _save_csv(sample_counts, reproduction_dir / "sample_counts.csv")
    source_manifest = {
        "source": "Greenfield et al. 2025 Appendix S2",
        "doi": "10.1111/acel.14465",
        "download_api": (
            "https://www.ebi.ac.uk/europepmc/webservices/rest/"
            "PMC12073903/supplementaryFiles?includeInlineImage=false"
        ),
        "workbook_filename": workbook_path.name,
        "sha256": file_sha256(workbook_path),
        "license": "CC BY 4.0",
        "raw_data_committed": False,
        "tissues": list(TISSUES),
        "brain_available": False,
        "parser_version": __version__,
    }
    write_json(root / "data" / "source_manifest.json", source_manifest)

    male_predictions, male_summary, male_tuning = reproduce_male_baseline(
        tissues, targets, grid=grid
    )
    _save_csv(male_predictions, reproduction_dir / "male_predictions.csv")
    _save_csv(male_summary, reproduction_dir / "male_reproduction.csv")
    _save_csv(male_tuning, reproduction_dir / "nested_tuning.csv")
    gate1 = evaluate_gate1(male_summary)
    write_json(reproduction_dir / "gate1.json", gate1)

    if not gate1["passed"] and not args.force_after_gate1:
        write_json(
            root / "results" / "run_manifest.json",
            {
                "status": "stopped_at_gate1",
                "seed": SEED,
                "grid": list(grid),
                "versions": _python_versions(),
                "source_sha256": source_manifest["sha256"],
            },
        )
        print("Gate 1 NO-GO: transfer was not run.", file=sys.stderr)
        return 2

    frozen, frozen_tuning = fit_frozen_models(
        tissues, targets, root / "results" / "models", grid=grid
    )
    _save_csv(frozen_tuning, transfer_dir / "frozen_model_tuning.csv")
    model_manifest = {
        tissue: {
            "fit_sex": "male only",
            "female_labels_seen": False,
            "n_estimators": item.n_estimators,
            "n_features": len(item.features),
            "feature_order_sha256": _feature_digest(item.features),
            "control_reference": item.control_reference,
            "seed": SEED,
            "model_binary_committed": False,
        }
        for tissue, item in sorted(frozen.items())
    }
    write_json(transfer_dir / "frozen_model_manifest.json", model_manifest)

    female_predictions = apply_frozen_models(tissues, frozen, targets)
    _save_csv(female_predictions, transfer_dir / "female_predictions.csv")
    tissue_summary, aggregate, metrics = summarise_transfer(
        female_predictions, targets, n_bootstrap=args.bootstrap
    )
    _save_csv(tissue_summary, transfer_dir / "tissue_summary.csv")
    _save_csv(aggregate, transfer_dir / "intervention_summary.csv")
    _save_csv(
        leave_one_intervention_sensitivity(aggregate),
        transfer_dir / "leave_one_intervention_sensitivity.csv",
    )

    detector_predictions, detector_tissue_metrics = fit_treatment_detectors(tissues)
    _save_csv(
        detector_predictions, transfer_dir / "treatment_detector_predictions.csv"
    )
    _save_csv(
        detector_tissue_metrics, transfer_dir / "treatment_detector_metrics.csv"
    )
    detector_groups = (
        detector_predictions.groupby(["tissue", "intervention"], as_index=False)
        .agg(treatment_probability=("treatment_probability", "median"))
    )
    _save_csv(detector_groups, transfer_dir / "treatment_detector_groups.csv")
    detector_aggregate = (
        detector_groups[detector_groups["intervention"].isin(INTERVENTIONS)]
        .groupby("intervention", as_index=False)
        .agg(treatment_probability=("treatment_probability", "median"))
        .merge(
            aggregate[["intervention", "observed_female_effect"]],
            on="intervention",
        )
    )
    detector_rho = float(
        spearmanr(
            detector_aggregate["treatment_probability"],
            detector_aggregate["observed_female_effect"],
        ).statistic
    )
    detector_metrics = {
        "median_female_auc": float(
            detector_tissue_metrics["female_treated_vs_control_auc"].median()
        ),
        "min_female_auc": float(
            detector_tissue_metrics["female_treated_vs_control_auc"].min()
        ),
        "group_spearman_rho": detector_rho,
    }
    write_json(transfer_dir / "treatment_detector_summary.json", detector_metrics)

    sex_separability = baseline_sex_separability(tissues)
    _save_csv(sex_separability, transfer_dir / "control_sex_separability.csv")
    sex_separability_metrics = {
        "median_control_sex_auc": float(
            sex_separability["control_sex_auc"].median()
        ),
        "min_control_sex_auc": float(sex_separability["control_sex_auc"].min()),
        "max_control_sex_auc": float(sex_separability["control_sex_auc"].max()),
    }
    write_json(
        transfer_dir / "control_sex_separability_summary.json",
        sex_separability_metrics,
    )

    label_null, label_permutation = permuted_training_label_test(
        tissues,
        frozen,
        targets,
        observed_rho=float(metrics["spearman_rho"]),
        n_permutations=args.label_permutations,
    )
    _save_csv(label_null, transfer_dir / "permuted_training_labels.csv")
    write_json(
        transfer_dir / "permuted_training_labels_summary.json", label_permutation
    )
    feature_null, feature_shuffle = shuffled_feature_test(
        tissues,
        frozen,
        targets,
        observed_rho=float(metrics["spearman_rho"]),
        n_permutations=args.feature_permutations,
    )
    _save_csv(feature_null, transfer_dir / "shuffled_features.csv")
    write_json(transfer_dir / "shuffled_features_summary.json", feature_shuffle)

    role_map = targets.set_index("intervention")["expected_role"]
    positive_tissue_count = 0
    for _, tissue_group in tissue_summary[
        tissue_summary["intervention"].isin(INTERVENTIONS)
    ].groupby("tissue"):
        positive = tissue_group["intervention"].map(role_map).eq(
            "positive female control"
        )
        separation = (
            tissue_group.loc[positive, "median_predicted_effect"].median()
            - tissue_group.loc[~positive, "median_predicted_effect"].median()
        )
        positive_tissue_count += int(separation > 0)

    strong = bool(
        metrics["spearman_rho"] >= 0.6
        and metrics["spearman_exact_permutation_p"] <= 0.10
        and metrics["positive_vs_weak_null_median_separation"] > 0
        and positive_tissue_count >= 4
        and not metrics["all_weak_null_positive"]
        and metrics["spearman_rho"] > detector_rho
    )
    if strong:
        classification = "SUPPORTED_WITH_LIMITS"
        conclusion_en = (
            "The frozen male model distinguishes the predeclared female "
            "positive controls from weak/null interventions better than a "
            "generic treatment detector, supporting partial longevity specificity."
        )
        conclusion_ru = (
            "Замороженная male-модель отличает заранее заданные female positive "
            "controls от weak/null interventions лучше простого детектора лечения; "
            "это ограниченно поддерживает longevity-specific signal."
        )
    else:
        classification = "LIMITATION_OR_FALSIFICATION"
        conclusion_en = (
            "The preregistered conditions for a strong specificity claim were "
            "not all met; the result is a limitation/falsification test, not "
            "validation of a female longevity biomarker."
        )
        conclusion_ru = (
            "Не все заранее заданные условия сильного specificity claim выполнены; "
            "результат следует трактовать как limitation/falsification, а не как "
            "валидацию female longevity biomarker."
        )
    gate2 = {
        "classification": classification,
        "strong_claim_allowed": strong,
        "positive_vs_weak_null_separation": metrics[
            "positive_vs_weak_null_median_separation"
        ],
        "tissues_with_positive_control_separation": positive_tissue_count,
        "weak_null_all_positive": metrics["all_weak_null_positive"],
        "transfer_spearman_rho": metrics["spearman_rho"],
        "treatment_detector_spearman_rho": detector_rho,
        **sex_separability_metrics,
        "criterion": (
            "rho>=0.6; exact p<=0.10; positive>weak/null in >=4/6 tissues; "
            "not all weak/null predictions positive; transfer rho>detector rho"
        ),
        "conclusion_en": conclusion_en,
        "conclusion_ru": conclusion_ru,
    }
    write_json(transfer_dir / "metrics.json", metrics)
    write_json(transfer_dir / "gate2.json", gate2)

    make_main_figure(
        male_summary,
        female_predictions,
        tissue_summary,
        aggregate,
        metrics,
        gate2,
        figures_dir / "main_figure.png",
        figures_dir / "main_figure.pdf",
    )
    write_bilingual_summary(
        root / "results" / "summary.md",
        gate1,
        gate2,
        metrics,
        detector_metrics,
        label_permutation,
        feature_shuffle,
        sex_separability_metrics,
        aggregate,
    )
    write_json(
        root / "results" / "run_manifest.json",
        {
            "status": "complete",
            "gate1": gate1["passed"],
            "gate2": classification,
            "seed": SEED,
            "grid": list(grid),
            "bootstrap": args.bootstrap,
            "label_permutations": args.label_permutations,
            "feature_permutations": args.feature_permutations,
            "versions": _python_versions(),
            "source_sha256": source_manifest["sha256"],
        },
    )
    print(json.dumps({"gate1": gate1, "gate2": gate2}, indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", required=True)
    parser.add_argument(
        "--targets", default="data/lifespan_targets.csv"
    )
    parser.add_argument("--project-root", default=".")
    parser.add_argument(
        "--grid", default=",".join(str(value) for value in N_ESTIMATORS_GRID)
    )
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--label-permutations", type=int, default=49)
    parser.add_argument("--feature-permutations", type=int, default=99)
    parser.add_argument(
        "--force-after-gate1",
        action="store_true",
        help="Diagnostic only; never used for the reported run.",
    )
    return parser


def main() -> None:
    raise SystemExit(run(build_parser().parse_args()))


if __name__ == "__main__":
    main()
