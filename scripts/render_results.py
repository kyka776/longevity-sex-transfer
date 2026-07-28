#!/usr/bin/env python3
"""Regenerate reports and figures from completed, immutable analysis tables."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from longevity_transfer.reporting import (
    make_main_figure,
    write_bilingual_summary,
    write_json,
)


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
REPRODUCTION = RESULTS / "reproduction"
TRANSFER = RESULTS / "transfer"


def read_json(path: Path) -> dict[str, object]:
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> None:
    gate1 = read_json(REPRODUCTION / "gate1.json")
    gate2 = read_json(TRANSFER / "gate2.json")
    metrics = read_json(TRANSFER / "metrics.json")
    detector = read_json(TRANSFER / "treatment_detector_summary.json")
    label_permutation = read_json(
        TRANSFER / "permuted_training_labels_summary.json"
    )
    feature_shuffle = read_json(TRANSFER / "shuffled_features_summary.json")
    sex = pd.read_csv(TRANSFER / "control_sex_separability.csv")
    sex_summary = {
        "median_control_sex_auc": float(sex["control_sex_auc"].median()),
        "min_control_sex_auc": float(sex["control_sex_auc"].min()),
        "max_control_sex_auc": float(sex["control_sex_auc"].max()),
    }
    gate2.update(sex_summary)
    write_json(TRANSFER / "control_sex_separability_summary.json", sex_summary)
    write_json(TRANSFER / "gate2.json", gate2)

    male_summary = pd.read_csv(REPRODUCTION / "male_reproduction.csv")
    female_predictions = pd.read_csv(TRANSFER / "female_predictions.csv")
    tissue_summary = pd.read_csv(TRANSFER / "tissue_summary.csv")
    aggregate = pd.read_csv(TRANSFER / "intervention_summary.csv")
    make_main_figure(
        male_summary,
        female_predictions,
        tissue_summary,
        aggregate,
        metrics,
        gate2,
        RESULTS / "figures" / "main_figure.png",
        RESULTS / "figures" / "main_figure.pdf",
    )
    write_bilingual_summary(
        RESULTS / "summary.md",
        gate1,
        gate2,
        metrics,
        detector,
        label_permutation,
        feature_shuffle,
        sex_summary,
        aggregate,
    )


if __name__ == "__main__":
    main()
