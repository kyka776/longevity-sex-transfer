import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def read_json(relative: str) -> dict[str, object]:
    return json.loads((ROOT / relative).read_text(encoding="utf-8"))


def test_reported_gates_match_committed_tables() -> None:
    gate1 = read_json("results/reproduction/gate1.json")
    gate2 = read_json("results/transfer/gate2.json")
    metrics = read_json("results/transfer/metrics.json")
    aggregate = pd.read_csv(ROOT / "results/transfer/intervention_summary.csv")

    assert gate1["passed"] is True
    assert gate1["positive_fraction"] == 29 / 30
    assert gate2["classification"] == "LIMITATION_OR_FALSIFICATION"
    assert gate2["strong_claim_allowed"] is False
    assert metrics["n_interventions"] == 5
    assert len(aggregate) == 5
    assert metrics["all_weak_null_positive"] is True


def test_manifest_and_control_sex_summary_are_consistent() -> None:
    run = read_json("results/run_manifest.json")
    source = read_json("data/source_manifest.json")
    gate2 = read_json("results/transfer/gate2.json")
    sex_auc = pd.read_csv(
        ROOT / "results/transfer/control_sex_separability.csv"
    )

    assert run["status"] == "complete"
    assert run["source_sha256"] == source["sha256"]
    assert source["raw_data_committed"] is False
    assert source["brain_available"] is False
    assert abs(
        float(sex_auc["control_sex_auc"].median())
        - float(gate2["median_control_sex_auc"])
    ) < 1e-9


def test_frozen_manifest_records_no_female_label_use() -> None:
    manifest = read_json("results/transfer/frozen_model_manifest.json")

    assert len(manifest) == 6
    assert all(item["fit_sex"] == "male only" for item in manifest.values())
    assert all(item["female_labels_seen"] is False for item in manifest.values())
    assert all(item["model_binary_committed"] is False for item in manifest.values())

