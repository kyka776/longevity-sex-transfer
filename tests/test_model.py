import numpy as np
import pandas as pd

from longevity_transfer.model import evaluate_gate1, tune_n_estimators


def test_tuning_is_deterministic():
    rng = np.random.default_rng(7)
    X = pd.DataFrame(rng.normal(size=(30, 5)))
    y = pd.Series(2 * X[0] - X[1])
    first, scores_a = tune_n_estimators(X, y, grid=(5, 10), seed=3)
    second, scores_b = tune_n_estimators(X, y, grid=(5, 10), seed=3)
    assert first == second
    pd.testing.assert_frame_equal(scores_a, scores_b)


def test_gate1_requires_each_intervention_across_tissues():
    rows = []
    for tissue in ["a", "b", "c", "d", "e", "f"]:
        for index, intervention in enumerate(
            ["17aE2", "Cana", "Aca", "Rapa", "CR"]
        ):
            rows.append(
                {
                    "tissue": tissue,
                    "intervention": intervention,
                    "predicted_effect": float(index + 1),
                    "observed_effect": float(index + 1),
                }
            )
    assert evaluate_gate1(pd.DataFrame(rows))["passed"]
    rows[0]["predicted_effect"] = -1
    rows[5]["predicted_effect"] = -1
    rows[10]["predicted_effect"] = -1
    assert not evaluate_gate1(pd.DataFrame(rows))["passed"]

