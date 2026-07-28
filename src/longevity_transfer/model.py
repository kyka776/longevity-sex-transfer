"""Leakage-aware reproduction, frozen transfer, and falsification models."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import permutations
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import pearsonr, spearmanr, ttest_ind
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold, StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier, XGBRegressor

from .io import CONTROL, INTERVENTIONS, TissueData


SEED = 20260729
N_ESTIMATORS_GRID = (100, 200, 300, 500, 750, 1000)
BASE_PARAMS = {
    "max_depth": 3,
    "learning_rate": 0.2,
    "subsample": 0.8,
    "colsample_bytree": 0.6,
    "objective": "reg:squarederror",
    "n_jobs": 1,
    "tree_method": "hist",
}


@dataclass(frozen=True)
class FrozenTissueModel:
    tissue: str
    model: XGBRegressor
    features: tuple[str, ...]
    n_estimators: int
    control_reference: float


def load_targets(path: str | Path) -> pd.DataFrame:
    targets = pd.read_csv(path)
    required = {
        "intervention",
        "male_lifespan_effect",
        "female_lifespan_effect",
        "primary_source",
        "expected_role",
    }
    missing = required - set(targets.columns)
    if missing:
        raise ValueError(f"Target table missing columns: {sorted(missing)}")
    expected = {CONTROL, *INTERVENTIONS}
    if set(targets["intervention"]) != expected:
        raise ValueError(
            "Target interventions differ from locked set: "
            f"{set(targets['intervention'])} vs {expected}"
        )
    return targets


def _regressor(n_estimators: int, seed: int = SEED) -> XGBRegressor:
    return XGBRegressor(
        n_estimators=int(n_estimators),
        random_state=int(seed),
        **BASE_PARAMS,
    )


def tune_n_estimators(
    X: pd.DataFrame,
    y: pd.Series | np.ndarray,
    grid: Iterable[int] = N_ESTIMATORS_GRID,
    seed: int = SEED,
) -> tuple[int, pd.DataFrame]:
    """Tune only on the supplied training set; never sees a held-out group."""

    y_array = np.asarray(y, dtype=float)
    n_splits = min(10, len(X))
    if n_splits < 3:
        raise ValueError("At least three samples are required for inner CV")
    splitter = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    candidates = tuple(int(value) for value in grid)

    def score_candidate(n_estimators: int) -> dict[str, float | int]:
        fold_mse: list[float] = []
        for fold, (train_idx, valid_idx) in enumerate(splitter.split(X), start=1):
            model = _regressor(n_estimators, seed=seed + fold)
            model.fit(X.iloc[train_idx], y_array[train_idx])
            prediction = model.predict(X.iloc[valid_idx])
            fold_mse.append(
                float(np.mean((prediction - y_array[valid_idx]) ** 2))
            )
        return {
            "n_estimators": int(n_estimators),
            "mean_cv_mse": float(np.mean(fold_mse)),
            "sd_cv_mse": float(np.std(fold_mse, ddof=1)),
            "n_folds": n_splits,
        }

    records = Parallel(
        n_jobs=min(6, len(candidates)), prefer="threads"
    )(delayed(score_candidate)(value) for value in candidates)
    scores = pd.DataFrame(records).sort_values(
        ["mean_cv_mse", "n_estimators"]
    )
    return int(scores.iloc[0]["n_estimators"]), scores.reset_index(drop=True)


def _target_vector(
    samples: pd.DataFrame, targets: pd.DataFrame, sex: str
) -> pd.Series:
    column = f"{sex}_lifespan_effect"
    mapping = targets.set_index("intervention")[column]
    result = samples["intervention"].map(mapping)
    if result.isna().any():
        missing = samples.loc[result.isna(), "intervention"].unique()
        raise ValueError(f"Missing {sex} targets for {missing}")
    return result.astype(float)


def _control_oof_reference(
    X: pd.DataFrame,
    samples: pd.DataFrame,
    y: pd.Series,
    n_estimators: int,
    seed: int,
) -> tuple[float, pd.DataFrame]:
    splitter = KFold(n_splits=min(10, len(X)), shuffle=True, random_state=seed)
    prediction = np.full(len(X), np.nan)
    for fold, (train_idx, valid_idx) in enumerate(splitter.split(X), start=1):
        model = _regressor(n_estimators, seed=seed + fold)
        model.fit(X.iloc[train_idx], y.iloc[train_idx])
        prediction[valid_idx] = model.predict(X.iloc[valid_idx])
    output = samples[["tissue", "sample_id", "mouse_id", "intervention"]].copy()
    output["prediction"] = prediction
    controls = output[output["intervention"] == CONTROL]
    if controls.empty:
        raise ValueError("No male control samples for OOF reference")
    return float(controls["prediction"].median()), controls


def reproduce_male_baseline(
    tissues: dict[str, TissueData],
    targets: pd.DataFrame,
    grid: Iterable[int] = N_ESTIMATORS_GRID,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Nested leave-one-intervention-out reproduction on male samples."""

    predictions: list[pd.DataFrame] = []
    summaries: list[dict[str, object]] = []
    tuning_rows: list[pd.DataFrame] = []
    for tissue_index, (tissue, data) in enumerate(sorted(tissues.items())):
        print(f"[male reproduction] {tissue}", flush=True)
        male_mask = data.samples["sex"].eq("male")
        X_male = data.X.loc[male_mask].reset_index(drop=True)
        samples = data.samples.loc[male_mask].reset_index(drop=True)
        y_male = _target_vector(samples, targets, "male")

        all_best_n, all_scores = tune_n_estimators(
            X_male, y_male, grid=grid, seed=SEED + tissue_index * 100
        )
        all_scores.insert(0, "held_out", "NONE_FULL_MALE")
        all_scores.insert(0, "tissue", tissue)
        tuning_rows.append(all_scores)
        control_reference, control_predictions = _control_oof_reference(
            X_male,
            samples,
            y_male,
            all_best_n,
            seed=SEED + tissue_index * 100 + 1,
        )

        for intervention_index, intervention in enumerate(INTERVENTIONS):
            test_mask = samples["intervention"].eq(intervention)
            train_mask = ~test_mask
            best_n, scores = tune_n_estimators(
                X_male.loc[train_mask].reset_index(drop=True),
                y_male.loc[train_mask].reset_index(drop=True),
                grid=grid,
                seed=SEED + tissue_index * 100 + intervention_index + 10,
            )
            scores.insert(0, "held_out", intervention)
            scores.insert(0, "tissue", tissue)
            tuning_rows.append(scores)
            model = _regressor(
                best_n, seed=SEED + tissue_index * 100 + intervention_index + 50
            )
            model.fit(X_male.loc[train_mask], y_male.loc[train_mask])
            held_out_prediction = model.predict(X_male.loc[test_mask])
            sub = samples.loc[
                test_mask,
                ["tissue", "sample_id", "mouse_id", "intervention"],
            ].copy()
            sub["prediction"] = held_out_prediction
            sub["control_reference"] = control_reference
            sub["predicted_effect"] = sub["prediction"] - control_reference
            sub["observed_effect"] = float(
                targets.set_index("intervention").loc[
                    intervention, "male_lifespan_effect"
                ]
            )
            sub["n_estimators"] = best_n
            predictions.append(sub)

            test = ttest_ind(
                held_out_prediction,
                control_predictions["prediction"].to_numpy(),
                equal_var=False,
            )
            summaries.append(
                {
                    "tissue": tissue,
                    "intervention": intervention,
                    "n": int(test_mask.sum()),
                    "n_control_oof": len(control_predictions),
                    "median_prediction": float(np.median(held_out_prediction)),
                    "control_reference": control_reference,
                    "predicted_effect": float(
                        np.median(held_out_prediction) - control_reference
                    ),
                    "observed_effect": float(sub["observed_effect"].iloc[0]),
                    "welch_p": float(test.pvalue),
                    "n_estimators": best_n,
                }
            )

    prediction_table = pd.concat(predictions, ignore_index=True)
    summary_table = pd.DataFrame(summaries)
    tuning_table = pd.concat(tuning_rows, ignore_index=True)
    return prediction_table, summary_table, tuning_table


def evaluate_gate1(summary: pd.DataFrame) -> dict[str, object]:
    """Qualitative replication gate predeclared for the six-tissue OA panel."""

    positive_fraction = float((summary["predicted_effect"] > 0).mean())
    positive_tissues = (
        summary.assign(positive=summary["predicted_effect"] > 0)
        .groupby("intervention")["positive"]
        .sum()
    )
    group_summary = summary.groupby("intervention", as_index=False).agg(
        predicted_effect=("predicted_effect", "median"),
        observed_effect=("observed_effect", "first"),
    )
    rho = float(
        spearmanr(
            group_summary["predicted_effect"], group_summary["observed_effect"]
        ).statistic
    )
    passed = bool(positive_fraction >= 0.80 and (positive_tissues >= 4).all())
    return {
        "passed": passed,
        "criterion": (
            ">=80% positive tissue-intervention deltas and every intervention "
            "positive in >=4/6 tissues, matching the paper's qualitative NIT claim"
        ),
        "positive_fraction": positive_fraction,
        "positive_tissues_by_intervention": {
            str(key): int(value) for key, value in positive_tissues.items()
        },
        "intervention_spearman_rho": rho,
    }


def fit_frozen_models(
    tissues: dict[str, TissueData],
    targets: pd.DataFrame,
    model_dir: str | Path,
    grid: Iterable[int] = N_ESTIMATORS_GRID,
) -> tuple[dict[str, FrozenTissueModel], pd.DataFrame]:
    """Fit one final model per tissue using male data only."""

    model_dir = Path(model_dir)
    model_dir.mkdir(parents=True, exist_ok=True)
    frozen: dict[str, FrozenTissueModel] = {}
    tuning_rows: list[pd.DataFrame] = []
    for tissue_index, (tissue, data) in enumerate(sorted(tissues.items())):
        print(f"[freeze male model] {tissue}", flush=True)
        male_mask = data.samples["sex"].eq("male")
        X_male = data.X.loc[male_mask].reset_index(drop=True)
        samples = data.samples.loc[male_mask].reset_index(drop=True)
        y_male = _target_vector(samples, targets, "male")
        best_n, scores = tune_n_estimators(
            X_male, y_male, grid=grid, seed=SEED + 1000 + tissue_index
        )
        scores.insert(0, "tissue", tissue)
        tuning_rows.append(scores)
        control_reference, _ = _control_oof_reference(
            X_male,
            samples,
            y_male,
            best_n,
            seed=SEED + 1100 + tissue_index,
        )
        model = _regressor(best_n, seed=SEED + 1200 + tissue_index)
        model.fit(X_male, y_male)
        model.save_model(model_dir / f"{tissue.lower()}_male_model.json")
        frozen[tissue] = FrozenTissueModel(
            tissue=tissue,
            model=model,
            features=tuple(X_male.columns),
            n_estimators=best_n,
            control_reference=control_reference,
        )
    return frozen, pd.concat(tuning_rows, ignore_index=True)


def apply_frozen_models(
    tissues: dict[str, TissueData],
    frozen: dict[str, FrozenTissueModel],
    targets: pd.DataFrame,
) -> pd.DataFrame:
    """Apply male-fitted models to female samples without female-label tuning."""

    outputs: list[pd.DataFrame] = []
    target_map = targets.set_index("intervention")["female_lifespan_effect"]
    for tissue, data in sorted(tissues.items()):
        female_mask = data.samples["sex"].eq("female")
        X_female = data.X.loc[female_mask, list(frozen[tissue].features)]
        samples = data.samples.loc[female_mask].reset_index(drop=True)
        prediction = frozen[tissue].model.predict(X_female)
        output = samples[
            [
                "tissue",
                "sample_id",
                "mouse_id",
                "source_label",
                "intervention",
                "injection_order",
            ]
        ].copy()
        output["prediction"] = prediction
        control_reference = float(
            np.median(
                output.loc[output["intervention"] == CONTROL, "prediction"]
            )
        )
        output["female_control_reference"] = control_reference
        output["predicted_effect"] = output["prediction"] - control_reference
        output["male_oof_control_reference"] = frozen[tissue].control_reference
        output["male_anchor_effect"] = (
            output["prediction"] - frozen[tissue].control_reference
        )
        output["observed_female_effect"] = output["intervention"].map(target_map)
        outputs.append(output)
    return pd.concat(outputs, ignore_index=True)


def _bootstrap_median_ci(
    values: np.ndarray, rng: np.random.Generator, n_bootstrap: int = 2000
) -> tuple[float, float]:
    draws = rng.choice(values, size=(n_bootstrap, len(values)), replace=True)
    medians = np.median(draws, axis=1)
    return tuple(float(value) for value in np.quantile(medians, [0.025, 0.975]))


def summarise_transfer(
    predictions: pd.DataFrame,
    targets: pd.DataFrame,
    n_bootstrap: int = 2000,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, object]]:
    rng = np.random.default_rng(SEED)
    tissue_rows: list[dict[str, object]] = []
    for (tissue, intervention), group in predictions.groupby(
        ["tissue", "intervention"], sort=True
    ):
        values = group["predicted_effect"].to_numpy()
        low, high = _bootstrap_median_ci(values, rng, n_bootstrap=n_bootstrap)
        tissue_rows.append(
            {
                "tissue": tissue,
                "intervention": intervention,
                "n": len(values),
                "median_predicted_effect": float(np.median(values)),
                "ci_low": low,
                "ci_high": high,
                "observed_female_effect": float(
                    group["observed_female_effect"].iloc[0]
                ),
            }
        )
    tissue_summary = pd.DataFrame(tissue_rows)
    treatment_only = tissue_summary[
        tissue_summary["intervention"] != CONTROL
    ].copy()
    aggregate = (
        treatment_only.groupby("intervention", as_index=False)
        .agg(
            predicted_effect=("median_predicted_effect", "median"),
            tissue_min=("median_predicted_effect", "min"),
            tissue_max=("median_predicted_effect", "max"),
            positive_tissues=("median_predicted_effect", lambda x: int((x > 0).sum())),
            observed_female_effect=("observed_female_effect", "first"),
        )
        .merge(
            targets[
                [
                    "intervention",
                    "female_lifespan_effect",
                    "expected_role",
                    "primary_source",
                ]
            ],
            on="intervention",
            how="left",
        )
    )
    rho_result = spearmanr(
        aggregate["predicted_effect"], aggregate["observed_female_effect"]
    )
    pearson_result = pearsonr(
        aggregate["predicted_effect"], aggregate["observed_female_effect"]
    )
    permutations_rho: list[float] = []
    observed = aggregate["observed_female_effect"].to_numpy()
    predicted = aggregate["predicted_effect"].to_numpy()
    for permuted in permutations(observed):
        permutations_rho.append(float(spearmanr(predicted, permuted).statistic))
    permutation_p = float(
        (1 + np.sum(np.abs(permutations_rho) >= abs(rho_result.statistic)))
        / (1 + len(permutations_rho))
    )

    positive = aggregate["expected_role"].eq("positive female control")
    separation = float(
        aggregate.loc[positive, "predicted_effect"].median()
        - aggregate.loc[~positive, "predicted_effect"].median()
    )
    metrics = {
        "n_interventions": 5,
        "spearman_rho": float(rho_result.statistic),
        "spearman_asymptotic_p": float(rho_result.pvalue),
        "spearman_exact_permutation_p": permutation_p,
        "pearson_r": float(pearson_result.statistic),
        "pearson_p": float(pearson_result.pvalue),
        "positive_vs_weak_null_median_separation": separation,
        "positive_controls_above_weak_null": bool(separation > 0),
        "all_weak_null_positive": bool(
            (aggregate.loc[~positive, "predicted_effect"] > 0).all()
        ),
    }
    return tissue_summary, aggregate, metrics


def fit_treatment_detectors(
    tissues: dict[str, TissueData],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Male treatment-vs-control classifier applied unchanged to females."""

    outputs: list[pd.DataFrame] = []
    tissue_metrics: list[dict[str, object]] = []
    for tissue_index, (tissue, data) in enumerate(sorted(tissues.items())):
        male_mask = data.samples["sex"].eq("male")
        female_mask = data.samples["sex"].eq("female")
        X_male = data.X.loc[male_mask].reset_index(drop=True)
        y_male = (
            data.samples.loc[male_mask, "intervention"].ne(CONTROL).astype(int)
        )
        model = XGBClassifier(
            n_estimators=300,
            max_depth=3,
            learning_rate=0.1,
            subsample=0.8,
            colsample_bytree=0.6,
            objective="binary:logistic",
            eval_metric="logloss",
            random_state=SEED + tissue_index,
            n_jobs=1,
            tree_method="hist",
        )
        model.fit(X_male, y_male)
        samples = data.samples.loc[female_mask].reset_index(drop=True)
        probability = model.predict_proba(data.X.loc[female_mask])[:, 1]
        output = samples[
            ["tissue", "sample_id", "mouse_id", "intervention"]
        ].copy()
        output["treatment_probability"] = probability
        outputs.append(output)
        y_female = samples["intervention"].ne(CONTROL).astype(int)
        tissue_metrics.append(
            {
                "tissue": tissue,
                "female_treated_vs_control_auc": float(
                    roc_auc_score(y_female, probability)
                ),
            }
        )
    return pd.concat(outputs, ignore_index=True), pd.DataFrame(tissue_metrics)


def baseline_sex_separability(
    tissues: dict[str, TissueData],
) -> pd.DataFrame:
    """Quantify control-sex differences without using intervention outcomes."""

    rows: list[dict[str, object]] = []
    for tissue_index, (tissue, data) in enumerate(sorted(tissues.items())):
        mask = data.samples["intervention"].eq(CONTROL)
        X = data.X.loc[mask].reset_index(drop=True)
        y = data.samples.loc[mask, "sex"].eq("female").astype(int).to_numpy()
        n_components = max(2, min(10, len(X) - 2, X.shape[1]))
        pipeline = make_pipeline(
            StandardScaler(),
            PCA(n_components=n_components, random_state=SEED),
            LogisticRegression(C=1.0, solver="liblinear", random_state=SEED),
        )
        splitter = StratifiedKFold(
            n_splits=min(5, int(np.bincount(y).min())),
            shuffle=True,
            random_state=SEED + tissue_index,
        )
        probability = cross_val_predict(
            pipeline, X, y, cv=splitter, method="predict_proba"
        )[:, 1]
        rows.append(
            {
                "tissue": tissue,
                "n_control": len(X),
                "control_sex_auc": float(roc_auc_score(y, probability)),
            }
        )
    return pd.DataFrame(rows)


def leave_one_intervention_sensitivity(
    aggregate: pd.DataFrame,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for intervention in aggregate["intervention"]:
        subset = aggregate[aggregate["intervention"] != intervention]
        rows.append(
            {
                "excluded_intervention": intervention,
                "n": len(subset),
                "spearman_rho": float(
                    spearmanr(
                        subset["predicted_effect"],
                        subset["observed_female_effect"],
                    ).statistic
                ),
            }
        )
    return pd.DataFrame(rows)


def permuted_training_label_test(
    tissues: dict[str, TissueData],
    frozen: dict[str, FrozenTissueModel],
    targets: pd.DataFrame,
    observed_rho: float,
    n_permutations: int = 49,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Refit models after permuting male group targets between interventions.

    Female labels are never used for fitting. Control remains fixed at zero,
    while the five male intervention targets are reassigned as a block.
    """

    rng = np.random.default_rng(SEED + 2000)
    male_mapping = targets.set_index("intervention")["male_lifespan_effect"]
    female_mapping = targets.set_index("intervention")["female_lifespan_effect"]
    records: list[dict[str, object]] = []
    for permutation_index in range(n_permutations):
        if permutation_index % 10 == 0:
            print(
                f"[male-label permutation] {permutation_index + 1}/"
                f"{n_permutations}",
                flush=True,
            )
        permuted_values = rng.permutation(
            [male_mapping.loc[name] for name in INTERVENTIONS]
        )
        permuted_mapping = {CONTROL: 0.0}
        permuted_mapping.update(
            dict(zip(INTERVENTIONS, permuted_values, strict=True))
        )
        group_rows: list[dict[str, object]] = []
        for tissue_index, (tissue, data) in enumerate(sorted(tissues.items())):
            male_mask = data.samples["sex"].eq("male")
            female_mask = data.samples["sex"].eq("female")
            y = (
                data.samples.loc[male_mask, "intervention"]
                .map(permuted_mapping)
                .astype(float)
            )
            model = _regressor(
                frozen[tissue].n_estimators,
                seed=SEED + 3000 + permutation_index * 10 + tissue_index,
            )
            model.fit(data.X.loc[male_mask], y)
            female_samples = data.samples.loc[female_mask].reset_index(drop=True)
            prediction = model.predict(data.X.loc[female_mask])
            control_reference = float(
                np.median(
                    prediction[
                        female_samples["intervention"].eq(CONTROL).to_numpy()
                    ]
                )
            )
            for intervention in INTERVENTIONS:
                mask = female_samples["intervention"].eq(intervention).to_numpy()
                group_rows.append(
                    {
                        "tissue": tissue,
                        "intervention": intervention,
                        "predicted_effect": float(
                            np.median(prediction[mask]) - control_reference
                        ),
                    }
                )
        group_table = pd.DataFrame(group_rows)
        aggregate = group_table.groupby("intervention")[
            "predicted_effect"
        ].median()
        observed = pd.Series(
            {name: female_mapping.loc[name] for name in INTERVENTIONS}
        )
        rho = float(spearmanr(aggregate.loc[list(INTERVENTIONS)], observed).statistic)
        records.append(
            {
                "permutation": permutation_index + 1,
                "spearman_rho": rho,
                "male_target_assignment": ";".join(
                    f"{name}={permuted_mapping[name]:g}" for name in INTERVENTIONS
                ),
            }
        )
    null = pd.DataFrame(records)
    p_value = float(
        (1 + (np.abs(null["spearman_rho"]) >= abs(observed_rho)).sum())
        / (1 + len(null))
    )
    return null, {
        "n_permutations": n_permutations,
        "observed_spearman_rho": float(observed_rho),
        "two_sided_monte_carlo_p": p_value,
    }


def shuffled_feature_test(
    tissues: dict[str, TissueData],
    frozen: dict[str, FrozenTissueModel],
    targets: pd.DataFrame,
    observed_rho: float,
    n_permutations: int = 99,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Destroy within-sample feature covariance before frozen prediction."""

    rng = np.random.default_rng(SEED + 4000)
    female_mapping = targets.set_index("intervention")["female_lifespan_effect"]
    records: list[dict[str, object]] = []
    for permutation_index in range(n_permutations):
        if permutation_index % 20 == 0:
            print(
                f"[feature shuffle] {permutation_index + 1}/{n_permutations}",
                flush=True,
            )
        group_rows: list[dict[str, object]] = []
        for tissue, data in sorted(tissues.items()):
            female_mask = data.samples["sex"].eq("female")
            samples = data.samples.loc[female_mask].reset_index(drop=True)
            matrix = data.X.loc[
                female_mask, list(frozen[tissue].features)
            ].to_numpy(copy=True)
            random_order = np.argsort(rng.random(matrix.shape), axis=0)
            shuffled = np.take_along_axis(matrix, random_order, axis=0)
            prediction = frozen[tissue].model.predict(shuffled)
            control_reference = float(
                np.median(
                    prediction[samples["intervention"].eq(CONTROL).to_numpy()]
                )
            )
            for intervention in INTERVENTIONS:
                mask = samples["intervention"].eq(intervention).to_numpy()
                group_rows.append(
                    {
                        "tissue": tissue,
                        "intervention": intervention,
                        "predicted_effect": float(
                            np.median(prediction[mask]) - control_reference
                        ),
                    }
                )
        group_table = pd.DataFrame(group_rows)
        aggregate = group_table.groupby("intervention")[
            "predicted_effect"
        ].median()
        observed = pd.Series(
            {name: female_mapping.loc[name] for name in INTERVENTIONS}
        )
        records.append(
            {
                "permutation": permutation_index + 1,
                "spearman_rho": float(
                    spearmanr(
                        aggregate.loc[list(INTERVENTIONS)], observed
                    ).statistic
                ),
            }
        )
    null = pd.DataFrame(records)
    p_value = float(
        (1 + (np.abs(null["spearman_rho"]) >= abs(observed_rho)).sum())
        / (1 + len(null))
    )
    return null, {
        "n_permutations": n_permutations,
        "observed_spearman_rho": float(observed_rho),
        "two_sided_monte_carlo_p": p_value,
    }
