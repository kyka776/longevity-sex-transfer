"""Input parsing and auditable data-quality checks."""

from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import re
from typing import Iterable

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import mannwhitneyu


TISSUES = ("Plasma", "Liver", "Muscle", "Kidney", "Gonadal", "Inguinal")
INTERVENTIONS = ("17aE2", "Cana", "Aca", "Rapa", "CR")
CONTROL = "Control"

_TREATMENT_MAP = {
    "17ae2": "17aE2",
    "aca": "Aca",
    "cana": "Cana",
    "rapa": "Rapa",
    "cr": "CR",
    "c12": CONTROL,
}


@dataclass(frozen=True)
class TissueData:
    """One tissue matrix with one row per animal sample."""

    tissue: str
    X: pd.DataFrame
    samples: pd.DataFrame
    features: pd.DataFrame


def file_sha256(path: str | Path) -> str:
    digest = sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _normalise_treatment(value: object) -> tuple[str, str] | None:
    if value is None:
        return None
    raw = str(value).strip()
    if "_" not in raw:
        return None
    base, suffix = raw.rsplit("_", 1)
    intervention = _TREATMENT_MAP.get(base.lower())
    sex = {"f": "female", "m": "male"}.get(suffix.lower())
    if intervention is None or sex is None:
        return None
    return intervention, sex


def _safe_float(value: object) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return np.nan
    return number if np.isfinite(number) else np.nan


def _msi_float(value: object) -> float:
    direct = _safe_float(value)
    if np.isfinite(direct):
        return direct
    match = re.match(r"\s*(\d+(?:\.\d+)?)", str(value))
    return float(match.group(1)) if match else np.nan


def _unique_feature_ids(bases: Iterable[object]) -> list[str]:
    counts: dict[str, int] = {}
    result: list[str] = []
    for raw_base in bases:
        base = str(raw_base).strip() if raw_base is not None else "feature"
        safe = re.sub(r"[^0-9A-Za-z_]+", "_", base).strip("_") or "feature"
        if safe[0].isdigit():
            safe = f"f_{safe}"
        counts[safe] = counts.get(safe, 0) + 1
        suffix = "" if counts[safe] == 1 else f"__{counts[safe]}"
        result.append(f"{safe}{suffix}")
    return result


def _header_index(headers: list[str], *needles: str) -> int | None:
    for index, header in enumerate(headers):
        if any(needle in header for needle in needles):
            return index
    return None


def load_tissue(workbook_path: str | Path, tissue: str) -> TissueData:
    """Load a tissue from the official Greenfield et al. supplementary workbook.

    The workbook stores sample metadata in rows 1--7 and metabolites in rows
    9 onward. Only 12-month control and the five intervention groups are kept.
    Intensities are transformed exactly as the public author cleaning notebook:
    non-positive/missing values become 1 before log2, hence 0 after log2.
    """

    if tissue not in TISSUES:
        raise ValueError(f"Unknown tissue {tissue!r}; expected one of {TISSUES}")

    workbook = load_workbook(workbook_path, read_only=True, data_only=True)
    sheet = workbook[tissue]
    rows = list(sheet.iter_rows(values_only=True))
    if len(rows) < 9:
        raise ValueError(f"{tissue}: expected at least 9 rows")

    sample_columns: list[int] = []
    sample_records: list[dict[str, object]] = []
    for column in range(len(rows[0])):
        treatment = _normalise_treatment(rows[4][column])
        if treatment is None:
            continue
        intervention, sex = treatment
        declared_sex = str(rows[5][column]).strip().lower()
        sex_inferred = declared_sex not in {"female", "male"}
        if not sex_inferred and declared_sex != sex:
            raise ValueError(
                f"{tissue}: treatment/sex mismatch in column {column + 1}: "
                f"{rows[4][column]!r} vs {rows[5][column]!r}"
            )
        source_label = str(rows[1][column]).strip()
        raw_sample_id = rows[0][column]
        sample_id_missing = raw_sample_id is None or not str(raw_sample_id).strip()
        sample_id = (
            f"{tissue}:{intervention}:{source_label}"
            if sample_id_missing
            else str(raw_sample_id).strip()
        )
        if not source_label or source_label == "None":
            raise ValueError(
                f"{tissue}: both source label and usable sample ID are missing "
                f"in column {column + 1}"
            )
        sample_columns.append(column)
        sample_records.append(
            {
                "tissue": tissue,
                "sample_id": sample_id,
                "sample_id_imputed": sample_id_missing,
                "source_label": source_label,
                "mouse_id": f"{intervention}:{source_label}",
                "sex": sex,
                "sex_inferred_from_treatment": sex_inferred,
                "intervention": intervention,
                "group": f"{sex[0].upper()}_{intervention}",
                "injection_order": _safe_float(rows[6][column]),
            }
        )

    samples = pd.DataFrame.from_records(sample_records)
    if samples.empty:
        raise ValueError(f"{tissue}: no eligible samples")
    if samples["sample_id"].duplicated().any():
        duplicates = samples.loc[samples["sample_id"].duplicated(), "sample_id"]
        raise ValueError(f"{tissue}: duplicate sample IDs: {duplicates.tolist()}")
    if samples["mouse_id"].duplicated().any():
        duplicates = samples.loc[samples["mouse_id"].duplicated(), "mouse_id"]
        raise ValueError(f"{tissue}: duplicate animal keys: {duplicates.tolist()}")

    headers = [
        "" if value is None else str(value).strip().lower() for value in rows[7]
    ]
    id_column = _header_index(headers, "id / binbase", "alignment \nid", "alignment id")
    mz_column = _header_index(headers, "m/z")
    rt_column = _header_index(headers, "retention time", "rt (min")
    name_column = _header_index(headers, "metabolite name")
    msi_column = _header_index(headers, "msi level", "msi confidence")
    assay_column = _header_index(headers, "assay", "platform")
    standard_column = _header_index(headers, "standardized")
    inchikey_column = _header_index(headers, "inchikey")
    class_column = _header_index(headers, "unified_class")
    if msi_column is None or name_column is None:
        raise ValueError(f"{tissue}: could not locate MSI/name columns in row 8")

    eligible_rows: list[tuple[object, ...]] = []
    feature_bases: list[str] = []
    for row in rows[8:]:
        msi = _msi_float(row[msi_column] if len(row) > msi_column else None)
        name = row[name_column] if len(row) > name_column else None
        if name is None or not np.isfinite(msi) or msi > 3:
            continue
        eligible_rows.append(row)
        source_id = (
            row[id_column]
            if id_column is not None and len(row) > id_column
            else None
        )
        if source_id is None:
            mz = row[mz_column] if mz_column is not None and len(row) > mz_column else ""
            rt = row[rt_column] if rt_column is not None and len(row) > rt_column else ""
            source_id = f"{name}|mz={mz}|rt={rt}"
        feature_bases.append(str(source_id))

    feature_ids = _unique_feature_ids(feature_bases)
    values = np.empty((len(sample_columns), len(eligible_rows)), dtype=float)
    feature_records: list[dict[str, object]] = []
    for feature_index, (feature_id, row) in enumerate(
        zip(feature_ids, eligible_rows, strict=True)
    ):
        feature_records.append(
            {
                "feature_id": feature_id,
                "source_id": feature_bases[feature_index],
                "metabolite_name": row[name_column],
                "msi_level": _msi_float(row[msi_column]),
                "assay": (
                    row[assay_column]
                    if assay_column is not None and len(row) > assay_column
                    else None
                ),
                "standard_name": (
                    row[standard_column]
                    if standard_column is not None and len(row) > standard_column
                    else None
                ),
                "inchikey": (
                    row[inchikey_column]
                    if inchikey_column is not None and len(row) > inchikey_column
                    else None
                ),
                "unified_class": (
                    row[class_column]
                    if class_column is not None and len(row) > class_column
                    else None
                ),
            }
        )
        for sample_index, column in enumerate(sample_columns):
            raw = _safe_float(row[column] if column < len(row) else None)
            values[sample_index, feature_index] = (
                np.log2(raw) if np.isfinite(raw) and raw > 0 else 0.0
            )

    X = pd.DataFrame(values, columns=feature_ids)
    features = pd.DataFrame.from_records(feature_records)
    if X.shape[0] != len(samples) or X.shape[1] != len(features):
        raise AssertionError(f"{tissue}: matrix/metadata shape mismatch")
    if not np.isfinite(X.to_numpy()).all():
        raise ValueError(f"{tissue}: non-finite values remain after transformation")
    return TissueData(tissue=tissue, X=X, samples=samples, features=features)


def load_workbook_tissues(
    workbook_path: str | Path, tissues: Iterable[str] = TISSUES
) -> dict[str, TissueData]:
    return {tissue: load_tissue(workbook_path, tissue) for tissue in tissues}


def data_quality_table(tissues: dict[str, TissueData]) -> pd.DataFrame:
    """Return one auditable QA row per tissue."""

    rows: list[dict[str, object]] = []
    for tissue, data in tissues.items():
        male_order = data.samples.loc[
            data.samples["sex"] == "male", "injection_order"
        ].dropna()
        female_order = data.samples.loc[
            data.samples["sex"] == "female", "injection_order"
        ].dropna()
        p_value = np.nan
        if len(male_order) and len(female_order):
            p_value = float(
                mannwhitneyu(male_order, female_order, alternative="two-sided").pvalue
            )
        group_counts = (
            data.samples.groupby(["sex", "intervention"], observed=True)
            .size()
            .to_dict()
        )
        rows.append(
            {
                "tissue": tissue,
                "n_samples": len(data.samples),
                "n_male": int((data.samples["sex"] == "male").sum()),
                "n_female": int((data.samples["sex"] == "female").sum()),
                "n_features": data.X.shape[1],
                "zero_fraction": float((data.X.to_numpy() == 0).mean()),
                "duplicate_sample_ids": int(
                    data.samples["sample_id"].duplicated().sum()
                ),
                "duplicate_animal_keys": int(
                    data.samples["mouse_id"].duplicated().sum()
                ),
                "imputed_sample_ids": int(data.samples["sample_id_imputed"].sum()),
                "inferred_sex_labels": int(
                    data.samples["sex_inferred_from_treatment"].sum()
                ),
                "injection_order_sex_p": p_value,
                "min_group_n": int(min(group_counts.values())),
                "max_group_n": int(max(group_counts.values())),
                "assays": ";".join(
                    sorted(data.features["assay"].dropna().astype(str).unique())
                ),
            }
        )
    return pd.DataFrame(rows).sort_values("tissue").reset_index(drop=True)
