from pathlib import Path

import numpy as np
from openpyxl import Workbook

from longevity_transfer.io import load_tissue


def _fixture(path: Path) -> None:
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Plasma"
    for row in range(1, 10):
        for column in range(1, 17):
            sheet.cell(row, column, None)
    # Sample metadata in columns P and Q.
    for column, treatment, sex, label in [
        (16, "C12_M", "male", "P_001"),
        (17, "Rapa_F", "female", "P_002"),
    ]:
        sheet.cell(1, column, f"sample_{column}")
        sheet.cell(2, column, label)
        sheet.cell(3, column, "mouse")
        sheet.cell(4, column, "plasma")
        sheet.cell(5, column, treatment)
        sheet.cell(6, column, sex)
        sheet.cell(7, column, column)
    sheet.cell(8, 1, "ID / BinBase id")
    sheet.cell(8, 4, "metabolite name")
    sheet.cell(8, 7, "MSI level")
    sheet.cell(8, 8, "assay")
    sheet.cell(9, 1, "feature")
    sheet.cell(9, 4, "Metabolite")
    sheet.cell(9, 7, 2)
    sheet.cell(9, 8, "posHILIC")
    sheet.cell(9, 16, 8)
    sheet.cell(9, 17, None)
    workbook.save(path)


def test_load_tissue_transforms_missing_as_zero(tmp_path):
    path = tmp_path / "fixture.xlsx"
    _fixture(path)
    data = load_tissue(path, "Plasma")
    assert data.X.shape == (2, 1)
    assert data.X.iloc[0, 0] == 3
    assert data.X.iloc[1, 0] == 0
    assert np.isfinite(data.X.to_numpy()).all()
    assert set(data.samples["intervention"]) == {"Control", "Rapa"}
