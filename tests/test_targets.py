from pathlib import Path

from longevity_transfer.model import load_targets


def test_locked_target_roles():
    path = Path(__file__).parents[1] / "data" / "lifespan_targets.csv"
    targets = load_targets(path).set_index("intervention")
    assert targets.loc["Rapa", "expected_role"] == "positive female control"
    assert targets.loc["CR", "expected_role"] == "positive female control"
    assert "weak/null" in targets.loc["17aE2", "expected_role"]
    assert targets.loc["Cana", "female_lifespan_effect"] == 1

