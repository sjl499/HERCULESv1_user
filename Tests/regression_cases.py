"""Regression-case definitions shared by the test runner and documentation."""

from dataclasses import dataclass
from pathlib import Path


TESTS_ROOT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class RegressionCase:
    name: str
    path: Path
    description: str
    input_file: str = "HERCULES_input.yml"
    input_version: str = "2"
    timeout_seconds: int = 300


CASES = (
    RegressionCase(
        name="single_structure/simple_rho-p_profile",
        path=TESTS_ROOT / "single_structure" / "simple_rho-p_profile",
        description=(
            "A 20-layer, two-material single structure using rho-p profiles "
            "for forsterite and iron."
        ),
    ),
)
