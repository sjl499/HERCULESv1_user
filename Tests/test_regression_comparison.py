#!/usr/bin/env python3
"""Focused tests for regression comparison exceptions."""

from types import SimpleNamespace

import numpy as np

from regression_cases import FieldTolerance
from run_regression_tests import compare_structure


def compare_layers(actual_rho: float, reference_rho: float) -> list[str]:
    actual = SimpleNamespace(rho=actual_rho, M=0.0, I=0.0)
    reference = SimpleNamespace(rho=reference_rho, M=1.0, I=2.0)
    failures: list[str] = []
    compare_structure(
        actual,
        reference,
        "planet.layers[0]",
        failures,
        rtol=1e-8,
        atol=1e-10,
        field_tolerances=(),
        negligible_incremental_density=1e-12,
    )
    return failures


def compare_field_tolerance() -> list[str]:
    actual = SimpleNamespace(
        Js=np.asarray([1.1]),
        Mout=np.asarray([1.1]),
        layers=[
            SimpleNamespace(
                Js=np.asarray([1.1]), M=1.1, I=1.1, b=1.1, xi=np.asarray([1.1]), rho=1.1
            )
        ],
    )
    reference = SimpleNamespace(
        Js=np.asarray([1.0]),
        Mout=np.asarray([1.0]),
        layers=[
            SimpleNamespace(
                Js=np.asarray([1.0]), M=1.0, I=1.0, b=1.0, xi=np.asarray([1.0]), rho=1.0
            )
        ],
    )
    failures: list[str] = []
    compare_structure(
        actual,
        reference,
        "planet",
        failures,
        rtol=1e-8,
        atol=1e-10,
        field_tolerances=(
            FieldTolerance("planet.Js", rtol=0.2, atol=1e-10),
            FieldTolerance("planet.layers", rtol=1e-8, atol=1e-10),
            FieldTolerance("planet.layers[].b", rtol=0.2, atol=1e-10),
            FieldTolerance("planet.layers[].xi", rtol=0.2, atol=1e-10),
            FieldTolerance("planet.layers[].I", rtol=0.2, atol=1e-10),
            FieldTolerance("planet.layers[].M", rtol=0.2, atol=1e-10),
            FieldTolerance("planet.layers[].Js", rtol=0.2, atol=1e-10),
        ),
        negligible_incremental_density=None,
    )
    return failures


def main() -> int:
    failures = compare_layers(0.0, 1e-18)
    if failures:
        print("Failed to ignore derived values for a negligible density increment")
        return 1

    failures = compare_layers(0.0, 1e-6)
    if not any(".M:" in failure for failure in failures):
        print("Incorrectly ignored the mass of a non-negligible density increment")
        return 1

    failures = compare_field_tolerance()
    if any("planet.Js" in failure for failure in failures):
        print("Did not apply the configured field tolerance")
        return 1
    if any("planet.layers[0].Js" in failure for failure in failures):
        print("Did not apply the configured indexed field tolerance")
        return 1
    if any("planet.layers[0].b" in failure for failure in failures):
        print("Did not apply the configured scalar layer tolerance")
        return 1
    if any("planet.layers[0].xi" in failure for failure in failures):
        print("Did not apply the configured indexed array tolerance")
        return 1
    if any("planet.layers[0].I" in failure or "planet.layers[0].M" in failure for failure in failures):
        print("Did not apply the configured derived layer tolerance")
        return 1
    if not any("planet.Mout" in failure for failure in failures):
        print("Incorrectly relaxed an output field without a configured tolerance")
        return 1
    if not any("planet.layers[0].rho" in failure for failure in failures):
        print("Incorrectly relaxed an indexed output field without a configured tolerance")
        return 1

    print("All regression comparison tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
