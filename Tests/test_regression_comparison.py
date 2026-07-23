#!/usr/bin/env python3
"""Focused tests for regression comparison exceptions."""

from types import SimpleNamespace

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
        negligible_incremental_density=1e-12,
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

    print("All regression comparison tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
