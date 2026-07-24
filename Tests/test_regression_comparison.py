#!/usr/bin/env python3
"""Focused tests for regression comparison exceptions."""

import json
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from regression_cases import CASES, FieldTolerance
from run_regression_tests import (
    HerculesOutput,
    ToleranceReport,
    compare_structure,
    output_name_failures,
    tolerance_for_path,
    validate_structure_invariants,
)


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


def check_tolerance_report() -> list[str]:
    report = ToleranceReport()
    report.record(
        "example_case",
        "example_final",
        "planet.layers[0].xi[99]",
        1.0002,
        1.0,
        1e-4,
        1e-10,
    )
    with tempfile.TemporaryDirectory() as temp_name:
        report_path = Path(temp_name) / "tolerance-report.json"
        report.write(report_path)
        contents = json.loads(report_path.read_text())
        markdown_path = report_path.with_suffix(".md")
        if not markdown_path.exists():
            return ["Did not write the Markdown tolerance summary"]
    fields = contents["cases"][0]["fields"]
    if fields[0]["field"] != "planet.layers[].xi[]":
        return ["Did not normalize indexed field names in the tolerance report"]
    if fields[0]["exceeds_configured_count"] != 1:
        return ["Did not record a tolerance-report exceedance"]
    return []


def check_structure_invariants() -> list[str]:
    layer = SimpleNamespace(a=2.0, b=1.8, xi=np.asarray([1.0, 0.9]))
    output = HerculesOutput(
        params=SimpleNamespace(flag_Mconc=0, flag_Lconc=0),
        planet=SimpleNamespace(Nlayer=1, Nmu=2, aspect=0.9, layers=[layer]),
    )
    failures = validate_structure_invariants(
        output,
        final_output=True,
        rtol=1e-8,
        atol=1e-10,
    )
    if failures:
        return ["Rejected a structurally consistent output"]

    output.planet.aspect = 0.8
    failures = validate_structure_invariants(
        output,
        final_output=True,
        rtol=1e-8,
        atol=1e-10,
    )
    if not any("planet.aspect_from_outer_xi" in failure for failure in failures):
        return ["Did not detect an inconsistent planetary aspect"]
    return []


def check_case_specific_tolerances() -> list[str]:
    cases = {case.name: case for case in CASES}
    expected = (
        ("single_structure/simple_rho-p_profile", "planet.aspect", 2e-4),
        ("single_structure/simple_rho-p_profile", "planet.layers[0].Js[1]", 5e-3),
        ("single_structure/mass_conservation_rho_scaling", "planet.Ulayers[9]", 1e-6),
        ("single_structure/mass_conservation_rho_scaling", "planet.aspect", 2e-4),
        (
            "single_structure/mass_conservation_radius_scaling",
            "planet.layers[0].xi[99]",
            3e-5,
        ),
        ("single_structure/mass_conservation_radius_scaling", "planet.press[1]", 3e-7),
        ("single_structure/M-S_thermal_profiles", "planet.T[0]", 2e-6),
        ("single_structure/M-S_thermal_profiles", "planet.layers[3].xi[97]", 1e-4),
    )
    for case_name, path, expected_rtol in expected:
        case = cases[case_name]
        rtol, _ = tolerance_for_path(path, 1e-8, 1e-10, case.field_tolerances)
        if rtol != expected_rtol:
            return [f"Incorrect tolerance for {case_name}/{path}: got {rtol}"]
    return []


def check_optional_reference_outputs() -> list[str]:
    case = next(case for case in CASES if case.name == "Arrays/AM_array_CoRoL_find")
    reference_names = {
        path.name for path in (case.path / "Output_ref").iterdir() if path.is_file()
    }
    actual_names = reference_names - set(case.optional_reference_outputs)
    failures = output_name_failures(
        case,
        reference_names,
        actual_names,
        update_references=False,
    )
    if failures:
        return ["Rejected an optional CoRoL-boundary structure"]

    failures = output_name_failures(
        case,
        reference_names,
        actual_names,
        update_references=True,
    )
    if not any("L2.80625" in failure for failure in failures):
        return ["Allowed a missing optional structure while updating references"]

    failures = output_name_failures(
        case,
        reference_names,
        actual_names | {"unexpected_final"},
        update_references=False,
    )
    if not any("unexpected output" in failure for failure in failures):
        return ["Allowed an unexpected CoRoL output"]
    return []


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

    failures = check_tolerance_report()
    if failures:
        print(failures[0])
        return 1

    failures = check_structure_invariants()
    if failures:
        print(failures[0])
        return 1

    failures = check_case_specific_tolerances()
    if failures:
        print(failures[0])
        return 1

    failures = check_optional_reference_outputs()
    if failures:
        print(failures[0])
        return 1

    print("All regression comparison tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
