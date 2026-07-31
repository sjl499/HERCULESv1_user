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
    collect_tolerance_measurements,
    compare_structure,
    output_name_failures,
    tolerance_for_path,
    validate_constant_material_density_initialization,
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


def check_high_order_gravitational_moments() -> list[str]:
    reference = SimpleNamespace(
        Js=np.ones(6),
        layers=[SimpleNamespace(Js=np.ones(6))],
    )
    actual = SimpleNamespace(
        Js=np.asarray([1.0, 1.0, 1.0, 1.0, 1.0, 2.0]),
        layers=[SimpleNamespace(Js=np.asarray([1.0, 1.0, 1.0, 1.0, 1.0, 3.0]))],
    )
    failures: list[str] = []
    compare_structure(
        actual,
        reference,
        "planet",
        failures,
        rtol=1e-8,
        atol=1e-10,
        field_tolerances=(),
        negligible_incremental_density=None,
    )
    if failures:
        return ["Did not ignore gravitational moments above J[4]"]

    report = ToleranceReport()
    collect_tolerance_measurements(
        actual,
        reference,
        "planet",
        report,
        case_name="example_case",
        output_name="example_final",
        rtol=1e-8,
        atol=1e-10,
        field_tolerances=(),
        negligible_incremental_density=None,
    )
    if any(
        values["different_count"] != 0
        for values in report.fields["example_case"].values()
    ):
        return ["Reported a gravitational moment above J[4]"]

    actual.Js[4] = 2.0
    compare_structure(
        actual,
        reference,
        "planet",
        failures,
        rtol=1e-8,
        atol=1e-10,
        field_tolerances=(),
        negligible_incremental_density=None,
    )
    if not any("planet.Js[4]" in failure for failure in failures):
        return ["Incorrectly ignored J[4]"]
    return []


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


def check_case_difference_summary() -> list[str]:
    report = ToleranceReport()
    report.record(
        "example_case",
        "example_final",
        "planet.Mtot",
        102.0,
        100.0,
        1e-8,
        1e-10,
    )
    report.record(
        "example_case",
        "example_final",
        "planet.aspect",
        0.95,
        0.9,
        1e-8,
        1e-10,
    )
    summary = report.case_difference_summary("example_case")
    if not any("2 at example_final:planet.Mtot" in line for line in summary):
        return ["Did not report the largest absolute difference for a case"]
    if not any("0.0526316 at example_final:planet.aspect" in line for line in summary):
        return ["Did not report the largest relative difference for a case"]

    exact_report = ToleranceReport()
    exact_report.record(
        "exact_case",
        "example_final",
        "planet.aspect",
        0.9,
        0.9,
        1e-8,
        1e-10,
    )
    if not all("0 (all compared" in line for line in exact_report.case_difference_summary("exact_case")):
        return ["Did not identify exactly matching numerical output"]

    unavailable_report = ToleranceReport()
    unavailable_report.add_issue(
        "failed_case",
        "HERCULES_input.yml",
        "calculation",
        "HERCULES exited with status 1",
    )
    unavailable = unavailable_report.case_difference_summary("failed_case")
    if len(unavailable) != 1 or "unavailable" not in unavailable[0]:
        return ["Did not identify a case with no comparable output"]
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


def check_constant_material_density_initialization() -> list[str]:
    layers = [
        SimpleNamespace(Vol=8.0, rho=2.0),
        SimpleNamespace(Vol=4.0, rho=0.0),
        SimpleNamespace(Vol=1.0, rho=2.0),
    ]
    output = HerculesOutput(
        params=SimpleNamespace(flag_start=2, flag_Mconc=2),
        planet=SimpleNamespace(
            Nlayer=3,
            Nmaterial=2,
            layers=layers,
            material_lay=np.asarray([2, 1]),
            M_materials=np.asarray([14.0, 4.0]),
            real_rho=np.asarray([2.0, 2.0, 4.0]),
            flag_material=np.asarray([0, 0, 1]),
        ),
    )
    failures = validate_constant_material_density_initialization(
        output, rtol=1e-12, atol=1e-10
    )
    if failures:
        return ["Rejected a constant material-density initialization"]

    output.planet.layers[1].rho = 1.0
    failures = validate_constant_material_density_initialization(
        output, rtol=1e-12, atol=1e-10
    )
    if not any("layers[1].rho" in failure for failure in failures):
        return ["Did not detect a non-zero interior density increment"]
    return []


def check_case_specific_tolerances() -> list[str]:
    validation_tags: set[str] = set()
    for case in CASES:
        if (case.output_rtol is None) != (case.output_atol is None):
            return [f"{case.name} specifies only one global output tolerance"]
        for tag in case.validation_tags:
            if tag in validation_tags:
                return [f"Input-validation tag {tag!r} is used by more than one case"]
            validation_tags.add(tag)

        tolerance_paths: set[str] = set()
        for tolerance in case.field_tolerances:
            if tolerance.path in tolerance_paths:
                return [f"{case.name} defines {tolerance.path} more than once"]
            tolerance_paths.add(tolerance.path)
            if tolerance.rtol <= 0.0 or tolerance.atol <= 0.0:
                return [f"{case.name}/{tolerance.path} has a non-positive tolerance"]

            indexed_path = tolerance.path.replace("[]", "[0]")
            rtol, atol = tolerance_for_path(
                indexed_path,
                1e-8,
                1e-10,
                case.field_tolerances,
            )
            if (rtol, atol) != (tolerance.rtol, tolerance.atol):
                return [
                    f"Did not apply {case.name}/{tolerance.path} to indexed output fields"
                ]
    return []


def check_optional_reference_outputs() -> list[str]:
    case = SimpleNamespace(
        name="optional-output example",
        optional_reference_outputs=("optional_final",),
    )
    reference_names = {"required_final", "optional_final"}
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
    if not any("optional_final" in failure for failure in failures):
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

    failures = check_high_order_gravitational_moments()
    if failures:
        print(failures[0])
        return 1

    failures = check_tolerance_report()
    if failures:
        print(failures[0])
        return 1

    failures = check_case_difference_summary()
    if failures:
        print(failures[0])
        return 1

    failures = check_structure_invariants()
    if failures:
        print(failures[0])
        return 1

    failures = check_constant_material_density_initialization()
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
