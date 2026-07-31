#!/usr/bin/env python3
"""Run HERCULES regression calculations and compare them to references."""

from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from numbers import Integral, Real
from pathlib import Path
from typing import Any, Iterable

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SOURCE_EXECUTABLE = REPO_ROOT / "Source_code" / "hercules"
PYTHON_SCRIPTS = REPO_ROOT / "Python_scripts"
sys.path.insert(0, str(PYTHON_SCRIPTS))

from HERCULES_structures import HERCULES_parameters, HERCULES_planet  # noqa: E402
from regression_cases import (  # noqa: E402
    CASES,
    DEFAULT_OUTPUT_ATOL,
    DEFAULT_OUTPUT_RTOL,
    FieldTolerance,
    RegressionCase,
)


@dataclass(frozen=True)
class HerculesOutput:
    params: HERCULES_parameters
    planet: HERCULES_planet


IGNORED_FIELDS = {
    "params.flag_verbosity",
    "params.output_dir",
}
MAX_REPORTED_DIFFERENCES = 20
MAX_TESTED_GRAVITATIONAL_MOMENT_ORDER = 4
DEFAULT_RTOL = DEFAULT_OUTPUT_RTOL
DEFAULT_ATOL = DEFAULT_OUTPUT_ATOL
INVARIANT_RTOL = 1e-12
INVARIANT_ATOL = 1e-10


@dataclass
class ToleranceReport:
    """Summarize numerical variation between generated and reference outputs."""

    fields: dict[str, dict[str, dict[str, Any]]] = field(default_factory=dict)
    issues: list[dict[str, str]] = field(default_factory=list)

    def add_issue(self, case_name: str, output_name: str, path: str, message: str) -> None:
        self.issues.append(
            {
                "case": case_name,
                "output": output_name,
                "path": path,
                "message": message,
            }
        )

    def record(
        self,
        case_name: str,
        output_name: str,
        path: str,
        actual: float,
        reference: float,
        rtol: float,
        atol: float,
    ) -> None:
        """Record one floating-point comparison using its configured tolerance."""
        if not math.isfinite(actual) or not math.isfinite(reference):
            self.add_issue(case_name, output_name, path, "non-finite comparison value")
            return

        normalized_path = re.sub(r"\[\d+\]", "[]", path)
        case_fields = self.fields.setdefault(case_name, {})
        entry = case_fields.setdefault(
            normalized_path,
            {
                "count": 0,
                "different_count": 0,
                "exceeds_configured_count": 0,
                "rtol": rtol,
                "atol": atol,
                "max_absolute_difference": 0.0,
                "max_relative_difference": None,
                "required_rtol_at_configured_atol": 0.0,
                "worst_absolute": None,
                "worst_relative": None,
                "worst_required_rtol": None,
            },
        )
        entry["count"] += 1

        absolute_difference = abs(actual - reference)
        if absolute_difference == 0.0:
            return

        entry["different_count"] += 1
        scale = max(abs(actual), abs(reference))
        relative_difference = absolute_difference / scale if scale != 0.0 else None
        configured_tolerance = max(atol, rtol * scale)
        required_rtol = (
            max(0.0, (absolute_difference - atol) / scale) if scale != 0.0 else 0.0
        )
        if absolute_difference > configured_tolerance:
            entry["exceeds_configured_count"] += 1

        sample = {
            "output": output_name,
            "path": path,
            "actual": actual,
            "reference": reference,
            "absolute_difference": absolute_difference,
            "relative_difference": relative_difference,
            "required_rtol_at_configured_atol": required_rtol,
        }
        if absolute_difference > entry["max_absolute_difference"]:
            entry["max_absolute_difference"] = absolute_difference
            entry["worst_absolute"] = sample
        if relative_difference is not None and (
            entry["max_relative_difference"] is None
            or relative_difference > entry["max_relative_difference"]
        ):
            entry["max_relative_difference"] = relative_difference
            entry["worst_relative"] = sample
        if required_rtol > entry["required_rtol_at_configured_atol"]:
            entry["required_rtol_at_configured_atol"] = required_rtol
            entry["worst_required_rtol"] = sample

    def case_difference_summary(self, case_name: str) -> list[str]:
        """Format the largest recorded numerical differences for one case."""
        fields = self.fields.get(case_name, {})
        worst_absolute = max(
            (
                values["worst_absolute"]
                for values in fields.values()
                if values["worst_absolute"] is not None
            ),
            key=lambda sample: sample["absolute_difference"],
            default=None,
        )
        worst_relative = max(
            (
                values["worst_relative"]
                for values in fields.values()
                if values["worst_relative"] is not None
            ),
            key=lambda sample: sample["relative_difference"],
            default=None,
        )

        if worst_absolute is not None and worst_relative is not None:
            return [
                self.format_difference("absolute", worst_absolute),
                self.format_difference("relative", worst_relative),
            ]
        if fields:
            return [
                "  \t largest absolute difference: 0 (all compared numerical values match)",
                "  \t largest relative difference: 0 (all compared numerical values match)",
            ]

        issues = [issue for issue in self.issues if issue["case"] == case_name]
        if issues:
            issue = issues[0]
            return [
                "  \t largest numerical differences: unavailable "
                f"({issue['path']}: {issue['message']})"
            ]
        return ["  \t largest numerical differences: no numerical outputs were compared"]

    @staticmethod
    def format_difference(kind: str, sample: dict[str, Any]) -> str:
        """Format one largest-difference sample for the console summary."""
        difference_key = f"{kind}_difference"
        difference = sample[difference_key]
        return (
            f"  \t largest {kind} difference: {difference:.6g} at "
            f"{sample['output']}:{sample['path']} "
            f"(actual {sample['actual']:.6g}, reference {sample['reference']:.6g})"
        )

    def write(self, json_path: Path) -> None:
        """Write machine-readable and human-readable calibration summaries."""
        json_path.parent.mkdir(parents=True, exist_ok=True)
        cases = []
        for case_name, case_fields in sorted(self.fields.items()):
            fields = [
                {"field": path, **values}
                for path, values in sorted(case_fields.items())
                if values["different_count"] != 0
            ]
            cases.append({"case": case_name, "fields": fields})
        report = {
            "schema_version": 1,
            "cases": cases,
            "issues": self.issues,
        }
        json_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

        markdown_path = json_path.with_suffix(".md")
        lines = ["# HERCULES tolerance calibration report", ""]
        lines.append(
            "This report records numerical differences between generated and reference outputs. "
            "It does not change the regression pass/fail criteria."
        )
        for case in cases:
            lines.extend(["", f"## {case['case']}", ""])
            if not case["fields"]:
                lines.append("No numerical differences were recorded.")
                continue
            lines.extend(
                [
                    "| Field | Required relative tolerance | Max relative difference | "
                    "Max absolute difference | Configured relative tolerance | "
                    "Exceeds configured tolerance |",
                    "| --- | ---: | ---: | ---: | ---: | ---: |",
                ]
            )
            for values in case["fields"]:
                relative = values["max_relative_difference"]
                relative_text = "n/a" if relative is None else f"{relative:.6g}"
                lines.append(
                    "| {field} | {required:.6g} | {relative} | {absolute:.6g} | "
                    "{rtol:.6g} | {exceeds} |".format(
                        field=values["field"],
                        required=values["required_rtol_at_configured_atol"],
                        relative=relative_text,
                        absolute=values["max_absolute_difference"],
                        rtol=values["rtol"],
                        exceeds=values["exceeds_configured_count"],
                    )
                )
        if self.issues:
            lines.extend(["", "## Structural issues", ""])
            for issue in self.issues:
                lines.append(
                    f"- {issue['case']}/{issue['output']}: {issue['path']}: {issue['message']}"
                )
        markdown_path.write_text("\n".join(lines) + "\n")


def ignore_gravitational_moment_index(path: str, index: tuple[int, ...]) -> bool:
    """Ignore numerical comparisons for gravitational moments above J[4]."""
    return (
        path.endswith(".Js")
        and len(index) == 1
        and index[0] > MAX_TESTED_GRAVITATIONAL_MOMENT_ORDER
    )


def collect_tolerance_measurements(
    actual: Any,
    reference: Any,
    path: str,
    report: ToleranceReport,
    *,
    case_name: str,
    output_name: str,
    rtol: float,
    atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
    negligible_incremental_density: float | None,
) -> None:
    """Collect all numerical differences using the same traversal as comparison."""
    if path in IGNORED_FIELDS:
        return

    if isinstance(reference, np.ndarray):
        if not isinstance(actual, np.ndarray) or actual.shape != reference.shape:
            report.add_issue(case_name, output_name, path, "array type or shape differs")
            return
        rtol, atol = tolerance_for_path(path, rtol, atol, field_tolerances)
        if np.issubdtype(reference.dtype, np.floating):
            for index in np.ndindex(reference.shape):
                if ignore_gravitational_moment_index(path, index):
                    continue
                index_label = "".join(f"[{value}]" for value in index)
                report.record(
                    case_name,
                    output_name,
                    f"{path}{index_label}",
                    float(actual[index]),
                    float(reference[index]),
                    rtol,
                    atol,
                )
        elif not np.array_equal(actual, reference):
            report.add_issue(case_name, output_name, path, "non-floating array differs")
        return

    if hasattr(reference, "__dict__"):
        if not hasattr(actual, "__dict__"):
            report.add_issue(case_name, output_name, path, "object type differs")
            return
        actual_fields = vars(actual)
        reference_fields = vars(reference)
        ignored_names: set[str] = set()
        if (
            negligible_incremental_density is not None
            and {"rho", "M", "I"}.issubset(actual_fields)
            and {"rho", "M", "I"}.issubset(reference_fields)
            and isinstance(actual_fields["rho"], Real)
            and isinstance(reference_fields["rho"], Real)
            and max(abs(actual_fields["rho"]), abs(reference_fields["rho"]))
            <= negligible_incremental_density
        ):
            ignored_names = {"M", "I"}
        for name in sorted(set(actual_fields) | set(reference_fields)):
            field_path = f"{path}.{name}" if path else name
            if field_path in IGNORED_FIELDS or name in ignored_names:
                continue
            if name not in actual_fields or name not in reference_fields:
                report.add_issue(case_name, output_name, field_path, "field differs")
                continue
            collect_tolerance_measurements(
                actual_fields[name],
                reference_fields[name],
                field_path,
                report,
                case_name=case_name,
                output_name=output_name,
                rtol=rtol,
                atol=atol,
                field_tolerances=field_tolerances,
                negligible_incremental_density=negligible_incremental_density,
            )
        return

    if isinstance(reference, (list, tuple)):
        if not isinstance(actual, type(reference)) or len(actual) != len(reference):
            report.add_issue(case_name, output_name, path, "sequence type or length differs")
            return
        for index, reference_item in enumerate(reference):
            collect_tolerance_measurements(
                actual[index],
                reference_item,
                f"{path}[{index}]",
                report,
                case_name=case_name,
                output_name=output_name,
                rtol=rtol,
                atol=atol,
                field_tolerances=field_tolerances,
                negligible_incremental_density=negligible_incremental_density,
            )
        return

    if isinstance(reference, Real) and not isinstance(reference, Integral):
        rtol, atol = tolerance_for_path(path, rtol, atol, field_tolerances)
        if not isinstance(actual, Real):
            report.add_issue(case_name, output_name, path, "floating-point type differs")
        else:
            report.record(
                case_name,
                output_name,
                path,
                float(actual),
                float(reference),
                rtol,
                atol,
            )
        return

    if actual != reference:
        report.add_issue(case_name, output_name, path, "non-floating value differs")


def read_hercules_output(path: Path) -> HerculesOutput:
    """Read one output using the structures shared with HERCULES analysis scripts."""
    params = HERCULES_parameters()
    planet = HERCULES_planet()

    with path.open("rb") as output_file:
        format_bytes = output_file.read(4)
        if len(format_bytes) != 4:
            raise ValueError(f"{path}: file is too short to contain a HERCULES output")

        params.flag_output_format = struct.unpack("i", format_bytes)[0]
        params.read_binary(output_file)
        planet.read_binary(
            output_file,
            params.flag_output_format,
            params.thermo_var_output,
        )

        if output_file.read(1):
            raise ValueError(f"{path}: unread data remains after the HERCULES structure")

    return HerculesOutput(params=params, planet=planet)


def compare_outputs(
    actual_path: Path,
    reference_path: Path,
    *,
    rtol: float,
    atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
    negligible_incremental_density: float | None,
) -> list[str]:
    actual = read_hercules_output(actual_path)
    reference = read_hercules_output(reference_path)
    failures: list[str] = []
    compare_structure(
        actual,
        reference,
        "",
        failures,
        rtol=rtol,
        atol=atol,
        field_tolerances=field_tolerances,
        negligible_incremental_density=negligible_incremental_density,
    )
    return failures


def validate_material_masses(
    output: HerculesOutput,
    *,
    rtol: float,
    atol: float,
) -> list[str]:
    """Check conserved material masses independently from the stored total mass."""
    if output.params.flag_Mconc not in (1, 2):
        return []

    planet = output.planet
    failures: list[str] = []
    if len(planet.layers) != planet.Nlayer:
        return [
            f"planet.layers: length differs, got {len(planet.layers)}, "
            f"expected {planet.Nlayer}"
        ]
    if planet.real_rho.size != planet.Nlayer:
        return [
            f"planet.real_rho: length differs, got {planet.real_rho.size}, "
            f"expected {planet.Nlayer}"
        ]
    if planet.flag_material.size != planet.Nlayer:
        return [
            f"planet.flag_material: length differs, got {planet.flag_material.size}, "
            f"expected {planet.Nlayer}"
        ]
    if planet.M_materials.size != planet.Nmaterial:
        return [
            f"planet.M_materials: length differs, got {planet.M_materials.size}, "
            f"expected {planet.Nmaterial}"
        ]

    calculated_masses = np.zeros(planet.Nmaterial)
    for layer_index in range(planet.Nlayer):
        material_index = int(planet.flag_material[layer_index])
        if material_index < 0 or material_index >= planet.Nmaterial:
            failures.append(
                f"planet.flag_material[{layer_index}]: got {material_index}, "
                f"expected a value from 0 to {planet.Nmaterial - 1}"
            )
            continue

        outer_volume = planet.layers[layer_index].Vol
        inner_volume = (
            planet.layers[layer_index + 1].Vol
            if layer_index + 1 < planet.Nlayer
            else 0.0
        )
        calculated_masses[material_index] += (
            outer_volume - inner_volume
        ) * planet.real_rho[layer_index]

    if failures:
        return failures

    for material_index, (calculated, target) in enumerate(
        zip(calculated_masses, planet.M_materials)
    ):
        if not floats_close(float(calculated), float(target), rtol=rtol, atol=atol):
            failures.append(
                format_float_difference(
                    f"planet.calculated_material_mass[{material_index}]",
                    float(calculated),
                    float(target),
                    rtol,
                    atol,
                )
            )

    return failures


def validate_finite_values(value: Any, path: str, failures: list[str]) -> None:
    """Report non-finite scalar and array values stored in an output structure."""
    if isinstance(value, np.ndarray):
        if np.issubdtype(value.dtype, np.floating):
            for index_array in np.argwhere(~np.isfinite(value))[:5]:
                index = tuple(int(item) for item in index_array)
                index_label = "".join(f"[{item}]" for item in index)
                failures.append(f"{path}{index_label}: non-finite value")
        return
    if hasattr(value, "__dict__"):
        for name, item in vars(value).items():
            item_path = f"{path}.{name}" if path else name
            validate_finite_values(item, item_path, failures)
        return
    if isinstance(value, (list, tuple)):
        for index, item in enumerate(value):
            validate_finite_values(item, f"{path}[{index}]", failures)
        return
    if isinstance(value, Real) and not isinstance(value, Integral) and not math.isfinite(value):
        failures.append(f"{path}: non-finite value")


def validate_structure_invariants(
    output: HerculesOutput,
    *,
    final_output: bool,
    rtol: float,
    atol: float,
) -> list[str]:
    """Check exact structural relationships and conserved final quantities."""
    planet = output.planet
    params = output.params
    failures: list[str] = []
    validate_finite_values(output, "", failures)

    if len(planet.layers) != planet.Nlayer:
        failures.append(
            f"planet.layers: length differs, got {len(planet.layers)}, expected {planet.Nlayer}"
        )
        return failures
    if planet.Nlayer <= 0:
        failures.append("planet.Nlayer: expected a positive layer count")
        return failures

    outer_xi = planet.layers[0].xi
    if outer_xi.size != planet.Nmu:
        failures.append(
            f"planet.layers[0].xi: length differs, got {outer_xi.size}, expected {planet.Nmu}"
        )
    elif not floats_close(
        float(planet.aspect), float(outer_xi[-1]), rtol=INVARIANT_RTOL, atol=INVARIANT_ATOL
    ):
        failures.append(
            format_float_difference(
                "planet.aspect_from_outer_xi",
                float(planet.aspect),
                float(outer_xi[-1]),
                INVARIANT_RTOL,
                INVARIANT_ATOL,
            )
        )

    for layer_index, layer in enumerate(planet.layers):
        if layer.xi.size != planet.Nmu:
            failures.append(
                f"planet.layers[{layer_index}].xi: length differs, "
                f"got {layer.xi.size}, expected {planet.Nmu}"
            )
            continue
        expected_b = float(layer.a) * float(layer.xi[-1])
        if not floats_close(float(layer.b), expected_b, rtol=INVARIANT_RTOL, atol=INVARIANT_ATOL):
            failures.append(
                format_float_difference(
                    f"planet.layers[{layer_index}].b_from_a_xi",
                    float(layer.b),
                    expected_b,
                    INVARIANT_RTOL,
                    INVARIANT_ATOL,
                )
            )

    if final_output and params.flag_Mconc in (1, 2):
        if not floats_close(float(planet.Mtot), float(planet.Mtot_tar), rtol=rtol, atol=atol):
            failures.append(
                format_float_difference(
                    "planet.total_mass_conservation",
                    float(planet.Mtot),
                    float(planet.Mtot_tar),
                    rtol,
                    atol,
                )
            )
    if final_output and params.flag_Lconc == 1:
        if not floats_close(float(planet.Ltot), float(planet.Ltot_tar), rtol=rtol, atol=atol):
            failures.append(
                format_float_difference(
                    "planet.total_AM_conservation",
                    float(planet.Ltot),
                    float(planet.Ltot_tar),
                    rtol,
                    atol,
                )
            )
    return failures


def validate_restart_resampling(
    source: HerculesOutput, output: HerculesOutput
) -> list[str]:
    """Check the material-by-material restart interpolation in an initial output."""
    source_planet = source.planet
    planet = output.planet
    failures: list[str] = []

    if source_planet.Nmaterial != planet.Nmaterial:
        return [
            "restart resampling: source and output have different numbers of materials"
        ]

    source_start = 0
    target_start = 0
    for material_index in range(planet.Nmaterial):
        source_count = int(source_planet.material_lay[material_index])
        target_count = int(planet.material_lay[material_index])
        source_end = source_start + source_count
        target_end = target_start + target_count
        if source_count <= 0 or target_count <= 0:
            failures.append(
                f"restart resampling material {material_index}: non-positive layer count"
            )
            break

        source_a = np.asarray(
            [layer.a for layer in source_planet.layers[source_start:source_end]], dtype=float
        )
        if target_count == 1:
            expected_a = source_a[:1]
        else:
            expected_a = np.linspace(source_a[0], source_a[-1], target_count)
        actual_a = np.asarray(
            [layer.a for layer in planet.layers[target_start:target_end]], dtype=float
        )
        if not np.allclose(actual_a, expected_a, rtol=INVARIANT_RTOL, atol=INVARIANT_ATOL):
            failures.append(
                format_float_difference(
                    f"restart resampling material {material_index}: outer radius",
                    float(actual_a[np.argmax(np.abs(actual_a - expected_a))]),
                    float(expected_a[np.argmax(np.abs(actual_a - expected_a))]),
                    INVARIANT_RTOL,
                    INVARIANT_ATOL,
                )
            )

        source_real_rho = source_planet.real_rho[source_start:source_end]
        source_dpdr = source_planet.dpdr[source_start:source_end]
        source_omega = np.asarray(
            [layer.omega for layer in source_planet.layers[source_start:source_end]], dtype=float
        )
        expected_real_rho = np.interp(expected_a, source_a[::-1], source_real_rho[::-1])
        expected_dpdr = np.interp(expected_a, source_a[::-1], source_dpdr[::-1])
        expected_omega = np.interp(expected_a, source_a[::-1], source_omega[::-1])
        profile_checks = (
            ("real_rho", planet.real_rho[target_start:target_end], expected_real_rho),
            ("dpdr", planet.dpdr[target_start:target_end], expected_dpdr),
            (
                "omega",
                np.asarray(
                    [layer.omega for layer in planet.layers[target_start:target_end]], dtype=float
                ),
                expected_omega,
            ),
        )
        for name, actual_values, expected_values in profile_checks:
            if not np.allclose(
                actual_values, expected_values, rtol=INVARIANT_RTOL, atol=INVARIANT_ATOL
            ):
                worst_index = int(np.argmax(np.abs(actual_values - expected_values)))
                failures.append(
                    format_float_difference(
                        f"restart resampling material {material_index}: {name}[{worst_index}]",
                        float(actual_values[worst_index]),
                        float(expected_values[worst_index]),
                        INVARIANT_RTOL,
                        INVARIANT_ATOL,
                    )
                )

        for target_local_index, target_layer in enumerate(
            planet.layers[target_start:target_end]
        ):
            expected_xi_at_source_surfaces = np.asarray(
                [
                    np.interp(
                        target_layer.mu, source_layer.mu, source_layer.xi
                    )
                    for source_layer in source_planet.layers[source_start:source_end]
                ]
            )
            expected_xi = np.asarray(
                [
                    np.interp(
                        expected_a[target_local_index],
                        source_a[::-1],
                        expected_xi_at_source_surfaces[:, mu_index][::-1],
                    )
                    for mu_index in range(planet.Nmu)
                ]
            )
            if not np.allclose(
                target_layer.xi, expected_xi, rtol=INVARIANT_RTOL, atol=INVARIANT_ATOL
            ):
                worst_mu_index = int(np.argmax(np.abs(target_layer.xi - expected_xi)))
                failures.append(
                    format_float_difference(
                        "restart resampling material "
                        f"{material_index}: xi[{target_local_index}][{worst_mu_index}]",
                        float(target_layer.xi[worst_mu_index]),
                        float(expected_xi[worst_mu_index]),
                        INVARIANT_RTOL,
                        INVARIANT_ATOL,
                    )
                )

        source_start = source_end
        target_start = target_end

    return failures


def validate_constant_material_density_initialization(
    output: HerculesOutput,
    *,
    rtol: float,
    atol: float,
) -> list[str]:
    """Check the piecewise-constant physical-density spheroid initialization."""
    if output.params.flag_start != 2:
        return []

    planet = output.planet
    failures: list[str] = []
    if output.params.flag_Mconc not in (1, 2):
        return ["constant material-density initialization requires flag_Mconc=1 or 2"]
    if len(planet.layers) != planet.Nlayer:
        return [
            f"constant material-density initialization: got {len(planet.layers)} layers, "
            f"expected {planet.Nlayer}"
        ]
    if planet.material_lay.size != planet.Nmaterial:
        return [
            "constant material-density initialization: material_lay length differs from "
            "Nmaterial"
        ]
    if planet.M_materials.size != planet.Nmaterial:
        return [
            "constant material-density initialization: M_materials length differs from "
            "Nmaterial"
        ]

    outside = 0
    rho_outside = 0.0
    for material_index in range(planet.Nmaterial):
        layer_count = int(planet.material_lay[material_index])
        inside = outside + layer_count
        if layer_count <= 0 or inside > planet.Nlayer:
            failures.append(
                "constant material-density initialization: invalid layer count for "
                f"material {material_index}"
            )
            break

        inner_volume = 0.0 if inside == planet.Nlayer else planet.layers[inside].Vol
        material_volume = planet.layers[outside].Vol - inner_volume
        if not math.isfinite(material_volume) or material_volume <= 0.0:
            failures.append(
                "constant material-density initialization: invalid volume for "
                f"material {material_index}"
            )
            break

        expected_density = planet.M_materials[material_index] / material_volume
        for layer_index in range(outside, inside):
            if not floats_close(
                float(planet.real_rho[layer_index]),
                float(expected_density),
                rtol=rtol,
                atol=atol,
            ):
                failures.append(
                    format_float_difference(
                        "constant material-density initialization: "
                        f"real_rho[{layer_index}]",
                        float(planet.real_rho[layer_index]),
                        float(expected_density),
                        rtol,
                        atol,
                    )
                )

            expected_increment = (
                expected_density - rho_outside if layer_index == outside else 0.0
            )
            if not floats_close(
                float(planet.layers[layer_index].rho),
                float(expected_increment),
                rtol=rtol,
                atol=atol,
            ):
                failures.append(
                    format_float_difference(
                        "constant material-density initialization: "
                        f"layers[{layer_index}].rho",
                        float(planet.layers[layer_index].rho),
                        float(expected_increment),
                        rtol,
                        atol,
                    )
                )

        rho_outside = expected_density
        outside = inside

    if outside != planet.Nlayer:
        failures.append(
            "constant material-density initialization: material layers do not cover "
            "the planet"
        )
    failures.extend(validate_material_masses(output, rtol=rtol, atol=atol))
    return failures


def compare_structure(
    actual: Any,
    reference: Any,
    path: str,
    failures: list[str],
    *,
    rtol: float,
    atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
    negligible_incremental_density: float | None,
) -> None:
    if path in IGNORED_FIELDS or len(failures) >= MAX_REPORTED_DIFFERENCES:
        return

    if isinstance(reference, np.ndarray):
        compare_array(
            actual,
            reference,
            path,
            failures,
            rtol=rtol,
            atol=atol,
            field_tolerances=field_tolerances,
        )
        return

    if hasattr(reference, "__dict__"):
        if not hasattr(actual, "__dict__"):
            failures.append(f"{path}: got {type(actual).__name__}, expected an object")
            return
        ignored_names: set[str] = set()
        actual_fields = vars(actual)
        reference_fields = vars(reference)
        if (
            negligible_incremental_density is not None
            and {"rho", "M", "I"}.issubset(actual_fields)
            and {"rho", "M", "I"}.issubset(reference_fields)
            and isinstance(actual_fields["rho"], Real)
            and isinstance(reference_fields["rho"], Real)
            and max(abs(actual_fields["rho"]), abs(reference_fields["rho"]))
            <= negligible_incremental_density
        ):
            # These values are proportional to an increment that is negligible
            # compared with the physical density of the corresponding layer.
            ignored_names = {"M", "I"}
        compare_fields(
            actual_fields,
            reference_fields,
            path,
            failures,
            rtol=rtol,
            atol=atol,
            field_tolerances=field_tolerances,
            negligible_incremental_density=negligible_incremental_density,
            ignored_names=ignored_names,
        )
        return

    if isinstance(reference, (list, tuple)):
        if not isinstance(actual, type(reference)):
            failures.append(
                f"{path}: got {type(actual).__name__}, expected {type(reference).__name__}"
            )
            return
        if len(actual) != len(reference):
            failures.append(f"{path}: length differs, got {len(actual)}, expected {len(reference)}")
            return
        for index, reference_item in enumerate(reference):
            compare_structure(
                actual[index],
                reference_item,
                f"{path}[{index}]",
                failures,
                rtol=rtol,
                atol=atol,
                field_tolerances=field_tolerances,
                negligible_incremental_density=negligible_incremental_density,
            )
        return

    if isinstance(reference, Real) and not isinstance(reference, Integral):
        rtol, atol = tolerance_for_path(path, rtol, atol, field_tolerances)
        if not isinstance(actual, Real) or not floats_close(
            float(actual), float(reference), rtol=rtol, atol=atol
        ):
            failures.append(
                format_float_difference(path, float(actual), float(reference), rtol, atol)
                if isinstance(actual, Real)
                else f"{path}: got {actual!r}, expected {reference!r}"
            )
        return

    if actual != reference:
        failures.append(f"{path}: got {actual!r}, expected {reference!r}")


def compare_fields(
    actual: dict[str, Any],
    reference: dict[str, Any],
    path: str,
    failures: list[str],
    *,
    rtol: float,
    atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
    negligible_incremental_density: float | None,
    ignored_names: set[str],
) -> None:
    actual_names = set(actual)
    reference_names = set(reference)
    for name in sorted(actual_names | reference_names):
        field_path = f"{path}.{name}" if path else name
        if field_path in IGNORED_FIELDS or name in ignored_names:
            continue
        if name not in actual:
            failures.append(f"{field_path}: missing field")
        elif name not in reference:
            failures.append(f"{field_path}: unexpected field")
        else:
            compare_structure(
                actual[name],
                reference[name],
                field_path,
                failures,
                rtol=rtol,
                atol=atol,
                field_tolerances=field_tolerances,
                negligible_incremental_density=negligible_incremental_density,
            )
        if len(failures) >= MAX_REPORTED_DIFFERENCES:
            return


def compare_array(
    actual: Any,
    reference: np.ndarray,
    path: str,
    failures: list[str],
    *,
    rtol: float,
    atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
) -> None:
    if not isinstance(actual, np.ndarray):
        failures.append(f"{path}: got {type(actual).__name__}, expected numpy.ndarray")
        return
    if actual.shape != reference.shape:
        failures.append(f"{path}: shape differs, got {actual.shape}, expected {reference.shape}")
        return

    rtol, atol = tolerance_for_path(path, rtol, atol, field_tolerances)
    if np.issubdtype(reference.dtype, np.floating):
        equal = np.isclose(actual, reference, rtol=rtol, atol=atol, equal_nan=True)
    else:
        equal = actual == reference

    for index_array in np.argwhere(~equal):
        index = tuple(int(value) for value in index_array)
        if ignore_gravitational_moment_index(path, index):
            continue
        index_label = "".join(f"[{value}]" for value in index)
        actual_value = actual[index]
        reference_value = reference[index]
        if np.issubdtype(reference.dtype, np.floating):
            failures.append(
                format_float_difference(
                    f"{path}{index_label}",
                    float(actual_value),
                    float(reference_value),
                    rtol,
                    atol,
                )
            )
        else:
            failures.append(
                f"{path}{index_label}: got {actual_value!r}, expected {reference_value!r}"
            )
        if len(failures) >= MAX_REPORTED_DIFFERENCES:
            return


def tolerance_for_path(
    path: str,
    default_rtol: float,
    default_atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
) -> tuple[float, float]:
    """Return the most specific configured tolerance that applies to ``path``."""
    normalized_path = re.sub(r"\[\d+\]", "[]", path)
    matches = [
        tolerance
        for tolerance in field_tolerances
        if any(
            candidate == tolerance.path
            or candidate.startswith(f"{tolerance.path}.")
            or candidate.startswith(f"{tolerance.path}[")
            for candidate in (path, normalized_path)
        )
    ]
    if not matches:
        return default_rtol, default_atol
    tolerance = max(matches, key=lambda candidate: len(candidate.path))
    return tolerance.rtol, tolerance.atol


def floats_close(actual: float, reference: float, *, rtol: float, atol: float) -> bool:
    if math.isnan(reference):
        return math.isnan(actual)
    return math.isclose(actual, reference, rel_tol=rtol, abs_tol=atol)


def format_float_difference(
    path: str,
    actual: float,
    reference: float,
    rtol: float,
    atol: float,
) -> str:
    tolerance = max(atol, rtol * max(abs(actual), abs(reference)))
    return (
        f"{path}: got {actual:.17g}, expected {reference:.17g}, "
        f"difference {abs(actual - reference):.3g} > tolerance {tolerance:.3g}"
    )


def prepare_workdir(case: RegressionCase, workdir: Path) -> None:
    skip_names = {"Output", "Output_ref", "_last_test_run", "hercules"}
    for item in case.path.iterdir():
        if item.name in skip_names or item.name.endswith("~"):
            continue
        target = workdir / item.name
        if item.is_dir():
            shutil.copytree(item, target, ignore=shutil.ignore_patterns("Output", "Output_ref"))
        elif item.is_file():
            shutil.copy2(item, target)
    (workdir / "Output").mkdir()


def reference_files(case: RegressionCase) -> Iterable[Path]:
    reference_dir = case.path / "Output_ref"
    return sorted(path for path in reference_dir.iterdir() if path.is_file())


def output_name_failures(
    case: RegressionCase,
    reference_names: set[str],
    actual_names: set[str],
    *,
    update_references: bool,
) -> list[str]:
    """Check output names, allowing explicitly optional boundary structures."""
    failures: list[str] = []
    optional_names = set(case.optional_reference_outputs)
    unknown_optional_names = optional_names - reference_names
    for name in sorted(unknown_optional_names):
        failures.append(f"{case.name}: optional reference output {name} does not exist")

    required_names = reference_names if update_references else reference_names - optional_names
    for missing_name in sorted(required_names - actual_names):
        failures.append(f"{case.name}: missing output {missing_name}")
    for extra_name in sorted(actual_names - reference_names):
        failures.append(f"{case.name}: unexpected output {extra_name}")
    return failures


def run_case(
    case: RegressionCase,
    *,
    executable: Path,
    mass_rtol: float,
    mass_atol: float,
    output_rtol: float,
    output_atol: float,
    field_tolerances: tuple[FieldTolerance, ...],
    keep_workdir: bool,
    run_only: bool,
    update_references: bool,
    tolerance_report: ToleranceReport | None,
) -> list[str]:
    failures: list[str] = []

    with tempfile.TemporaryDirectory(prefix="hercules-regression-") as temp_name:
        workdir = Path(temp_name)
        prepare_workdir(case, workdir)

        command = [str(executable), "-if", case.input_file, "-iv", case.input_version]
        result = subprocess.run(
            command,
            cwd=workdir,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=case.timeout_seconds,
            check=False,
        )

        if result.returncode != 0:
            failures.append(f"{case.name}: HERCULES exited with status {result.returncode}")
            failures.extend(indent_output("stdout", result.stdout))
            failures.extend(indent_output("stderr", result.stderr))
            if tolerance_report is not None:
                tolerance_report.add_issue(
                    case.name,
                    case.input_file,
                    "calculation",
                    f"HERCULES exited with status {result.returncode}",
                )
        elif result.stderr.strip() and not run_only:
            failures.append(f"{case.name}: HERCULES wrote unexpected stderr output")
            failures.extend(indent_output("stderr", result.stderr))

        if result.returncode == 0 and not run_only:
            reference_paths = list(reference_files(case))
            actual_names = {
                path.name for path in (workdir / "Output").iterdir() if path.is_file()
            }
            reference_names = {path.name for path in reference_paths}
            name_failures = output_name_failures(
                case,
                reference_names,
                actual_names,
                update_references=update_references,
            )
            failures.extend(name_failures)
            if tolerance_report is not None:
                for failure in name_failures:
                    tolerance_report.add_issue(
                        case.name,
                        "Output",
                        "output structure",
                        failure.removeprefix(f"{case.name}: "),
                    )

            if not failures:
                for reference_path in reference_paths:
                    actual_path = workdir / "Output" / reference_path.name
                    if not actual_path.exists():
                        continue
                    try:
                        actual_output = read_hercules_output(actual_path)
                        # Initial structures are guesses. In particular, restart
                        # resampling changes the discrete shell quadrature before
                        # the mass-control iteration restores the target masses.
                        actual_mass_failures = (
                            validate_material_masses(
                                actual_output,
                                rtol=mass_rtol,
                                atol=mass_atol,
                            )
                            if actual_path.name.endswith("_final")
                            else []
                        )
                    except (OSError, ValueError, struct.error) as error:
                        failures.append(
                            f"{case.name}/{reference_path.name}: could not read generated output: {error}"
                        )
                        if tolerance_report is not None:
                            tolerance_report.add_issue(
                                case.name,
                                reference_path.name,
                                "generated output",
                                f"could not read generated output: {error}",
                            )
                        continue
                    actual_invariant_failures = validate_structure_invariants(
                        actual_output,
                        final_output=actual_path.name.endswith("_final"),
                        rtol=mass_rtol,
                        atol=mass_atol,
                    )
                    failures.extend(
                        f"{case.name}/{reference_path.name}: generated output mass check: {failure}"
                        for failure in actual_mass_failures
                    )
                    failures.extend(
                        f"{case.name}/{reference_path.name}: generated output invariant check: {failure}"
                        for failure in actual_invariant_failures
                    )
                    if (
                        case.restart_resampling_source is not None
                        and actual_path.name.endswith("_0")
                    ):
                        restart_source = read_hercules_output(
                            case.path / case.restart_resampling_source
                        )
                        restart_failures = validate_restart_resampling(
                            restart_source, actual_output
                        )
                        failures.extend(
                            f"{case.name}/{reference_path.name}: restart resampling check: {failure}"
                            for failure in restart_failures
                        )
                    if actual_path.name.endswith("_0"):
                        initialization_failures = (
                            validate_constant_material_density_initialization(
                                actual_output,
                                rtol=mass_rtol,
                                atol=mass_atol,
                            )
                        )
                        failures.extend(
                            f"{case.name}/{reference_path.name}: "
                            f"constant material-density initialization check: {failure}"
                            for failure in initialization_failures
                        )

                    reference_output: HerculesOutput | None = None
                    try:
                        reference_output = read_hercules_output(reference_path)
                    except (OSError, ValueError, struct.error) as error:
                        failures.append(
                            f"{case.name}/{reference_path.name}: could not compare: {error}"
                        )
                        if tolerance_report is not None:
                            tolerance_report.add_issue(
                                case.name,
                                reference_path.name,
                                "reference output",
                                f"could not read reference output: {error}",
                            )
                        continue

                    reference_mass_failures = (
                        validate_material_masses(
                            reference_output,
                            rtol=mass_rtol,
                            atol=mass_atol,
                        )
                        if reference_path.name.endswith("_final")
                        else []
                    )
                    reference_invariant_failures = validate_structure_invariants(
                        reference_output,
                        final_output=reference_path.name.endswith("_final"),
                        rtol=mass_rtol,
                        atol=mass_atol,
                    )
                    failures.extend(
                        f"{case.name}/{reference_path.name}: reference output mass check: {failure}"
                        for failure in reference_mass_failures
                    )
                    failures.extend(
                        f"{case.name}/{reference_path.name}: reference output invariant check: {failure}"
                        for failure in reference_invariant_failures
                    )
                    if reference_path.name.endswith("_0"):
                        reference_initialization_failures = (
                            validate_constant_material_density_initialization(
                                reference_output,
                                rtol=mass_rtol,
                                atol=mass_atol,
                            )
                        )
                        failures.extend(
                            f"{case.name}/{reference_path.name}: "
                            f"reference constant material-density initialization check: {failure}"
                            for failure in reference_initialization_failures
                        )

                    if tolerance_report is not None:
                        collect_tolerance_measurements(
                            actual_output,
                            reference_output,
                            "",
                            tolerance_report,
                            case_name=case.name,
                            output_name=reference_path.name,
                            rtol=output_rtol,
                            atol=output_atol,
                            field_tolerances=field_tolerances,
                            negligible_incremental_density=case.negligible_incremental_density,
                        )

                    if update_references:
                        continue

                    # A documented case exception only relaxes profile comparisons.
                    file_failures = compare_outputs(
                        actual_path,
                        reference_path,
                        rtol=output_rtol,
                        atol=output_atol,
                        field_tolerances=field_tolerances,
                        negligible_incremental_density=case.negligible_incremental_density,
                    )
                    failures.extend(
                        f"{case.name}/{reference_path.name}: {failure}"
                        for failure in file_failures
                    )

            if update_references and not failures:
                for reference_path in reference_paths:
                    shutil.copy2(workdir / "Output" / reference_path.name, reference_path)
                print(f"Updated reference outputs for {case.name}")

        if keep_workdir:
            kept_path = case.path / "_last_test_run"
            if kept_path.exists():
                shutil.rmtree(kept_path)
            shutil.copytree(workdir, kept_path)
            print(f"Kept {case.name} work directory at {kept_path}")

    if run_only:
        print("  \t largest numerical differences: not compared (--run-only)")
    elif tolerance_report is not None:
        for line in tolerance_report.case_difference_summary(case.name):
            print(line)

    return failures


def indent_output(label: str, output: str) -> list[str]:
    if not output.strip():
        return []
    lines = output.strip().splitlines()
    return [f"  {label}: {line}" for line in lines[-20:]]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, default=SOURCE_EXECUTABLE)
    parser.add_argument(
        "--rtol",
        type=float,
        help="Override relative tolerances for output comparisons and mass validation",
    )
    parser.add_argument(
        "--atol",
        type=float,
        help="Override absolute tolerances for output comparisons and mass validation",
    )
    parser.add_argument("--keep-workdir", action="store_true")
    parser.add_argument(
        "--run-only",
        action="store_true",
        help="Run calculations without numerical comparisons (for instrumented builds)",
    )
    parser.add_argument(
        "--update-references",
        action="store_true",
        help=(
            "Replace Output_ref files after verifying output names and generated material masses"
        ),
    )
    parser.add_argument(
        "--tolerance-report",
        type=Path,
        help=(
            "Write JSON and Markdown summaries of measured output variation without "
            "altering comparison tolerances"
        ),
    )
    parser.add_argument("cases", nargs="*", help="Optional case names to run")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.run_only and args.update_references:
        print("--run-only cannot be used with --update-references", file=sys.stderr)
        return 2
    executable = args.executable.resolve()
    if not executable.exists():
        print(f"HERCULES executable not found: {executable}", file=sys.stderr)
        print("Build it first with `make -C Source_code` or run `make test`.", file=sys.stderr)
        return 2

    selected_cases = [case for case in CASES if not args.cases or case.name in args.cases]
    unknown_cases = sorted(set(args.cases) - {case.name for case in CASES})
    if unknown_cases:
        print(f"Unknown regression case(s): {', '.join(unknown_cases)}", file=sys.stderr)
        return 2

    print(f"Running {len(selected_cases)} HERCULES regression test(s)")
    failures: list[str] = []
    tolerance_report = ToleranceReport()
    mass_rtol = args.rtol if args.rtol is not None else DEFAULT_RTOL
    mass_atol = args.atol if args.atol is not None else DEFAULT_ATOL
    for case in selected_cases:
        print(f"  {case.name}")
        # Command-line tolerances deliberately override all case-specific exceptions.
        output_rtol = (
            args.rtol
            if args.rtol is not None
            else case.output_rtol if case.output_rtol is not None else DEFAULT_RTOL
        )
        output_atol = (
            args.atol
            if args.atol is not None
            else case.output_atol if case.output_atol is not None else DEFAULT_ATOL
        )
        field_tolerances = (
            () if args.rtol is not None or args.atol is not None else case.field_tolerances
        )
        failures.extend(
            run_case(
                case,
                executable=executable,
                mass_rtol=mass_rtol,
                mass_atol=mass_atol,
                output_rtol=output_rtol,
                output_atol=output_atol,
                field_tolerances=field_tolerances,
                keep_workdir=args.keep_workdir,
                run_only=args.run_only,
                update_references=args.update_references,
                tolerance_report=tolerance_report,
            )
        )

    if args.tolerance_report is not None:
        tolerance_report_path = args.tolerance_report.resolve()
        tolerance_report.write(tolerance_report_path)
        print(f"Wrote tolerance calibration report to {tolerance_report_path}")

    if failures:
        print("\nFAILED")
        for failure in failures:
            print(f"- {failure}")
        return 1

    if args.run_only:
        print("\nAll calculations completed successfully")
    elif args.update_references:
        print("\nAll reference outputs updated successfully")
    else:
        print("\nAll regression tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
