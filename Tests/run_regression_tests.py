#!/usr/bin/env python3
"""Run HERCULES regression calculations and compare them to references."""

from __future__ import annotations

import argparse
import math
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from numbers import Integral, Real
from pathlib import Path
from typing import Any, Iterable

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SOURCE_EXECUTABLE = REPO_ROOT / "Source_code" / "hercules"
PYTHON_SCRIPTS = REPO_ROOT / "Python_scripts"
sys.path.insert(0, str(PYTHON_SCRIPTS))

from HERCULES_structures import HERCULES_parameters, HERCULES_planet  # noqa: E402
from regression_cases import CASES, FieldTolerance, RegressionCase  # noqa: E402


@dataclass(frozen=True)
class HerculesOutput:
    params: HERCULES_parameters
    planet: HERCULES_planet


IGNORED_FIELDS = {
    "params.flag_verbosity",
    "params.output_dir",
}
MAX_REPORTED_DIFFERENCES = 20
DEFAULT_RTOL = 1e-8
DEFAULT_ATOL = 1e-10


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
        elif result.stderr.strip() and not run_only:
            failures.append(f"{case.name}: HERCULES wrote unexpected stderr output")
            failures.extend(indent_output("stderr", result.stderr))

        if result.returncode == 0 and not run_only:
            reference_paths = list(reference_files(case))
            actual_names = {
                path.name for path in (workdir / "Output").iterdir() if path.is_file()
            }
            reference_names = {path.name for path in reference_paths}
            for missing_name in sorted(reference_names - actual_names):
                failures.append(f"{case.name}: missing output {missing_name}")
            for extra_name in sorted(actual_names - reference_names):
                failures.append(f"{case.name}: unexpected output {extra_name}")

            if not failures:
                for reference_path in reference_paths:
                    actual_path = workdir / "Output" / reference_path.name
                    try:
                        actual_output = read_hercules_output(actual_path)
                        actual_mass_failures = validate_material_masses(
                            actual_output,
                            rtol=mass_rtol,
                            atol=mass_atol,
                        )
                    except (OSError, ValueError, struct.error) as error:
                        failures.append(
                            f"{case.name}/{reference_path.name}: could not read generated output: {error}"
                        )
                        continue
                    failures.extend(
                        f"{case.name}/{reference_path.name}: generated output mass check: {failure}"
                        for failure in actual_mass_failures
                    )

                    if update_references:
                        continue

                    try:
                        reference_output = read_hercules_output(reference_path)
                        reference_mass_failures = validate_material_masses(
                            reference_output,
                            rtol=mass_rtol,
                            atol=mass_atol,
                        )
                        # A documented case exception only relaxes profile comparisons.
                        file_failures = compare_outputs(
                            actual_path,
                            reference_path,
                            rtol=output_rtol,
                            atol=output_atol,
                            field_tolerances=field_tolerances,
                            negligible_incremental_density=case.negligible_incremental_density,
                        )
                    except (OSError, ValueError, struct.error) as error:
                        failures.append(
                            f"{case.name}/{reference_path.name}: could not compare: {error}"
                        )
                        continue
                    failures.extend(
                        f"{case.name}/{reference_path.name}: reference output mass check: {failure}"
                        for failure in reference_mass_failures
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
            )
        )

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
