#!/usr/bin/env python3
"""Check input combinations that should fail before a HERCULES calculation."""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from regression_cases import CASES, RegressionCase
from run_regression_tests import read_hercules_output, reference_files


REPO_ROOT = Path(__file__).resolve().parents[1]
EXECUTABLE = REPO_ROOT / "Source_code" / "hercules"
def validation_case(tag: str) -> RegressionCase:
    """Return the one regression case registered for an input-validation role."""
    matches = [case for case in CASES if tag in case.validation_tags]
    if len(matches) != 1:
        raise ValueError(f"Expected one regression case tagged {tag!r}, found {len(matches)}")
    return matches[0]


BASE_CASE = validation_case("input_validation_baseline")
BASE_INPUT = BASE_CASE.path / BASE_CASE.input_file
MASS_CONSERVATION_CASE = validation_case("input_validation_mass_conservation")
MASS_CONSERVATION_INPUT = (
    MASS_CONSERVATION_CASE.path / MASS_CONSERVATION_CASE.input_file
)
MATERIAL_LAY_PATTERN = re.compile(
    r"(?m)^(?P<indent>[ \t]*)material_lay:[ \t]*\[(?P<values>[^\]]+)\]"
    r"(?P<comment>[ \t]*(?:#.*)?)$"
)
NMATERIAL_PATTERN = re.compile(
    r"(?m)^[ \t]*Nmaterial:[ \t]*(?P<count>\d+)[ \t]*(?:#.*)?$"
)
SCALAR_PATTERN = re.compile(
    r"(?m)^(?P<indent>[ \t]*)(?P<key>[A-Za-z_][A-Za-z0-9_]*):[ \t]*"
    r"(?P<value>[^#\r\n]*?)(?P<comment>[ \t]*(?:#.*)?)$"
)


def scalar_match(input_text: str, key: str, source: Path) -> re.Match[str]:
    """Return the uniquely defined scalar entry for ``key`` in an input file."""
    matches = [match for match in SCALAR_PATTERN.finditer(input_text) if match["key"] == key]
    if len(matches) != 1:
        raise ValueError(f"Expected one {key!r} entry in {source}, found {len(matches)}")
    return matches[0]


def replace_input_scalar(input_text: str, key: str, value: str, source: Path) -> str:
    """Replace a scalar input value without depending on its previous value."""
    match = scalar_match(input_text, key, source)
    replacement = f"{match['indent']}{key}:    {value}{match['comment']}"
    return input_text[: match.start()] + replacement + input_text[match.end() :]


def insert_input_scalar_after(
    input_text: str, anchor_key: str, key: str, value: str, source: Path
) -> str:
    """Insert an optional scalar using the indentation of a neighbouring entry."""
    match = scalar_match(input_text, anchor_key, source)
    addition = f"\n{match['indent']}{key}:    {value}"
    return input_text[: match.end()] + addition + input_text[match.end() :]


def replace_or_insert_input_scalar(
    input_text: str, anchor_key: str, key: str, value: str, source: Path
) -> str:
    """Set an optional scalar whether or not the baseline already defines it."""
    matches = [match for match in SCALAR_PATTERN.finditer(input_text) if match["key"] == key]
    if len(matches) == 1:
        return replace_input_scalar(input_text, key, value, source)
    if not matches:
        return insert_input_scalar_after(input_text, anchor_key, key, value, source)
    raise ValueError(f"Expected at most one {key!r} entry in {source}, found {len(matches)}")


def input_with_too_short_material_lay() -> tuple[str, str, int]:
    """Return an input with a one-entry material_lay array."""
    input_text = BASE_INPUT.read_text()
    material_lay_match = MATERIAL_LAY_PATTERN.search(input_text)
    nmaterial_match = NMATERIAL_PATTERN.search(input_text)
    if material_lay_match is None or nmaterial_match is None:
        raise ValueError(f"Could not read material_lay and Nmaterial from {BASE_INPUT}")

    values = [value.strip() for value in material_lay_match.group("values").split(",")]
    if len(values) < 2:
        raise ValueError(f"Expected material_lay in {BASE_INPUT} to have at least two entries")

    too_short_value = f"[{values[0]}]"
    replacement = (
        f"{material_lay_match.group('indent')}material_lay:    {too_short_value}"
        f"{material_lay_match.group('comment')}"
    )
    return (
        input_text[: material_lay_match.start()]
        + replacement
        + input_text[material_lay_match.end() :],
        too_short_value,
        int(nmaterial_match.group("count")),
    )


def input_for_restart(start_file: str | None = None) -> str:
    """Return the basic input with restart initialization selected."""
    input_text = replace_input_scalar(BASE_INPUT.read_text(), "flag_start", "1", BASE_INPUT)
    if start_file is not None:
        input_text = insert_input_scalar_after(
            input_text,
            "flag_start",
            "start_file",
            start_file,
            BASE_INPUT,
        )
    return input_text


def input_for_constant_material_density_without_mass_conservation() -> str:
    """Return an invalid constant-material-density initialization input."""
    input_text = replace_input_scalar(BASE_INPUT.read_text(), "flag_start", "2", BASE_INPUT)
    return replace_input_scalar(input_text, "flag_Mconc", "0", BASE_INPUT)


def run_hercules(
    workdir: Path,
    case: RegressionCase,
    input_file: str | None = None,
    *,
    extra_arguments: tuple[str, ...] = (),
) -> subprocess.CompletedProcess[str]:
    """Run HERCULES with the input in the supplied working directory."""
    return subprocess.run(
        [
            str(EXECUTABLE),
            *extra_arguments,
            "-if",
            input_file or case.input_file,
            "-iv",
            case.input_version,
        ],
        cwd=workdir,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )


def copy_case_support_files(case: RegressionCase, workdir: Path) -> None:
    """Copy the files a validation fixture needs apart from its input and outputs."""
    excluded_names = {case.input_file, "Output", "Output_ref", "_last_test_run", "hercules"}
    for item in case.path.iterdir():
        if item.name in excluded_names or item.name.endswith("~"):
            continue
        target = workdir / item.name
        if item.is_dir():
            shutil.copytree(item, target)
        elif item.is_file():
            shutil.copy2(item, target)


def require_clean_failure(
    result: subprocess.CompletedProcess[str], expected_error: str, label: str
) -> None:
    """Check that an invalid input failed with the expected message."""
    if result.returncode != 1:
        raise AssertionError(
            f"{label} returned {result.returncode}, expected 1\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    if expected_error not in result.stderr:
        raise AssertionError(
            f"{label} did not report the expected error\n"
            f"expected:\n{expected_error}\nstderr:\n{result.stderr}"
        )
    if "Segmentation fault" in result.stderr:
        raise AssertionError(
            f"{label} crashed instead of failing cleanly\nstderr:\n{result.stderr}"
        )


def check_missing_input_file(workdir: Path) -> None:
    """Check that a missing input file fails before file parsing."""
    missing_input = "missing_input.yml"
    result = run_hercules(workdir, BASE_CASE, missing_input)
    require_clean_failure(
        result,
        f"Error opening parameter file '{missing_input}'.",
        "Missing input file",
    )


def check_malformed_scalar(workdir: Path) -> None:
    """Check that an invalid scalar value is a fatal parser error."""
    input_path = workdir / BASE_CASE.input_file
    input_path.write_text(
        replace_input_scalar(
            BASE_INPUT.read_text(), "flag_run_mode", "not_an_int", BASE_INPUT
        )
    )
    result = run_hercules(workdir, BASE_CASE)
    require_clean_failure(
        result,
        "Tried parsing int 'Main:flag_run_mode' but found 'not_an_int'",
        "Malformed scalar",
    )


def check_invalid_shape_residual_tolerance(workdir: Path) -> None:
    """Check that a non-positive shape residual tolerance is rejected."""
    input_path = workdir / BASE_CASE.input_file
    input_path.write_text(
        replace_or_insert_input_scalar(
            BASE_INPUT.read_text(),
            "xi_toll",
            "xi_residual_toll",
            "0",
            BASE_INPUT,
        )
    )
    result = run_hercules(workdir, BASE_CASE)
    require_clean_failure(
        result,
        "HERCULES error: Iteration:xi_residual_toll must be finite and positive",
        "Invalid shape residual tolerance",
    )


def check_too_short_array(workdir: Path) -> None:
    """Check that arrays with too few entries are fatal parser errors."""
    input_path = workdir / BASE_CASE.input_file
    input_text, too_short_value, nmaterial = input_with_too_short_material_lay()
    input_path.write_text(input_text)
    result = run_hercules(workdir, BASE_CASE)
    require_clean_failure(
        result,
        (
            "Array 'Planet:material_lay' with value "
            f"'{too_short_value}' has too few values, expected {nmaterial}"
        ),
        "Too-short array",
    )


def check_missing_start_file(workdir: Path) -> None:
    """Check that restart initialization requires a start file."""
    input_path = workdir / BASE_CASE.input_file
    input_path.write_text(input_for_restart())
    result = run_hercules(workdir, BASE_CASE)

    expected_error = (
        "HERCULES error: Initialization:start_file must be specified when "
        "Initialization:flag_start=1"
    )
    require_clean_failure(result, expected_error, "Missing start file")
    if "Initialization:start_file:" in result.stderr:
        raise AssertionError(
            "The empty parser-default warning was still emitted\n"
            f"stderr:\n{result.stderr}"
        )


def check_constant_material_density_requires_mass_conservation(workdir: Path) -> None:
    """Check that constant material density requires a mass-control mode."""
    copy_case_support_files(BASE_CASE, workdir)
    (workdir / BASE_CASE.input_file).write_text(
        input_for_constant_material_density_without_mass_conservation()
    )
    result = run_hercules(workdir, BASE_CASE)
    require_clean_failure(
        result,
        "Error in input. Constant material-density initialization requires mass conservation.",
        "Constant material density without mass conservation",
    )


def check_supplied_start_file(workdir: Path) -> None:
    """Check that a matching-grid restart can be forced onto an equal radial grid."""
    restart_name = "restart_structure"
    final_references = [path for path in reference_files(BASE_CASE) if path.name.endswith("_final")]
    if len(final_references) != 1:
        raise ValueError(f"Expected one final reference output in {BASE_CASE.path / 'Output_ref'}")

    shutil.copy2(final_references[0], workdir / restart_name)
    copy_case_support_files(BASE_CASE, workdir)
    (workdir / "Output").mkdir()
    input_text = input_for_restart(restart_name)
    input_text = replace_or_insert_input_scalar(
        input_text, "flag_start", "flag_force_relayer", "1", BASE_INPUT
    )
    (workdir / BASE_CASE.input_file).write_text(input_text)

    result = run_hercules(workdir, BASE_CASE, extra_arguments=("-v",))
    if result.returncode != 0 or result.stderr.strip():
        raise AssertionError(
            f"Valid start file returned {result.returncode}, expected a quiet success\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    if "Forced relayer requested; resampling each material" not in result.stdout:
        raise AssertionError(
            "Forced relayering was not reported for a matching-grid restart\n"
            f"stdout:\n{result.stdout}"
        )

    initial_files = list((workdir / "Output").glob("*_0"))
    if len(initial_files) != 1:
        raise AssertionError(f"Expected one initial output, found {len(initial_files)}")
    start_output = read_hercules_output(workdir / restart_name)
    initial_output = read_hercules_output(initial_files[0])
    source_start = 0
    target_start = 0
    for material, count in enumerate(start_output.planet.material_lay):
        source_count = int(count)
        target_count = int(initial_output.planet.material_lay[material])
        if source_count != target_count:
            raise AssertionError("Restart fixture no longer has matching layer counts")
        source_radii = [
            layer.a
            for layer in start_output.planet.layers[source_start : source_start + source_count]
        ]
        expected_spacing = (
            (source_radii[-1] - source_radii[0]) / (target_count - 1)
            if target_count > 1
            else 0.0
        )
        for layer_index in range(target_count):
            expected_radius = source_radii[0] + layer_index * expected_spacing
            actual_radius = initial_output.planet.layers[target_start + layer_index].a
            if abs(actual_radius - expected_radius) > 1.0e-8:
                raise AssertionError(
                    "Forced relayering did not create an equally spaced material grid"
                )
        source_start += source_count
        target_start += target_count

    output_files = list((workdir / "Output").glob("*_final"))
    if len(output_files) != 1:
        raise AssertionError(f"Expected one final output, found {len(output_files)}")
    output = read_hercules_output(output_files[0])
    if output.params.start_file != restart_name:
        raise AssertionError(
            f"Output recorded start_file={output.params.start_file!r}, "
            f"expected {restart_name!r}"
        )


def check_main_iteration_limit(workdir: Path) -> None:
    """Check that an exhausted main iteration limit is a fatal error."""
    copy_case_support_files(BASE_CASE, workdir)
    (workdir / "Output").mkdir()
    (workdir / BASE_CASE.input_file).write_text(
        replace_input_scalar(BASE_INPUT.read_text(), "nint_max", "0", BASE_INPUT)
    )
    result = run_hercules(workdir, BASE_CASE)
    require_clean_failure(
        result,
        "HERCULES error: Main structure iteration did not converge",
        "Main iteration limit",
    )


def check_mass_iteration_limit(workdir: Path) -> None:
    """Check that an exhausted mass/AM iteration limit is a fatal error."""
    copy_case_support_files(MASS_CONSERVATION_CASE, workdir)
    (workdir / "Output").mkdir()
    (workdir / MASS_CONSERVATION_CASE.input_file).write_text(
        replace_input_scalar(
            MASS_CONSERVATION_INPUT.read_text(),
            "xi_nint_max",
            "0",
            MASS_CONSERVATION_INPUT,
        )
    )
    result = run_hercules(workdir, MASS_CONSERVATION_CASE)
    require_clean_failure(
        result,
        "HERCULES error: Mass/AM iteration did not converge",
        "Mass/AM iteration limit",
    )


def main() -> int:
    if not EXECUTABLE.exists():
        raise FileNotFoundError(f"HERCULES executable not found: {EXECUTABLE}")

    with tempfile.TemporaryDirectory(prefix="hercules-input-validation-") as temp_name:
        temp_root = Path(temp_name)
        missing_input_workdir = temp_root / "missing-input"
        malformed_scalar_workdir = temp_root / "malformed-scalar"
        invalid_shape_residual_tolerance_workdir = temp_root / "invalid-shape-residual-tolerance"
        too_short_array_workdir = temp_root / "too-short-array"
        missing_workdir = temp_root / "missing"
        constant_material_density_workdir = temp_root / "constant-material-density"
        valid_workdir = temp_root / "valid"
        iteration_limit_workdir = temp_root / "iteration-limit"
        mass_iteration_limit_workdir = temp_root / "mass-iteration-limit"
        missing_input_workdir.mkdir()
        malformed_scalar_workdir.mkdir()
        invalid_shape_residual_tolerance_workdir.mkdir()
        too_short_array_workdir.mkdir()
        missing_workdir.mkdir()
        constant_material_density_workdir.mkdir()
        valid_workdir.mkdir()
        iteration_limit_workdir.mkdir()
        mass_iteration_limit_workdir.mkdir()
        check_missing_input_file(missing_input_workdir)
        check_malformed_scalar(malformed_scalar_workdir)
        check_invalid_shape_residual_tolerance(invalid_shape_residual_tolerance_workdir)
        check_too_short_array(too_short_array_workdir)
        check_missing_start_file(missing_workdir)
        check_constant_material_density_requires_mass_conservation(
            constant_material_density_workdir
        )
        check_supplied_start_file(valid_workdir)
        check_main_iteration_limit(iteration_limit_workdir)
        check_mass_iteration_limit(mass_iteration_limit_workdir)

    print("All input validation tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
