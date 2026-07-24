#!/usr/bin/env python3
"""Check input combinations that should fail before a HERCULES calculation."""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from run_regression_tests import read_hercules_output


REPO_ROOT = Path(__file__).resolve().parents[1]
EXECUTABLE = REPO_ROOT / "Source_code" / "hercules"
BASE_CASE = (
    REPO_ROOT
    / "Tests"
    / "single_structure"
    / "simple_rho-p_profile"
)
BASE_INPUT = BASE_CASE / "HERCULES_input.yml"
MASS_CONSERVATION_CASE = (
    REPO_ROOT
    / "Tests"
    / "single_structure"
    / "mass_conservation_rho_scaling"
)
MASS_CONSERVATION_INPUT = MASS_CONSERVATION_CASE / "HERCULES_input.yml"
MATERIAL_LAY_PATTERN = re.compile(
    r"(?m)^(?P<indent>[ \t]*)material_lay:[ \t]*\[(?P<values>[^\]]+)\]"
    r"(?P<comment>[ \t]*(?:#.*)?)$"
)
NMATERIAL_PATTERN = re.compile(
    r"(?m)^[ \t]*Nmaterial:[ \t]*(?P<count>\d+)[ \t]*(?:#.*)?$"
)


def input_with_replacement(original: str, replacement: str) -> str:
    """Return the basic input with one exact text replacement."""
    input_text = BASE_INPUT.read_text()
    if input_text.count(original) != 1:
        raise ValueError(f"Expected one '{original}' entry in {BASE_INPUT}")
    return input_text.replace(original, replacement, 1)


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
    original = "    flag_start:    0"
    replacement = "    flag_start:    1"
    if start_file is not None:
        replacement += f"\n    start_file:    {start_file}"
    return input_with_replacement(original, replacement)


def run_hercules(
    workdir: Path, input_file: str = "HERCULES_input.yml"
) -> subprocess.CompletedProcess[str]:
    """Run HERCULES with the input in the supplied working directory."""
    return subprocess.run(
        [str(EXECUTABLE), "-if", input_file, "-iv", "2"],
        cwd=workdir,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )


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
    result = run_hercules(workdir, missing_input)
    require_clean_failure(
        result,
        f"Error opening parameter file '{missing_input}'.",
        "Missing input file",
    )


def check_malformed_scalar(workdir: Path) -> None:
    """Check that an invalid scalar value is a fatal parser error."""
    input_path = workdir / "HERCULES_input.yml"
    input_path.write_text(
        input_with_replacement(
            "    flag_run_mode:    0",
            "    flag_run_mode:    not_an_int",
        )
    )
    result = run_hercules(workdir)
    require_clean_failure(
        result,
        "Tried parsing int 'Main:flag_run_mode' but found 'not_an_int'",
        "Malformed scalar",
    )


def check_too_short_array(workdir: Path) -> None:
    """Check that arrays with too few entries are fatal parser errors."""
    input_path = workdir / "HERCULES_input.yml"
    input_text, too_short_value, nmaterial = input_with_too_short_material_lay()
    input_path.write_text(input_text)
    result = run_hercules(workdir)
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
    input_path = workdir / "HERCULES_input.yml"
    input_path.write_text(input_for_restart())
    result = run_hercules(workdir)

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


def check_supplied_start_file(workdir: Path) -> None:
    """Check that a supplied start file is retained and used."""
    restart_name = "restart_structure"
    reference_files = list((BASE_CASE / "Output_ref").glob("*_final"))
    if len(reference_files) != 1:
        raise ValueError(f"Expected one final reference output in {BASE_CASE / 'Output_ref'}")

    shutil.copy2(reference_files[0], workdir / restart_name)
    for eos_file in BASE_CASE.glob("HERCULES_EOS_*.txt"):
        shutil.copy2(eos_file, workdir / eos_file.name)
    (workdir / "Output").mkdir()
    (workdir / "HERCULES_input.yml").write_text(input_for_restart(restart_name))

    result = run_hercules(workdir)
    if result.returncode != 0 or result.stderr.strip():
        raise AssertionError(
            f"Valid start file returned {result.returncode}, expected a quiet success\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )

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
    for eos_file in BASE_CASE.glob("HERCULES_EOS_*.txt"):
        shutil.copy2(eos_file, workdir / eos_file.name)
    (workdir / "Output").mkdir()
    (workdir / "HERCULES_input.yml").write_text(
        input_with_replacement(
            "    nint_max:    500",
            "    nint_max:    0",
        )
    )
    result = run_hercules(workdir)
    require_clean_failure(
        result,
        "HERCULES error: Main structure iteration did not converge",
        "Main iteration limit",
    )


def check_mass_iteration_limit(workdir: Path) -> None:
    """Check that an exhausted mass/AM iteration limit is a fatal error."""
    for eos_file in MASS_CONSERVATION_CASE.glob("HERCULES_EOS_*.txt"):
        shutil.copy2(eos_file, workdir / eos_file.name)
    (workdir / "Output").mkdir()
    input_text = MASS_CONSERVATION_INPUT.read_text()
    original = "    xi_nint_max:    500"
    if input_text.count(original) != 1:
        raise ValueError(f"Expected one '{original}' entry in {MASS_CONSERVATION_INPUT}")
    (workdir / "HERCULES_input.yml").write_text(
        input_text.replace(original, "    xi_nint_max:    0", 1)
    )
    result = run_hercules(workdir)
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
        too_short_array_workdir = temp_root / "too-short-array"
        missing_workdir = temp_root / "missing"
        valid_workdir = temp_root / "valid"
        iteration_limit_workdir = temp_root / "iteration-limit"
        mass_iteration_limit_workdir = temp_root / "mass-iteration-limit"
        missing_input_workdir.mkdir()
        malformed_scalar_workdir.mkdir()
        too_short_array_workdir.mkdir()
        missing_workdir.mkdir()
        valid_workdir.mkdir()
        iteration_limit_workdir.mkdir()
        mass_iteration_limit_workdir.mkdir()
        check_missing_input_file(missing_input_workdir)
        check_malformed_scalar(malformed_scalar_workdir)
        check_too_short_array(too_short_array_workdir)
        check_missing_start_file(missing_workdir)
        check_supplied_start_file(valid_workdir)
        check_main_iteration_limit(iteration_limit_workdir)
        check_mass_iteration_limit(mass_iteration_limit_workdir)

    print("All input validation tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
