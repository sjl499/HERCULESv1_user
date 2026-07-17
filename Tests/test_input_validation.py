#!/usr/bin/env python3
"""Check input combinations that should fail before a HERCULES calculation."""

from __future__ import annotations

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


def input_for_restart(start_file: str | None = None) -> str:
    """Return the basic input with restart initialization selected."""
    input_text = BASE_INPUT.read_text()
    original = "    flag_start:    0"
    replacement = "    flag_start:    1"
    if start_file is not None:
        replacement += f"\n    start_file:    {start_file}"
    if input_text.count(original) != 1:
        raise ValueError(f"Expected one '{original}' entry in {BASE_INPUT}")
    return input_text.replace(original, replacement, 1)


def run_hercules(workdir: Path) -> subprocess.CompletedProcess[str]:
    """Run HERCULES with the input in the supplied working directory."""
    return subprocess.run(
        [str(EXECUTABLE), "-if", "HERCULES_input.yml", "-iv", "2"],
        cwd=workdir,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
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
    if result.returncode != 1:
        raise AssertionError(
            f"Missing start file returned {result.returncode}, expected 1\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    if expected_error not in result.stderr:
        raise AssertionError(
            f"Missing start file did not report the expected error\n"
            f"stderr:\n{result.stderr}"
        )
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


def main() -> int:
    if not EXECUTABLE.exists():
        raise FileNotFoundError(f"HERCULES executable not found: {EXECUTABLE}")

    with tempfile.TemporaryDirectory(prefix="hercules-input-validation-") as temp_name:
        temp_root = Path(temp_name)
        missing_workdir = temp_root / "missing"
        valid_workdir = temp_root / "valid"
        missing_workdir.mkdir()
        valid_workdir.mkdir()
        check_missing_start_file(missing_workdir)
        check_supplied_start_file(valid_workdir)

    print("All input validation tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
