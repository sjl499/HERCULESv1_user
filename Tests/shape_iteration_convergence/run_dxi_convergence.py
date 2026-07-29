#!/usr/bin/env python3
"""Measure the AM-array sensitivity to the shape derivative step, dxi.

This diagnostic runs the AM-array regression fixture repeatedly in temporary
directories. It records the high-angular-momentum final structure for each
dxi value, then plots the changes relative to the finest step and to the
stored regression reference.
"""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
DEFAULT_CASE_DIR = REPO_ROOT / "Tests" / "Arrays" / "AM_arrays"
DEFAULT_EXECUTABLE = REPO_ROOT / "Source_code" / "hercules"
DEFAULT_DXI_VALUES = (
    1.0e-1,
    3.0e-2,
    1.0e-2,
    3.0e-3,
    1.0e-3,
    3.0e-4,
    1.0e-4,
    3.0e-5,
    1.0e-5,
    3.0e-6,
    1.0e-6,
    3.0e-7,
    1.0e-7,
    3.0e-8,
    1.0e-8,
    3.0e-9,
    1.0e-9,
    3.0e-10,
    1.0e-10,
)
DXI_PATTERN = re.compile(r"^(\s*dxi:\s*)[^#\n]+(\s*#.*)?$", re.MULTILINE)
RESULT_FIELDS = ("Mtot", "Ltot", "amax", "aspect", "pcore", "J1", "J2", "J3", "J4")

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "hercules-matplotlib"))

import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(REPO_ROOT / "Python_scripts"))
from HERCULES_structures import HERCULES_parameters, HERCULES_planet  # noqa: E402


def parse_arguments() -> argparse.Namespace:
    """Return command-line options for the convergence diagnostic."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dxi",
        type=float,
        nargs="+",
        default=DEFAULT_DXI_VALUES,
        help="Derivative steps to test, from coarse to fine (default: built-in sweep).",
    )
    parser.add_argument(
        "--case-dir",
        type=Path,
        default=DEFAULT_CASE_DIR,
        help="AM-array case directory to copy for each calculation.",
    )
    parser.add_argument(
        "--executable",
        type=Path,
        default=DEFAULT_EXECUTABLE,
        help="Built HERCULES executable to run.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=SCRIPT_DIR,
        help="Directory for the CSV and PNG/SVG convergence plots.",
    )
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="Regenerate the PNG and SVG from an existing convergence CSV.",
    )
    parser.add_argument(
        "--append",
        action="store_true",
        help="Update selected dxi rows in an existing convergence CSV.",
    )
    return parser.parse_args()


def read_output(path: Path) -> HERCULES_planet:
    """Read one HERCULES binary structure using the shared Python reader."""
    parameters = HERCULES_parameters()
    planet = HERCULES_planet()

    with path.open("rb") as output_file:
        format_bytes = output_file.read(4)
        if len(format_bytes) != 4:
            raise ValueError(f"{path}: file is too short to be a HERCULES output")

        parameters.flag_output_format = struct.unpack("i", format_bytes)[0]
        parameters.read_binary(output_file)
        planet.read_binary(
            output_file,
            parameters.flag_output_format,
            parameters.thermo_var_output,
        )

        if output_file.read(1):
            raise ValueError(f"{path}: unread data remains after the HERCULES structure")

    return planet


def final_output_with_largest_angular_momentum(output_dir: Path) -> HERCULES_planet:
    """Return the final AM-array structure with the largest total AM."""
    final_files = sorted(output_dir.glob("*_final"))
    if not final_files:
        raise FileNotFoundError(f"No final HERCULES outputs found in {output_dir}")

    candidates = [(read_output(path), path) for path in final_files]
    return max(candidates, key=lambda candidate: candidate[0].Ltot)[0]


def result_values(planet: HERCULES_planet) -> dict[str, float]:
    """Extract scalar quantities used in the convergence comparison."""
    if planet.Js.size < 5:
        raise ValueError("The selected output does not contain gravitational moments through J[4]")

    return {
        "Mtot": float(planet.Mtot),
        "Ltot": float(planet.Ltot),
        "amax": float(planet.amax),
        "aspect": float(planet.aspect),
        "pcore": float(planet.pcore),
        "J1": float(planet.Js[1]),
        "J2": float(planet.Js[2]),
        "J3": float(planet.Js[3]),
        "J4": float(planet.Js[4]),
    }


def copy_case(source_dir: Path, workdir: Path) -> None:
    """Copy the input data needed for a calculation without generated outputs."""
    excluded_names = {"Output", "Output_ref", "_last_test_run", "hercules", "__pycache__"}
    for source in source_dir.iterdir():
        if source.name in excluded_names or source.name.endswith("~"):
            continue
        target = workdir / source.name
        if source.is_dir():
            shutil.copytree(source, target, ignore=shutil.ignore_patterns("__pycache__"))
        else:
            shutil.copy2(source, target)


def set_dxi(input_path: Path, dxi: float) -> None:
    """Replace exactly one Iteration:dxi entry in a copied input file."""
    updated_input, replacements = DXI_PATTERN.subn(
        rf"\g<1>{dxi:.0e}\g<2>", input_path.read_text(), count=1
    )
    if replacements != 1:
        raise ValueError(f"Expected exactly one dxi entry in {input_path}")
    input_path.write_text(updated_input)


def run_case(case_dir: Path, executable: Path, dxi: float) -> dict[str, float]:
    """Run one isolated calculation and return its high-AM final values."""
    with tempfile.TemporaryDirectory(prefix="hercules-dxi-convergence-") as temporary_dir:
        workdir = Path(temporary_dir)
        copy_case(case_dir, workdir)
        (workdir / "Output").mkdir()
        set_dxi(workdir / "HERCULES_input.yml", dxi)

        start_time = time.perf_counter()
        result = subprocess.run(
            [str(executable), "-if", "HERCULES_input.yml", "-iv", "2"],
            cwd=workdir,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        runtime_seconds = time.perf_counter() - start_time
        if result.returncode != 0:
            message = result.stderr.strip() or result.stdout.strip() or "no diagnostic output"
            raise RuntimeError(f"dxi={dxi:.0e}: HERCULES exited with status {result.returncode}: {message}")

        values = result_values(final_output_with_largest_angular_momentum(workdir / "Output"))
        values["dxi"] = dxi
        values["runtime_s"] = runtime_seconds
        return values


def write_results(path: Path, results: list[dict[str, float]]) -> None:
    """Write the numerical values that produced the convergence figures."""
    fieldnames = ("dxi", "runtime_s", *RESULT_FIELDS)
    with path.open("w", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for result in results:
            row = {name: f"{result[name]:.17g}" for name in fieldnames}
            row["dxi"] = f"{result['dxi']:.1e}"
            writer.writerow(row)


def read_results(path: Path) -> list[dict[str, float]]:
    """Read previously measured convergence values from the output CSV."""
    fieldnames = {"dxi", "runtime_s", *RESULT_FIELDS}
    with path.open(newline="") as input_file:
        reader = csv.DictReader(input_file)
        if reader.fieldnames is None or set(reader.fieldnames) != fieldnames:
            raise ValueError(f"{path}: unexpected convergence CSV columns")
        results = [{name: float(row[name]) for name in reader.fieldnames} for row in reader]

    if not results:
        raise ValueError(f"{path}: convergence CSV contains no results")
    return results


def relative_difference(value: float, baseline: float) -> float:
    """Return a symmetric fractional difference, including values near zero."""
    return abs(value - baseline) / max(abs(value), abs(baseline), np.finfo(float).tiny)


def remove_trailing_whitespace(path: Path) -> None:
    """Normalize generated text so it passes the repository whitespace check."""
    lines = [line.rstrip() for line in path.read_text().splitlines()]
    path.write_text("\n".join(lines) + "\n")


def plot_convergence(
    output_dir: Path,
    results: list[dict[str, float]],
    reference: dict[str, float],
) -> None:
    """Plot each output's convergence with dxi and the stored-reference offset."""
    finest = min(results, key=lambda result: result["dxi"])
    baseline_text = f"{finest['dxi']:.0e}"
    ordered_results = sorted(results, key=lambda result: result["dxi"], reverse=True)
    dxi_values = np.asarray([result["dxi"] for result in ordered_results])
    metric_labels = {
        "J1": r"$J_1$",
        "J2": r"$J_2$",
        "J3": r"$J_3$",
        "J4": r"$J_4$",
        "amax": r"$a_{\rm max}$",
        "aspect": "aspect ratio",
        "pcore": r"$p_{\rm core}$",
    }
    metric_order = ("J1", "J2", "J3", "J4", "amax", "aspect", "pcore")

    figure, axes = plt.subplots(3, 3, figsize=(13.2, 10.8), constrained_layout=True)
    plotted_axes = axes.flat
    minimum_plot_value = 1.0e-16
    for axis, metric in zip(plotted_axes, metric_order):
        differences = np.asarray(
            [relative_difference(result[metric], finest[metric]) for result in ordered_results]
        )
        reference_difference = relative_difference(reference[metric], finest[metric])
        display_differences = np.maximum(differences, minimum_plot_value)

        axis.loglog(dxi_values, display_differences, marker="o", color="C0", linewidth=1.4)
        axis.axhline(
            reference_difference,
            color="C3",
            linestyle="--",
            linewidth=1.1,
            label="stored reference",
        )
        axis.set_title(metric_labels[metric])
        axis.set_xlabel(r"$\delta\xi$")
        axis.set_ylabel(f"relative difference from dxi={baseline_text}")
        axis.grid(True, which="both", color="0.88", linewidth=0.6)
        axis.set_xlim(dxi_values.max() * 1.2, dxi_values.min() / 1.2)

    runtime_axis = plotted_axes[7]
    runtime_axis.semilogx(
        dxi_values,
        [result["runtime_s"] for result in ordered_results],
        marker="o",
        color="C2",
        linewidth=1.4,
        label="calculation",
    )
    runtime_axis.set_xlim(dxi_values.max() * 1.2, dxi_values.min() / 1.2)
    runtime_axis.set_xlabel(r"$\delta\xi$")
    runtime_axis.set_ylabel("runtime (s)")
    runtime_axis.set_title("high-AM calculation runtime")
    runtime_axis.grid(True, which="both", color="0.88", linewidth=0.6)
    runtime_axis.legend(loc="best")

    notes_axis = plotted_axes[8]
    notes_axis.axis("off")
    notes_axis.text(
        0.0,
        1.0,
        "AM-array shape-derivative convergence\n\n"
        "Blue curves: each run relative to the finest tested step.\n"
        "Dashed red: stored regression reference relative to that same run.\n"
        f"The dxi={baseline_text} point is plotted at 1e-16 because its exact difference is zero.\n\n"
        "Results use the final output with the largest total angular momentum.",
        va="top",
        ha="left",
        fontsize=9.5,
        linespacing=1.5,
    )

    figure.suptitle("AM-array convergence with shape derivative step", fontsize=15)
    figure.savefig(output_dir / "AM_array_dxi_convergence.png", dpi=180)
    svg_path = output_dir / "AM_array_dxi_convergence.svg"
    figure.savefig(svg_path)
    plt.close(figure)
    remove_trailing_whitespace(svg_path)


def main() -> int:
    """Run the selected dxi sweep and write its tabulated and plotted results."""
    arguments = parse_arguments()
    if not (arguments.case_dir / "HERCULES_input.yml").is_file():
        raise FileNotFoundError(f"No HERCULES_input.yml found in {arguments.case_dir}")
    if not arguments.plot_only and not arguments.executable.is_file():
        raise FileNotFoundError(
            f"HERCULES executable not found at {arguments.executable}; run make first or use --executable"
        )
    if not arguments.plot_only and any(dxi <= 0.0 for dxi in arguments.dxi):
        raise ValueError("All dxi values must be positive")
    if arguments.plot_only and arguments.append:
        raise ValueError("--plot-only and --append cannot be used together")

    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    reference = result_values(
        final_output_with_largest_angular_momentum(arguments.case_dir / "Output_ref")
    )
    results_path = arguments.output_dir / "AM_array_dxi_convergence.csv"
    if arguments.plot_only:
        results = read_results(results_path)
    else:
        existing_results = read_results(results_path) if arguments.append and results_path.exists() else []
        results_by_dxi = {result["dxi"]: result for result in existing_results}
        for dxi in arguments.dxi:
            print(f"Running AM-array convergence calculation with dxi={dxi:.0e}", flush=True)
            result = run_case(arguments.case_dir, arguments.executable, dxi)
            results_by_dxi[dxi] = result
            print(
                "  runtime={runtime_s:.2f} s, J1={J1:.10g}, J2={J2:.10g}, "
                "amax={amax:.7g} m".format(**result),
                flush=True,
            )
        results = sorted(results_by_dxi.values(), key=lambda result: result["dxi"], reverse=True)
        write_results(results_path, results)

    plot_convergence(arguments.output_dir, results, reference)
    print(f"Wrote convergence results and plots to {arguments.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
