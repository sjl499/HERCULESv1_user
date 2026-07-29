#!/usr/bin/env python3
"""Plot HERCULES cumulative Nbar and Kbar integrals from one saved structure."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import struct
import sys
import tempfile

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
PYTHON_SCRIPTS = REPO_ROOT / "Python_scripts"
DEFAULT_REFERENCE_DIR = (
    REPO_ROOT
    / "Tests"
    / "single_structure"
    / "mass_conservation_radius_scaling"
    / "Output_ref"
)

# Keep Matplotlib's cache out of the user's home directory when no cache is set.
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "hercules-matplotlib"))

import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(PYTHON_SCRIPTS))
from HERCULES_structures import HERCULES_parameters, HERCULES_planet  # noqa: E402


def default_output_path() -> Path:
    """Return the sole final reference output for the demonstration case."""
    final_outputs = sorted(DEFAULT_REFERENCE_DIR.glob("*_final"))
    if len(final_outputs) != 1:
        raise ValueError(
            "Expected exactly one '*_final' output in "
            f"{DEFAULT_REFERENCE_DIR}, found {len(final_outputs)}"
        )
    return final_outputs[0]


def read_output(path: Path) -> HERCULES_planet:
    """Read a HERCULES binary output using the shared analysis structures."""
    params = HERCULES_parameters()
    planet = HERCULES_planet()

    with path.open("rb") as output_file:
        format_bytes = output_file.read(4)
        if len(format_bytes) != 4:
            raise ValueError(f"{path}: file is too short to be a HERCULES output")

        params.flag_output_format = struct.unpack("i", format_bytes)[0]
        params.read_binary(output_file)
        planet.read_binary(
            output_file,
            params.flag_output_format,
            params.thermo_var_output,
        )

        if output_file.read(1):
            raise ValueError(f"{path}: unread data remains after the HERCULES structure")

    return planet


def integrate(values: np.ndarray, spacing: float, start: int, end: int) -> float:
    """Apply the same composite integration rules as general_functions.cc."""
    intervals = end - start
    if intervals >= 5:
        result = 3.0 / 8.0 * (values[start] + values[end])
        result += 7.0 / 6.0 * (values[start + 1] + values[end - 1])
        result += 23.0 / 24.0 * (values[start + 2] + values[end - 2])
        result += values[start + 3 : end - 2].sum()
    elif intervals == 4:
        result = 14.0 * (values[start] + values[end])
        result += 64.0 * (values[start + 1] + values[end - 1])
        result += 24.0 * values[start + 2]
        result /= 45.0
    elif intervals == 3:
        result = 3.0 * (values[start] + values[end])
        result += 9.0 * (values[start + 1] + values[end - 1])
        result /= 8.0
    elif intervals == 2:
        result = (values[start] + 4.0 * values[start + 1] + values[end]) / 3.0
    elif intervals == 1:
        result = 0.5 * (values[start] + values[end])
    elif intervals == 0:
        result = 0.0
    else:
        raise ValueError("Integration endpoints are not ordered")
    return spacing * result


def cumulative_integral(values: np.ndarray, spacing: float) -> np.ndarray:
    """Reproduce the cumulative Nbar_mu/Kbar_mu construction in HERCULES."""
    cumulative = np.zeros_like(values)
    cumulative[-1] = integrate(values, spacing, 0, len(values) - 1)
    midpoint = len(values) // 2

    for index in range(1, midpoint):
        cumulative[index] = cumulative[-1] - integrate(values, spacing, index, len(values) - 1)
    for index in range(midpoint, len(values) - 1):
        cumulative[index] = integrate(values, spacing, 0, index)

    return cumulative


def hermite_samples(
    mu: np.ndarray,
    cumulative: np.ndarray,
    integrand: np.ndarray,
    samples_per_interval: int = 4,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample the cubic-Hermite cumulative-integral interpolation in the code."""
    dense_mu: list[float] = []
    dense_values: list[float] = []

    for index in range(len(mu) - 1):
        fraction = np.linspace(0.0, 1.0, samples_per_interval, endpoint=False)
        fraction2 = fraction * fraction
        fraction3 = fraction2 * fraction
        h00 = 2.0 * fraction3 - 3.0 * fraction2 + 1.0
        h10 = fraction3 - 2.0 * fraction2 + fraction
        h01 = -2.0 * fraction3 + 3.0 * fraction2
        h11 = fraction3 - fraction2
        step = mu[index + 1] - mu[index]

        dense_mu.extend(mu[index] + fraction * step)
        dense_values.extend(
            h00 * cumulative[index]
            + h10 * step * integrand[index]
            + h01 * cumulative[index + 1]
            + h11 * step * integrand[index + 1]
        )

    dense_mu.append(float(mu[-1]))
    dense_values.append(float(cumulative[-1]))
    return np.asarray(dense_mu), np.asarray(dense_values)


def cumulative_terms(mu: np.ndarray, xi: np.ndarray, kmax: int) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    """Build the Nbar and Kbar arrays, and their Hermite-interpolated curves."""
    if len(mu) < 2 or not np.allclose(mu, np.linspace(0.0, 1.0, len(mu)), rtol=0.0, atol=1.0e-12):
        raise ValueError("The output does not contain the expected uniform mu grid")

    spacing = 1.0 / (len(mu) - 1)
    nbar_values: list[np.ndarray] = []
    kbar_values: list[np.ndarray] = []
    nbar_dense: list[np.ndarray] = []
    kbar_dense: list[np.ndarray] = []

    for order in range(kmax + 1):
        legendre_coefficients = [0.0] * (2 * order) + [1.0]
        legendre = np.polynomial.legendre.legval(mu, legendre_coefficients)
        legendre[-1] = 1.0

        if order == 0:
            nbar_integrand = xi**2
        elif order == 1:
            nbar_integrand = np.log(xi) * legendre
        else:
            nbar_integrand = xi ** (2.0 - 2.0 * order) * legendre

        if order == 0:
            kbar_integrand = xi**3
        else:
            kbar_integrand = xi ** (3.0 + 2.0 * order) * legendre

        nbar = cumulative_integral(nbar_integrand, spacing)
        kbar = cumulative_integral(kbar_integrand, spacing)
        _, nbar_interpolated = hermite_samples(mu, nbar, nbar_integrand)
        _, kbar_interpolated = hermite_samples(mu, kbar, kbar_integrand)

        nbar_values.append(nbar)
        kbar_values.append(kbar)
        nbar_dense.append(nbar_interpolated)
        kbar_dense.append(kbar_interpolated)

    return nbar_values, kbar_values, nbar_dense, kbar_dense


def dense_mu(mu: np.ndarray) -> np.ndarray:
    """Return the mu coordinates matching hermite_samples()."""
    points = []
    for index in range(len(mu) - 1):
        points.extend(np.linspace(mu[index], mu[index + 1], 4, endpoint=False))
    points.append(mu[-1])
    return np.asarray(points)


def plot_term(
    axis: plt.Axes,
    mu: np.ndarray,
    dense_coordinate: np.ndarray,
    values: np.ndarray,
    interpolated: np.ndarray,
    order: int,
    symbol: str,
    sample_every: int,
    show_x_label: bool = True,
    show_y_label: bool = True,
) -> None:
    """Plot one pre-computed cumulative term and its Hermite interpolation."""
    axis.plot(dense_coordinate, interpolated, color="C0", linewidth=1.4, label="Cubic Hermite")
    axis.plot(
        mu[::sample_every],
        values[::sample_every],
        linestyle="none",
        marker="o",
        markersize=2.5,
        color="C1",
        label=f"Pre-computed (every {sample_every}th)",
    )
    if (len(mu) - 1) % sample_every:
        axis.plot(mu[-1], values[-1], linestyle="none", marker="o", markersize=2.5, color="C1")

    axis.axhline(0.0, color="0.65", linewidth=0.7)
    axis.set_xlim(0.0, 1.0)
    if show_x_label:
        axis.set_xlabel(r"$\mu$")
    if show_y_label:
        axis.set_ylabel("Cumulative integral")
    axis.set_title(rf"$\bar{{{symbol}}}_{{{order}}}(\mu)$")
    axis.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3), useMathText=True)


def make_order_zero_plot(
    mu: np.ndarray,
    dense_coordinate: np.ndarray,
    nbar: list[np.ndarray],
    kbar: list[np.ndarray],
    nbar_dense: list[np.ndarray],
    kbar_dense: list[np.ndarray],
    sample_every: int,
) -> plt.Figure:
    """Create the paired zero-order Nbar/Kbar figure."""
    figure, axes = plt.subplots(1, 2, figsize=(11.0, 4.4), constrained_layout=True)
    plot_term(axes[0], mu, dense_coordinate, nbar[0], nbar_dense[0], 0, "N", sample_every)
    plot_term(axes[1], mu, dense_coordinate, kbar[0], kbar_dense[0], 0, "K", sample_every)
    axes[0].legend(loc="best")
    return figure


def make_higher_order_plot(
    mu: np.ndarray,
    dense_coordinate: np.ndarray,
    values: list[np.ndarray],
    interpolated: list[np.ndarray],
    symbol: str,
    sample_every: int,
) -> plt.Figure:
    """Create a small-multiple figure for terms one through kmax."""
    number_of_terms = len(values) - 1
    columns = min(4, number_of_terms)
    rows = int(np.ceil(number_of_terms / columns))
    figure, axes = plt.subplots(
        rows,
        columns,
        figsize=(3.8 * columns, 3.1 * rows),
        constrained_layout=True,
        squeeze=False,
    )

    for order in range(1, len(values)):
        row = (order - 1) // columns
        column = (order - 1) % columns
        axis = axes[row][column]
        plot_term(
            axis,
            mu,
            dense_coordinate,
            values[order],
            interpolated[order],
            order,
            symbol,
            sample_every,
            show_x_label=row == rows - 1,
            show_y_label=column == 0,
        )

    for axis in axes.flat[number_of_terms:]:
        axis.set_visible(False)

    axes[0][0].legend(loc="best")
    return figure


def save_figure(figure: plt.Figure, stem: str, output_dir: Path, formats: list[str]) -> list[Path]:
    """Save one figure in every requested format and close it."""
    saved = []
    for image_format in formats:
        path = output_dir / f"{stem}.{image_format}"
        figure.savefig(path, dpi=220)
        saved.append(path)
    plt.close(figure)
    return saved


def parse_arguments() -> argparse.Namespace:
    """Parse plotting inputs and output settings."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        default=default_output_path(),
        help="HERCULES binary output to plot (default: the committed radius-scaling reference output)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=SCRIPT_DIR,
        help="Directory for generated figures (default: this directory)",
    )
    parser.add_argument(
        "--layer",
        type=int,
        default=0,
        help="Zero-based concentric-layer index to plot (default: 0)",
    )
    parser.add_argument(
        "--sample-every",
        type=int,
        default=10,
        help="Plot every Nth pre-computed mu point (default: 10)",
    )
    parser.add_argument(
        "--formats",
        choices=("png", "svg"),
        nargs="+",
        default=("png", "svg"),
        help="Figure formats to write (default: png svg)",
    )
    return parser.parse_args()


def main() -> int:
    """Generate zero-order and higher-order cumulative-integral figures."""
    arguments = parse_arguments()
    if arguments.sample_every < 1:
        raise ValueError("--sample-every must be positive")

    output_path = arguments.output.resolve()
    if not output_path.is_file():
        raise ValueError(f"HERCULES output does not exist: {output_path}")

    planet = read_output(output_path)
    if not 0 <= arguments.layer < planet.Nlayer:
        raise ValueError(f"--layer must be between 0 and {planet.Nlayer - 1}")

    layer = planet.layers[arguments.layer]
    mu = np.asarray(layer.mu, dtype=float)
    xi = np.asarray(layer.xi, dtype=float)
    nbar, kbar, nbar_dense, kbar_dense = cumulative_terms(mu, xi, layer.kmax)
    interpolated_mu = dense_mu(mu)

    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    saved_paths = []
    saved_paths.extend(
        save_figure(
            make_order_zero_plot(mu, interpolated_mu, nbar, kbar, nbar_dense, kbar_dense, arguments.sample_every),
            "Nbar_Kbar_order_0",
            arguments.output_dir,
            arguments.formats,
        )
    )
    if layer.kmax >= 1:
        saved_paths.extend(
            save_figure(
                make_higher_order_plot(mu, interpolated_mu, nbar, nbar_dense, "N", arguments.sample_every),
                "Nbar_higher_orders",
                arguments.output_dir,
                arguments.formats,
            )
        )
        saved_paths.extend(
            save_figure(
                make_higher_order_plot(mu, interpolated_mu, kbar, kbar_dense, "K", arguments.sample_every),
                "Kbar_higher_orders",
                arguments.output_dir,
                arguments.formats,
            )
        )

    print(f"Read {output_path}")
    print(f"Plotted layer {arguments.layer} with Nmu={layer.Nmu}, kmax={layer.kmax}")
    for path in saved_paths:
        print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
