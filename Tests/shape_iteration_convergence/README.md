# Shape-iteration convergence diagnostic

`run_dxi_convergence.py` measures how the `Arrays/AM_arrays` regression
calculation changes as the finite-difference derivative step `dxi` is reduced.
It uses the final structure with the largest total angular momentum from every
AM-array calculation. Each run occurs in a temporary copy of the fixture, so
the script never changes the regression inputs or their `Output_ref` files.

This is an optional convergence diagnostic, rather than part of `make test` or
the GitHub regression workflow. The AM-array fixture keeps
`flag_array_toll=0` for this diagnostic, so every structure uses the final
mass/AM and shape tolerances. The full nineteen-point sweep takes about
twenty-six minutes on a typical development machine.

From the repository root, first build HERCULES and activate the
`hercules-build` Conda environment. Then run:

```console
python3 Tests/shape_iteration_convergence/run_dxi_convergence.py
```

The default sweep uses:

```text
1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6,
3e-7, 1e-7, 3e-8, 1e-8, 3e-9, 1e-9, 3e-10, 1e-10
```

The script rewrites three files in this directory:

- `AM_array_dxi_convergence.csv`: measured scalar outputs and runtimes;
- `AM_array_dxi_convergence.png`: a raster convergence figure;
- `AM_array_dxi_convergence.svg`: an editable vector version of the figure.

Each parameter panel gives its relative difference from the finest tested
value, `dxi=1e-10`. The dashed line shows the stored regression reference's
difference from that same finest-step calculation. The runtime panel records
wall-clock time for the full AM-array calculation. Since the finest run is the
comparison baseline, its zero difference is displayed at `1e-16` on the
logarithmic axis.

The smallest step is a comparison convention, not necessarily the most
accurate result. Reducing `dxi` decreases finite-difference truncation error,
but eventually amplifies double-precision cancellation and iteration noise.
The plotted curves should therefore be used to identify a stable range, rather
than to require monotonic convergence to the smallest tested value.

Use `--help` for options. For example, to make a quick local sweep without
overwriting the committed results:

```console
python3 Tests/shape_iteration_convergence/run_dxi_convergence.py \
    --dxi 1e-2 1e-3 1e-4 1e-5 \
    --output-dir /tmp/hercules-dxi-convergence
```

To regenerate the figures from an existing CSV without repeating the HERCULES
calculations, use `--plot-only`.

For a long sweep interrupted part way through, use `--append` with the missing
steps. It replaces the matching rows in the existing CSV, retains the other
measurements, and redraws the figures. For example:

```console
python3 Tests/shape_iteration_convergence/run_dxi_convergence.py \
    --dxi 1e-8 3e-9 1e-9 --append
```
