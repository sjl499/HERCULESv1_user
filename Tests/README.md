# HERCULES regression tests

Run the complete regression suite from the repository root:

```console
make test
```

This builds the current HERCULES executable, checks input validation, runs each
calculation in a temporary directory, and compares its output with the files in
the case's `Output_ref` directory. Successful calculations must not write to
standard error. Output files are read with `Python_scripts/HERCULES_structures.py`.
After each regression calculation, the runner reports the largest absolute and
relative numerical differences found between the generated and reference
outputs. These diagnostics are printed whether the comparison passes or fails;
if no numerical output can be compared, the runner reports the reason instead.
They do not change the configured pass/fail tolerances.
Floating-point values normally use a relative tolerance of `1e-8` and an
absolute tolerance of `1e-10`. A case may define a documented exception for
detailed output comparisons when an iterative calculation is known to be
compiler-sensitive. Material-mass validation always uses the default tolerances
unless they are explicitly overridden on the command line.
Only gravitational moments from `J[0]` through `J[4]` are compared for the
planet and individual spheroids. Higher-order moments are excluded because
their small values are sensitive to compiler-level numerical variation.
For a documented platform-sensitive iteration boundary, a reference output may
be marked optional: the stable reference outputs remain required, and an
optional output is compared whenever it is produced. Optional outputs are not
accepted when regenerating the reference set.

## Add a calculation

1. Create a directory under `Tests` containing the input file and any EOS or
   thermal-profile data needed by the calculation.
2. Put the accepted output files in an `Output_ref` directory inside the case.
3. Add a `RegressionCase` entry to `CASES` in `regression_cases.py`, including a
   short description of the calculation. Use `output_rtol`, `output_atol`, and
   `comparison_note` only for a documented case-specific output exception.
4. Run `make test` before committing the case.

The Sphinx documentation reads the same case definitions, so its list of
available tests is updated when the documentation is rebuilt.

Do not commit a copied `hercules` executable, a generated `Output` directory, or
 editor backup files. Update `Output_ref` only when an accepted numerical or
 scientific result intentionally changes and has been reviewed.

To regenerate the existing reference outputs after such a reviewed change, run:

```console
python3 Tests/run_regression_tests.py --update-references
```

This only replaces files when the generated output names exactly match the
existing reference set and the generated material masses pass the strict check.

To preserve the temporary calculation for debugging, run:

```console
python3 Tests/run_regression_tests.py --keep-workdir
```

The calculation is copied to `_last_test_run` inside its case directory. The
`--rtol` and `--atol` options override both the default and case-specific
comparison tolerances, and also override the material-mass tolerances.

## Cumulative-integral tests and plots

`make test` includes the `test-cumulative-interpolation` unit test. It checks
`integrate_cumulative()` against direct integrations in both directions on grids
from 1 to 1000 points, including the lower/upper-half construction used for
`Nbar_mu` and `Kbar_mu`. It also checks `interpolate_cumulative_integral()`
against the directly evaluated cumulative integral :math:`\mu^3`, including
both interpolation intervals and their shared endpoint. Run that focused test
with:

```console
make -C Source_code test-cumulative-interpolation
```

`cumulative_integral_plots` contains a reproducible visual check of the
`Nbar` and `Kbar` interpolation used by `calc_N()` and `calc_K()`. It plots
the directly calculated discrete cumulative values against the cubic-Hermite
curve. From that directory, activate the `hercules-build` environment and run
`python3 plot_cumulative_integrals.py`. The local README describes the default
reference output, generated figures, and options for plotting a different
HERCULES structure.

## Shape-derivative convergence diagnostic

`shape_iteration_convergence` contains an optional AM-array sweep of the
shape-derivative step `dxi`. It runs the array calculation in temporary
directories, compares the high-AM final structures over nineteen derivative
steps from `1e-1` to `1e-10`, and writes CSV, PNG, and SVG results. It is not
part of `make test` because the complete diagnostic takes about twenty-six
minutes with final array tolerances enabled.
Run it with `python3 Tests/shape_iteration_convergence/run_dxi_convergence.py`;
the local README explains the plotted quantities and available options.

## Calibrating compiler variation

The normal regression tolerances are hard limits: a test never changes them at
run time. To measure the variation required by a particular compiler platform,
run:

```console
make test-regression-calibration
```

This preserves each calculation in `_last_test_run` and writes
`ci-tolerance-report.json` plus a Markdown summary. The report gives the
largest absolute and relative difference for each case-specific output field,
and the relative tolerance required after retaining the configured absolute
tolerance. It includes the output and value that produced each maximum. It
does not relax a failing test. Use the report to set documented,
field-specific tolerances with a reviewed safety margin after comparing the
supported compiler platforms.

The GitHub workflow uses a pinned Linux GCC toolchain and uploads the report
and generated outputs for every run. Finite values, output structure, material
masses, target mass/AM conservation, and internal shape relationships remain
strict checks rather than tolerance-calibration candidates.
