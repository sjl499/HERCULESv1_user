# Cumulative-integral plots

`plot_cumulative_integrals.py` reconstructs the cumulative `Nbar` and `Kbar`
arrays from a saved HERCULES binary structure. It applies the same composite
integration rules as `Source_code/general_functions.cc`, then compares those
directly calculated discrete cumulative values with samples of the
cubic-Hermite cumulative-integral interpolation used by `calc_N()` and
`calc_K()`.

From this directory, create the committed demonstration plots with:

```console
conda activate hercules-build
python3 plot_cumulative_integrals.py
```

The default input is the final reference output from the
`mass_conservation_radius_scaling` regression case. It writes PNG and SVG
versions of:

- `Nbar_Kbar_order_0`: the zero-order cumulative terms;
- `Nbar_higher_orders`: `Nbar_1` through the highest available order;
- `Kbar_higher_orders`: `Kbar_1` through the highest available order.

The plotted markers are every tenth pre-computed `mu` point from the direct
cumulative calculation. The line is four cubic-Hermite samples per original
interval, using the cumulative values and their integrands as endpoint slopes.

To plot a different binary output, or write figures elsewhere:

```console
python3 plot_cumulative_integrals.py /path/to/HERCULES_final --layer 0 --output-dir /tmp/hercules-plots
```

Available options are listed with:

```console
python3 plot_cumulative_integrals.py --help
```

The standard `hercules-build` Conda environment includes `numpy` and
`matplotlib`. The script also uses the shared
`Python_scripts/HERCULES_structures.py` reader supplied in this repository.
