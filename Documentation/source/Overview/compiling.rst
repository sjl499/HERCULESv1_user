.. Compilation notes
   

.. _HUG-sec-compiling:

Compilation
=========================================================================================================

HERCULES requires a C++14-capable compiler. It can be compiled using both the `GNU <https://gcc.gnu.org/>`_ and `Intel <https://software.intel.com/en-us/c-compilers>`_ C++ compilers. A default :file:`Makefile` and older compiler-specific example make files, :file:`Makefile_gcc` and :file:`Makefile_icc`, are provided with the HERCULES source code. The main text of the make files is similar but the compiler flags may need to be adjusted for the local location of the boost libraries.
Using the default make file, HERCULES can be compiled from the :file:`Source_code` directory using the :code:`make` command.



Required C++ libraries
-------------------------------

Other than the standard C++ libraries, HERCULES requires the `boost special function maths library
<https://www.boost.org/doc/libs/1_90_0/libs/math/doc/html/index.html>`_.
The current development machine uses boost 1.90.0_1 installed through Homebrew, with ``BOOST_LIB_VERSION`` reported as ``1_90`` in :file:`/opt/homebrew/include/boost/version.hpp`.
The active :file:`Makefile` now forces this version: it reads :file:`boost/version.hpp` before compiling and stops the build unless ``BOOST_VERSION`` is ``109000`` and ``BOOST_LIB_VERSION`` is ``1_90``.
For new installations, use boost 1.90. Older boost versions may also work if they provide the required special functions, but they are not accepted by the current default build.
The *boost* libraries are used to efficiently calculate the Legendre polynomials and could be replaced by another library if preferred.

A conda environment file for compiling and testing the C++ code is provided at :file:`Source_code/environment.yaml`.
It installs a C++ compiler, :code:`make`, the boost headers pinned to version 1.90.0, Python, NumPy, and Matplotlib.
From the top-level HERCULES directory, the environment can be created using

.. code:: bash

	  conda env create -f Source_code/environment.yaml
	  conda activate hercules-build
	  cd Source_code
	  make

When the environment is active, the default :file:`Makefile` can use ``CONDA_PREFIX`` to find the boost headers.
It only accepts that path if the headers are boost 1.90, and otherwise checks common Homebrew locations.
For a non-conda installation, or for boost installed in a different location, set ``BOOST_ROOT`` to the boost installation prefix or set ``BOOST_INCLUDE`` directly.


GNU compiler
---------------------------

The default :file:`Makefile` uses the GNU C++ compiler, unless the active build environment provides another C++ compiler through ``CXX``.
The current flags use C++14 and include boost through the ``BOOST_INCLUDE`` variable.
The default :file:`Makefile` searches for boost 1.90 headers in the active conda environment, :file:`/opt/homebrew/include`, and :file:`/usr/local/opt/boost/include`.
Use the path appropriate for the local system if boost is installed elsewhere.

.. code:: bash
	  
	  make BOOST_ROOT=/path/to/boost
	  make BOOST_INCLUDE=/path/to/boost/include

The core compiler settings are

.. code:: makefile

	  CFLAGS = -o3 -ansi -g -Wall -std=c++14 -I $(BOOST_INCLUDE)
	  LIBS = -l stdc++ -lm
	  ifeq ($(origin CXX),default)
	  CXX = g++
	  endif


Intel compilers
------------------------

The following flags for the Intel C++ compiler have been used to successfully compile HERCULES on the `Harvard Odyssey cluster <https://www.rc.fas.harvard.edu/odyssey/>`_.
Note that a flag to the location of the boost libraries might be required on other systems. 

.. code:: bash
	  
	  CFLAGS = -O3 -std=c++14
	  LIBS = 
	  CXX=icc


The build on Odyssey required some minor alterations to the code to run with the new compiler. 
The corrections were well flagged by the compiler and simple to make.


Regression tests
-------------------------------

HERCULES includes focused EOS checks and regression calculations in :file:`Tests` that check whether a code change alters established results.
Each calculation is run in a temporary directory and its generated files are compared with the accepted files in its :file:`Output_ref` directory.
The binary outputs are read using :file:`Python_scripts/HERCULES_structures.py` and all quantities exposed by those structures are compared, except for the verbosity and output-directory settings.
Floating-point values normally use a relative tolerance of :math:`10^{-8}` and an absolute tolerance of :math:`10^{-10}`; integer and text values must match exactly.
Some cases have a documented output-comparison exception where an iterative calculation is known to be sensitive to compiler-level numerical differences.
These exceptions do not relax the material-mass validation.
Only gravitational moments from ``J[0]`` through ``J[4]`` are compared for the planet and individual spheroids. Higher-order moments are excluded because their small values are sensitive to compiler-level numerical variation.
For calculations using density or radius scaling (``flag_Mconc=1`` or ``flag_Mconc=2``), the mass of each material is also reconstructed from the calculated shell volumes and densities.
The reconstructed masses in both the reference and generated outputs must match the target material masses read from the input file.

With the ``hercules-build`` environment active, run all tests from the top-level HERCULES directory using

.. code:: bash

      make test

This builds the current executable before running the calculations.
Focused tests of EOS interpolation bounds, multiple branches, M-S thermal-profile validation, and conditional input requirements are run before the regression calculations.
Successful regression calculations must not write warnings or other messages to standard error.
After every regression calculation, the runner prints the largest absolute and relative numerical differences between the generated and reference outputs. This is reported for both passing and failing comparisons; when no numerical output can be compared, the runner reports the reason instead. These diagnostics do not change the configured pass/fail tolerances.
A single test can be run by passing its name to the test runner, for example

.. code:: bash

      python3 Tests/run_regression_tests.py single_structure/simple_rho-p_profile

To retain the temporary calculation for inspection after the comparison, add ``--keep-workdir``.
The calculation is then copied to :file:`_last_test_run` within its test directory.
The GitHub Actions workflow runs the regression suite with a pinned Linux GCC toolchain and uploads a ``regression-calibration`` artifact for every run. It includes the generated outputs and ``ci-tolerance-report.json`` with a Markdown summary, retained for 14 days. The report records the largest absolute and relative numerical variation for each case-specific output field, and the relative tolerance required after retaining the configured absolute tolerance. It does not relax the test at run time. Use it to set reviewed, documented field-specific tolerances across the supported compiler platforms. Finite values, output structure, material masses, target mass/AM conservation, and internal shape relationships are strict checks.

After a reviewed change that intentionally alters the accepted numerical result, regenerate the existing reference outputs using

.. code:: bash

      python3 Tests/run_regression_tests.py --update-references

This only replaces files when the generated output names exactly match the existing reference set and the generated material masses pass the strict check.

Memory errors can be checked with an AddressSanitizer build using

.. code:: bash

      make test-asan

This runs the registered calculations with the instrumented executable but does not compare their numerical values, because compiler instrumentation can change floating-point results.

Local runtime profiles
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a local function-call profile, build the instrumented executable with

.. code:: bash

      make -C Source_code profile

It writes a function-level report, including call counts and inclusive and exclusive times, to :file:`/tmp/hercules_profile.txt` by default. To profile the representative M-S thermal-profile calculation without comparing its floating-point output, run

.. code:: bash

      HERCULES_PROFILE_REPORT=/tmp/hercules-ms-profile.txt \\
      python3 Tests/run_regression_tests.py --executable /tmp/hercules_profile \\
          --run-only single_structure/M-S_thermal_profiles

The instrumentation has a measurable runtime cost, so use an ordinary build and the regression runner when comparing wall-clock runtimes. The profile is intended to identify the functions responsible for the work, not to report production performance.

Available tests
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following list is generated from the same case definitions used by the test runner:
For each test, the table lists the effective tolerance for all other floating-point fields followed by every more-specific override.
Material masses and structural consistency checks remain strict and are not included in these comparison-tolerance tables.

.. hercules-test-index::

Adding a test
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Create a directory under :file:`Tests` containing :file:`HERCULES_input.yml` and any required EOS or thermal-profile files, and place the reviewed output files in an :file:`Output_ref` directory.
Add the calculation and its description to :file:`Tests/regression_cases.py`.
The available-test list above is updated automatically when the documentation is rebuilt.
Run :code:`make test` before committing a new case, and update reference outputs only when a change in the expected scientific result is intentional.
