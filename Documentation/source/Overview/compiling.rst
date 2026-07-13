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

A conda environment file for compiling the C++ code is provided at :file:`Source_code/environment.yaml`.
It installs a C++ compiler, :code:`make`, and the boost headers pinned to version 1.90.0.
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
