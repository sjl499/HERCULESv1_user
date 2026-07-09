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
For new installations, use boost 1.90 or later if available. Older boost versions may also work if they provide the required special functions, but the current build has been checked against boost 1.90.
The *boost* libraries are used to efficiently calculate the Legendre polynomials and could be replaced by another library if preferred.


GNU compiler
---------------------------

The default :file:`Makefile` uses the GNU C++ compiler. The current flags use C++14 and include common Homebrew boost include paths. Use the path appropriate for the local system; if multiple :code:`CFLAGS` lines are present, the last active line is the one used by :code:`make`.

.. code:: bash
	  
	  CFLAGS = -o3 -ansi -g -Wall -std=c++14 -I /usr/local/opt/boost/include
	  CFLAGS = -o3 -ansi -g -Wall -std=c++14 -I /opt/homebrew/include
	  LIBS = -l stdc++ -lm
	  CXX = g++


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
