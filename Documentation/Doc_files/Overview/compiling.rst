.. Compilation notes
   

.. _HUG-sec-compiling:

Compilation
=========================================================================================================

HERCULES can be compiled using both the `GNU <https://gcc.gnu.org/>`_ and `intel <https://software.intel.com/en-us/c-compilers>`_ C++ compilers. Example make files, :file:`Makefile_gcc` and :file:`Makefile_icc`, are provided with the HERCULES source code. The main text of the make file is the same in both cases but the flags relevant to the two compilers are given below.
Using these make files, HERCULES can be compiled using the :code:`make` command.



Required C++ libraries
-------------------------------

Other than the standard C++ libraries, HERCULES requires the `boost special function maths library
<http://www.boost.org/doc/libs/1_60_0/libs/math/doc/html/special.html>`_.
The *boost* libraries are to efficiently calculate the Legendre polynomials and could be replaced by another library if preferred. 


GNU compilers
---------------------------

I used the following flags for the GNU C++ compiler to compile HERCULES on a late-2013 iMac running macOS Sierra version 10.12.6.
Note that the :code:`-l` flag is the location of the boost libraries.

.. code:: bash
	  
	  CFLAGS = -o1 -ansi -g -Wall -std=c++11 -I /Applications/C_libraries/boost_1_59_0
	  LIBS = -l stdc++ -lm
	  CXX = g++


Intel compilers
------------------------

The followings flags for the intel C++ compiler have been used to successfully compile HERCULES on the `Harvard Odyssey cluster <https://www.rc.fas.harvard.edu/odyssey/>`_.
Note that a flag to the location of the boost libraries might be required on other systems. 

.. code:: bash
	  
	  CFLAGS = -O3 -std=c++11 
	  LIBS = 
	  CXX=icc


The build on Odyssey required some minor alterations to the code to run with the new compiler. 
The corrections were well flagged by the compiler and simple to make.

