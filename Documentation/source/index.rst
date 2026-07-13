.. HERCULES: Highly Eccentric Rotating Concentric U Layers Equilibrium Structure documentation master file, created by
   sphinx-quickstart on Tue Jul 18 16:05:13 2023.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to HERCULES: Highly Eccentric Rotating Concentric U Layers Equilibrium Structure's documentation!
=========================================================================================================

HERCULES - short for Highly Eccentric Rotating Concentric *U* (potential) Layers Equilibrium Structure - is a code designed to find the equilibrium structure of fluid planets, including bodies that are rotating rapidly. 
This code was originally developed to understand the corotation limit (CoRoL) :cite:`Lock2017` and the origin of the Moon :cite:`Lock2018moon`, but can be used for a wide range of studies where the equilibrium structure of a planet is important.


HERCULES cannot reach the level of accuracy in the gravitational moments needed for modern orbital mission data, but it has the advantage of being able to deal with many layered structures at a large range of rotation rates.
It can also conserve mass and angular momentum, which is needed when modeling planets without an accurate determination of radius. 
The code is efficient, allowing for rapid exploration of phase space.

This user guide contains the :ref:`theoretical background <SecTheory>` for the codeand a description of its :ref:`numerical implementation <SecNumAlgo>`. Sections~\ref{HUG:sec:structures} and \ref{HUG:sec:file_structure} describe the structure of the code, Section~\ref{HUG:sec:input} outlines the input file, Section~\ref{HUG:sec:run} gives instructions as to how to run the code, and the output files are described in Section~\ref{HUG:sec:output}.
Notes on compiling HERCULES are given in Section~\ref{HUG:sec:compiling}.
We also include performance and accuracy tests (Section~\ref{HUG:sec:testing}).
The standard release of HERCULES includes scripts for the analysis of the output produced by the code and a simple tutorial for first-time users, the details of which are given in Sections~\ref{HUG:sec:scripts} and \ref{HUG:sec:tutorial}.
Finally, notes on the different versions of HERCULES, including a list of known issues with the code, are given in Section~\ref{HUG:sec:versions} and a list of published papers using HERCULES is given in Section~\ref{HUG:sec:papers}.


.. toctree::
   :maxdepth: 2
   :caption: Getting started

   Overview/index
   Overview/acquiring
   Overview/compiling
   Overview/running
   Overview/input
   Overview/output
   Overview/Testing/index
   Overview/tutorial
   Overview/citing
   Overview/papers
   Overview/acknowledgements


.. toctree::
   :maxdepth: 2
   :caption: Options and functions

   Numerics/index
   Numerics/algorithm
   Numerics/program_flow
   Numerics/Input/index
   Numerics/Setup/index
   Numerics/Initialization/index
   Numerics/shape
   Numerics/EOS/index
   Numerics/Thermal_pro/index
   Numerics/Mass_conc/index
   Numerics/AM_conc/index
   Numerics/planet_arrays
   Numerics/Integrals/index
   Numerics/Custom/index
   Numerics/Structures/index
   Numerics/File_structure/index
   Numerics/known_issues



   
.. toctree::
   :maxdepth: 2
   :caption: Analysis

   Tools/output.rst
   Tools/Python/index.rst
   Tools/Internal/index.rst
   


.. toctree::
   :maxdepth: 2
   :caption: Theoretical background

   Theory/index
   Theory/table_of_var
   Theory/bib

   


Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
