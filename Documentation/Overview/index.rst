.. Overview of HERCULES
.. _Overview:
   

Overview
=========================================================================================================
   

HERCULES - short for Highly Eccentric Rotating Concentric *U* (potential) Layers Equilibrium Structure - is a code designed to find the equilibrium structure of fluid planets, including bodies that are rotating rapidly. 
This code was originally developed to understand the corotation limit (CoRoL) :cite:`Lock2017` and the origin of the Moon :cite:`Lock2018moon`, but can be used for a wide range of studies where the equilibrium structure of a planet is important.


The code is based on a theoretical framework originally developed for studying the structure of giant planets :cite:`Hubbard2012,Hubbard2013`, but extended to overcome the problems of numerical convergence in modeling highly oblate bodies :cite:`Hubbard2014, Kong2013`.
A planet is modeled as a series of concentric, constant-density spheroids.
The gravitational potential due to each of these spheroids can be calculated and summed to give the total potential at any point within or without the body.
The shape of each of the spheroids is altered iteratively until the surface of each of the spheroids is an equipotential surface.
The code can also iterate to conserve the mass of a number of material layers and the total angular momentum of the structure. HERCULES can use realistic equations of state (EOS) to calculate thermodynamically consistent structures.

HERCULES cannot reach the level of accuracy in the gravitational moments needed for modern orbital mission data, but it has the advantage of being able to deal with many layered structures at a large range of rotation rates.
It can also conserve mass and angular momentum, which is needed when modeling planets without an accurate determination of radius. 
The code is efficient, allowing for rapid exploration of phase space.

This user guide contains the :ref:`theoretical background <SecTheory>` for the codeand a description of its :ref:`numerical implementation <SecNumAlgo>`. Sections~\ref{HUG:sec:structures} and \ref{HUG:sec:file_structure} describe the structure of the code, Section~\ref{HUG:sec:input} outlines the input file, Section~\ref{HUG:sec:run} gives instructions as to how to run the code, and the output files are described in Section~\ref{HUG:sec:output}.
Notes on compiling HERCULES are given in Section~\ref{HUG:sec:compiling}.
We also include performance and accuracy tests (Section~\ref{HUG:sec:testing}).
The standard release of HERCULES includes scripts for the analysis of the output produced by the code and a simple tutorial for first-time users, the details of which are given in Sections~\ref{HUG:sec:scripts} and \ref{HUG:sec:tutorial}.
Finally, notes on the different versions of HERCULES, including a list of known issues with the code, are given in Section~\ref{HUG:sec:versions} and a list of published papers using HERCULES is given in Section~\ref{HUG:sec:papers}.
