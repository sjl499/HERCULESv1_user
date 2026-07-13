.. Acquiring HERCULES
   

Acquiring HERCULES
=========================================================================================================
   

HERCULES is an open-acces code made available through a GNU General Public License v3, which allows for unrestricted use, copying, and development of the code. We encourage everyone to make use of any and all aspects of the code that they wnt!

The most recent robust release of HERCULES can be acquired through a `GitHub repository <https://github.com/sjl499/HERCULESv1_user/>`_ and releases used in publications should be archived on `Zenodo <https://zenodo.org/>`_. There is also a forked development repository for HERCULES, access to which is available on request from `Simon Lock <https://sjl499.github.io/>`_, which contains more experimental features and updates to the code which have not necesseraly been fully tested. Any developments used in publications should be pushed to the publice version of HERCULES.


Build environment
-------------------------------

A conda environment file for compiling the C++ source code is included at :file:`Source_code/environment.yaml`.
This environment pins the boost headers to version 1.90.0, matching the version required by the default :file:`Makefile`, and installs the compiler tools used for local builds.
From the top-level HERCULES directory, the environment can be created using

.. code:: bash

	  conda env create -f Source_code/environment.yaml
	  conda activate hercules-build
