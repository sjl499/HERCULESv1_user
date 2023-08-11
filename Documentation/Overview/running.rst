.. running options
   
.. _HUG-sec-run:

Running the code
=========================================================================================================


After compilation (see Section :ref:`HUG-sec-compiling`) HERCULES is run by simply typing ``./hercules`` in the command line. Some parameters can be set at runtime:

``-if`` or ``--input-file`` **string**
   The parameter file to use in the simulation. If not specified, defaults to ``HERCULES_input.yml`` in the run directory.

``-iv`` or ``--input-version`` **int**
   Format version of the input file. If not specified, defaults to YAML input format.
      0: Allows for running of HERCULES using the bespoke input file format employed by HERCULES v1 (Section :ref:`HUG-sec-input-v1`).
      
      1: Modified `YAML <https://yaml.org/>`_ format (Section :ref:`HUG-sec-input`).

``-v``, ``-vv``, or ``-vvv``; or ``--verbosity`` **int**
   Sets the detail of command line output. 
   



.. Note::
   The output directory specified in the parameter file, by default an ``Output`` directory in the run directory, should exist before runtime.
