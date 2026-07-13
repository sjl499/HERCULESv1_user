NOTES ON PRODUCING DOCUMENTATION

Documentation for HERCULES is produced by a combination of Sphinx, Doxygen, and the Breathe add-on to Sphinx (https://github.com/breathe-doc/breathe/tree/main).

To create a reproducible documentation build environment with conda:

    conda env create -f source/environment.yml
    conda activate hercules-docs

If you update the documentation source files, you can generate new documentation by running the build_docs.sh script from the Documentation/source directory:

    ./build_docs.sh

The script builds Doxygen first, then Sphinx, so that Sphinx can include Doxygen-generated API documentation through Breathe. It removes old generated documentation before copying the new output into Documentation/Sphinx_html and Documentation/doxygen_html.

Some Sphinx pages also use project-specific helpers. In particular, the code file structure page uses the local hercules-code-index directive in source/_extensions/hercules_code_index.py. This directive reads the Doxygen XML generated during the build and creates a compact file-by-file code index that links back to the Doxygen HTML output.
