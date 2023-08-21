#!bash
#Script to buidl documentation

doxygen Doxyfile

sphinx-build -E -b html . _build

cp -r doxygen_output/html ../doxygen_html

cp -r _build ../Sphinx_html
