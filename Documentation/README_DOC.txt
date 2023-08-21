NOTES ON PRODUCING DOCUMENTATION

Documentation for HERCULES is produced by a combination of Sphinx, Doxygen, and the breathe add on to Sphinx (https://github.com/breathe-doc/breathe/tree/main). If you update the documentation, you can compile by first running the Doxygen makefile by running:

doxygen Doxyfile

in the Documents directory. You then compile Sphinx by running

sphinx-build -E -b html . _build

Integration between these documentations is still a work in progress. More updates soon. 
