# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
from pathlib import Path
import sys
# sys.path.insert(0, os.path.abspath('.'))

docs_source_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(docs_source_dir / "_extensions"))


# -- Project information -----------------------------------------------------

project = 'HERCULES: Highly Eccentric Rotating Concentric *U* Layers Equilibrium Structure'
copyright = '2023, Simon J. Lock'
author = 'Simon J. Lock'

# The full version, including alpha/beta/rc tags
release = 'v2.0alpha'


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    'sphinx_rtd_theme',
    'sphinxcontrib.bibtex',
    'breathe',
    'hercules_code_index',
    'hercules_test_index',
]


# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']


# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
#html_theme = 'alabaster'
html_theme = "sphinx_rtd_theme"

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']


html_theme_options = {
    #'analytics_id': 'G-XXXXXXXXXX',  #  Provided by Google in your dashboard
    #'analytics_anonymize_ip': False,
    'logo_only': False,
    'prev_next_buttons_location': 'bottom',
    'style_external_links': False,
    'vcs_pageview_mode': '',
    'style_nav_header_background': 'white',
    # Toc options
    'collapse_navigation': True,
    'sticky_navigation': True,
    'navigation_depth': 4,
    'includehidden': True,
    'titles_only': False,
}


bibtex_bibfiles = ['References_processed.bib']

bibtex_default_style = 'plain'
bibtex_reference_style = 'author_year'

# Enable numref
numfig = True

# Keep the checked-in HTML output focused on files needed for browsing.
html_copy_source = False
html_show_sourcelink = False

html_css_files = ['css/custom.css',]

#def setup(app):
#    app.add_css_file('custom.css')

#html_context = {
#    'css_files': [
#        '_static/custom.css',  # overrides for wide tables in RTD theme
#    ],
#}


# For the Breathe extension. Doxygen writes XML into this path before Sphinx is
# run, and Breathe imports that XML into selected Sphinx pages.
breathe_projects = {"hercules": str(docs_source_dir / "doxygen_output" / "xml")}
breathe_default_project = "hercules"
