## docs/conf.py — Sphinx configuration for interpolation

import subprocess, os

# -- Project info -------------------------------------------------------------
project   = "interpolation"
copyright = "2026, Ludovic Andrieux"
author    = "Ludovic Andrieux"
release   = "0.2.0"

# -- Extensions ---------------------------------------------------------------
extensions = [
    "breathe",          # bridge Doxygen XML → Sphinx
    "myst_parser",      # parse .md files
    "sphinx.ext.autodoc",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinx_rtd_theme",
]

# -- MyST (Markdown) ----------------------------------------------------------
myst_enable_extensions = ["colon_fence", "deflist", "dollarmath"]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}

# -- Breathe ------------------------------------------------------------------
breathe_projects        = {"interpolation": "../doxygen/xml", "interpolation_fr": "../doxygen-fr/xml"}
breathe_default_project = "interpolation"

# -- HTML output --------------------------------------------------------------
html_theme = "sphinx_rtd_theme"
html_logo = "../assets/logo.png"
html_favicon = "../assets/icon.png"
html_theme_options = {
    "navigation_depth": 4,
    "collapse_navigation": False,
    "titles_only": False,
}

# -- General ------------------------------------------------------------------
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# Build each locale independently; common source names preserve page URLs.
language = os.environ.get("DOC_LANGUAGE", "en")
breathe_default_project = "interpolation_fr" if language == "fr" else "interpolation"
html_static_path = ["_static"]
html_js_files = ["language-switch.js"]
exclude_patterns += ["INTERPOLATORS.md", "INTERPOLATORS.en.md", "INTERPOLATORS.fr.md",
                     "api_reference_fr.rst", "getting_started_fr.md",
                     "validation_fr.md", "benchmarks_fr.md", "index_fr.rst",
                     "piecewise_chebyshev.md", "readme.md", "changelog.md", "license.md"]

# External and dependent C++ names are not all part of our API inventory.
# Keep nitpicky checks for explicit document and API links; exempt only
# implicit C++ identifier references emitted inside generated signatures.
nitpick_ignore_regex = [("cpp:identifier", r".*")]
