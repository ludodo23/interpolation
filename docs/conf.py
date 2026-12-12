## docs/conf.py — Sphinx configuration for interpolation

import subprocess, os, re
from pathlib import Path

# -- Project info -------------------------------------------------------------
project   = "interpolation"
copyright = "2026, Ludovic Andrieux"
author    = "Ludovic Andrieux"
release   = "0.4.0"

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

# Breathe appends a build-dependent suffix to some Doxygen refids.
# Resolve only the known namespace member refid to its stable API anchor.
from docutils import nodes

def resolve_doxygen_member(app, env, node, contnode):
    target = node.get("reftarget", "")
    if node.get("refdomain") != "std" or node.get("reftype") != "ref":
        return None
    if not target.startswith("namespaceinterpolation_1aceffacf26abcad483690706f4aace917a"):
        return None
    if app.builder.format == "latex":
        return contnode
    uri = app.builder.get_relative_uri(node["refdoc"], "api_reference")
    return nodes.reference("", "", contnode, refuri=uri + "#extrapolation-mode")

def setup(app):
    app.connect("missing-reference", resolve_doxygen_member)

# Printable manual from the same localized source tree.
latex_engine = "lualatex"
latex_logo = "../assets/logo.png"
latex_documents = [("index", "interpolation-" + language + ".tex",
                    "Interpolation — Documentation complète" if language == "fr" else "Interpolation — Complete Documentation",
                    author, "manual")]
latex_elements = {"papersize": "a4paper", "pointsize": "11pt",
                  "preamble": r"\usepackage{microtype}"}

# Use the standard TeX indexer instead of the failing xindy locale module.
latex_use_xindy = False
