# Sphinx configuration for the wbsae Python documentation.
# Build:  pip install .[docs]  &&  sphinx-build -b html docs docs/_build/html
import os
import sys

sys.path.insert(0, os.path.abspath(".."))
import wbsae  # noqa: E402

project = "wbsae"
author = "Minh Cong Nguyen, Paul Andres Corral Rodas, Joao Pedro Azevedo, Qinghua Zhao, Diana Carolina Garcia Rojas, Hoa Bao Nguyen"
copyright = "2026, " + author
release = wbsae.__version__
version = ".".join(release.split(".")[:2])

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.mathjax",
    "sphinx.ext.intersphinx",
    "sphinx.ext.viewcode",
    "numpydoc",
    "myst_parser",
    "sphinx_copybutton",
]

autosummary_generate = True
autodoc_typehints = "none"           # signatures and types are documented in the docstrings
autodoc_member_order = "bysource"
numpydoc_show_class_members = False
numpydoc_xref_param_type = False
numpydoc_xref_ignore = {"optional", "default", "of", "or", "array-like", "int", "float",
                        "str", "bool", "dict", "list", "sequence", "object"}
numpydoc_xref_aliases = {
    "DataFrame": "pandas.DataFrame", "Series": "pandas.Series",
    "LMMResult": "wbsae.LMMResult", "REMLResult": "wbsae.REMLResult",
    "EBResult": "wbsae.EBResult", "SimResult": "wbsae.SimResult",
}
myst_heading_anchors = 3
myst_enable_extensions = ["dollarmath"]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "pandas": ("https://pandas.pydata.org/docs/", None),
}

html_theme = "furo"
html_title = f"wbsae {release}"
html_static_path = ["_static"]
templates_path = ["_templates"]
exclude_patterns = ["_build"]
suppress_warnings = ["myst.xref_missing"]
copybutton_prompt_text = r">>> |\.\.\. "
copybutton_prompt_is_regexp = True
