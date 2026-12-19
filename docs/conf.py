# outline for a myst_nb project with sphinx
# build with: sphinx-build -nW --keep-going -b html . ./_build/html

# load extensions
extensions = [
    "myst_nb",
    "sphinx_rtd_theme",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
]

# Options for autodoc
autodoc_class_signature = "separated"
autodoc_member_order = "bysource"

myst_enable_extensions = ["dollarmath"]

html_logo = "_static/WAM_logo_v3.png"

# a page with code that fails should not be published
nb_execution_raise_on_error = True
nb_execution_timeout = 120  # seconds; Read the Docs is slower than your own computer

# specify project details
master_doc = "index"
project = "WAM2layers"

# basic build settings
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "**.ipynb_checkpoints"]
nitpicky = True

html_theme = "sphinx_rtd_theme"
