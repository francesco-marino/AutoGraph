from pathlib import Path


DOCS_DIR = Path(__file__).resolve().parent

project = "AutoGraph"
author = "AutoGraph developers"
copyright = "2026, AutoGraph developers"

extensions = ["breathe"]
breathe_projects = {
    "AutoGraph": str(DOCS_DIR / "_build" / "doxygen" / "xml"),
}
breathe_default_project = "AutoGraph"

primary_domain = "cpp"
highlight_language = "cpp"
exclude_patterns = ["_build", "REPORT.md"]

html_theme = "sphinx_rtd_theme"
html_logo = "../Logo_AutoGraph.png"
html_theme_options = {
    "navigation_depth": 3,
    "collapse_navigation": False,
}
