# Documentation workflow report

## Purpose

This work was prepared on the `documenting-code` branch to introduce a small,
maintainable Doxygen, Breathe, and Sphinx documentation workflow without
changing AutoGraph's runtime behavior or public C++ interfaces.

## Changes

- Added a Sphinx site with an overview, getting-started guide, API reference,
  search page, and general index.
- Added Doxygen XML generation for the root C++ headers and sources.
- Promoted existing comments for the main configuration, vertex, diagram,
  manager, and Wick types into compact Doxygen documentation.
- Standardized class descriptions and converted existing function-level
  comments across the C++ headers and sources to Doxygen blocks.
- Added reproducible Python documentation dependencies and local Make targets.
- Added GitHub Actions validation and Read the Docs configuration.
- Added documentation build instructions to the project README.

## Data flow

1. Doxygen reads the C++ declarations and comments and writes XML under
   `docs/_build/doxygen/xml`.
2. Breathe maps the Doxygen XML into directives used by `docs/api.rst`.
3. Sphinx builds the guide and API reference into `docs/_build/html` using the
   Read the Docs theme.

## Local workflow

Install Doxygen using the system package manager and install the Python tools:

```bash
python3 -m pip install -r docs/requirements.txt
```

Build or clean the documentation from the repository root:

```bash
make -C docs html
make -C docs clean
```

The HTML entry point is `docs/_build/html/index.html`.

## Automation

`.github/workflows/docs.yml` runs the same HTML build for relevant pull
requests and pushes to `main` or `documenting-code`. Warnings fail the build.

`.readthedocs.yaml` installs Doxygen, generates XML before Sphinx starts, and
uses `docs/conf.py`. To publish, import the GitHub repository into Read the
Docs, authorize its webhook, and select the desired default branch. No project
credentials belong in this repository.

## Validation results

Validated locally on 4 November 2026:

- Doxygen 1.15.0 generated `docs/_build/doxygen/xml/index.xml` successfully.
- Sphinx 8.2.3 and Breathe 4.36.0 completed the warnings-as-errors HTML build.
- The overview, API reference, search page, and general index were generated;
  the API page contains the selected `Vertex`, `DiagramManager`, and `Wick`
  references.
- Both YAML configuration files passed syntax parsing, and `git diff --check`
  reported no whitespace errors.
- GitHub Actions configuration is ready; an external run requires a push.
- Read the Docs configuration is ready; an external build requires repository
  import and connection.

## Limitations and next steps

- The initial API reference intentionally covers representative public types;
  many small accessors and implementation helpers remain undocumented.
- Usage documentation currently reuses the README quick start rather than
  describing the complete input-file grammar.
- Good next targets are the input format, output conventions, and one worked
  example for each diagram family.
