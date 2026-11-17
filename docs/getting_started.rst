Getting started
===============

Requirements
------------

Building AutoGraph requires a C++20 compiler, Armadillo, BLAS, and LAPACK. On
GNU/Linux or WSL, adjust the Armadillo paths in ``Makefiles/makefile_GNU`` when
needed and run:

.. code-block:: console

   make -f Makefiles/makefile_GNU

This creates ``Main.exe`` in the repository root.

Generate diagrams
-----------------

Generate the default LaTeX output for the CCSD example:

.. code-block:: console

   ./Main.exe Examples/CCSD.in

Select another output with ``--format=latex``, ``--format=einsum``, or
``--format=amc``. For example:

.. code-block:: console

   ./Main.exe Examples/CCSD.in --format=einsum

Run ``./Main.exe --help`` for the command summary. Additional inputs for MBPT,
self-energy, equation-of-motion CC, and Bogoliubov CC are available under
``Examples/``.

Build these docs
----------------

Install Doxygen and the Python dependencies, then build the HTML site:

.. code-block:: console

   python3 -m pip install -r docs/requirements.txt
   make -C docs html

The result is written to ``docs/_build/html``.

Keep the docs updated
---------------------

The C++ reference is generated from Doxygen comments, and ``EXTRACT_ALL`` is
off, so a class or member appears only when it carries one. To document code,
add a one-line ``///`` or ``/** ... */`` comment above the declaration. To add
a new class to the reference, add a ``.. doxygenclass:: Name`` directive in
``docs/api.rst``; edit the prose pages (``index.rst``, ``getting_started.rst``)
directly.

Every push rebuilds the site on Read the Docs and in the GitHub Actions
``Documentation`` workflow. Both fail on warnings, so a broken reference must be
fixed before it can merge.
