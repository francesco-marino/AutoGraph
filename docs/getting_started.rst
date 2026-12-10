Getting started
===============

Requirements
------------

Building AutoGraph requires a C++20 compiler, Armadillo, BLAS, and LAPACK. The
program runs serially; no MPI or OpenMP is needed.

Build
-----

On GNU/Linux or WSL, adjust the Armadillo settings at the top of
``Makefiles/makefile_GNU`` if needed and run:

.. code-block:: console

   make -f Makefiles/makefile_GNU

This creates ``Main.exe`` in the repository root. ``Makefiles/makefile_intel``
does the same with the Intel compiler and MKL; point ``ARMADILLO_HOME`` at your
Armadillo installation. Run ``make -f Makefiles/makefile_GNU clean`` to remove
the build products.

Generate diagrams
-----------------

Generate the default LaTeX output for the CCSD example:

.. code-block:: console

   ./Main.exe Examples/CCSD.in

Select another output with ``--format=latex``, ``--format=einsum``, or
``--format=amc``. For example:

.. code-block:: console

   ./Main.exe Examples/CCSD.in --format=einsum

Run ``./Main.exe --help`` for the command summary. :doc:`input` describes how
to write your own input files.

Examples
--------

The ``Examples/`` folder contains ready-to-run inputs:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Input
     - Content
   * - ``CCSD.in``
     - CCSD energy, singles, and doubles equations with a one- and two-body
       Hamiltonian.
   * - ``CCSDT1.in``
     - CCSDT-1a approximation.
   * - ``Coupled_Cluster_Eqs.in``
     - Coupled-cluster equations up to high excitation levels; edit the final
       ``Diagram`` block to choose the truncation.
   * - ``Hbar_ccsd.in``
     - One- and two-body terms of the CCSD similarity-transformed Hamiltonian.
   * - ``Lambda.in``
     - Coupled-cluster Lambda (left) equations in terms of Hbar.
   * - ``Eom_Ccsd.in``
     - Right and left EOM-CCSD amplitude equations.
   * - ``Eom_1pa.in``, ``Eom_1pr.in``
     - One-particle-attached and one-particle-removed EOM.
   * - ``Eom_2pa.in``, ``Eom_2pr.in``
     - Two-particle-attached and two-particle-removed EOM.
   * - ``Bogoliubov_Ccsdt.in``
     - Bogoliubov CCSDT equations.
   * - ``Mbpt.in``
     - Time-ordered MBPT energy diagrams through sixth order (883 diagrams).
   * - ``SelfEnergy.in``
     - Time-ordered self-energy through third order.

Some inputs come with reference outputs for comparison: ``CCSD.out``,
``CCSD.einsum``, ``CCSDT.out``, ``Eom_Ccsd.out``, ``Eom_Ccsd.tex``,
``Eom_Ccsd.amc``, ``Eom_2pr.out``, and ``Mbpt.out``. The header comment of each
input cites the reference it was benchmarked against.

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
``docs/api.rst``. Edit the prose pages (``index.rst``, ``getting_started.rst``,
``input.rst``) directly.

Read the Docs rebuilds the site on every push. Doxygen and Sphinx both treat
warnings as errors, so build the docs locally before pushing a change to them.
