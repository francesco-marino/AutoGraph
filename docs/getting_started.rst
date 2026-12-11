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
   * - ``CCSD_3N.in``, ``CCSDT_3N.in``
     - CCSD and CCSDT equations with a one-, two-, and three-body Hamiltonian.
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
   * - ``Bogoliubov_Ccsdtq.in``
     - Bogoliubov CCSDTQ equations.
   * - ``Mbpt.in``
     - Time-ordered MBPT energy diagrams through sixth order (28183 diagrams).
   * - ``SelfEnergy.in``
     - Time-ordered self-energy through third order.

Where an input was benchmarked against the literature, its header comment
cites the reference.

Reference outputs
~~~~~~~~~~~~~~~~~

The ``Examples`` folder also holds reference outputs produced by the current
version of the code:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Output
     - Content
   * - ``CCSD.out``, ``CCSD.einsum``
     - CCSD equations as LaTeX and as ``opt_einsum`` code (48 diagrams).
   * - ``CCSDT.out``
     - CCSDT equations from ``Coupled_Cluster_Eqs.in`` (102 diagrams).
   * - ``CCSD_3N.out``, ``CCSDT_3N.out``
     - CCSD and CCSDT equations with a three-body Hamiltonian (116 and 376
       diagrams).
   * - ``Bogoliubov_Ccsdtq.out``
     - Bogoliubov CCSDTQ equations (81 diagrams).
   * - ``Eom_Ccsd.out``, ``Eom_Ccsd.amc``
     - Right and left EOM-CCSD equations as LaTeX and as AMC input
       (26 diagrams). ``Eom_Ccsd.tex`` is the coupled form that AMC produces
       from ``Eom_Ccsd.amc``.
   * - ``Eom_2pr.out``
     - Two-particle-removed EOM equations (19 diagrams).
   * - ``Mbpt.out``
     - MBPT energy diagrams through sixth order (28183 diagrams).

Each ``.out`` and ``.einsum`` file starts with a short comment header that
describes the content and gives the command that produced it. To regenerate
every reference output and compare it with the stored file, run:

.. code-block:: console

   bash Examples/check_outputs.sh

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
