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

The ``Examples/`` folder contains the inputs and reference outputs for the
applications discussed in the AutoGraph paper, together with a few additional
examples. All reference outputs were produced by the current version of the
code.

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Application
     - Input
     - Reference output (diagrams)
   * - Coupled cluster, two-body Hamiltonian
     - ``CCSD.in``, ``Coupled_Cluster_Eqs.in``
     - ``CCSD.out``, ``CCSDT.out``, ``CCSDTQ.out``, ``CCSDTQP.out``, ``CCSDTQPH.out`` (48, 102, 183, 289, 431 diagrams)
   * - Coupled cluster, three-body Hamiltonian
     - ``Coupled_Cluster_Eqs.in``
     - ``CCSD_3B.out``, ``CCSDT_3B.out``, ``CCSDTQ_3B.out`` (116, 376, 822)
   * - Similarity-transformed Hamiltonian (CCSD)
     - ``Hbar_ccsd.in``
     - ``Hbar_ccsd.out`` (94)
   * - Bogoliubov coupled cluster
     - ``Bogoliubov_Ccsdt.in``
     - ``BCCSD.out``, ``BCCSDT.out``, ``BCCSDTQ.out``, ``BCCSDTQP.out`` (27, 50, 81, 120)
   * - Time-ordered MBPT energy, 2nd to 6th order
     - ``Mbpt.in``
     - ``Mbpt.out`` (28183)
   * - Time-ordered self-energy, 2nd and 3rd order
     - ``SelfEnergy.in``
     - ``SelfEnergy.out`` (20)
   * - EOM-CCSD, right and left
     - ``Eom_Ccsd.in``
     - ``Eom_Ccsd.out``, ``Eom_Ccsd.amc``, ``Eom_Ccsd.tex`` (26)
   * - Particle-attached and -removed EOM (EA, IP, DEA, DIP)
     - ``Eom_1pa.in``, ``Eom_1pr.in``, ``Eom_2pa.in``, ``Eom_2pr.in``
     - ``Eom_1pa.out``, ``Eom_1pr.out``, ``Eom_2pa.out``, ``Eom_2pr.out`` (8, 8, 19, 19)
   * - ``opt_einsum`` contractions (NuLattice demonstration)
     - ``CCSD.in``, ``Coupled_Cluster_Eqs.in``
     - ``CCSD.einsum``, ``CCSDT.einsum`` (48, 102)
   * - Coupled-cluster Lambda equations
     - ``Lambda.in``
     - ``Lambda.out`` (29)
   * - CCSDT-1a approximation
     - ``CCSDT1.in``
     - ``CCSDT1.out`` (57)

``Coupled_Cluster_Eqs.in`` and ``Bogoliubov_Ccsdt.in`` cover several
truncations: edit their final ``Diagram`` block to choose one (the files list
the settings). Each ``.out`` and ``.einsum`` file starts with a short comment
header that describes its content and gives the command, and any ``Diagram``
settings, that reproduce it. Where an input was benchmarked against the
literature, its header comment cites the reference.

``Eom_Ccsd.tex`` is the angular-momentum-coupled form of the EOM-CCSD
equations, obtained by running AMC on ``Eom_Ccsd.amc``:

.. code-block:: console

   ./Main.exe Examples/Eom_Ccsd.in --format=amc > Examples/Eom_Ccsd.amc
   amc -o Examples/Eom_Ccsd.tex Examples/Eom_Ccsd.amc

The scripts that use the ``opt_einsum`` output to solve the CCSD and CCSDT
equations with NuLattice are available at
https://github.com/francesco-marino/NuLattice.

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
