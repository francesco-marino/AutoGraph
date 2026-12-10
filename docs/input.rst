Input files
===========

An AutoGraph input file declares operator vertices and then lists the diagram
families to generate from them. It is a plain-text file made of blocks:

.. code-block:: text

   Vertex { ... }               // one operator, or a named group of operators
   ExponentialOperator { ... }  // a truncated e^T built from cluster vertices
   Diagram { ... }              // one family of diagrams to generate
   Options { ... }              // legacy, ignored

Blocks may appear in any order and any number of times. Inside a block, each
setting is a ``key = value`` assignment on its own line.

.. note::

   The parser is deliberately simple. Write each block header exactly as shown,
   with a single space before ``{``. A block ends at the first ``}``.

   Lines starting with ``//`` are comments, but only in a limited sense: a
   commented assignment such as ``// H = Ham3b`` is ignored, but a commented
   block header such as ``// Diagram {`` is still recognised. To disable a
   block, delete it. Keep comments outside ``Vertex`` blocks, because keys there
   are matched anywhere in the block text.

Command line
------------

.. code-block:: console

   ./Main.exe <input-file> [--format=latex|einsum|amc]
   ./Main.exe --help

``--format`` selects the output:

``latex`` (default)
   Symbolic LaTeX expressions, one per diagram, followed by the total number
   of diagrams and the run time.
``einsum``
   Python contractions for ``opt_einsum``. The definitions of the permutation
   operators (``pAB``, ``pIJ``, ...) are printed once, before the diagrams.
``amc``
   Tensor declarations and equations for the AMC angular-momentum-coupling
   code. Only the AMC input is printed.

Output goes to standard output; redirect it to a file to keep it.

Vertex
------

A ``Vertex`` block declares one operator. This is the cluster amplitude
:math:`T_2` from ``Examples/CCSD.in``:

.. code-block:: text

   Vertex {
       name = T2
       type = pp,hh
       symbol = t
       scalar = true
   }

``name`` (required)
   Identifier used by groups, exponential operators, and ``Diagram`` blocks.
   For ``--format=amc`` it must also be a valid AMC identifier.
``type`` (required)
   Lines attached to the vertex, in one of two forms:

   * ``(n,m)``: *n* outgoing and *m* incoming lines of unrestricted kind,
     e.g. ``(2,2)`` for a two-body interaction.
   * ``bra,ket``: one character per line, outgoing lines left of the comma,
     incoming lines right of it. ``p`` is a particle line, ``h`` a hole line,
     and ``a`` a quasiparticle line of either kind (used for Bogoliubov
     amplitudes). Either side may be empty: ``p,`` is a single outgoing
     particle line and ``aa,`` two outgoing quasiparticle lines.

   For an ``external`` vertex the two sides are swapped.
``symbol``
   Symbol used for the tensor in LaTeX and AMC output (one token, no spaces).
``Hvertex``
   ``true`` marks the Hamiltonian (or another operator being transformed) in
   coupled-cluster diagrams. Default ``false``. Declare Hamiltonian vertices
   with the ``(n,m)`` form of ``type``; the ``bra,ket`` form triggers a
   warning.
``external``
   ``true`` marks the projection vertex that carries the open lines of the
   result, e.g. the singles or doubles projection :math:`\langle\Phi_{ij}^{ab}|`.
   Default ``false``.
``scalar``
   Whether the tensor is a rotational scalar. It only affects the
   ``scalar=`` field of AMC declarations. Default ``true``.
``must_be_connected``
   Accepted for compatibility but currently ignored.

Vertex groups
~~~~~~~~~~~~~

A ``Vertex`` block that contains a ``vertices`` key defines a named group
instead of an operator:

.. code-block:: text

   Vertex {
       name = Ham2b
       vertices = [F, V]
   }

``vertices`` is a single entry or a bracketed, comma-separated list. An entry
can be:

* a vertex name;
* another group (groups may nest, but not form cycles);
* ``0``, meaning "no vertex";
* a product ``A*B*...`` of vertices, which is meaningful in ``ampl``
  (see below). For example, ``Examples/Mbpt.in`` defines
  ``H3`` with ``vertices = V*V*V``.

Wherever a ``Diagram`` key accepts a vertex, it also accepts a group. AutoGraph
then generates one diagram family per group member.

ExponentialOperator
-------------------

An ``ExponentialOperator`` block names a truncated exponential
:math:`e^{T}` built from cluster vertices:

.. code-block:: text

   ExponentialOperator {
       name = Ccsd
       vertices = [T1, T2]
   }

``name`` (required)
   Identifier used in ``ampl``.
``vertices`` (required)
   The cluster vertices, ordered by increasing excitation level
   (``T1, T2, ...``). Groups are expanded.
``max_number``
   Maximum number of copies of the last (highest-level) vertex allowed in a
   product. Default 50, i.e. effectively unlimited. Set it, for example, to 1
   to keep at most one :math:`T_3` factor.

Used in ``ampl``, the operator expands to every product of its vertices with 0
to 4 factors, including the empty product. If the ``H`` vertex is a three-body
Hamiltonian (``type = (3,3)`` with ``Hvertex = true``) the limit is 6 factors.

Diagram
-------

Each ``Diagram`` block requests one or more diagram families. The CCSD
amplitude equations in ``Examples/CCSD.in`` are:

.. code-block:: text

   Diagram {
       out = [0, S, D]
       H = Ham2b
       ampl = Ccsd
   }

``out`` (required)
   The external (projection) vertex. ``0`` means none, e.g. for the energy.
``H``
   The Hamiltonian vertex. Required for coupled-cluster diagrams and not
   allowed when ``time_ordered = true``.
``ampl`` (required)
   The amplitude vertices. Each list entry is an alternative, and each
   alternative is a product ``A*B*...`` whose factors are vertices, groups, or
   exponential operators.
``ampl_left``
   An optional second amplitude field with the same syntax. Each alternative
   is combined with each alternative of ``ampl``.
``include_disconnected``
   ``true`` keeps disconnected diagrams. Default ``false``.
``time_ordered``
   ``true`` generates time-ordered (Goldstone) diagrams, as used for MBPT and
   self-energies, instead of coupled-cluster diagrams. Default ``false``.

AutoGraph expands every combination of ``out`` × ``H`` × ``ampl``
(× ``ampl_left``) into a separate set of vertices and generates all valid
diagrams for each. So the block above yields the energy and the singles and
doubles equations in one run.

A time-ordered example from ``Examples/Mbpt.in``:

.. code-block:: text

   Diagram {
       out = 0
       ampl = [H2, H3, H4, H5, H6]
       time_ordered = true
   }

Options
-------

An ``Options`` block with ``include_3n = true|false`` is still accepted so
that old coupled-cluster inputs keep working, but it has no effect. Three-body terms are selected by
including a three-body vertex in ``H``.
