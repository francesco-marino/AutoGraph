C++ reference
=============

AutoGraph runs in three stages. ``ConfigReader`` parses the input into
``DiagramSpecification`` objects. For each one, a ``DiagramManager`` subclass
enumerates every adjacency matrix compatible with the vertices' line counts
and builds a ``Diagram`` from each. Each diagram contracts its operators with
``Wick`` and renders the result as LaTeX, ``opt_einsum``, or AMC output.

Configuration and vertices
--------------------------

.. doxygenstruct:: ProgramOptions
   :members:

.. doxygenstruct:: DiagramSpecification
   :members:

.. doxygenclass:: ConfigReader
   :members:

.. doxygenclass:: Vertex
   :members:

Diagram model
-------------

.. doxygenclass:: Diagram
   :members:

.. doxygenclass:: DiagramManager
   :members:

Coupled-cluster diagrams
------------------------

.. doxygenclass:: ExponentialOperator
   :members:

.. doxygenclass:: CoupledClusterDiagram
   :members:

.. doxygenclass:: CoupledClusterDiagramManager
   :members:

Time-ordered diagrams
---------------------

.. doxygenclass:: TimeOrderedDiagram
   :members:

.. doxygenclass:: TimeOrderedDiagramManager
   :members:

Wick contractions
-----------------

.. doxygenstruct:: AmcTerm
   :members:

.. doxygenstruct:: WickCut
   :members:

.. doxygenclass:: FieldOp
   :members:

.. doxygenclass:: MbOperator
   :members:

.. doxygenclass:: DiagStats
   :members:

.. doxygenclass:: Wick
   :members:

Utilities
---------

.. doxygenfunction:: cartesian_product

.. doxygenfunction:: generate_sequences

.. doxygenfunction:: select_by_condition

.. doxygenfunction:: IndexUpperTriangular

.. doxygenfunction:: ProcessMbString

.. doxygenfunction:: ReadKeyValue

.. doxygenfunction:: GetTime
