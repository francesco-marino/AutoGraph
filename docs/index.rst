AutoGraph documentation
=======================

.. image:: ../Logo_AutoGraph.png
   :alt: AutoGraph
   :width: 620px
   :align: center

AutoGraph generates connected many-body diagrams and their algebraic
expressions. It enumerates directed graphs from operator vertices and evaluates
their contractions with Wick's theorem.

The project supports coupled-cluster (including EOM, Lambda, and Bogoliubov
variants), many-body perturbation theory, and self-energy calculations.
Expressions can be written as LaTeX, Python ``opt_einsum`` contractions, or AMC
input.

Start with :doc:`getting_started` to build the program and run the examples,
then see :doc:`input` to write your own inputs. :doc:`api` documents the C++
classes for developers.

.. toctree::
   :maxdepth: 2
   :caption: Contents

   getting_started
   input
   api

Indices
-------

* :ref:`genindex`
* :ref:`search`
