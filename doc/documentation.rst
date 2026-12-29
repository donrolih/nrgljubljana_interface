.. _documentation:

Documentation
*************

Examples
--------

.. toctree::
   :maxdepth: 1

   guide/aim
   guide/holstein
   guide/hubbard
   guide/tight_binding
   guide/square_tprime
   guide/2orb-UJ
   guide/spin_mixing
   guide/pairing

DMFT
----

.. toctree::
   :maxdepth: 1

   dmft

Models
------

.. toctree::
   :maxdepth: 1

   models/SIAM
   models/Holstein
   models/2orb-UJ
   guide/defining_models

Miscelaneous
------------

.. toctree::
   :maxdepth: 1

   options_results
   parallelization
   temporary

C++ reference manual
--------------------

The C++ reference manual can be found `here <./doxygen/index.html>`_.

Python reference manual
-----------------------

.. autosummary::
   :toctree: _ref
   :template: autosummary_module_template.rst
   :recursive:

   nrgljubljana_interface.solver
   nrgljubljana_interface.solver_core

Links to all relevant solver parameters:

* :doc:`Construction parameters <_ref/nrgljubljana_interface.solver_core.ConstrParamsT>`
* :doc:`Solve parameters <_ref/nrgljubljana_interface.solver_core.SolveParamsT>`
* :doc:`Low-level NRG parameters <_ref/nrgljubljana_interface.solver_core.NrgParamsT>`
* :doc:`Solve options <_ref/nrgljubljana_interface.solver_core.OptionsT>`
* :doc:`Solve result <_ref/nrgljubljana_interface.solver_core.ResultT>`
* :doc:`Broadening parameters <_ref/nrgljubljana_interface.solver_core.BroadeningParamsT>`
