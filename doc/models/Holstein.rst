.. _Holstein:

Holstein
========

The single-orbital Anderson-Holstein model: the SIAM with one local phonon mode coupled to the impurity charge.
Symmetry type ``QS`` (charge and spin).

Hamiltonian
-----------

.. math::

  H_\mathrm{imp} = \epsilon_1 n + U_1 n_\uparrow n_\downarrow + \omega a^\dagger a + g_1 (n - n_1) (a + a^\dagger)

The phonon space is cut off at :math:`N_\mathrm{ph}` phonons.

.. literalinclude:: ../../models/Holstein/model.m
   :language: mathematica
   :caption: models/Holstein/model.m

Parameters
----------

- :math:`\epsilon_1`, ``eps1``, energy level; in a DMFT loop pass 0 (``DMFTLoop`` sets ``h_loc`` to the on-site energy minus μ)
- :math:`U_1`, ``U1``, electron-electron interaction
- :math:`\omega`, ``omega``, phonon frequency
- :math:`g_1`, ``g1``, electron-phonon coupling
- :math:`n_1`, ``n1``, offset (charge reference point for the electron-phonon coupling)
- :math:`N_\mathrm{ph}`, ``Nph``, phonon cutoff, e.g. 10

Expectation values
------------------

- :math:`\langle n \rangle`, ``n_d``, impurity occupancy
- :math:`\langle n^2 \rangle`, ``n_d^2``, impurity occupancy squared
- :math:`\langle \sum_\sigma d^\dagger_\sigma f_{0\sigma} + \text{h.c.} \rangle`, ``hop0``, hopping between the
  impurity and the zero-th site of the Wilson chain
- :math:`\langle a^\dagger a \rangle`, ``nph``, phonon number
- :math:`\langle a \rangle`, ``aan``, phonon annihilation operator
- :math:`\langle a+a^\dagger \rangle`, ``displ``, phonon displacement
- :math:`\langle (a+a^\dagger)^2 \rangle`, ``displ^2``, phonon displacement squared

The phonon operators come from the model's own operators:

.. literalinclude:: ../../models/Holstein/modeloperators.m
   :language: mathematica
   :caption: models/Holstein/modeloperators.m

Block structure
---------------

One block ``imp``, 1x1.

Susceptibilities
----------------

Charge (``chi_NN``) and spin (``chi_SS``).
