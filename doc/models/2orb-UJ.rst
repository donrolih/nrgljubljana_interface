.. _2orb-UJ:

2orb-UJ
=======

The two-orbital Anderson impurity model, each orbital coupled to its own channel, with intra- and inter-orbital
interactions and a Hund's coupling. Symmetry types ``QS`` (charge and spin), ``U1`` (charge only: spin mixing) and
``SPSU2`` (spin only: pairing). The same model in all three; it has no field.

Hamiltonian
-----------

.. math::

  H_\mathrm{imp} = \sum_{i} \epsilon_i n_i + \sum_i U_i n_{i\uparrow} n_{i\downarrow} + U_{12} n_1 n_2
  + J_{12} \mathbf{S}_1 \cdot \mathbf{S}_2

where :math:`\mathbf{S}_i` are the spin operators:

.. math::

  \mathbf{S}_i = \frac{1}{2} d_{i\alpha}^\dagger \boldsymbol{\sigma}_{\alpha\beta} d_{i\beta}

.. literalinclude:: ../../models/2orb-UJ/model.m
   :language: mathematica
   :caption: models/2orb-UJ/model.m

Parameters
----------

- :math:`\epsilon_i`, ``eps1`` and ``eps2``, energy levels; in a DMFT loop pass 0 (``DMFTLoop`` sets ``h_loc`` to the on-site energy minus μ)
- :math:`U_i`, ``U1`` and ``U2``, electron-electron interaction
- :math:`U_{12}`, ``U12``, inter-orbital charge repulsion
- :math:`J_{12}`, ``J12``, inter-orbital exchange (Hund's) coupling

A hopping between the orbitals is an off-diagonal element of ``h_loc``.

Expectation values
------------------

- :math:`\langle n_i \rangle`, ``n_d1`` and ``n_d2``, orbital occupancies
- :math:`\langle n_i^2 \rangle`, ``n_d1^2`` and ``n_d2^2``, orbital occupancies squared
- :math:`\langle n_1 n_2 \rangle`, ``n_d1n_d2``, charge correlation
- :math:`\langle \mathbf{S}_1 \cdot \mathbf{S}_2 \rangle`, ``S_d1S_d2``, spin correlation
- ``U1``: :math:`\langle S_{z,i} \rangle`, ``SZd1`` and ``SZd2``; :math:`\langle n_{i\uparrow} \rangle` and
  :math:`\langle n_{i\downarrow} \rangle`, ``n_d1_u``, ``n_d1_d``, ``n_d2_u`` and ``n_d2_d``

``n_d1n_d2`` and ``S_d1S_d2`` come from the model's own operators:

.. literalinclude:: ../../models/2orb-UJ/modeloperators.m
   :language: mathematica
   :caption: models/2orb-UJ/modeloperators.m

Block structure
---------------

``QS``: one block ``imp``, 2x2 (the orbitals). ``U1``: one block ``ud``, 4x4 (d1↑, d2↑, d1↓, d2↓). ``SPSU2``: one
block ``nambu``, 4x4, the Nambu spinor (d1↑, d2↑, d1↓†, d2↓†).

Susceptibilities
----------------

Charge (``chi_NN``) and spin (``chi_SS``), 2x2: every pair of orbitals.
