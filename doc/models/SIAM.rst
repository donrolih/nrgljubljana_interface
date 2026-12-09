.. _SIAM:

SIAM
====

The single-impurity Anderson model: one orbital coupled to one channel. Symmetry types ``QS`` (charge and spin),
``QSZ`` (charge and the z-component of spin) and ``ISO`` (isospin and spin, particle-hole symmetric).

Hamiltonian
-----------

.. math::

  H_\mathrm{imp} = \epsilon_1 n + U_1 n_\uparrow n_\downarrow + B_1 S_z

where :math:`n_\sigma = d^\dagger_{\sigma} d_{\sigma}`, :math:`n=\sum_\sigma n_\sigma` and
:math:`S_z = (n_\uparrow - n_\downarrow)/2`. The field :math:`B_1` exists only in ``QSZ``.

In ``ISO`` the model is particle-hole symmetric, :math:`\epsilon_1 = -U_1/2` and no field; the impurity term is
written through the isospin, :math:`2 U_1 I_z^2 - U_1/2 = U_1 n_\uparrow n_\downarrow - U_1 n / 2`, and ``h_loc``
must be zero.

.. literalinclude:: ../../models/SIAM/model.m
   :language: mathematica
   :caption: models/SIAM/model.m (QS)

.. literalinclude:: ../../models/SIAM/QSZ/model.m
   :language: mathematica
   :caption: models/SIAM/QSZ/model.m

.. literalinclude:: ../../models/SIAM/ISO/model.m
   :language: mathematica
   :caption: models/SIAM/ISO/model.m

Parameters
----------

- :math:`U_1`, ``U1``, electron-electron interaction
- :math:`\epsilon_1`, ``eps1``, energy level (``QS``, ``QSZ``); in a DMFT loop pass 0 (``DMFTLoop`` sets ``h_loc`` to the on-site energy minus μ)
- :math:`B_1`, ``B1``, magnetic field (``QSZ``)

The index 1 is an orbital index, kept so that the names are those of models with several orbitals.

Expectation values
------------------

- :math:`\langle n \rangle`, ``n_d``, impurity occupancy
- :math:`\langle n^2 \rangle`, ``n_d^2``, impurity occupancy squared
- :math:`\langle \sum_\sigma d^\dagger_\sigma f_{0\sigma} + \text{h.c.} \rangle`, ``hop0``, hopping between the
  impurity and the zero-th site of the Wilson chain, :math:`f_0` (the bath orbital at the impurity)
- ``QSZ`` only: :math:`\langle S_z \rangle`, ``SZd``, magnetization; :math:`\langle n_\uparrow \rangle` and
  :math:`\langle n_\downarrow \rangle`, ``n_d_u`` and ``n_d_d``

Block structure
---------------

``QS`` and ``ISO``: one block ``imp``, 1x1. ``QSZ``: two blocks ``up`` and ``dn``, 1x1 each.

Susceptibilities
----------------

Charge (``chi_NN``) in all three; spin (``chi_SS``) in ``QS`` and ``QSZ``.
