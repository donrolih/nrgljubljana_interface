.. _defining_models:

Defining models
===============

An impurity model is a file ``model.m`` in the language of ``nrginit++``, the model generator of NRG Ljubljana
(based on sneg_). The interface reads the model, finds its impurity orbitals and builds everything else: the block
structure, the operators, the correlators, the NRG input of each twist. Nothing has to be generated in advance, and
Mathematica is not needed.

.. _sneg: http://nrgljubljana.ijs.si/sneg

What a model states
-------------------

A model states three things:

- the band, with ``def1ch[n]`` ... ``def4ch[n]``: K = 1 ... 4 channels and n impurity orbitals;
- the impurity orbitals: ``impuritybasis = {d[1], ..., d[n]}``, or without it ``d[]`` (and ``a[]`` for n = 2);
- ``Hint``: everything at the impurity that is not a one-body fermion term, that is the interaction, phonons or
  local spins. Parameters stay symbolic; their values are the ``model_parameters`` of the solve.

Optionally, ``Heps`` holds the model's own one-body terms (levels, a magnetic field, a hopping between orbitals),
again with symbolic parameters.

A model does not set ``H``; a model that does is refused. The interface assembles the Hamiltonian as

.. code-block:: mathematica

   H = H0 + Heps + Hloc + Hint + Hc;

where ``H0`` and ``Hc`` are the first site of the Wilson chain and the hybridization, both from the discretized Δ,
and ``Hloc`` is written from ``h_loc`` (below). Everything else of the ``nrginit++`` language may be used.

Example: two orbitals
---------------------

The shipped model ``2orb-UJ``, two orbitals each coupled to its own channel, with Hubbard U on each, an
inter-orbital density interaction and a Hund's coupling:

.. literalinclude:: ../../models/2orb-UJ/model.m
   :language: mathematica

``def2ch[2]`` declares two channels and two orbitals; ``impuritybasis`` names the orbitals ``d[1]`` and ``d[2]``, and
orbital k couples to channel k. ``Heps`` holds the levels, ``Hint`` the interaction, written with the sneg_ functions
``number``, ``hubbard``, ``nc`` and ``spinspin``. The parameters ``eps1``, ``eps2``, ``U1``, ``U2``, ``U12``, ``J12``
are set at the solve::

    S = Solver(model="2orb-UJ", symtype="QS")
    S.solve(..., model_parameters={"U1": 1.0, "U2": 1.0, "U12": 0.5, "J12": 0.2, "eps1": -0.5, "eps2": -0.5})

A model parameter the model does not use is refused, so a misspelled name is an error.

One-body terms: ``Heps`` and ``h_loc``
--------------------------------------

The one-body part of the impurity can come from two places:

- ``Heps`` in the model, in the model's parameters;
- ``h_loc``, a solve parameter: one matrix per block, ``h_loc[block][i, j]`` the coefficient of
  :math:`d_i^\dagger d_j`. It is written as ``Hloc``, zero for a block not given.

Both enter the non-interacting Green's function, :math:`G_0^{-1} = \omega - h - \Delta(\omega)`, and neither enters
the self-energy: the auxiliary operators of the self-energy trick are commutators with ``Hint`` alone. The DMFT loop
sets ``h_loc`` to the lattice's local term minus μ in every iteration, so in a DMFT script the model's own levels are
zero (``eps1=0``); a level in both places would be counted twice. :ref:`dmft_level` compares the two forms in a DMFT
iteration.

A one-body term inside ``Hint`` still gives the exact Σ (its static part is in the Hartree term, the rest cancels),
but less accurately, since the cancellation is only approximate with broadened spectra. The interface cannot detect
such a term. A simple check is a solve at U = 0: Σ must vanish there.

The exception is ``symtype="ISO"``, where a level would break the isospin symmetry: ``h_loc`` must be zero and
``Hint`` holds the whole impurity term (see ``models/SIAM/ISO/model.m``).

Coupled and side-coupled orbitals
---------------------------------

With ``defKch[n]`` the first K orbitals couple to channels 1 ... K, in order; the other n − K orbitals are
side-coupled, they couple only to other impurity orbitals. A dot side-coupled to the SIAM:

.. code-block:: mathematica

   def1ch[2];
   Hint = U1 hubbard[d[]] + Ua hubbard[a[]];

``def1ch[2]`` names the orbitals ``d[]`` (coupled) and ``a[]`` (side-coupled). The levels and the hopping t between
them are a one-body term, here in ``h_loc``::

    S = Solver(model="side.m", symtype="QS")
    S.Delta_w['imp'][0, 0] << ...   # the bath of d; the other elements of Delta_w stay zero
    S.solve(..., model_parameters={"U1": 0.5, "Ua": 0.3},
            h_loc={"imp": np.array([[eps_d, t], [t, eps_a]])})

``Delta_w`` has the rows and columns of every orbital, but those of a side-coupled orbital must be zero; a nonzero
element is refused, never dropped.

Block structure
---------------

The blocks of G, Σ and Δ follow from the symmetry type and the n impurity orbitals:

=============  ==========================  ========  ===========================================================
``symtype``    blocks                      size      components, in the order of the rows and columns
=============  ==========================  ========  ===========================================================
``QS``         ``imp``                     n         :math:`d_1, \ldots, d_n`, for both spins
``ISO``        ``imp``                     n         :math:`d_1, \ldots, d_n`, for both spins
``QSZ``        ``up``, ``dn``              n each    :math:`d_{1\uparrow}, \ldots, d_{n\uparrow}`; :math:`d_{1\downarrow}, \ldots, d_{n\downarrow}`
``U1``         ``ud``                      2n        :math:`d_{1\uparrow}, \ldots, d_{n\uparrow}, d_{1\downarrow}, \ldots, d_{n\downarrow}`
``SPSU2``      ``nambu``                   2n        :math:`d_{1\uparrow}, \ldots, d_{n\uparrow}, d_{1\downarrow}^\dagger, \ldots, d_{n\downarrow}^\dagger`
``SPU1``       ``nambu``                   2n        as ``SPSU2``
=============  ==========================  ========  ===========================================================

The names:

- ``imp``: one block standing for both spins, in the symmetry types where the two are equivalent (spin SU(2)). Its
  degeneracy is 2: a sum over the spins, such as the occupancy, counts it twice. TRIQS has no such block; a code
  that expects one block per spin gets two copies of it, or renames it (``up_0`` for dft_tools).
- ``up`` and ``dn``: one block per spin, when only :math:`S_z` is conserved (a magnetic field).
- ``ud``: one block for both spins, with the spin-flip elements, when spin is not conserved; the TRIQS name of a
  spin-mixing block.
- ``nambu``: the Nambu spinor, the particles :math:`d_{i\uparrow}` and the holes :math:`d_{i\downarrow}^\dagger`,
  when charge is not conserved (pairing). Element :math:`(i, n + j)` is the anomalous propagator of
  :math:`d_{i\uparrow}` and :math:`d_{j\downarrow}`; the hole block :math:`(n + i, n + j)` is that of the holes,
  :math:`-G_{ji\downarrow}(-\omega)^*` for a normal state. ``SPSU2`` keeps spin SU(2), ``SPU1`` only
  :math:`S_z`.

The solver describes its blocks::

    S = Solver(model="2orb-UJ", symtype="SPSU2")
    S.gf_struct       # [('nambu', 4)]
    S.degeneracy()    # {'nambu': 1}
    S.components()    # {'nambu': [('d1', 'up', 'particle'), ('d2', 'up', 'particle'),
                      #            ('d1', 'dn', 'hole'), ('d2', 'dn', 'hole')]}
    S.holes()         # {'nambu': array([2, 3])}

Blocks are renamed at construction, ``Solver(..., block_names={"imp": "up_0"})``; the other functions follow the new
names.

Spin mixing and pairing
-----------------------

The model is written for the physical orbitals in every symmetry type: ``Heps`` and ``Hint`` hold :math:`d_{i\sigma}`
and their parameters, whatever the blocks. ``Delta_w`` and ``h_loc`` are given in the block's components.

In ``U1`` a block ``ud`` holds both spins. Element :math:`(i, n + j)` of ``h_loc["ud"]`` is the coefficient of
:math:`d_{i\uparrow}^\dagger d_{j\downarrow}`, so a field along x enters there: for one orbital,
``h_loc={"ud": [[eps + Bz/2, Bx/2], [Bx/2, eps - Bz/2]]}``. ``Delta_w["ud"]`` may mix the spins with any Hermitian
Γ, also with complex elements; then the run is complex.

In ``SPSU2`` and ``SPU1`` the block ``nambu`` holds the spinor :math:`(d_\uparrow, d_\downarrow^\dagger)` of each orbital.
Its one-body term is

.. math::

   h_\mathrm{loc} = \begin{pmatrix} \epsilon_\uparrow & D \\ D^\dagger & -\epsilon_\downarrow^T \end{pmatrix},
   \qquad \psi^\dagger h_\mathrm{loc} \psi = \sum_{ij} \epsilon_{\uparrow ij} d_{i\uparrow}^\dagger d_{j\uparrow}
   + \sum_{ij} \epsilon_{\downarrow ij} d_{i\downarrow}^\dagger d_{j\downarrow}
   + \sum_{ij} \left( D_{ij} d_{i\uparrow}^\dagger d_{j\downarrow}^\dagger + \mathrm{h.c.} \right) + \mathrm{const}:

a hole's level is minus the level of its spin-down orbital, and :math:`D_{ij}` is the pairing, the coefficient of
:math:`d_{i\uparrow}^\dagger d_{j\downarrow}^\dagger`. ``SPSU2`` conserves spin, so it takes
:math:`\epsilon_\downarrow = \epsilon_\uparrow` and singlet pairing, :math:`D = D^T`; ``SPU1`` allows a field
(:math:`\epsilon_\downarrow \ne \epsilon_\uparrow`). A level in the model, such as ``eps1``, needs no such care: it
is written for the physical orbitals.

``Delta_w["nambu"]`` is the hybridization of the spinor. For a normal bath its hole block is that of the holes,
:math:`\Delta_{n+i, n+j}(\omega) = -\Delta_{\downarrow ij}(-\omega)^*`; for a bath symmetric in ω and spin, the
same matrix as the particle block (``0.1 * SemiCircular(1.0)`` times the identity, for example). A bath with pairing
has particle-hole elements. Their integral over ω must vanish: it would couple the impurity directly to an anomalous
first site, which the chain cannot hold, and such a Δ is refused. A BCS bath, whose anomalous part is odd in ω,
qualifies, and so does the Δ of a DMFT loop.

``h_loc`` must be Hermitian, and in ``SPSU2`` ``h_loc`` and Γ = (Δ† − Δ)/2i must be spin symmetric as above. Each
may depart from that by ``symmetry_tolerance`` (relative to the largest element of the block, default 1e-10), and then
only the symmetric part is solved; beyond it the solve is refused, naming the element. The result records both
deviations (``S.last_result().Gamma_symmetry_deviation``, ``h_loc_symmetry_deviation``).

In a block with off-diagonal elements a truncated solve gives spectral matrices that are Hermitian only up to an
artifact of FDM; the solve measures it and warns, see :ref:`spectral_hermiticity`.

The occupancy counts a hole component as :math:`1 - N_{hh}` (``S.occupancy()``), and the DMFT loop applies μ with
:math:`\tau_3`: :math:`-\mu` on a particle, :math:`+\mu` on a hole. :ref:`guide_spin_mixing` and
:ref:`guide_pairing` solve one example of each.

Operators and results
---------------------

For each orbital the interface defines its operators; their names carry the orbital's label, ``d[]`` gives ``A_d``
and ``d[1]`` gives ``A_d1`` (written x below):

- ``A_x`` and ``self_x``: the orbital and its commutator with ``Hint``, for G and Σ; in ``U1`` one of each per spin,
  ``A_x_u``, ``A_x_d``, ``self_x_u``, ``self_x_d``;
- in ``SPSU2`` and ``SPU1`` also ``Ac_x`` and ``selfc_x``, the hole :math:`d_{x\downarrow}^\dagger` (as the doublet
  :math:`(-d_{x\downarrow}, d_{x\uparrow})`) and its commutator with ``Hint``;
- ``n_x`` and ``n_x^2``: occupancy and its square, as expectation values;
- in ``QS`` and ``SPSU2`` ``sigma_x``, for χ_SS; in ``QSZ``, ``U1`` and ``SPU1`` ``SZx``, ``n_x_u`` and ``n_x_d``;
- ``hop0``, the hopping from ``d[]`` to the first site of its chain, when the first orbital is ``d[]``;
- except in ``ISO``, the Hartree term of each element (i, j), i ≤ j, of each block: ``SigmaHartree_s`` on the
  diagonal and ``SigmaHartree_s_t`` off it (with its imaginary part ``SigmaHartree_s_t_im`` in a complex run), s and
  t the components:
  the orbital x, with ``_u`` or ``_d`` in ``QSZ`` and ``U1`` and ``c`` for a hole (``SigmaHartree_d1_u_d2_u``,
  ``SigmaHartree_d_dc`` for the anomalous term of ``d[]``).

The solve returns G, F_l, F_r, I, Σ and Σ_H for every element of every block, χ_NN for every pair of orbitals, and
χ_SS for every pair of orbitals except in ``ISO``. Expectation values are in ``S.expv``. ``S.A_w`` is the spectral
matrix :math:`-(G - G^\dagger)/(2\pi i)`, Hermitian; for a real symmetric G it is :math:`-\mathrm{Im}\, G / \pi`
element by element.

Each element of a block comes from one correlator of NRG Ljubljana, listed in ``S.last_result().correlator_table``
with its ``sign``: the element is the sign times the correlator. The sign is −1 between a particle and a hole of a
Nambu block, since the hole enters through ``Ac_x`` = :math:`(-d_{x\downarrow}, d_{x\uparrow})`, and +1 otherwise. The
Green's functions of the solver (``S.G_w`` and the others) have it applied.

Further operators come from a file ``modeloperators.m`` next to the model, written with the functions of
``nrginit++``; each operator it defines is an expectation value in ``S.expv``. ``2orb-UJ`` adds two:

.. literalinclude:: ../../models/2orb-UJ/modeloperators.m
   :language: mathematica

Where models are found
----------------------

``model`` takes:

- a name, looked up in ``modeldir``, otherwise in ``$NRGIF_MODEL_DIR``, otherwise among the installed models
  (``SIAM``, ``2orb-UJ``, ``Holstein``);
- the path of a directory with ``model.m`` and optionally ``modeloperators.m``;
- the path of a file ending in ``.m``, with a ``modeloperators.m`` next to it used if present.

In a directory, a subdirectory named after a symmetry type may replace either file for that type: the shipped
``SIAM`` has ``SIAM/ISO/model.m``, and a ``model.m`` with a field in ``SIAM/QSZ``, ``SIAM/U1`` and ``SIAM/SPU1``.
The shipped models are directories of this kind, in ``models/`` of the source; copying one is a good start for a new
model.

What the interface writes
-------------------------

For each twist, the interface writes a calculation directory with

- ``model.m``: the model, then ``Hloc`` from ``h_loc`` and the assembled ``H``;
- ``modeloperators.m``: the model's operators and those of the interface;
- ``param``: the NRG parameters, the selected operators and spectra, and the model parameters;
- ``chain.dat``: the Wilson chain of the twist.

These are removed after the solve; with the solve option ``keep_workdir=True`` they are kept (see
:ref:`temporary`), which is the place to look when a model does not behave as expected.
