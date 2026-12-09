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

The blocks of G, Σ and Δ follow from the symmetry type and the n orbitals:

=============  ==================  ========  =============================
``symtype``    blocks              size      components
=============  ==================  ========  =============================
``QS``         ``imp``             n         :math:`d_i`, both spins
``ISO``        ``imp``             n         :math:`d_i`, both spins
``QSZ``        ``up``, ``dn``      n each    :math:`d_{i\uparrow}`, :math:`d_{i\downarrow}`
=============  ==================  ========  =============================

Blocks are renamed at construction, ``Solver(..., block_names={"imp": "up_0"})``; ``S.gf_struct`` shows the
structure.

Operators and results
---------------------

For each orbital the interface defines its operators; their names carry the orbital's label, ``d[]`` gives ``A_d``
and ``d[1]`` gives ``A_d1`` (written x below):

- ``A_x`` and ``self_x``: the orbital and its commutator with ``Hint``, for G and Σ;
- ``n_x`` and ``n_x^2``: occupancy and its square, as expectation values;
- in ``QS`` ``sigma_x``, for χ_SS; in ``QSZ`` ``SZx``, ``n_x_u``, ``n_x_d``;
- ``hop0``, the hopping from ``d[]`` to the first site of its chain, when the first orbital is ``d[]``;
- ``SigmaHartree_x`` and ``SigmaHartree_x_y``, the Hartree term of each element of a block.

The solve returns G, F_l, F_r, I, Σ and Σ_H for every element of every block, χ_NN for every pair of orbitals, and
χ_SS (in ``QS`` and ``QSZ``). Expectation values are in ``S.expv``.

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
``SIAM`` has ``SIAM/ISO/model.m`` and ``SIAM/QSZ/model.m``. The shipped models are directories of this kind, in
``models/`` of the source; copying one is a good start for a new model.

What the interface writes
-------------------------

For each twist, the interface writes a calculation directory with

- ``model.m``: the model, then ``Hloc`` from ``h_loc`` and the assembled ``H``;
- ``modeloperators.m``: the model's operators and those of the interface;
- ``param``: the NRG parameters, the selected operators and spectra, and the model parameters;
- ``chain.dat``: the Wilson chain of the twist.

These are removed after the solve; with the solve option ``keep_workdir=True`` they are kept (see
:ref:`temporary`), which is the place to look when a model does not behave as expected.
