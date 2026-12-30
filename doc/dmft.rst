.. _dmft:

The DMFT layer
==============

The package ``nrgljubljana_interface.dmft`` holds the pieces of a DMFT calculation with the NRG solver: functions
on retarded Green's functions, lattices, the loop controls, and a loop that combines them. The numerics are in C++;
the Python names are listed below. All Green's functions are ``BlockGf`` on the solver's logarithmic mesh, in the
block structure of the model; constant block matrices (on-site energies, Hartree self-energies, occupancies) are
lists of matrices in the block order.

Functions
---------

=================================================  ===============================================================
``spectral_part(F)``                               :math:`S = (F^\dagger - F)/2i`; for Δ this is Γ
``causal_projection(F, floor)``                    raises the eigenvalues of S to ``floor`` and corrects the
                                                   Hermitian part by Kramers-Kronig; returns ``(F, report)``
``rebuild_hermitian_part(F, F_inf)``               the Hermitian part from S and the high-frequency limit
``high_frequency_limit(F)``                        :math:`F_\infty` per block
``hybridization_from_Gamma(Gamma, h, floor)``      Δ from Γ and the on-site energy ⟨h⟩; returns ``(Delta, report)``
``Sigma_IFG(G, F_l, F_r, I, Sigma_H)``             :math:`\Sigma = \Sigma_H + I - F_l G^{-1} F_r`
``Sigma_FG(G, F_l)``                               :math:`\Sigma = F_l G^{-1}`
``impurity_gf(Delta, Sigma, h_imp)``               :math:`G = (\omega - h_{imp} - \Delta - \Sigma)^{-1}`
``occupancy(G, T, degeneracy)``                    occupancy matrices and their total, with the degeneracy of each
                                                   block (e.g. ``{"imp": 2}`` for spin)
``spectral_weight(G)``                             :math:`\int A\, d\omega` per block
``spectral_distance(a, b)``                        :math:`\int |A_a - A_b|\, d\omega` per element, and the largest
``hilbert_transform(dos, z, moment=0)``            :math:`\int \epsilon^n \rho(\epsilon)/(z - \epsilon)\, d\epsilon`
                                                   for a complex z, an array of z, or a square matrix z
=================================================  ===============================================================

Lattices
--------

A lattice gives, for a local self-energy and μ, the moments :math:`G_n = \frac{1}{N}\sum_k h_k^n (z - h_k)^{-1}`,
:math:`z = \omega + \mu - \Sigma`, and the on-site energy :math:`\langle h \rangle`. ``lattice.self_consistency(Sigma,
mu)`` returns the local Green's function and the hybridization :math:`\Delta = G_1 G_0^{-1}`.

- ``BetheLattice(half_bandwidth)``: closed forms.
- ``TabulatedLattice(dos)``: a tabulated DOS, ``DosT(energy=..., density=...)`` or
  ``TabulatedLattice.read_dos("DOS.dat")``, one for all orbitals or one per element; normalized to one.
- ``CallableLattice(moments, onsite_energy, local_gf=None, description="callable")``: a lattice written in Python;
  ``moments(Sigma, mu)`` returns ``(G0, G1)``. The description identifies the lattice when a run is resumed.
- ``StrukturaLattice(model, Sigma, T=...)``: a tight-binding, Wannier90 or DOS model of struktura, see below.

.. _dmft_struktura:

Lattices from struktura
-----------------------

`struktura <https://github.com/rokzitko/struktura>`_ computes the local Green's function of tight-binding models (from
hoppings or Wannier90 files) and of densities of states, with a matrix self-energy and a controlled error.
``StrukturaLattice`` makes such a model a lattice of this package; :ref:`guide_tight_binding` is a complete example.

.. code-block:: python

   lattice = StrukturaLattice(model, S.Sigma_w, T=T, blocks=None, holes=None, name=None, threads=0,
                              **controls)

- ``Sigma`` gives the blocks and the mesh; its values are not used.
- ``blocks`` assigns the orbitals of the model to each block, ``{"imp": [0, 1]}``; by default the correlated orbitals
  in order.
- ``holes`` names the hole components of a ``nambu`` block, ``holes=S.holes()``; see below.
- ``threads`` is the number of threads of struktura; by default ``STRUKTURA_NUM_THREADS``, or else all cores.
- ``controls`` are arguments of ``struktura.gloc``, such as ``rtol``, ``max_evaluations`` and ``timeout_seconds``; the
  evaluations and the time are limits per frequency.

The hybridization is :math:`\Delta = z - G_{loc}^{-1}` with :math:`z = \omega + \mu - \Sigma`, as for the other
lattices: its high-frequency limit is the on-site energy ⟨h⟩, here the local level of the model.

For a superconductor (the ``nambu`` block of SPSU2 and SPU1) the model is the ordinary one, without pairing, which comes
from Σ:

.. code-block:: python

   lattice = StrukturaLattice(st.models.square(t=0.25), S.Sigma_w, T=T, holes=S.holes())

Then :math:`z = \omega + \mu\tau_3 - \Sigma`, and :math:`G_{loc}` follows from the ordinary :math:`G_{loc}` of the model at
the two eigenvalues of :math:`\tau_3 z`. This needs one orbital with :math:`\varepsilon(-k) = \varepsilon(k)`.

Struktura is optional: it is imported when a ``StrukturaLattice`` is made, and nothing else needs it. Build it with its
Python module against the Python and the TRIQS of this package (its own documentation describes the installation), and
put it on ``PYTHONPATH``. The adapter is tested with struktura's commit ``95baea0``; its interface may still change
before its version 1.0. For the tests of the adapter, configure this package with ``-DSTRUKTURA_ROOT=<prefix>``; without
struktura they are skipped.

Limits:

- A result that struktura does not accept within its error budget is an error, which names μ. This happens on the
  square lattice with a next-nearest-neighbour hopping when Im Σ is small; :ref:`guide_square_tprime` explains why,
  the settings, and a closed form for that lattice.
- Discrete poles of Δ, as in a gapped lattice, are not detected; do not use it for such a lattice.
- A ``nambu`` block of several orbitals, and a model with pairing in the lattice (such as d-wave), are refused.

The loop
--------

``DMFTLoop(solver, lattice, mixer, convergence, mu_control=None, **kw)`` runs the iteration: ``h_loc`` set to
⟨h⟩ − μ, the solve, Σ made causal, μ from the μ control, the new Δ from the lattice, the convergence test, and the
mixing of Γ. The keyword arguments are those of ``Solver.solve`` and ``Gamma_floor``, ``Sigma_floor``, ``run_dir``,
``keep_history``. ``h_loc`` is not among them, since the loop sets it; the levels of the model (``eps1``, ...) are
passed as 0, or the level would be counted twice. :ref:`hubbard` is a complete example.

- ``LinearMixer(alpha)`` mixes Γ.
- ``MuControl(goal=..., maxdx=..., under=...)`` adjusts μ towards the filling ``goal`` with Σ held fixed; without a
  μ control, μ stays fixed.
- ``Convergence(eps=..., window=..., min_iter=..., max_iter=...)`` decides ``continue``, ``converged`` or ``stop``.

``loop.initialize(Sigma0, mu0)`` starts from a self-energy (a ``BlockGf`` or a constant), ``loop.step()`` runs one
iteration and returns its ``StepResultT``, ``loop.run(max_steps=0)`` runs until the status is ``converged`` or
``stop``. ``loop.set_callback(f)`` calls ``f(step)`` after each iteration. ``loop.mu()``, ``loop.Delta()``,
``loop.Sigma()``, ``loop.G_loc()`` and ``loop.last_step()`` give the current state.

With a run directory, rank 0 writes ``stats.dat`` (one line per iteration), ``checkpoint.h5`` (the latest
iteration, replaced atomically) and ``history.h5`` (all iterations). ``loop.resume(run_dir)`` continues from the
checkpoint; it checks that the parameters, the lattice, the mixer, the model and the mesh are those of the
checkpoint, and names each difference (``allow_changes=True`` continues with the new ones).
``loop.initialize_from(run_dir)`` starts a new run from the Δ and μ of another run.

Without the loop
----------------

The same steps can be written in Python, for full control of each one:

.. code-block:: python

   import numpy as np
   from nrgljubljana_interface import Solver
   from nrgljubljana_interface.dmft import (TabulatedLattice, MuControl, LinearMixer, MuInputT, causal_projection,
                                            hybridization_from_Gamma, spectral_part, impurity_gf, spectral_distance)

   U, goal, T = 4.0, 0.8, 0.0025
   S = Solver(model="SIAM", symtype="QS", mesh_min=1e-7, mesh_max=40.0, mesh_ratio=1.01)
   lattice = TabulatedLattice(TabulatedLattice.read_dos("DOS.dat"))
   mu_control, mixer = MuControl(goal=goal), LinearMixer(0.5)
   h = lattice.onsite_energy(S.gf_struct)             # ⟨h⟩ per block, in the block order

   mu = 0.51
   Sigma = S.Sigma_w.copy()
   Sigma << U / 2 - 1e-4j
   G_loc, Delta_out = lattice.self_consistency(Sigma, mu)
   Delta, projection = hybridization_from_Gamma(spectral_part(Delta_out), h, 1e-6)
   for iteration in range(1, 51):
       S.Delta_w << Delta
       h_loc = {name: h[b] - mu * np.eye(size) for b, (name, size) in enumerate(S.gf_struct)}
       S.solve(T=T, Lambda=2.0, Nz=4, keep=2000, bandrescale=10.0, model_parameters={"U1": U, "eps1": 0}, h_loc=h_loc)
       Sigma, Sigma_projection = causal_projection(S.Sigma_w, 1e-12)

       adjusted = mu_control.adjust(MuInputT(Sigma=Sigma, mu=mu, T=T, degeneracy={"imp": 2}), lattice)
       G_loc_next, Delta_out = lattice.self_consistency(Sigma, adjusted.mu_next)
       G_imp = impurity_gf(Delta, Sigma, [np.array([[-mu]], dtype=complex)])

       mixed = mixer.mix_hybridization(iteration, Delta, Delta_out, h, 1e-6)
       distance = spectral_distance(G_loc_next, G_loc).max   # the largest over the matrix elements
       print(iteration, mu, adjusted.filling, distance, spectral_distance(G_imp, G_loc).max)
       Delta, G_loc, mu = mixed.Delta_mix, G_loc_next, adjusted.mu_next
       if distance < 1e-6 and abs(adjusted.filling - goal) < 1e-6:
           break

``h_loc`` is ⟨h⟩ − μ, rebuilt from the current μ before each solve, as ``DMFTLoop`` does; ``eps1`` stays 0 (see
:ref:`dmft_level`).

The NRG energy window is [−``bandrescale``, ``bandrescale``] (by default [−``mesh_max``, ``mesh_max``]), here
[−10, 10]. It must contain the support of Γ in every iteration, which in a DMFT loop can grow beyond the band (the
Hubbard bands at large U); a window much wider than the support of Γ needs a larger ``keep`` for the same accuracy
(see :ref:`the guide <aim>`).

``lattice.self_consistency(Sigma, mu)`` returns the local Green's function and Δ at that μ; here the G_loc at the
next μ is the one compared in the next iteration. ``mixer.mix_hybridization`` mixes Γ = −Im Δ of Δ and Δ_out and
rebuilds the next Δ (``mixed.Delta_mix``), with the report of the mixer (``mixed.report``) and of the causal
projection (``mixed.projection``); with a mixer that moves μ it also gives ``mixed.mu_next``, and takes ``mu``,
``filling`` and ``goal``. ``spectral_distance`` returns the distance of each matrix element (``elements``) and the
largest (``max``).

.. _dmft_level:

The impurity level
------------------

The one-body term of the impurity, its level ⟨h⟩ − μ in a DMFT iteration, can be given in two places: in the model's
``Heps`` through a model parameter such as ``eps1``, or in the solve parameter ``h_loc``. The interface writes both
into the Hamiltonian of each twist,

.. code-block:: mathematica

   Heps = eps1 number[d[]];
   Hloc = (-0.1) number[d[]];    (* from h_loc; 0 when h_loc is not given *)
   H = H0 + Heps + Hloc + Hint + Hc;

and both are one-body terms: they enter :math:`G_0` and neither enters Σ, since the operators of the self-energy are
commutators with ``Hint`` alone. A solve with ``eps1`` = ⟨h⟩ − μ and no ``h_loc`` therefore gives the same G and Σ as
one with ``eps1 = 0`` and ``h_loc`` = ⟨h⟩ − μ. What matters is that only one of the two carries the level; with both,
it is counted twice.

``DMFTLoop`` uses ``h_loc``: before each solve it sets ``h_loc`` to ⟨h⟩ − μ at the current μ, and it refuses an
``h_loc`` among its keyword arguments. The model's own levels are passed as 0, ``model_parameters={"U1": U, "eps1":
0}``, in every iteration; they cannot be left out, since the model uses them (a parameter the model uses and
``model_parameters`` does not give is an error naming it). A loop written with explicit calls may do either:

.. code-block:: python

   # the level in h_loc, as DMFTLoop does; eps1 stays 0
   h_loc = {name: h[b] - mu * np.eye(size) for b, (name, size) in enumerate(S.gf_struct)}
   S.solve(..., model_parameters={"U1": U, "eps1": 0}, h_loc=h_loc)

   # the level in the model parameter; no h_loc, so Hloc is empty
   S.solve(..., model_parameters={"U1": U, "eps1": h[0][0, 0].real - mu})

``h_loc`` is the general form: it works for any model without knowing the names of its parameters, and it takes
whole matrices, so several orbitals and the off-diagonal terms of ⟨h⟩ (a hopping between orbitals). The model
parameter fits a model whose level is one number.

A model written for DMFT only may leave out ``Heps`` (for example ``def1ch[1]; Hint = U1 hubbard[d[]];``); then it
has no level parameter, and ``h_loc`` is its only level. The shipped models keep ``eps1``, ``eps2`` and ``B1`` so that
a single solve outside a loop can set the level by name.
