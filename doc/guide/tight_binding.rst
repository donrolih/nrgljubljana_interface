.. _guide_tight_binding:

DMFT for a tight-binding model
==============================

The lattice of a DMFT calculation can also be a tight-binding model, given by its hoppings. The local Green's function
then comes from `struktura <https://github.com/rokzitko/struktura>`_, an optional package (:ref:`dmft_struktura`). Here
it is the Hubbard model on the square lattice,

.. math::

  h(\mathbf{k}) = -2t\, (\cos k_x + \cos k_y),

with :math:`t = 0.25` (half-bandwidth :math:`4t = 1`), :math:`U = 2`, filling :math:`n = 0.85` (both spins) and
:math:`T = 0.01`. Here is the :download:`script <tight_binding.py>`:

.. literalinclude:: tight_binding.py

It runs in about 10 minutes on eight cores and writes :file:`tight_binding_solution.h5`. Only the lattice differs from
:ref:`hubbard`, where the solver, the loop controls and the files of a run are explained.

The model is made with struktura. A hopping ``st.hopping(R, a, b, value)`` is the matrix element between the orbital
``a`` in the home cell and the orbital ``b`` in the cell ``R``; its Hermitian partner, the hopping by ``-R``, must be
given too. ``impurity_blocks`` lists the correlated orbitals:

.. literalinclude:: tight_binding.py
  :start-at: # The square lattice
  :end-before: # The impurity solver

``StrukturaLattice`` takes the model and the solver's self-energy, from which it reads the blocks and the mesh:

.. literalinclude:: tight_binding.py
  :start-at: lattice = StrukturaLattice
  :end-at: lattice = StrukturaLattice

The loop converges in 26 iterations. The plot shows the local spectral function with the density of states of the bare
lattice, and the self-energy:

.. plot:: guide/tight_binding_plot.py
   :include-source:
   :scale: 100

The spectral function has a lower and an upper Hubbard band and between them a quasiparticle band. The bare density of
states has a logarithmic van Hove singularity at the band centre, :math:`\epsilon = 0`. With the interaction it lies
where :math:`\omega + \mu - \mathrm{Re}\,\Sigma(\omega) = 0`, here just above the Fermi level, at
:math:`\omega \approx 0.025`, and is rounded by :math:`\mathrm{Im}\,\Sigma`.
