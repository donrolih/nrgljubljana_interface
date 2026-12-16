.. _guide_spin_mixing:

Spin mixing: a transverse magnetic field
========================================

In the symmetry type ``U1`` only the charge is conserved, so both spins are in one block ``ud``, with the spin-flip
elements. Here the single-impurity Anderson model in the Kondo regime is put in a magnetic field along x, while the
spins of the block stay quantized along z:

.. math::

  H_\mathrm{imp} = \epsilon n + U n_\uparrow n_\downarrow + B S_x, \qquad
  B S_x = \frac{B}{2} \left( d_\uparrow^\dagger d_\downarrow + d_\downarrow^\dagger d_\uparrow \right).

The field is a one-body term in the spin-flip element of ``h_loc["ud"]``; the shipped ``SIAM`` in ``U1``
(:ref:`SIAM`) has a field ``B1`` only along z, set to 0 here. For comparison, the same model is solved in ``QSZ``
with the field along z. A rotation of the spin axes maps one onto the other: with :math:`A_\pm` the spectral
functions along the field (those of ``up`` and ``dn`` in ``QSZ``),

.. math::

  A_{\uparrow\uparrow} = A_{\downarrow\downarrow} = \frac{A_+ + A_-}{2}, \qquad
  A_{\uparrow\downarrow} = \frac{A_+ - A_-}{2},

and :math:`\langle S_x \rangle` in ``U1``, from the off-diagonal occupancy :math:`\langle d_\uparrow^\dagger
d_\downarrow \rangle`, is :math:`\langle S_z \rangle` of ``QSZ``. The python :download:`script <spin_mixing.py>`:

.. literalinclude:: spin_mixing.py

It runs in about 2 minutes on eight cores and writes :file:`spin_mixing_solution.h5`. The field splits the Kondo
resonance into two peaks at about :math:`\pm B`; in ``U1`` they appear in the diagonal of the spectral matrix
``S.A_w["ud"]`` with equal weight, and their difference is in its off-diagonal, which carries the magnetization:

.. plot:: guide/spin_mixing_plot.py
   :include-source:
   :scale: 100

The two routes agree to rounding, since NRG keeps the same states in both. The narrow rise at
:math:`|\omega| \lesssim 2T` is an artifact of the broadening at the temperature, as in :ref:`aim`.
