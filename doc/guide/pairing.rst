.. _guide_pairing:

Pairing: a magnetic impurity on a superconductor
================================================

In the symmetry types ``SPSU2`` and ``SPU1`` the charge is not conserved, and the Green's functions are those of the
Nambu spinor :math:`\psi = (d_\uparrow, d_\downarrow^\dagger)` in a block ``nambu``. Here the single-impurity
Anderson model is coupled to an s-wave BCS superconductor with gap :math:`\Delta`. The hybridization of the spinor is

.. math::

  -\mathrm{Im}\, \Delta(\omega) = \frac{\Gamma}{\sqrt{\omega^2 - \Delta^2}}
  \begin{pmatrix} |\omega| & -\Delta \,\mathrm{sgn}\,\omega \\ -\Delta \,\mathrm{sgn}\,\omega & |\omega| \end{pmatrix}
  \quad \text{for } \Delta < |\omega| < D,

zero inside the gap. Its off-diagonal, anomalous part is odd in ω, so it integrates to zero, as a hybridization of
the Nambu block must (:ref:`defining_models`). Only :math:`\Gamma = (\Delta^\dagger - \Delta)/2i` enters the solve,
so the script sets the imaginary part of ``Delta_w`` alone.

A magnetic impurity binds a quasiparticle in the gap, the Yu-Shiba-Rusinov state, at :math:`\pm E_b`. For weak
coupling Γ the impurity keeps its spin (a doublet ground state); for strong coupling the Kondo screening wins and
the ground state is a singlet. At the transition :math:`E_b` crosses zero, and the pair amplitude
:math:`\langle d_\downarrow d_\uparrow \rangle` on the impurity changes sign (the π shift). The python
:download:`script <pairing.py>` solves the model in ``SPSU2`` for a range of Γ:

.. literalinclude:: pairing.py

It runs in about 12 minutes on eight cores and writes :file:`pairing_solution.h5`. The pair amplitude is read from
the anomalous Hartree term, ``SigmaHartree_d_dc`` = :math:`U \langle d_\downarrow d_\uparrow \rangle`. The plot
shows the spectral function of the particle, :math:`A_{11}`, with the bound state inside the gap (a δ peak,
broadened as the bins are), and the bound-state energy, signed by the pair amplitude, against Γ:

.. plot:: guide/pairing_plot.py
   :include-source:
   :scale: 100

The bound state comes down from the gap edge as Γ grows and crosses zero between Γ = 0.095 and 0.1, where the pair
amplitude turns over; where exactly depends a little on the discretization (Λ).
