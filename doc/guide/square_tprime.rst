.. _guide_square_tprime:

The square lattice with t′: struktura's settings and a closed form
==================================================================

This page adds a next-nearest-neighbour hopping :math:`t'` to the square lattice of :ref:`guide_tight_binding`,

.. math::

  \epsilon(\mathbf{k}) = -2t\, (\cos k_x + \cos k_y) - 4t' \cos k_x \cos k_y .

With a small :math:`-\mathrm{Im}\,\Sigma` the local Green's function of this lattice is expensive, and struktura may
refuse it at its default settings. The page explains why, describes the settings, and then replaces the integral by a
closed form, written as a lattice in Python.

The problem
-----------

The lattice enters DMFT through

.. math::

  G_{loc}(z) = \int \frac{d^2k}{(2\pi)^2}\, \frac{1}{z - \epsilon(\mathbf{k})}, \qquad z = \omega + \mu - \Sigma(\omega).

The integrand is large along the contour :math:`\epsilon(\mathbf{k}) = \mathrm{Re}\, z`, on a ridge whose width is set by
the damping :math:`\eta = \mathrm{Im}\, z = -\mathrm{Im}\,\Sigma`. A k-grid must resolve the ridge, so its number of
points per direction grows as :math:`1/\eta`.

Struktura avoids the two-dimensional grid. The integral over :math:`k_x` is elementary: with
:math:`a = z + 2t \cos k_y` and :math:`b = 2t + 4t' \cos k_y`,

.. math::

  g(k_y) = \int \frac{dk_x}{2\pi}\, \frac{1}{a + b \cos k_x} = \frac{1}{\sqrt{a - b}\, \sqrt{a + b}} .

The integral over :math:`k_y` is left for a uniform grid. Its integrand still has a peak that sharpens as η decreases,
here at :math:`\mathrm{Re}\, z = 0.1`:

.. plot:: guide/square_tprime_integrand_plot.py
   :scale: 80

For :math:`t' = 0` struktura has a closed form for the whole integral, and the damping does not matter.

How struktura computes G_loc
----------------------------

Each frequency is computed separately, with an estimate of its error. With ``method="auto"``, struktura tries, roughly in
this order:

1. *Lattice reductions*, for lattices it recognizes from their hoppings. Some are closed forms (chain, square with
   nearest neighbours, triangular, bcc); others leave a grid in fewer dimensions (square with :math:`t'`, cubic, fcc).
   Many frequencies with the same scalar Σ on all orbitals can also share a density of states.
2. ``bcd``, a complex deformation of the Brillouin zone: **k** is shifted into the complex plane, away from the poles.
   The result is that of the original integral, with no additional broadening. Tried when a plain grid would be too
   large.
3. ``ptr``, a periodic grid, refined until the results agree and then checked on a displaced grid.
4. ``iai``, nested adaptive integrals, which put the points near the ridge.

A frequency is accepted when its error is at most ``atol`` + ``rtol`` :math:`\lVert G \rVert`, with the norm of the whole
matrix. ``StrukturaLattice`` raises an error if any frequency is not accepted.

The settings
------------

These are keyword arguments of ``StrukturaLattice``, passed on to ``struktura.gloc`` in each call:

======================  ==============  ==========================================================================
Setting                 Default         Meaning
======================  ==============  ==========================================================================
``method``              ``"auto"``      or only one method: ``"analytic"`` (the lattice reductions), ``"bcd"``,
                                        ``"ptr"``, ``"iai"``
``rtol``                1e-6            relative error
``atol``                1e-12           absolute error, in 1/energy
``initial_nodes``       16              points of the first grid, per direction
``max_nodes``           262144          largest number of grid points per direction; for ``iai``, of live panels
``max_evaluations``     1000000         largest number of evaluations per frequency, over all grids and checks
``timeout_seconds``     5               time limit per frequency
``bcd_alpha``           automatic       starting strength of the complex shift
``bcd_energy_window``   automatic       energy range around ω in which **k** is shifted
``bcd_max_cells``       256             largest number of cells for the check that the shift crosses no pole
``irreducible_bz``      ``False``       use the point group of the lattice, after verifying it, to reduce the grid
======================  ==============  ==========================================================================

The limits act together: ``max_evaluations`` alone does not help when ``max_nodes`` is reached. With
``method="auto"`` a lattice reduction that needs a grid gets half of the evaluations and of the time, and the rest is kept
for the other methods. A method given by name must succeed at every frequency, since nothing replaces it.

The number of ``threads`` is an argument of ``StrukturaLattice`` itself. It sets ``frequency``, ``axis``, ``mu``,
``embedding``, ``strict``, ``context`` and ``comm``, which are therefore refused.

What the damping costs
----------------------

This :download:`script <square_tprime_settings.py>` computes :math:`G_{loc}` for a constant damping, at the default
settings and with larger limits, and compares it with the closed form of the next section:

.. literalinclude:: square_tprime_settings.py

At :math:`\omega = 0.1`, on one thread:

=========  =============  ==========  =======================================
η          Grid points    Time        At the default settings
=========  =============  ==========  =======================================
10⁻¹       1236           0.01 s      accepted
10⁻²       14515          0.1 s       accepted
10⁻³       168830         1.2 s       accepted
10⁻⁴       1926565        13 s        not accepted, above ``max_nodes``
=========  =============  ==========  =======================================

With ``max_nodes=4_000_000``, ``max_evaluations=20_000_000`` and ``timeout_seconds=60`` the last line is accepted as well,
but 13 s for each frequency is too slow for a DMFT loop, where the mesh has more than a thousand points and the search
for μ calls the lattice about 30 times per iteration.

What to do then:

- The damping that matters is that of Σ inside the band. If it is small only in the first iteration, start from a more
  damped self-energy, for example ``loop.initialize(U * n / 2 - 1e-2j, mu)``.
- If the converged Σ has a small damping, as at low temperatures, use a closed form where there is one.

The closed form
---------------

The integral over :math:`k_y` can be done too. Both factors under the roots are linear in :math:`\cos k_y`,

.. math::

  a - b = (z - 2t) + (2t - 4t') \cos k_y, \qquad a + b = (z + 2t) + (2t + 4t') \cos k_y ,

and :math:`u = \tan(k_y/2)` gives

.. math::

  G_{loc}(z) = \frac{2}{\pi} \int_0^\infty
  \frac{du}{\sqrt{(z - 4t') + (z - 4t + 4t')\, u^2}\; \sqrt{(z + 4t + 4t') + (z - 4t')\, u^2}} .

This is a complete elliptic integral, which Gauss's arithmetic-geometric mean (AGM) evaluates:

.. math::

  \int_0^\infty \frac{du}{\sqrt{A^2 + B^2 u^2}\, \sqrt{C^2 + D^2 u^2}} = \frac{\pi}{2\, \mathrm{AGM}(AD, BC)}
  \quad \Rightarrow \quad
  G_{loc}(z) = \frac{1}{\mathrm{AGM}\!\left(z - 4t',\; \sqrt{z - 4t + 4t'}\, \sqrt{z + 4t + 4t'}\right)} .

The AGM is the common limit of :math:`a \to (a + b)/2`, :math:`b \to \sqrt{a}\sqrt{b}`, reached to machine precision in a
few steps at any damping. For :math:`\mathrm{Im}\, z > 0` the roots are taken one by one, each in the upper half-plane;
the root of a product could end up on the wrong branch. The formula holds for one orbital with equal hoppings along *x*
and *y* and no longer-ranged ones.

A lattice of the DMFT layer needs the moments :math:`G_0 = G_{loc}` and :math:`G_1 = z G_0 - 1`, and the on-site energy
:math:`\langle \epsilon \rangle`, which is zero here. ``CallableLattice`` takes them from Python
(:download:`square_closed_form.py <square_closed_form.py>`):

.. literalinclude:: square_closed_form.py

``local_gf`` is optional; the search for μ uses it, since it needs :math:`G_{loc}` only. The description identifies the
lattice when a run is resumed, so it contains the parameters. The formula agrees with a sum over 3000 × 3000 k-points to
:math:`10^{-15}`, and with struktura wherever struktura accepts its result.

DMFT with t′
------------

The :download:`script <square_tprime.py>` is that of :ref:`guide_tight_binding` with :math:`t' = -0.3\,t` and the lattice
``ClosedForm(t, tp)``; :file:`square_closed_form.py` must be in the same directory:

.. literalinclude:: square_tprime.py

The number of kept states matters for the convergence of the loop. When the truncation keeps too few, Σ jumps as a small
change of Δ moves a state across the cutoff: with ``keep=2000, keepenergy=8`` this loop came down to a distance of
:math:`10^{-5}` and was then thrown back to :math:`10^{-3}`, repeatedly. If :file:`stats.dat` shows such jumps, raise
``keepenergy`` and ``keep`` rather than ``max_iter``.

The plot compares the result with that for :math:`t' = 0`:

.. plot:: guide/square_tprime_plot.py
   :include-source:
   :scale: 100

Without the interaction, :math:`t'` moves the van Hove singularity from the band centre to :math:`4t' = -0.3`, the energy of
the saddle points :math:`(\pi, 0)` and :math:`(0, \pi)`. At this filling it then lies close to the Fermi level, and it stays there with the
interaction: the singularity is at :math:`\omega \approx -0.013`, just below the Fermi level, while for :math:`t' = 0` it
is just above, at 0.025. The quasiparticle weight, from the slope of :math:`\mathrm{Re}\,\Sigma` at ω = 0, is about 0.22
instead of 0.31.

The converged Σ has a damping of at least 0.024 inside the band. Struktura accepts it at the default settings and gives
the same :math:`G_{loc}` to :math:`10^{-15}`, in 4 s on eight threads. Here the closed form saves time; at a lower
temperature, where the damping decreases, it becomes necessary.
