.. _options_results:

Solve options and results
=========================

.. code-block:: python

   from nrgljubljana_interface import Solver, broaden
   from h5 import HDFArchive

   S = Solver(model="SIAM", symtype="QS", mesh_min=1e-4, mesh_max=2.0, mesh_ratio=1.05)
   S.Delta_w['imp'] << ...
   S.solve(T=1e-3, Lambda=2.0, Nz=4, model_parameters={"U1": 0.5, "eps1": -0.25},
           correlators=["G", "F_l", "F_r", "I"])          # solve options next to the solve parameters

   r = S.last_result()                                    # options, parameters, raw data of each twist, ...
   with HDFArchive("result.h5", 'w') as ar:
       ar["result"] = r                                   # or r.without_bins(): smaller, cannot be broadened again

   G = broaden(r, "G", alpha=0.5)                         # broaden the stored bins again
   S.broaden("G", alpha=0.5)                              # the same, and update S.G_w and S.A_w

- **Options** (:class:`OptionsT <nrgljubljana_interface.solver_core.OptionsT>`): ``fdm``, ``correlators``,
  ``broaden``, ``keep_bins``, ``energies``, ``z``, ``keep_workdir``, ``symmetrize_spectra`` (below). The defaults
  compute and broaden all correlators of the model, as before. A container (``S.G_w``, ...) is set only for a
  correlator that was broadened.
- **Result** (:class:`ResultT <nrgljubljana_interface.solver_core.ResultT>`): what was solved, the raw data of each
  twist (spectral bins, ``custom``, ``td``, FDM values, energy flow), their averages and the broadened correlators.
- **Broadening** (:class:`BroadeningParamsT <nrgljubljana_interface.solver_core.BroadeningParamsT>`): ``alpha``,
  ``gamma`` (unset: those of the solve) and ``omega0_ratio``; T is that of the solve. Only correlators of the
  model, not Sigma.
- **Independent solvers**: ``Solver(..., mpi=False)`` makes no MPI calls and solves all twists itself, so that
  different MPI ranks can solve different problems at the same time.

.. _density_interpolation:

Interpolation of Γ in the discretization
----------------------------------------

The Wilson chain is made of integrals of Γ over energy intervals, for which Γ is interpolated between its mesh points.
``S.set_nrg_params(density_interpolation=...)`` chooses how:

- ``steffen``, a monotone cubic: for a smooth Γ more accurate, the more so the finer the mesh;
- ``linear``: about as accurate at sharp band edges, on a coarse mesh slightly more;
- ``auto``, the default: ``linear`` for SPSU2, ``steffen`` for the other symmetry types.

In SPSU2 the chain must be the same for both spins. They are computed from Γ at ω and at −ω, and with ``steffen`` the two
differ by the error of a numerical integral, which grows along the chain. Although far below any other error, with pairing
it often exceeds what NRG Ljubljana accepts, and the solve stops with "violates Hermiticity, pairing antisymmetry, or
symtype=SPSU2". ``S.last_result().nrg_params.density_interpolation`` is the interpolation used.

.. _spectral_hermiticity:

Hermiticity of the spectral matrices: an artifact of FDM
--------------------------------------------------------

The spectral matrix of G, and of I, is Hermitian at every frequency: :math:`\rho_{ij}(\omega) = \rho_{ji}(\omega)^*`,
real on the diagonal. In a block with off-diagonal elements (orbital mixing, spin mixing, pairing), the spectra NRG
Ljubljana computes with FDM satisfy this only summed over ω, not at each ω, whenever states are truncated. The cause
is FDM's energy assignment: a term with an off-diagonal element :math:`\rho_{jk}` of the reduced density matrix,
between two kept states, is binned at the energy of one of them, while its Hermitian partner is binned at the energy
of the other. In a real run this makes :math:`\rho_{ij} \ne \rho_{ji}`; in a complex run the diagonal also gets
imaginary weights. The departure vanishes when every state is kept, and is of the size of the FDM truncation error
(a few 1e-3 of the largest element in a two-orbital example with keep 300). It is an artifact of the method, not of
the model.

Every solve measures it: ``S.last_result().spectral_hermiticity_deviation`` is the largest
:math:`|\rho_{ij}(\omega) - \rho_{ji}(\omega)^*| / 2` (with the imaginary part on the diagonal), relative to the
largest element, over G and I. Above the solve parameter ``spectral_hermiticity_tolerance`` (default 1e-4) the solve
warns. Blocks of one element, and every symmetry type without off-diagonal elements, are not affected.

The solve option ``symmetrize_spectra=True`` replaces the spectral matrices of G and I by their Hermitian part
:math:`(\rho + \rho^\dagger)/2` before the Kramers-Kronig transform: each such term then counts half at the energy of
either kept state. That is no more exact than FDM's own assignment, but it has the symmetry of the exact spectral
matrix, and it leaves the sum rules unchanged. It is off by default, so that the solver returns what NRG Ljubljana
computes; the deviation the result records is the one before symmetrizing. F_l and F_r are not changed.
