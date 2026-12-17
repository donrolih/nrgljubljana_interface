###############################################################################
#
# nrgljubljana_interface: A TRIQS based impurity solver
#
# Copyright (c) 2019 The Simons foundation
#   authors: Nils Wentzell
#
# nrgljubljana_interface is free software: you can redistribute it and/or modify it under the
# terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version.
#
# nrgljubljana_interface is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
# details.
#
# You should have received a copy of the GNU General Public License along with
# nrgljubljana_interface. If not, see <http://www.gnu.org/licenses/>.
#
##############################################################################
"""
High-level interface to the NRGLjubljana impurity solver.

Defines the :class:`Solver` convenience subclass over the compiled
:class:`~nrgljubljana_interface.solver_core.SolverCore`, accepting the construction,
solve, and low-level NRG parameters as keyword arguments and importing
:mod:`triqs.utility.mpi` so that MPI is initialized before the solver runs.
"""
from .solver_core import SolverCore, ConstrParamsT, SolveParamsT, NrgParamsT, OptionsT, BroadeningParamsT
from .solver_core import broaden as _broaden, broadening_mesh_warning

import warnings

import numpy as np

from triqs.gfs import *
from triqs.utility import mpi


# Fields of OptionsT, which Solver.solve takes as keyword arguments next to the solve parameters
OPTIONS_FIELDS = ('fdm', 'correlators', 'broaden', 'keep_bins', 'energies', 'z', 'keep_workdir', 'symmetrize_spectra')


def broaden(result, correlator, mesh=None, **params_kw):
    """
    Broaden the stored bins of a correlator of a result, without running NRG Ljubljana.

    Parameters
    ----------
    result : ResultT
        A solve result, e.g. ``S.last_result()`` or read from an HDF5 archive; it must hold the bins.
    correlator : str
        A correlator of the model (G, F_l, F_r, I, chi_NN, ...).
    mesh : MeshReFreqLog, optional
        The mesh; the solver mesh of the result if not given.
    params_kw : dict {'param':value}
        alpha, gamma, omega0_ratio; unset ones are those of the solve.

    Returns
    -------
    The Green's function of the correlator.
    """
    w = broadening_mesh_warning(mesh if mesh is not None else result.mesh, result.solve_params.T,
                                params_kw.get('gamma', result.solve_params.gamma))
    if w:
        warnings.warn(w)
    return _broaden(result, correlator, BroadeningParamsT(**params_kw), mesh)


def _solve_arguments(args, params_kw):
    """The solve parameters and the options from the arguments of solve(): objects, or keyword arguments"""
    options_kw = {k: params_kw.pop(k) for k in OPTIONS_FIELDS if k in params_kw}
    if 'h_loc' in params_kw:
        params_kw['h_loc'] = {b: np.array(np.atleast_2d(m), dtype=complex) for b, m in params_kw['h_loc'].items()}
    sp = args[0] if args else SolveParamsT(**params_kw)
    options = args[1] if len(args) > 1 else OptionsT(**options_kw)
    return sp, options


# === The SolverCore Wrapper

class Solver(SolverCore):
    r"""
    NRGLjubljana impurity solver.

    Thin Python wrapper over the compiled
    :class:`~nrgljubljana_interface.solver_core.SolverCore`. Construct it with the model,
    symmetry type and frequency mesh (the block structure follows from the model and the
    symmetry type: ``S.gf_struct``, ``S.degeneracy()``, ``S.holes()``, and ``S.components()``, what each row
    and column of a block is), assign the hybridization function
    ``S.Delta_w['imp'] << ...``, then call :meth:`solve` and read the results
    (``S.A_w``, ``S.G_w``, ``S.Sigma_w``, ...).

    The :meth:`__init__`, :meth:`solve` and :meth:`set_nrg_params` methods each accept
    either keyword arguments (which are used to build the corresponding parameter object)
    or a single parameter object positionally, so a stored ``S.constr_params`` /
    ``S.last_solve_params`` / ``S.nrg_params`` can be passed straight back in.

    Parameters
    ----------
    args : ConstrParamsT, optional
        A construction-parameter object (e.g. a stored ``constr_params``) passed positionally,
        instead of the keyword arguments below.
    model : str, optional
        Impurity model in the language of nrginit++: a name looked up in ``modeldir`` (e.g. ``'SIAM'``,
        ``'2orb-UJ'``, ``'Holstein'``), the path of a model directory, or the path of a model file ending in
        ``.m``. Default ``'SIAM'``.
    modeldir : str, optional
        Directory of the named models. Default: ``$NRGIF_MODEL_DIR`` if set, else the installed models.
    symtype : str, optional
        NRGLjubljana symmetry code: ``'QS'``, ``'QSZ'``, ``'ISO'``, ``'U1'`` (spin mixing), ``'SPSU2'`` or
        ``'SPU1'`` (pairing, without and with a field). Default ``'QS'``.
    block_names : dict, optional
        New names of blocks, from their default names (``imp`` for QS and ISO; ``up``, ``dn`` for QSZ; ``ud`` for U1;
        ``nambu`` for SPSU2 and SPU1).
    mesh_max : float, optional
        Maximum frequency of the logarithmic mesh. Default ``10``.
    mesh_min : float, optional
        Minimum frequency of the logarithmic mesh. Default ``1e-4``.
    mesh_ratio : float, optional
        Common ratio of the geometric (logarithmic) frequency mesh. Default ``1.05``.
    mpi : bool, optional
        Solve on MPI_COMM_WORLD, splitting the twists over its ranks (default). If ``False``, the solver makes no
        MPI calls and solves all twists itself, so that independent solvers can run on different ranks.

    Notes
    -----
    See :class:`~nrgljubljana_interface.solver_core.ConstrParamsT` for the full list of
    construction parameters.
    """

    def __init__(self, *args, mpi=True, **params_kw):
        cp = args[0] if args else ConstrParamsT(**params_kw)
        SolverCore.__init__(self, cp, mpi)

    def solve(self, *args, **params_kw):
        """
        Solve the impurity problem.

        Parameters
        ----------
        args : SolveParamsT, optional
            A solve-parameter object (e.g. a stored ``last_solve_params``), optionally followed by an OptionsT.
        params_kw : dict {'param':value}
            Solve parameters (Lambda, Nz, T, model_parameters, h_loc, ...; see SolveParamsT) and solve options (fdm,
            correlators, broaden, keep_bins, energies, z, keep_workdir, symmetrize_spectra; see OptionsT).
        """
        sp, options = _solve_arguments(args, params_kw)
        return SolverCore.solve(self, sp, options)

    def discretize(self, *args, **params_kw):
        """
        The Wilson chain of each twist, from Delta_w.

        Takes the arguments of solve(); the twists are the option z, or i/Nz. Returns a TwistChainT per twist: the
        chain (WilsonChainT: V, E, T over the modes) and the block component of G of each mode. Collective over the
        solver's ranks.
        """
        sp, options = _solve_arguments(args, params_kw)
        return SolverCore.discretize(self, sp, options)

    def solve_chain(self, chain, *args, **params_kw):
        """
        Solve one chain (a TwistChainT of discretize) on the calling rank; its raw results as a TwistResultT.

        Takes the arguments of solve() after the chain. h_loc maps block names to matrices (or numbers, for blocks of
        size 1), the one-body term added to the model. The twist results of several chains, also solved in other
        processes and stored with HDFArchive, are combined by process.
        """
        sp, options = _solve_arguments(args, params_kw)
        return SolverCore.solve_chain(self, chain, sp, options)

    def process(self, results, *args, **params_kw):
        """
        Process twist results (TwistResultT) into a result, as solve() does, and fill the result containers
        (G_w, Sigma_w, expv, ...). Takes the arguments of solve() after the results; returns the ResultT.
        """
        sp, options = _solve_arguments(args, params_kw)
        return SolverCore.process(self, list(results), sp, options)

    def broaden(self, correlator, *args, **params_kw):
        """
        Broaden the bins of a correlator of the last result again, on the solver mesh, and update the solver.

        The new Green's function is stored in the solver: it replaces the correlator in last_result().processed and
        in its container (G_w for "G", F_l_w for "F_l", ...), and the spectral density of that container is
        recomputed (A_w from G_w, B_l_w from F_l_w, ...). All other containers are unchanged; in particular Sigma_w
        still comes from the broadening of the solve.

        Parameters
        ----------
        correlator : str
            A correlator of the model (G, F_l, F_r, I, chi_NN, ...).
        args : BroadeningParamsT, optional
            A broadening-parameter object.
        params_kw : dict {'param':value}
            alpha, gamma, omega0_ratio; unset ones are those of the solve.

        Returns
        -------
        The Green's function of the correlator.
        """
        b = args[0] if args else BroadeningParamsT(**params_kw)
        return SolverCore.broaden(self, correlator, b)

    def occupancy(self, G=None, T=None):
        """
        The occupancy of a Green's function with the blocks of the solver: the matrix N = ∫ f A of each block and the
        number of particles, each block counted degeneracy() times and a hole component (d↓† of a Nambu block, see
        holes()) as 1 − N_ii.

        Parameters
        ----------
        G : BlockGf, optional
            A Green's function with the blocks of the solver (G_w, a lattice G_loc, ...); by default G_w of the last
            solve.
        T : float, optional
            The temperature; by default that of the last solve.

        Returns
        -------
        OccupancyT, as nrgljubljana_interface.dmft.occupancy.
        """
        from .dmft import occupancy
        if G is None:
            G = self.G_w
            if G is None:
                raise RuntimeError("occupancy: no G given and no solve yet")
        if T is None:
            if self.last_solve_params is None:
                raise RuntimeError("occupancy: no T given and no solve yet")
            T = self.last_solve_params.T
        blocks = [(name, size) for name, size in self.gf_struct]
        given = [(name, G[name].target_shape[0]) for name in G.indices]
        if given != blocks:
            raise ValueError(f"occupancy: G has the blocks {given}, the solver {blocks}")
        return occupancy(G, T, self.degeneracy(), holes=self.holes())

    def set_nrg_params(self, *args, **params_kw):
        """
        Set the advanced (low-level) NRG parameters.

        Parameters
        ----------
        args : NrgParamsT, optional
            A low-level NRG-parameter object (e.g. a stored ``nrg_params``).
        params_kw : dict {'param':value}
            Low-level NRG parameters; see NrgParamsT.
        """
        np = args[0] if args else NrgParamsT(**params_kw)
        return SolverCore.set_nrg_params(self, np)
