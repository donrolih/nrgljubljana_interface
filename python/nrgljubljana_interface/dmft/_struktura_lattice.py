"""
A lattice from struktura: tight-binding, Wannier90 and DOS models with a matrix Σ.

struktura (https://github.com/rokzitko/struktura) is optional; it is imported when a :class:`StrukturaLattice` is
made, not with this package.
"""
import hashlib
import os

import numpy as np

from ._dmft import CallableLatticeT

# The struktura commit the adapter was tested with
TESTED_COMMIT = "95baea0"


def _import_struktura():
    try:
        import struktura
        import struktura.triqs
    except ImportError as error:
        raise ImportError(f"StrukturaLattice needs struktura with its TRIQS adapter (tested with commit {TESTED_COMMIT}): "
                          f"{error}") from error
    return struktura, struktura.triqs


def _commit(st):
    path = os.path.join(os.path.dirname(st.__file__), "COMMIT")
    try:
        with open(path) as f:
            return f.read().strip()[:7]
    except OSError:
        return "commit unknown"


def _matmul(a, b):
    return np.einsum("wij,wjk->wik", a, b)


class StrukturaLattice(CallableLatticeT):
    """
    The lattice of a struktura model, for the DMFT functions and :class:`DMFTLoop`.

    Parameters
    ----------
    model : struktura model
        A lattice model (``struktura.models.*``, ``from_hoppings``, Wannier90) or a DOS model
        (``struktura.models.bethe``, ``tabulated``, ...).
    Sigma : BlockGf
        A self-energy with the blocks and the mesh the lattice will be called with (``S.Sigma_w``); only its
        structure and mesh are used.
    T : float
        The temperature (struktura requires it; it does not enter G_loc on the real axis).
    blocks : dict, optional
        The model orbitals of each block, ``{name: [orbital indices or labels]}``, as in
        ``struktura.triqs.self_consistency``. By default the correlated orbitals in order.
    name : str, optional
        A name for the description; the description also holds a fingerprint of the lattice on the mesh, which is
        what resume compares.
    threads : int, optional
        Threads of struktura's worker pool (0: STRUKTURA_NUM_THREADS, else all cores).
    **controls
        Further controls of ``struktura.dmft_step`` (``preset``, ``rtol``, ``max_evaluations``, ``timeout_seconds``,
        ...).

    Notes
    -----
    The moments are G0 = G_loc and G1 = Δ G0, with struktura's Δ in its ``klm`` convention, which includes the local
    level ⟨h⟩ as this package's Δ does; the on-site energy is struktura's bare local level. The μ search uses G_loc
    alone, without the bath. A result struktura does not accept within its error budget is an error. Discrete poles
    of Δ (a gapped lattice) are not searched for. Blocks with hole components (Nambu) are not supported yet.
    """

    def __init__(self, model, Sigma, *, T, blocks=None, name=None, threads=0, **controls):
        st, sst = _import_struktura()
        for key in ("convention", "compute_state", "n_target", "mu0", "context", "nambu"):
            if key in controls:
                raise ValueError(f"StrukturaLattice sets {key} itself")
        controls.setdefault("split_poles", False)
        controls.setdefault("strict", True)
        self._st, self._sst = st, sst
        self._model, self._T, self._blocks, self._controls = model, float(T), blocks, controls
        self._context = st.Context(threads=threads)
        self._is_dos = isinstance(model, st.DOSModel)

        # The bare level and the embedding from one call with a probe Σ = −i on the mesh
        probe = Sigma.copy()
        for _, g in probe:
            g.data[...] = -1j * np.eye(g.target_shape[0])
        G, _, info = self._call(probe, 0.0)
        self._embedding = () if self._is_dos else list(info.embedding)
        onsite = [np.asarray(info.h_loc[bn], dtype=complex) for bn, _ in probe]

        digest = hashlib.sha256()
        for h in onsite:
            digest.update(np.round(h, 10).tobytes())
        for _, g in G:
            digest.update(np.round(g.data, 10).tobytes())
        label = name or type(model).__name__
        description = f"struktura {st.__version__} ({_commit(st)}): {label}, lattice {digest.hexdigest()[:16]}"

        CallableLatticeT.__init__(self, self._moments, onsite, local_gf=self._local_gf, description=description)

    def _call(self, Sigma, mu):
        G, Delta, info = self._sst.self_consistency(self._model, Sigma, blocks=self._blocks, T=self._T, mu0=mu,
                                                    convention="klm", compute_state=False, context=self._context,
                                                    **self._controls)
        if G is None or not info.accepted:
            raise RuntimeError(f"struktura did not accept the lattice step at mu = {mu}: "
                               f"{info.diagnostics.get('status', 'unresolved')}")
        return G, Delta, info

    def _moments(self, Sigma, mu):
        G, Delta, _ = self._call(Sigma, mu)
        G1 = G.copy()
        for bn, g in G:
            G1[bn].data[...] = _matmul(Delta[bn].data, g.data)
        return G, G1

    def _local_gf(self, Sigma, mu):
        source = self._sst.from_triqs(Sigma, model=self._model, blocks=self._blocks, T=self._T)
        result = self._st.dmft_step(self._model, source, T=self._T, mu=mu, embedding=self._embedding, impurities=(),
                                    compute_state=False, context=self._context, **self._controls)
        if result.green is None or not result.accepted:
            raise RuntimeError(f"struktura did not accept G_loc at mu = {mu}")
        return self._sst.to_triqs(result.green, Sigma, model=self._model, blocks=self._blocks, project_blocks=True)
