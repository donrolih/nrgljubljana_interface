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
        Further controls of ``struktura.gloc`` (``rtol``, ``atol``, ``method``, ``max_evaluations``,
        ``timeout_seconds``, ...); the evaluations and the time are limits per frequency.

    Notes
    -----
    Only G_loc is taken from struktura for a given Σ: the moments are G0 = G_loc and G1 = ζ G0 − 1 with
    ζ = ω + μ − Σ, which holds for any lattice with a local Σ, so Δ = ζ − G0⁻¹. The on-site energy ⟨h⟩ is struktura's
    bare local level. A result struktura does not accept within its error budget is an error. Discrete poles of Δ (a
    gapped lattice) are not searched for. Blocks with hole components (Nambu) are not supported yet.
    """

    def __init__(self, model, Sigma, *, T, blocks=None, name=None, threads=0, **controls):
        st, sst = _import_struktura()
        for key in ("frequency", "mu", "axis", "strict", "context", "embedding", "comm"):
            if key in controls:
                raise ValueError(f"StrukturaLattice sets {key} itself")
        self._st, self._sst = st, sst
        self._model, self._T, self._blocks, self._controls = model, float(T), blocks, controls
        self._context = st.Context(threads=threads)

        # The bare level and the embedding, from one lattice step of struktura with a strongly damped probe Σ = −i
        probe = Sigma.copy()
        for _, g in probe:
            g.data[...] = -1j * np.eye(g.target_shape[0])
        G, _, info = sst.self_consistency(model, probe, blocks=blocks, T=self._T, mu0=0.0, compute_state=False,
                                          split_poles=False, strict=True, context=self._context)
        self._embedding = () if isinstance(model, st.DOSModel) else list(info.embedding)
        onsite = [np.asarray(info.h_loc[bn], dtype=complex) for bn, _ in probe]
        self._local_gf(probe, 0.0)  # an unknown control is an error here, not in the loop

        digest = hashlib.sha256()
        for h in onsite:
            digest.update(np.round(h, 10).tobytes())
        for _, g in G:
            digest.update(np.round(g.data, 10).tobytes())
        label = name or type(model).__name__
        description = f"struktura {st.__version__} ({_commit(st)}): {label}, lattice {digest.hexdigest()[:16]}"

        CallableLatticeT.__init__(self, self._moments, onsite, local_gf=self._local_gf, description=description)

    def _local_gf(self, Sigma, mu):
        source = self._sst.from_triqs(Sigma, model=self._model, blocks=self._blocks, T=self._T)
        try:
            result = self._st.gloc(self._model, source, mu=mu, embedding=self._embedding, strict=True,
                                   context=self._context, **self._controls)
        except self._st.AccuracyError as error:
            raise RuntimeError(f"struktura did not reach the accuracy of G_loc at mu = {mu}: {error}") from error
        return self._sst.to_triqs(result, Sigma, model=self._model, blocks=self._blocks, project_blocks=True)

    def _moments(self, Sigma, mu):
        G0 = self._local_gf(Sigma, mu)
        G1 = G0.copy()
        w = np.asarray(Sigma.mesh.values())
        for bn, g in G0:
            one = np.eye(g.target_shape[0])
            G1[bn].data[...] = ((w + mu)[:, None, None] * one - Sigma[bn].data) @ g.data - one
        return G0, G1
