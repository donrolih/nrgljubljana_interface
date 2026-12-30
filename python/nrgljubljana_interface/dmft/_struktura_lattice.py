"""
A lattice from struktura: tight-binding, Wannier90 and DOS models with a matrix Σ.

struktura (https://github.com/rokzitko/struktura) is optional; it is imported when a :class:`StrukturaLattice` is
made, not with this package.
"""
import hashlib
import os

import numpy as np

from triqs.gfs import BlockGf, Gf

from ._dmft import CallableLatticeT

# The struktura commit the adapter was tested with
TESTED_COMMIT = "95baea0"

# The largest condition number of the eigenvectors of a Nambu block, as for the built-in lattices
MAX_CONDITION = 1e8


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
    holes : dict, optional
        The hole components of each block, ``S.holes()``, for a Nambu block (d↑, d↓†) of one orbital. The model is the
        ordinary one, without pairing; its orbital is that of the block.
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
    gapped lattice) are not searched for.

    In a Nambu block ζ = ω + μτ₃ − Σ, with τ₃ = −1 on the hole, and ⟨h⟩ is τ₃ times the local level. With
    τ₃ζ = V diag(z₁, z₂) V⁻¹, G_loc = V diag(H(z₁), H(z₂)) V⁻¹ τ₃, where H is struktura's G_loc of the model. This needs a
    single band with h(−k) = h(k); several orbitals and a model with pairing are refused.
    """

    def __init__(self, model, Sigma, *, T, blocks=None, holes=None, name=None, threads=0, **controls):
        st, sst = _import_struktura()
        for key in ("frequency", "mu", "axis", "strict", "context", "embedding", "comm"):
            if key in controls:
                raise ValueError(f"StrukturaLattice sets {key} itself")
        self._st, self._sst = st, sst
        self._model, self._T, self._blocks, self._controls = model, float(T), blocks, controls
        self._context = st.Context(threads=threads)

        # The bare level and the embedding, from one lattice step of struktura with a strongly damped probe Σ = −i
        holes = {bn: list(v) for bn, v in (holes or {}).items() if len(v)}
        self._tau = self._nambu_signs(model, Sigma, holes) if holes else None
        probe = self._one_component(Sigma) if holes else Sigma.copy()
        for _, g in probe:
            g.data[...] = -1j * np.eye(g.target_shape[0])
        G, _, info = sst.self_consistency(model, probe, blocks=blocks, T=self._T, mu0=0.0, compute_state=False,
                                          split_poles=False, strict=True, context=self._context)
        self._embedding = () if isinstance(model, st.DOSModel) else list(info.embedding)
        onsite = [np.asarray(info.h_loc[bn], dtype=complex) for bn, _ in probe]
        self._normal_gf(probe, 0.0)  # an unknown control is an error here, not in the loop

        digest = hashlib.sha256()
        for h in onsite:
            digest.update(np.round(h, 10).tobytes())
        for _, g in G:
            digest.update(np.round(g.data, 10).tobytes())
        if holes:
            onsite = [self._tau * h for h in onsite]
        label = name or type(model).__name__
        description = f"struktura {st.__version__} ({_commit(st)}): {label}, lattice {digest.hexdigest()[:16]}"

        CallableLatticeT.__init__(self, self._moments, onsite, local_gf=self._local_gf, description=description,
                                  holes=holes)

    def _nambu_signs(self, model, Sigma, holes):
        """The matrix τ₃ of the Nambu block; an error if the block or the model is not supported"""
        names = [bn for bn, _ in Sigma]
        for bn, indices in holes.items():
            if bn not in names:
                raise ValueError(f"StrukturaLattice: holes for block {bn}, not in Sigma")
            n = Sigma[bn].target_shape[0]
            if n != 2 or len(indices) != 1 or indices[0] not in (0, 1):
                raise ValueError(f"StrukturaLattice: block {bn} has {n} components with holes {indices}; a Nambu block must "
                                 "have one particle and one hole component")
        if len(names) != 1:
            raise ValueError(f"StrukturaLattice: a Nambu block must be the only block, got {', '.join(names)}")
        if not isinstance(model, self._st.DOSModel):
            lattice = self._st.models.as_model(model)
            if lattice.metadata.nambu is not None:
                raise ValueError(f"StrukturaLattice: the model for the Nambu block {names[0]} must be the ordinary one, "
                                 "not a BdG model")
            if len(lattice.orbitals) != 1:
                raise ValueError(f"StrukturaLattice: the Nambu block {names[0]} needs a model with one orbital, got "
                                 f"{len(lattice.orbitals)}")
            if any(complex(h.value).imag != 0 for h in lattice.hoppings):
                raise ValueError(f"StrukturaLattice: the Nambu block {names[0]} needs h(-k) = h(k), but the model "
                                 "has complex hoppings")
        return np.diag([-1.0 if i in holes[names[0]] else 1.0 for i in range(2)])

    @staticmethod
    def _one_component(Sigma):
        """A BlockGf with the names and the mesh of Σ and one component per block"""
        return BlockGf(name_list=[bn for bn, _ in Sigma],
                       block_list=[Gf(mesh=g.mesh, target_shape=[1, 1]) for _, g in Sigma], make_copies=False)

    def _zeta(self, bn, g, mu):
        """ζ = ω + μ − Σ, in a Nambu block ω + μτ₃ − Σ"""
        one = np.eye(g.target_shape[0])
        level = mu * (one if self._tau is None else self._tau)
        return np.asarray(g.mesh.values())[:, None, None] * one + level - g.data

    def _local_gf(self, Sigma, mu):
        return self._normal_gf(Sigma, mu) if self._tau is None else self._nambu_gf(Sigma, mu)

    def _nambu_gf(self, Sigma, mu):
        result = Sigma.copy()
        for bn, g in Sigma:
            w = np.asarray(g.mesh.values())
            z, V = np.linalg.eig(self._tau @ self._zeta(bn, g, mu))
            condition = np.linalg.cond(V)
            if not np.all(condition <= MAX_CONDITION):
                raise RuntimeError(f"StrukturaLattice: the eigenvectors of Σ are ill-conditioned in block {bn} at "
                                   f"ω = {w[np.argmax(condition)]}")
            # the side of the real axis of each eigenvalue, for a causal Σ the sign of v† τ₃ v
            side = np.einsum("i,wim->wm", np.diag(self._tau), np.abs(V)**2)
            if np.any(side == 0):
                raise RuntimeError(f"StrukturaLattice: an eigenvector in block {bn} at ω = "
                                   f"{w[np.any(side == 0, axis=1)][0]} is on neither side of the real axis")
            H = np.empty_like(z)
            for m in range(2):
                advanced = side[:, m] < 0
                retarded = np.where(advanced, z[:, m].conj(), z[:, m])
                scalar = self._one_component(Sigma)
                scalar[bn].data[:, 0, 0] = w + mu - retarded
                h = self._normal_gf(scalar, mu)[bn].data[:, 0, 0]
                H[:, m] = np.where(advanced, h.conj(), h)
            result[bn].data[...] = (V * H[:, None, :]) @ np.linalg.inv(V) @ self._tau
        return result

    def _normal_gf(self, Sigma, mu):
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
        for bn, g in G0:
            G1[bn].data[...] = self._zeta(bn, Sigma[bn], mu) @ g.data - np.eye(g.target_shape[0])
        return G0, G1
