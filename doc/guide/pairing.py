from nrgljubljana_interface import Solver
from h5 import HDFArchive
import numpy as np

# A magnetic impurity on a BCS superconductor: the SIAM in the Nambu block (d_up, d_dn^dagger)
D = 1.0        # half-bandwidth
gap = 0.05     # superconducting gap
U = 0.5
eps = -U / 2   # particle-hole symmetric
T = 1e-4
Gammas = [0.02, 0.04, 0.06, 0.07, 0.08, 0.085, 0.09, 0.095, 0.1, 0.11, 0.12, 0.15]


def bcs_hybridization(S, Gamma):
    """Delta of a flat band with an s-wave gap: in Nambu space
    -Im Delta(w) = Gamma / sqrt(w^2 - gap^2) [[|w|, -gap sgn w], [-gap sgn w, |w|]] for gap < |w| < D, zero in the gap.
    Only Gamma = (Delta^dagger - Delta)/2i enters the solve, so the real part is left out."""
    w = np.array([x.real for x in S.Delta_w['nambu'].mesh.values()])
    G = np.zeros((len(w), 2, 2))
    band = (np.abs(w) > gap) & (np.abs(w) < D)
    r = Gamma / np.sqrt(w[band] ** 2 - gap ** 2)
    G[band, 0, 0] = G[band, 1, 1] = r * np.abs(w[band])
    G[band, 0, 1] = G[band, 1, 0] = -r * gap * np.sign(w[band])
    S.Delta_w['nambu'].data[:] = -1j * G


S = Solver(model="SIAM", symtype="SPSU2", mesh_max=D, mesh_min=1e-4, mesh_ratio=1.02)
with HDFArchive("pairing_solution.h5", 'w') as arch:
    arch["Gammas"] = np.array(Gammas)
    arch["gap"] = gap
    for k, Gamma in enumerate(Gammas):
        bcs_hybridization(S, Gamma)
        S.solve(T=T, Lambda=2.0, Nz=2, Tmin=T, keep=1000, keepenergy=8.0, model_parameters={"U1": U, "eps1": eps})
        arch[str(k)] = {"A_w": S.A_w, "expv": dict(S.expv)}
        # The anomalous Hartree term is U <d_dn d_up>
        print(f"Gamma={Gamma}: <n>={S.expv['n_d']:.4f}, <d_dn d_up>={S.expv['SigmaHartree_d_dc'] / U:+.4f}")
