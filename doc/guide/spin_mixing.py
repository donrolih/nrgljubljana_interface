from nrgljubljana_interface import Solver, Flat
from h5 import HDFArchive
import numpy as np

# The SIAM in the Kondo regime in a magnetic field B: along x in the block ud of U1 (up, down along z), and along z
# in QSZ for comparison
D = 1.0        # half-bandwidth
Gamma = 0.04   # hybridization, -Im Delta
U = 0.4
eps = -U / 2
B = 0.01
T = 1e-5
solve_params = dict(T=T, Lambda=3.0, Nz=4, Tmin=T / 10, keep=2000, keepenergy=10.0)
mesh = dict(mesh_max=2.0, mesh_min=1e-5, mesh_ratio=1.02)

# Field along x: B S_x = (B/2) (d_up^dagger d_dn + h.c.), the off-diagonal of h_loc
S = Solver(model="SIAM", symtype="U1", **mesh)
S.Delta_w['ud'] << Gamma * (2 * D / np.pi) * Flat(D) * np.eye(2)
S.solve(model_parameters={"U1": U, "eps1": eps, "B1": 0.0}, h_loc={"ud": np.array([[0.0, B / 2], [B / 2, 0.0]])},
        **solve_params)
N = S.occupancy().matrix[0]    # <d_j^dagger d_i> of the block ud, from G

# Field along z, the model's B1 spinz
Z = Solver(model="SIAM", symtype="QSZ", **mesh)
for b in ("up", "dn"):
    Z.Delta_w[b] << Gamma * (2 * D / np.pi) * Flat(D)
Z.solve(model_parameters={"U1": U, "eps1": eps, "B1": B}, **solve_params)

with HDFArchive("spin_mixing_solution.h5", 'w') as arch:
    arch["U1"] = {"A_w": S.A_w, "G_w": S.G_w, "expv": dict(S.expv), "occupancy": N}
    arch["QSZ"] = {"A_w": Z.A_w, "G_w": Z.G_w, "expv": dict(Z.expv)}

print("U1, field along x: <S_x> =", N[0, 1].real, " <S_z> =", S.expv["SZd"])
print("QSZ, field along z: <S_z> =", Z.expv["SZd"])
