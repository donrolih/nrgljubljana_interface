# DMFT(NRG) for the Hubbard model on the square lattice, the lattice from struktura: U = 2, n = 0.85, T = 0.01
# (the hopping t = 0.25, the bandwidth W = 8t = 2)

import os
import numpy as np
from h5 import HDFArchive
from triqs.utility import mpi
import struktura as st
from nrgljubljana_interface import Solver
from nrgljubljana_interface.dmft import StrukturaLattice, LinearMixer, MuControl, Convergence, DMFTLoop

# Physical parameters
t = 0.25              # hopping to the nearest neighbours
U = 2.0               # Hubbard repulsion
goal = 0.85           # band filling, both spins
T = 0.01              # temperature

# The square lattice: one orbital per cell, h(k) = -2t (cos kx + cos ky)
hoppings = [st.hopping(R, 0, 0, -t) for R in ([1, 0], [-1, 0], [0, 1], [0, -1])]
model = st.models.from_hoppings(np.eye(2), [st.orbital("d", [0.0, 0.0])], hoppings, impurity_blocks=[[0]],
                                spin_degeneracy=2.0)

# The impurity solver and the lattice; the lattice is made for the blocks and the mesh of the solver's Sigma
S = Solver(model="SIAM", symtype="QS", mesh_min=1e-5, mesh_max=10.0, mesh_ratio=1.02)
lattice = StrukturaLattice(model, S.Sigma_w, T=T, name="square t=0.25")

# The loop controls and the loop; the impurity level comes from the loop (h_loc), so eps1 is 0
mixer = LinearMixer(alpha=0.5)
mu_control = MuControl(goal=goal, maxdx=0.05, under=1.0)
convergence = Convergence(eps=1e-5, window=3, min_iter=5, max_iter=40)
loop = DMFTLoop(S, lattice, mixer, convergence, mu_control=mu_control,
                Gamma_floor=1e-6, Sigma_floor=1e-12, run_dir="run",
                T=T, Lambda=3.0, Nz=4, Tmin=1e-4, keep=8000, keepmin=200, keepenergy=12.0,
                model_parameters={"U1": U, "eps1": 0})

# Start from the Hartree self-energy, or continue an interrupted run
if os.path.exists("run/checkpoint.h5"):
    loop.resume("run")
else:
    loop.initialize(U * goal / 2 - 1e-4j, 0.75)

status = loop.run()

# The density of states of the bare lattice (U = 0), for comparison: G_loc at a small broadening and mu = 0
Sigma0 = S.Sigma_w.copy()
Sigma0['imp'].data[...] = -1e-3j
dos0 = lattice.local_gf(Sigma0, 0.0)

if mpi.is_master_node():
    with HDFArchive("tight_binding_solution.h5", "w") as ar:
        ar["status"] = status
        ar["mu"] = loop.mu()
        ar["Sigma"] = loop.Sigma()
        ar["G_loc"] = loop.G_loc()
        ar["last_step"] = loop.last_step()
        ar["G_loc_U0"] = dos0
