# DMFT(NRG) for the Hubbard model on the square lattice with t', the lattice in closed form: U = 2, n = 0.85, T = 0.01
# (t = 0.25, t' = -0.3 t, the bandwidth W = 8t = 2)

import os
import numpy as np
from h5 import HDFArchive
from triqs.utility import mpi
from nrgljubljana_interface import Solver
from nrgljubljana_interface.dmft import LinearMixer, MuControl, Convergence, DMFTLoop
from square_closed_form import ClosedForm

# Physical parameters
t = 0.25              # hopping to the nearest neighbours
tp = -0.075           # hopping to the next-nearest neighbours
U = 2.0               # Hubbard repulsion
goal = 0.85           # band filling, both spins
T = 0.01              # temperature

# The impurity solver and the lattice
S = Solver(model="SIAM", symtype="QS", mesh_min=1e-5, mesh_max=10.0, mesh_ratio=1.02)
lattice = ClosedForm(t, tp)

# The loop controls and the loop; the impurity level comes from the loop (h_loc), so eps1 is 0
mixer = LinearMixer(alpha=0.5)
mu_control = MuControl(goal=goal, maxdx=0.05, under=1.0)
convergence = Convergence(eps=1e-5, window=3, min_iter=5, max_iter=60)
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
    with HDFArchive("square_tprime_solution.h5", "w") as ar:
        ar["status"] = status
        ar["mu"] = loop.mu()
        ar["Sigma"] = loop.Sigma()
        ar["G_loc"] = loop.G_loc()
        ar["last_step"] = loop.last_step()
        ar["G_loc_U0"] = dos0
