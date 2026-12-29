# G_loc of the square lattice with t' from struktura: the grid it needs against the damping, and the settings

import time
import warnings
import numpy as np
from triqs.gfs import BlockGf, Gf, MeshReFreqLog
import struktura as st
from nrgljubljana_interface.dmft import StrukturaLattice
from square_closed_form import ClosedForm

t, tp, T = 0.25, -0.075, 0.01
hoppings = [st.hopping(R, 0, 0, -t) for R in ([1, 0], [-1, 0], [0, 1], [0, -1])]
hoppings += [st.hopping(R, 0, 0, -tp) for R in ([1, 1], [-1, -1], [1, -1], [-1, 1])]
model = st.models.from_hoppings(np.eye(2), [st.orbital("d", [0.0, 0.0])], hoppings, impurity_blocks=[[0]])
exact = ClosedForm(t, tp)

large = dict(max_nodes=4_000_000, max_evaluations=20_000_000, timeout_seconds=60.0)
warnings.simplefilter("ignore", st.StrukturaAccuracyWarning)

print("The grid at omega = 0.1")
for eta in (1e-1, 1e-2, 1e-3, 1e-4):
    Sigma = st.self_energy(st.frequency_mesh(np.array([0.1])), np.array([[[-1j * eta]]]))
    for label, settings in (("default", {}), ("large", large)):
        result = st.gloc(model, Sigma, **settings)
        d = result.diagnostics[0]
        error = abs(result.values[0, 0, 0] - exact.G(np.array([0.1 + 1j * eta]))[0])
        print(f"  eta = {eta:.0e}, {label:7s}: {d.engine:15s} {d.evaluations:8d} evaluations, {d.elapsed_seconds:6.3f} s, "
              f"{'accepted' if result.accepted else 'not accepted'}, error {error:.0e}")

mesh = MeshReFreqLog(eps=0.05, w_max=3.0, ratio=1.34)
print(f"The lattice on a mesh of {len(list(mesh.values()))} frequencies")
for eta, settings in ((1e-2, {}), (1e-3, {}), (1e-4, {}), (1e-2, dict(method="analytic")), (1e-2, dict(method="ptr"))):
    Sigma = BlockGf(name_list=["imp"], block_list=[Gf(mesh=mesh, target_shape=[1, 1])])
    Sigma["imp"].data[...] = -1j * eta
    start = time.perf_counter()
    try:
        G = StrukturaLattice(model, Sigma, T=T, **settings).local_gf(Sigma, 0.0)
        error = abs(G["imp"].data - exact.local_gf(Sigma, 0.0)["imp"].data).max()
        outcome = f"accepted, error {error:.0e}"
    except RuntimeError as e:
        outcome = str(e).splitlines()[-1]
    print(f"  eta = {eta:.0e}, {settings}: {time.perf_counter() - start:.2f} s, {outcome}")
