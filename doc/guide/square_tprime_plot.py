import numpy as np
import matplotlib.pyplot as plt

from triqs.gfs import *
from h5 import *

fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for name, label in (('tight_binding', "$t' = 0$"), ('square_tprime', "$t' = -0.3\\,t$")):
    with HDFArchive(name + '_solution.h5', 'r') as ar:
        G, G0 = ar['G_loc']['imp'], ar['G_loc_U0']['imp']
    w = np.array([x.real for x in G.mesh.values()])
    left.plot(w, -G0.data[:, 0, 0].imag / np.pi, label=label)
    right.plot(w, -G.data[:, 0, 0].imag / np.pi, label=label)
left.set_title(r'$U = 0$, $\mu = 0$')
right.set_title('$U = 2$, $n = 0.85$')
left.set_xlim(-1.5, 1.5)
right.set_xlim(-2, 3)
left.set_ylim(0, 2)
left.set_ylabel(r'$A(\omega)$')
for ax in (left, right):
    ax.set_xlabel(r'$\omega$')
    ax.legend()
plt.tight_layout()
plt.show()
