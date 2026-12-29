import numpy as np
import matplotlib.pyplot as plt

from triqs.gfs import *
from h5 import *

with HDFArchive('tight_binding_solution.h5', 'r') as ar:
    G, G0, Sigma = ar['G_loc']['imp'], ar['G_loc_U0']['imp'], ar['Sigma']['imp']

w = np.array([x.real for x in G.mesh.values()])

fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4))
left.plot(w, -G.data[:, 0, 0].imag / np.pi, label='$U = 2$, $n = 0.85$')
left.plot(w, -G0.data[:, 0, 0].imag / np.pi, '--', label=r'$U = 0$, $\mu = 0$')
left.set_xlim(-2, 3)
left.set_ylim(0, 2)
left.set_xlabel(r'$\omega$')
left.set_ylabel(r'$A(\omega)$')
left.legend()

right.plot(w, Sigma.data[:, 0, 0].real, label=r'Re $\Sigma$')
right.plot(w, Sigma.data[:, 0, 0].imag, label=r'Im $\Sigma$')
right.set_xlim(-2, 3)
right.set_xlabel(r'$\omega$')
right.legend()
plt.tight_layout()
plt.show()
