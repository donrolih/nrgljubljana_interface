import numpy as np
import matplotlib.pyplot as plt

from triqs.gfs import *
from h5 import *

U = 0.5
with HDFArchive('pairing_solution.h5', 'r') as ar:
    Gammas, gap = ar['Gammas'], ar['gap']
    A = [ar[str(k)]['A_w']['nambu'] for k in range(len(Gammas))]
    pair = np.array([ar[str(k)]['expv']['SigmaHartree_d_dc'] / U for k in range(len(Gammas))])

w = np.array([x.real for x in A[0].mesh.values()])
# The bound state: the in-gap peak of the particle spectrum at w > 0
E = np.array([w[(w > 0) & (w < gap)][np.argmax(a.data[(w > 0) & (w < gap), 0, 0].real)] for a in A])

fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4))
for k in (1, 4, 10):
    left.plot(w / gap, A[k].data[:, 0, 0].real, label=rf'$\Gamma = {Gammas[k]}$')
left.set_xlim(-2, 2)
left.set_yscale('log')
left.set_ylim(1e-2, 1e3)
left.set_xlabel(r'$\omega / \Delta$')
left.set_ylabel(r'$A_{11}(\omega)$')
left.legend()

right.plot(Gammas, np.sign(pair) * E / gap, 'o-', label=r'$\pm E_b / \Delta$')
right.plot(Gammas, pair / np.abs(pair).max(), 's-', label=r'$\langle d_\downarrow d_\uparrow \rangle$ (scaled)')
right.axhline(0, color='k', lw=0.5)
right.set_xlabel(r'$\Gamma$')
right.legend()
plt.show()
