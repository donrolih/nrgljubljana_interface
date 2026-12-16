import numpy as np
import matplotlib.pyplot as plt

from triqs.gfs import *
from h5 import *

with HDFArchive('spin_mixing_solution.h5', 'r') as ar:
    A = ar['U1']['A_w']['ud']                  # spectral matrix, rows and columns (up, down) along z
    A_p = ar['QSZ']['A_w']['up'].data[:, 0, 0].real   # along the field
    A_m = ar['QSZ']['A_w']['dn'].data[:, 0, 0].real
    print("<S_x> (U1, field along x) =", ar['U1']['occupancy'][0, 1].real)
    print("<S_z> (QSZ, field along z) =", ar['QSZ']['expv']['SZd'])

w = np.array([x.real for x in A.mesh.values()])
plt.plot(w, A.data[:, 0, 0].real, label=r'$A_{\uparrow\uparrow}$, U1')
plt.plot(w, A.data[:, 0, 1].real, label=r'$A_{\uparrow\downarrow}$, U1')
plt.plot(w, (A_p + A_m) / 2, 'k:', label=r'$(A_+ + A_-)/2$, QSZ')
plt.plot(w, (A_p - A_m) / 2, 'k--', label=r'$(A_+ - A_-)/2$, QSZ')
plt.xlim(-0.05, 0.05)
plt.xlabel(r'$\omega$')
plt.legend()
plt.show()
