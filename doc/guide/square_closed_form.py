# The square lattice with a next-nearest-neighbour hopping t' as a lattice of the DMFT layer, in closed form

import numpy as np
from nrgljubljana_interface.dmft import CallableLattice


class ClosedForm(CallableLattice):
    """One orbital on the square lattice, eps(k) = -2t (cos kx + cos ky) - 4t' cos kx cos ky."""

    def __init__(self, t, tp):
        self.t, self.tp = t, tp
        onsite = [np.zeros((1, 1), dtype=complex)]      # <eps> = 0
        CallableLattice.__init__(self, self.moments, onsite, local_gf=self.G_loc,
                                 description=f"square lattice in closed form, t = {t}, t' = {tp}")

    def G(self, z):
        """The Brillouin-zone average of 1/(z - eps(k)) for Im z > 0."""
        t, tp = self.t, self.tp
        a = z - 4 * tp
        b = np.sqrt(z - 4 * t + 4 * tp) * np.sqrt(z + 4 * t + 4 * tp)
        for _ in range(12):                 # the arithmetic-geometric mean; the correct digits double in each step
            a, b = (a + b) / 2, np.sqrt(a) * np.sqrt(b)
        return 1 / a

    def zeta(self, Sigma, mu):
        w = np.array([x.real for x in Sigma.mesh.values()])
        return {name: w + mu - g.data[:, 0, 0] for name, g in Sigma}

    def G_loc(self, Sigma, mu):
        G0 = Sigma.copy()
        for name, z in self.zeta(Sigma, mu).items():
            G0[name].data[:, 0, 0] = self.G(z)
        return G0

    def moments(self, Sigma, mu):
        """G0 = G_loc and G1, the average of eps(k)/(z - eps(k)) = z G0 - 1."""
        G0 = self.G_loc(Sigma, mu)
        G1 = G0.copy()
        for name, z in self.zeta(Sigma, mu).items():
            G1[name].data[:, 0, 0] = z * G0[name].data[:, 0, 0] - 1
        return G0, G1
