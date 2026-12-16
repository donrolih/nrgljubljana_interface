#!/usr/bin/env python3

# The shipped 2orb-UJ in U1 against QS, on a short chain with every state kept, where the two agree exactly. The U1
# block is (d1↑, d2↑, d1↓, d2↓): each spin is G of QS, no spin-flip part; the expectation values are those of QS,
# per spin half of each occupancy, no magnetization, and the Hartree terms of each spin those of QS.

import unittest

import numpy as np

from nrgljubljana_interface import Solver, SemiCircular

KW = dict(T=0.5, Lambda=8.0, Nz=1, Tmin=0.5, keep=100000, keepenergy=1000.0,
          model_parameters={"U1": 1.0, "U2": 0.9, "eps1": -0.5, "eps2": -0.4, "U12": 0.1, "J12": 0.05})
GAMMA = [0.5, 0.4]


def solve(symtype):
    S = Solver(model="2orb-UJ", symtype=symtype, mesh_min=1e-2, mesh_max=2.0, mesh_ratio=1.05)
    for b in S.Delta_w.indices:
        n = S.Delta_w[b].target_shape[0]
        S.Delta_w[b] << 0.0 * SemiCircular(1.0) * np.eye(n)
        for i in range(n):
            S.Delta_w[b][i, i] << GAMMA[i % 2] * SemiCircular(1.0)
    S.solve(**KW)
    return S


class test_2orb_uj_u1(unittest.TestCase):

    def test_against_qs(self):
        qs, u1 = solve("QS"), solve("U1")
        G0, G = qs.G_w['imp'].data, u1.G_w['ud'].data
        scale = np.abs(G0).max()
        self.assertGreater(abs(G0[:, 0, 0] - G0[:, 1, 1]).max(), 0.01 * scale)  # the orbitals differ
        np.testing.assert_allclose(G[:, :2, :2], G0, atol=1e-8 * scale)
        np.testing.assert_allclose(G[:, 2:, 2:], G0, atol=1e-8 * scale)
        self.assertLess(np.abs(G[:, :2, 2:]).max(), 1e-8 * scale)
        self.assertLess(np.abs(G[:, 2:, :2]).max(), 1e-8 * scale)

        e, f = qs.expv, u1.expv
        for k in ("n_d1", "n_d2", "n_d1^2", "n_d2^2", "n_d1n_d2", "S_d1S_d2"):
            self.assertAlmostEqual(f[k], e[k], delta=1e-8, msg=k)
        for o in ("d1", "d2"):
            for s in ("u", "d"):
                self.assertAlmostEqual(f[f"n_{o}_{s}"], e[f"n_{o}"] / 2, delta=1e-8, msg=o + s)
                self.assertAlmostEqual(f[f"SigmaHartree_{o}_{s}"], e[f"SigmaHartree_{o}"], delta=1e-8, msg=o + s)
            self.assertAlmostEqual(f[f"SZ{o}"], 0, delta=1e-8, msg=o)
        for k in ("SigmaHartree_d1_u_d2_u", "SigmaHartree_d1_d_d2_d"):
            self.assertAlmostEqual(f[k], e["SigmaHartree_d1_d2"], delta=1e-8, msg=k)
        for k in ("SigmaHartree_d1_u_d1_d", "SigmaHartree_d1_u_d2_d", "SigmaHartree_d2_u_d1_d", "SigmaHartree_d2_u_d2_d"):
            self.assertAlmostEqual(f[k], 0, delta=1e-8, msg=k)


if __name__ == '__main__':
    unittest.main()
