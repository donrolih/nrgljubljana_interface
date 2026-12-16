#!/usr/bin/env python3

# The shipped SIAM with a level and a field (eps1, B1) in the symmetry types that conserve S_z: U1 and SPU1 against
# QSZ, on a short chain with every state kept, where the three agree exactly. The diagonal of the U1 block is G of
# QSZ per spin; the particle of the SPU1 block is G_up, the hole -conj G_dn(-w); no spin-flip or anomalous part;
# the expectation values are the same. SPSU2 refuses B1, which its model does not have.

import unittest

import numpy as np

from nrgljubljana_interface import Solver, SemiCircular

KW = dict(T=0.5, Lambda=8.0, Nz=1, Tmin=0.5, keep=100000, keepenergy=1000.0,
          model_parameters={"U1": 0.5, "eps1": -0.2, "B1": 0.1})
KEYS = ["n_d", "n_d^2", "n_d_u", "n_d_d", "SZd", "SigmaHartree_d"]


def solve(symtype):
    S = Solver(model="SIAM", symtype=symtype, mesh_min=1e-3, mesh_max=2.0, mesh_ratio=1.05)
    for b in S.Delta_w.indices:
        n = S.Delta_w[b].target_shape[0]
        S.Delta_w[b] << 0.1 * SemiCircular(1.0) * (np.eye(n) if n > 1 else 1)
    S.solve(**KW)
    return S


class test_siam_field(unittest.TestCase):

    def test_against_qsz(self):
        qsz = solve("QSZ")
        up, dn = qsz.G_w['up'].data[:, 0, 0], qsz.G_w['dn'].data[:, 0, 0]
        scale = np.abs(up).max()
        self.assertGreater(abs(qsz.expv["n_d_u"] - qsz.expv["n_d_d"]), 0.03)  # the field acts

        u1 = solve("U1")
        G = u1.G_w['ud'].data
        np.testing.assert_allclose(G[:, 0, 0], up, atol=1e-8 * scale)
        np.testing.assert_allclose(G[:, 1, 1], dn, atol=1e-8 * scale)
        self.assertLess(np.abs(G[:, 0, 1]).max(), 1e-8 * scale)

        spu1 = solve("SPU1")
        G = spu1.G_w['nambu'].data
        np.testing.assert_allclose(G[:, 0, 0], up, atol=1e-8 * scale)
        np.testing.assert_allclose(G[:, 1, 1], -np.conj(dn[::-1]), atol=1e-8 * scale)
        self.assertLess(np.abs(G[:, 0, 1]).max(), 1e-8 * scale)

        for S in (u1, spu1):
            for k in KEYS:
                if k in qsz.expv and k in S.expv:
                    self.assertAlmostEqual(S.expv[k], qsz.expv[k], delta=1e-8, msg=k)
            for k in ("n_d", "n_d_u", "n_d_d", "SZd"):
                self.assertIn(k, S.expv)

    def test_spsu2_refuses_B1(self):
        with self.assertRaisesRegex(RuntimeError, "B1 is not a parameter of the model"):
            solve("SPSU2")


if __name__ == '__main__':
    unittest.main()
