#!/usr/bin/env python3

import unittest

import numpy as np

from nrgljubljana_interface import Solver, SemiCircular


def siam_parameters(symtype, **p):
    """The parameters of the shipped SIAM: B1 (here 0) in the symmetry types with a field"""
    return dict(p, B1=0.0) if symtype in ("QSZ", "U1", "SPU1") else p


class test_block_structure(unittest.TestCase):

    def solver(self, symtype, **kw):
        return Solver(model="SIAM", symtype=symtype, mesh_max=1.0, mesh_min=1e-3, mesh_ratio=1.1, **kw)

    def test_blocks_and_components(self):
        expected = {
            "QS": ([("imp", 1)], {"imp": 2}, {"imp": [("d", "both", "particle")]}),
            "QSZ": ([("up", 1), ("dn", 1)], {"up": 1, "dn": 1},
                    {"up": [("d", "up", "particle")], "dn": [("d", "dn", "particle")]}),
            "U1": ([("ud", 2)], {"ud": 1}, {"ud": [("d", "up", "particle"), ("d", "dn", "particle")]}),
            "SPSU2": ([("nambu", 2)], {"nambu": 1}, {"nambu": [("d", "up", "particle"), ("d", "dn", "hole")]}),
            "SPU1": ([("nambu", 2)], {"nambu": 1}, {"nambu": [("d", "up", "particle"), ("d", "dn", "hole")]}),
        }
        for symtype, (gf_struct, degeneracy, components) in expected.items():
            S = self.solver(symtype)
            self.assertEqual([tuple(b) for b in S.gf_struct], gf_struct, symtype)
            self.assertEqual(dict(S.degeneracy()), degeneracy, symtype)
            self.assertEqual({k: [tuple(c) for c in v] for k, v in S.components().items()}, components, symtype)
            self.assertEqual(list(S.Delta_w.indices), [b for b, _ in gf_struct], symtype)

    def test_renamed(self):
        S = self.solver("SPSU2", block_names={"nambu": "sc"})
        self.assertEqual(list(S.components().keys()), ["sc"])

    def test_discretize_nambu(self):
        # A normal bath in the Nambu block (the identity times a semicircle): a chain in the nambu gauge
        S = self.solver("SPSU2")
        S.Delta_w["nambu"] << 0.1 * SemiCircular(1.0)
        chains = S.discretize(Lambda=4.0, Nz=1, Tmin=1e-3, symmetry_tolerance=1e-10,
                              model_parameters={"U1": 0.5, "eps1": -0.25})
        self.assertEqual(len(chains), 1)
        self.assertEqual([(m.block, m.index) for m in chains[0].modes], [("nambu", 0), ("nambu", 1)])
        c = chains[0].chain
        self.assertEqual(c.gauge, "nambu")
        self.assertEqual(c.modes, 2)
        self.assertLessEqual(c.anomalous_coupling, 1e-10)

    def test_solve(self):
        # A normal bath at particle-hole symmetry: the dot half filled, no spin-flip or anomalous part in G
        for symtype, block in (("U1", "ud"), ("SPSU2", "nambu"), ("SPU1", "nambu")):
            S = self.solver(symtype)
            S.Delta_w[block] << 0.1 * SemiCircular(1.0)
            S.solve(T=1e-2, Lambda=4.0, Nz=1, Tmin=1e-2, keep=100, keepenergy=6.0,
                    model_parameters=siam_parameters(symtype, U1=0.5, eps1=-0.25))
            self.assertAlmostEqual(S.expv["n_d"], 1.0, places=4, msg=symtype)
            G = S.G_w[block].data
            self.assertEqual(G.shape[1:], (2, 2), symtype)
            self.assertLess(abs(G[:, 0, 1]).max(), 1e-4 * abs(G[:, 0, 0]).max(), symtype)
            self.assertLess(abs(G[:, 1, 0]).max(), 1e-4 * abs(G[:, 0, 0]).max(), symtype)
            self.assertEqual(S.Sigma_w[block].data.shape[1:], (2, 2), symtype)
            r = S.last_result()
            self.assertLessEqual(r.Gamma_symmetry_deviation, 1e-12, symtype)
            self.assertEqual(r.h_loc_symmetry_deviation, 0.0, symtype)
            self.assertLessEqual(r.twists[0].anomalous_coupling, 1e-10, symtype)

    def test_occupancy(self):
        # Away from half filling the occupancy of G_w equals the expectation value <n> of the solve, within what the
        # broadening of G allows; a hole counts 1 - N_hh. U1 with spin mixing, SPSU2 with pairing and SPU1 with a
        # field in h_loc, QS for comparison; in U1 and SPU1 also each spin.
        cases = (("QS", "imp", None),
                 ("U1", "ud", np.array([[0.02, 0.03 + 0.01j], [0.03 - 0.01j, -0.02]], dtype=complex)),
                 ("SPSU2", "nambu", np.array([[0.0, 0.05], [0.05, 0.0]], dtype=complex)),
                 ("SPU1", "nambu", np.array([[0.05, 0.04], [0.04, 0.05]], dtype=complex)))
        for symtype, block, h in cases:
            S = Solver(model="SIAM", symtype=symtype, mesh_max=2.0, mesh_min=1e-3, mesh_ratio=1.05)
            S.Delta_w[block] << 0.1 * SemiCircular(1.0)
            kw = dict(T=1e-2, Lambda=4.0, Nz=1, Tmin=1e-2, keep=200, keepenergy=8.0,
                      model_parameters=siam_parameters(symtype, U1=0.5, eps1=-0.1))
            if h is not None:
                kw["h_loc"] = {block: h}
            S.solve(**kw)
            n = S.expv["n_d"]
            self.assertGreater(abs(n - 1), 0.05, symtype)
            occupancy = S.occupancy()
            self.assertAlmostEqual(occupancy.total, n, delta=2e-2, msg=symtype)
            N = occupancy.matrix[0]
            if symtype == "U1":
                # A_w is the Hermitian spectral matrix of the complex block, -Im G / π on its diagonal
                G, A = S.G_w[block].data, S.A_w[block].data
                np.testing.assert_allclose(A, np.conj(np.transpose(A, (0, 2, 1))), atol=1e-14)
                np.testing.assert_allclose(A[:, 0, 0].real, -G[:, 0, 0].imag / np.pi, atol=1e-14)
                np.testing.assert_allclose(A[:, 0, 1], 1j * (G[:, 0, 1] - np.conj(G[:, 1, 0])) / (2 * np.pi), atol=1e-14)
                self.assertGreater(np.abs(A[:, 0, 1].imag).max(), 1e-3)
                self.assertAlmostEqual(N[0, 0].real, S.expv["n_d_u"], delta=2e-2, msg=symtype)
                self.assertAlmostEqual(N[1, 1].real, S.expv["n_d_d"], delta=2e-2, msg=symtype)
            if symtype == "SPU1":
                self.assertAlmostEqual(N[0, 0].real, S.expv["n_d_u"], delta=2e-2, msg=symtype)
                self.assertAlmostEqual(1 - N[1, 1].real, S.expv["n_d_d"], delta=2e-2, msg=symtype)
            self.assertEqual(S.occupancy(S.G_w, 1e-2).total, occupancy.total, symtype)
            if symtype in ("SPSU2", "SPU1"):
                self.assertEqual(S.holes(), {"nambu": [1]})
                # counted as a particle, the hole would give n_up + 1 - n_dn, far from <n>
                self.assertGreater(abs(N[0, 0].real + N[1, 1].real - n), 0.05, symtype)
            else:
                self.assertEqual(S.holes(), {})

    def test_occupancy_refused(self):
        S = self.solver("SPSU2")
        with self.assertRaisesRegex(RuntimeError, "no solve yet"):
            S.occupancy()
        G = S.Delta_w.copy()
        with self.assertRaisesRegex(RuntimeError, "no T given and no solve yet"):
            S.occupancy(G)
        Q = self.solver("QS")
        with self.assertRaisesRegex(ValueError, r"occupancy: G has the blocks \[\('imp', 1\)\], the solver \[\('nambu', 2\)\]"):
            S.occupancy(Q.Delta_w, 0.01)


if __name__ == '__main__':
    unittest.main()
