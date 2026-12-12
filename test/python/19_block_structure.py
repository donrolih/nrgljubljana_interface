#!/usr/bin/env python3

import unittest

from nrgljubljana_interface import Solver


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

    def test_solve_refused(self):
        S = self.solver("SPSU2")
        with self.assertRaisesRegex(RuntimeError, "symtype=SPSU2: the solve is not implemented"):
            S.solve(T=1e-3, Lambda=4.0, Nz=1, model_parameters={"U1": 0.5, "eps1": -0.25})


if __name__ == '__main__':
    unittest.main()
