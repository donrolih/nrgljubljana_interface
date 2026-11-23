#!/usr/bin/env python3

# The steps of a solve as separate calls (in-process templates): discretize, solve_chain and process compose to
# solve(); chains and twist results through HDF5; a freely chosen z; a script template refuses them.

import unittest

import numpy as np

from h5 import HDFArchive
from triqs.utility import mpi
from nrgljubljana_interface import Solver, SemiCircular

KW = dict(T=1e-3, Lambda=4.0, Nz=2, Tmin=1e-4, keep=50, keepenergy=6.0, model_parameters={"U1": 0.5, "eps1": -0.24})
GFS = ("A_w", "G_w", "F_l_w", "F_r_w", "I_w", "Sigma_w")


def solver(symtype="QS"):
    S = Solver(model="SIAM", symtype=symtype, mesh_max=1.0, mesh_min=1e-3, mesh_ratio=1.1)
    S.set_nrg_params(bins=50)
    for name, d in S.Delta_w:
        d << 0.1 * SemiCircular(1.0)
    return S


def containers(S):
    return {g: getattr(S, g).copy() for g in GFS}, dict(S.expv)


class test_separate_calls(unittest.TestCase):

    def assert_same(self, a, b):
        (ga, ea), (gb, eb) = a, b
        for g in GFS:
            self.assertEqual(float(np.max(np.abs(ga[g]['imp'].data - gb[g]['imp'].data))), 0.0, g)
        self.assertEqual(ea, eb)

    def test_composition(self):
        S = solver()
        S.solve(**KW)
        solved = containers(S)
        solved_result = S.last_result()

        chains = S.discretize(**KW)
        self.assertEqual([c.z for c in chains], [0.5, 1.0])
        results = [S.solve_chain(c, **KW) for c in chains]
        r = S.process(results, **KW)
        self.assert_same(containers(S), solved)
        self.assertEqual(list(r.z), list(solved_result.z))
        self.assertTrue(r.complete_z_average)
        self.assertEqual(r.Gamma_projected_points, solved_result.Gamma_projected_points)
        for a, b in zip(results, solved_result.twists):
            self.assertEqual(a.param, b.param)

        # a chain and a twist result through HDF5, as from another process
        name = "16_separate_calls_np%d.h5" % mpi.size
        if mpi.is_master_node():
            with HDFArchive(name, "w") as ar:
                ar["chain"] = chains[1]
                ar["twist"] = results[1]
        mpi.barrier()
        with HDFArchive(name, "r") as ar:
            chain, twist = ar["chain"], ar["twist"]
        self.assertEqual(chain.z, chains[1].z)
        self.assertEqual(list(chain.channels[0].xi), list(chains[1].channels[0].xi))
        S.process([results[0], twist], **KW)
        self.assert_same(containers(S), solved)

    def test_free_z(self):
        S = solver()
        chains = S.discretize(z=[0.37], **KW)
        self.assertEqual(len(chains), 1)
        self.assertAlmostEqual(chains[0].z, 0.37, places=15)
        twist = S.solve_chain(chains[0], z=[0.37], **KW)
        r = S.process([twist], z=[0.37], **KW)
        self.assertFalse(r.complete_z_average)
        composed = containers(S)
        S.solve(z=[0.37], **KW)
        self.assert_same(containers(S), composed)

    def test_script_template_refuses(self):
        S = solver("QSZ")
        with self.assertRaisesRegex(RuntimeError, "pipeline=library"):
            S.discretize(**dict(KW, model_parameters={"U1": 0.5, "eps1": -0.24, "B1": 0.0}))


if __name__ == '__main__':
    unittest.main()
