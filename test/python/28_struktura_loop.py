#!/usr/bin/env python3

# The Hubbard loop of 14_dmft_hubbard_short with the struktura lattice of the Bethe lattice: the same iterations as
# with BetheLattice, a resume compares the lattice; and an attractive U with pairing (SPSU2). Serial or on several ranks; skipped (exit code 77) without
# struktura.

import shutil
import sys
import unittest

import numpy as np

from triqs.utility import mpi
from nrgljubljana_interface import Solver
from nrgljubljana_interface.dmft import BetheLattice, StrukturaLattice, LinearMixer, MuControl, Convergence, DMFTLoop

try:
    import struktura as st
except ImportError:
    print("struktura is not available: skipped")
    sys.exit(77)

U, goal, T = 2.0, 0.8, 0.01


def solver():
    S = Solver(model="SIAM", symtype="QS", mesh_min=1e-5, mesh_max=10.0, mesh_ratio=1.03)
    S.set_nrg_params(bins=50)
    return S


def struktura_lattice(S):
    return StrukturaLattice(st.models.bethe(half_bandwidth=1.0), S.Sigma_w, T=T, name="bethe D=1", threads=2)


def make_loop(S, lattice, run_dir):
    return DMFTLoop(S, lattice, LinearMixer(0.5), Convergence(eps=1e-6, min_iter=5),
                    mu_control=MuControl(goal=goal, maxdx=0.05, weight_tol=1e-3), run_dir=run_dir,
                    T=T, Lambda=4.0, Nz=2, Tmin=1e-3, keep=100, keepenergy=6.0, model_parameters={"U1": U, "eps1": 0})


def fresh(name):
    run_dir = "%s_np%d" % (name, mpi.size)
    if mpi.is_master_node():
        shutil.rmtree(run_dir, ignore_errors=True)
    mpi.barrier()
    return run_dir


def state(loop):
    return dict(mu=loop.mu(), Sigma=loop.Sigma()['imp'].data.copy(), G_loc=loop.G_loc()['imp'].data.copy(),
                Delta=loop.Delta()['imp'].data.copy())


class test_struktura_loop(unittest.TestCase):

    def assert_same(self, a, b, tol):
        self.assertAlmostEqual(a["mu"], b["mu"], delta=tol)
        for key in ("Sigma", "G_loc", "Delta"):
            np.testing.assert_allclose(a[key], b[key], rtol=0, atol=tol, err_msg=key)

    def test_loop(self):
        # two iterations with the built-in Bethe lattice and with struktura's
        S = solver()
        bethe = make_loop(S, BetheLattice(1.0), fresh("run_struktura_bethe"))
        bethe.initialize(U / 2 - 1e-4j, U / 2)
        self.assertEqual(bethe.run(2), "continue")

        S = solver()
        run_dir = fresh("run_struktura_loop")
        loop = make_loop(S, struktura_lattice(S), run_dir)
        steps = []
        loop.set_callback(lambda step: steps.append(step))
        loop.initialize(U / 2 - 1e-4j, U / 2)
        self.assertEqual(loop.run(2), "continue")
        self.assertEqual([s.iteration for s in steps], [1, 2])
        self.assertLess(abs(steps[1].filling - goal), abs(steps[0].filling - goal))
        self.assert_same(state(loop), state(bethe), 1e-8)
        self.assertEqual(mpi.bcast(loop.mu()), loop.mu())

        # one iteration, then a new loop resumes and does the second: as the two in one go
        S = solver()
        resumed_dir = fresh("run_struktura_resume")
        first = make_loop(S, struktura_lattice(S), resumed_dir)
        first.initialize(U / 2 - 1e-4j, U / 2)
        self.assertEqual(first.run(1), "continue")
        S = solver()
        second = make_loop(S, struktura_lattice(S), resumed_dir)
        second.resume(resumed_dir)
        self.assertEqual(second.run(1), "continue")
        self.assert_same(state(second), state(loop), 1e-10)

        # another lattice is refused on resume
        S = solver()
        other = make_loop(S, BetheLattice(1.0), resumed_dir)
        with self.assertRaisesRegex(Exception, "the lattice"):
            other.resume(resumed_dir)

    def test_nambu_loop(self):
        # the attractive Hubbard model at half filling, from a seed with pairing
        U = -2.0
        mu = U / 2

        def run(name, make_lattice):
            S = Solver(model="SIAM", symtype="SPSU2", mesh_min=1e-4, mesh_max=10.0, mesh_ratio=1.05)
            loop = DMFTLoop(S, make_lattice(S), LinearMixer(0.5), Convergence(eps=1e-12, min_iter=5), run_dir=fresh(name),
                            T=T, Lambda=4.0, Nz=1, Tmin=1e-2, keep=200, keepenergy=8.0, model_parameters={"U1": U, "eps1": 0})
            seed = S.Delta_w.copy()
            seed['nambu'].data[...] = np.array([[U / 2 - 1e-4j, 0.3], [0.3, -U / 2 - 1e-4j]])
            loop.initialize(seed, mu)
            self.assertEqual(loop.run(2), "continue")
            return {k: getattr(loop, k)()['nambu'].data.copy() for k in ("Sigma", "G_loc", "Delta")}

        bethe = run("run_struktura_nambu_bethe", lambda S: BetheLattice(1.0))
        res = run("run_struktura_nambu", lambda S: StrukturaLattice(st.models.bethe(half_bandwidth=1.0), S.Sigma_w, T=T,
                                                                    holes=S.holes(), threads=2))
        self.assertGreater(np.abs(res["G_loc"][:, 0, 1]).max(), 0.05)
        for key in bethe:
            np.testing.assert_allclose(res[key], bethe[key], rtol=0, atol=1e-8, err_msg=key)


if __name__ == '__main__':
    unittest.main()
