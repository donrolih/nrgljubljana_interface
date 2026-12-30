#!/usr/bin/env python3

# The DMFT loop with matrix blocks on the Bethe lattice, a few iterations at fixed μ:
# - SPSU2 without pairing against QS: the solves agree, so the particle of G_loc and of Σ of the last solve is that of
#   QS and the hole -conj of it at -w, with no anomalous part;
# - U1 against QS on a short chain with every state kept, where the two agree exactly (with truncation U1 keeps fewer
#   spin multiplets than QS for the same number of states);
# - the attractive Hubbard model in SPSU2 from a seed with pairing: the pairing stays, and the anomalous Hartree term
#   of the solve is U <d_dn d_up>, the anomalous element of the occupancy of G.

import shutil
import unittest

import numpy as np

from nrgljubljana_interface import Solver
from nrgljubljana_interface.dmft import BetheLattice, LinearMixer, Convergence, DMFTLoop

MESH = dict(mesh_min=1e-4, mesh_max=10.0, mesh_ratio=1.05)


def loop_of(name, symtype, U, mu, steps, iterations, seed, interpolation="auto", **solve_kw):
    run_dir = "run_dmft_nambu_%s_%s" % (name, symtype)
    shutil.rmtree(run_dir, ignore_errors=True)
    S = Solver(model="SIAM", symtype=symtype, **MESH)
    S.set_nrg_params(density_interpolation=interpolation)
    loop = DMFTLoop(S, BetheLattice(1.0), LinearMixer(0.5), Convergence(eps=1e-12, min_iter=iterations + 1), run_dir=run_dir,
                    model_parameters=dict({"U1": U, "eps1": 0}, **({"B1": 0} if symtype in ("U1", "SPU1") else {})), **solve_kw)
    loop.set_callback(lambda step: steps.append(step))
    loop.initialize(seed(S) if callable(seed) else seed, mu)
    status = loop.run(iterations)
    return S, loop, status


class test_dmft_nambu(unittest.TestCase):

    def test_spsu2_against_qs(self):
        U, mu = 2.0, 0.7  # away from half filling
        kw = dict(T=0.01, Lambda=4.0, Nz=1, Tmin=1e-2, keep=200, keepenergy=8.0)
        qs_steps, steps = [], []
        # Γ interpolated as in SPSU2
        Q, qs, _ = loop_of("spsu2", "QS", U, mu, qs_steps, 2, U / 2 - 1e-4j, interpolation="linear", **kw)
        S, nambu, _ = loop_of("spsu2", "SPSU2", U, mu, steps, 2, U / 2 - 1e-4j, **kw)
        G, N = qs.G_loc()['imp'].data[:, 0, 0], nambu.G_loc()['nambu'].data
        scale = np.abs(G).max()
        np.testing.assert_allclose(N[:, 0, 0], G, atol=1e-8 * scale)
        np.testing.assert_allclose(N[:, 1, 1], -np.conj(G[::-1]), atol=1e-8 * scale)
        self.assertLess(np.abs(N[:, 0, 1]).max(), 1e-8 * scale)
        Sigma, Sigma_N = Q.Sigma_w['imp'].data[:, 0, 0], S.Sigma_w['nambu'].data
        scale = np.abs(Sigma).max()
        np.testing.assert_allclose(Sigma_N[:, 0, 0], Sigma, atol=1e-8 * scale)
        np.testing.assert_allclose(Sigma_N[:, 1, 1], -np.conj(Sigma[::-1]), atol=1e-8 * scale)
        self.assertLess(np.abs(Sigma_N[:, 0, 1]).max(), 1e-8 * scale)
        self.assertLess(np.abs(Sigma_N[:, 1, 0]).max(), 1e-8 * scale)
        for a, b in zip(qs_steps, steps):
            # 2 n_up against n_up + 1 - N_hh: equal up to the spectral weight outside the mesh
            self.assertAlmostEqual(a.filling, b.filling, delta=1e-4)
            self.assertAlmostEqual(a.expv["n_d"], b.expv["n_d"], delta=1e-8)
            self.assertLess(b.Gamma_symmetry_deviation, 1e-8)
        self.assertGreater(abs(steps[-1].filling - 1), 0.05)

    def test_u1_against_qs(self):
        U, mu = 2.0, 0.7
        kw = dict(T=0.5, Lambda=8.0, Nz=1, Tmin=0.5, keep=100000, keepenergy=1000.0)
        qs_steps, steps = [], []
        _, qs, _ = loop_of("u1", "QS", U, mu, qs_steps, 2, U / 2 - 1e-4j, **kw)
        _, u1, _ = loop_of("u1", "U1", U, mu, steps, 2, U / 2 - 1e-4j, **kw)
        G, N = qs.G_loc()['imp'].data[:, 0, 0], u1.G_loc()['ud'].data
        scale = np.abs(G).max()
        for i in range(2):
            np.testing.assert_allclose(N[:, i, i], G, atol=1e-8 * scale)
        self.assertLess(np.abs(N[:, 0, 1]).max(), 1e-8 * scale)
        for a, b in zip(qs_steps, steps):
            self.assertAlmostEqual(a.filling, b.filling, delta=1e-8)
            self.assertAlmostEqual(a.expv["n_d"], b.expv["n_d"], delta=1e-10)

    def test_attractive_pairing(self):
        U = -2.0
        mu = U / 2  # half filling
        kw = dict(T=0.01, Lambda=4.0, Nz=1, Tmin=1e-2, keep=200, keepenergy=8.0)

        def seed(S):
            Sigma0 = S.Delta_w.copy()
            Sigma0.zero()
            d = Sigma0['nambu'].data
            d[:, 0, 0] = U / 2 - 1e-4j
            d[:, 1, 1] = -U / 2 - 1e-4j
            d[:, 0, 1] = d[:, 1, 0] = 0.3
            return Sigma0

        steps = []
        S, loop, _ = loop_of("pairing", "SPSU2", U, mu, steps, 3, seed, **kw)
        pairing = [s.expv["SigmaHartree_d_dc"] for s in steps]
        # the pairing stays: the anomalous Hartree term keeps its size and sign
        self.assertGreater(min(abs(p) for p in pairing), 0.1)
        self.assertTrue(all(np.sign(p) == np.sign(pairing[0]) for p in pairing))
        self.assertGreater(np.abs(loop.G_loc()['nambu'].data[:, 0, 1]).max(), 0.05)
        # Σ_H[0,1] = U <d_dn d_up> = U N[0,1], the occupancy of G of the last solve (5e-5 measured)
        N = S.occupancy().matrix[0]
        self.assertAlmostEqual(pairing[-1], U * N[0, 1].real, delta=1e-3 * abs(pairing[-1]))
        self.assertLess(abs(N[0, 1].imag), 1e-5)
        self.assertAlmostEqual(steps[-1].expv["SigmaHartree_d"], U * (1 - N[1, 1].real), delta=1e-3 * abs(U))
        # half filling
        self.assertAlmostEqual(steps[-1].filling, 1.0, delta=2e-3)
        self.assertLess(steps[-1].Gamma_symmetry_deviation, 1e-8)

    def test_pairing_away_from_half_filling(self):
        # the chain is the same for both spins to the accuracy NRG Ljubljana asks for, whatever the mesh and Lambda
        U = -2.0

        def seed(S):
            Sigma0 = S.Delta_w.copy()
            Sigma0['nambu'].data[...] = np.array([[U / 2 - 1e-4j, 0.3], [0.3, -U / 2 - 1e-4j]])
            return Sigma0

        for mu, Lambda in ((-0.8, 4.0), (-0.95, 4.0), (-0.6, 2.0)):
            steps = []
            S, _, _ = loop_of("doped", "SPSU2", U, mu, steps, 1, seed, T=0.01, Lambda=Lambda, Nz=1, Tmin=1e-2, keep=60, keepenergy=5.0)
            self.assertEqual(S.last_result().nrg_params.density_interpolation, "linear")
            self.assertGreater(abs(steps[0].expv["SigmaHartree_d_dc"]), 0.05)


if __name__ == '__main__':
    unittest.main()
