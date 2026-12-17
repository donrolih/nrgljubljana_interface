#!/usr/bin/env python3

# The Hermiticity of the spectral matrices of G and I, which FDM breaks at each frequency in a truncated solve with
# off-diagonal elements (an artifact of its energy assignment; with every state kept it vanishes): the result records
# the departure, and symmetrize_spectra takes the Hermitian part. In a real run that makes G(0,1) and G(1,0) the same
# function, which without it they are not.

import unittest

import numpy as np

from nrgljubljana_interface import Solver, SemiCircular

TWO_ORBITALS = dict(U1=0.5, U2=0.4, U12=0.2, J12=0.05, eps1=-0.2, eps2=-0.15)
TRUNCATED = dict(T=1e-2, Lambda=4.0, Nz=1, Tmin=1e-2, keep=200, keepenergy=8.0)
EVERY_STATE = dict(T=0.5, Lambda=8.0, Nz=1, Tmin=0.5, keep=100000, keepenergy=1000.0)


def two_orbitals(**kw):
    S = Solver(model="2orb-UJ", symtype="QS", mesh_max=2.0, mesh_min=1e-4, mesh_ratio=1.05)
    S.Delta_w['imp'] << SemiCircular(1.0) * np.array([[0.1, 0.03], [0.03, 0.08]])
    S.solve(model_parameters=TWO_ORBITALS, h_loc={"imp": np.array([[0.0, 0.04], [0.04, 0.02]])}, **kw)
    return S


class test_spectral_hermiticity(unittest.TestCase):

    def test_one_element(self):
        S = Solver(model="SIAM", symtype="QS", mesh_max=2.0, mesh_min=1e-4, mesh_ratio=1.05)
        S.Delta_w['imp'] << 0.1 * SemiCircular(1.0)
        S.solve(model_parameters={"U1": 0.5, "eps1": -0.2}, **TRUNCATED)
        self.assertEqual(S.last_result().spectral_hermiticity_deviation, 0.0)

    def test_mixing(self):
        S = two_orbitals(**TRUNCATED)
        deviation = S.last_result().spectral_hermiticity_deviation
        G = S.G_w['imp'].data
        self.assertGreater(deviation, S.last_result().solve_params.spectral_hermiticity_tolerance)
        self.assertGreater(np.abs(G[:, 0, 1] - G[:, 1, 0]).max(), 1e-4 * np.abs(G).max())

        H = two_orbitals(symmetrize_spectra=True, **TRUNCATED)
        self.assertEqual(H.last_result().spectral_hermiticity_deviation, deviation)  # the departure before it
        G = H.G_w['imp'].data
        self.assertLess(np.abs(G[:, 0, 1] - G[:, 1, 0]).max(), 1e-12 * np.abs(G).max())
        self.assertTrue(H.last_result().options.symmetrize_spectra)

    def test_every_state_kept(self):
        S = two_orbitals(**EVERY_STATE)
        self.assertLess(S.last_result().spectral_hermiticity_deviation, 1e-10)


if __name__ == '__main__':
    unittest.main()
