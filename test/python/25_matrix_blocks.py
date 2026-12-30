#!/usr/bin/env python3

# The solves of the matrix blocks against a stored reference: the SIAM in U1 (a spin-mixing bath, a tilted field in
# h_loc), in SPSU2 (pairing in h_loc) and in SPU1 (a field and pairing), and 2orb-UJ in SPSU2 (two orbitals, a
# complex hopping, an orbital-mixing bath and pairing: the 4x4 Nambu block, a shorter solve). Truncated solves
# with broadening.

import unittest

import numpy as np

from nrgljubljana_interface import Solver, SemiCircular

from h5 import HDFArchive
from ref_compare import compare_to_reference

SOLVE = dict(T=1e-3, Lambda=4.0, Nz=2, Tmin=1e-4, keep=200, keepenergy=6.0)
RESULTS = ("G_w", "F_l_w", "F_r_w", "I_w", "Sigma_w", "chi_NN_w", "chi_SS_w")


def nambu(eps_up, eps_dn, D):
    """[[ε↑, D], [D†, -ε↓ᵀ]]"""
    return np.block([[eps_up, D], [np.conj(D).T, -eps_dn.T]])


CASES = {
    "SIAM_U1": ("SIAM", "U1", "ud", np.array([[0.1, 0.02 + 0.01j], [0.02 - 0.01j, 0.08]]),
                {"U1": 0.5, "eps1": -0.2, "B1": 0.0}, np.array([[0.01, 0.015], [0.015, -0.01]], complex)),
    "SIAM_SPSU2": ("SIAM", "SPSU2", "nambu", 0.1 * np.eye(2),
                   {"U1": 0.5, "eps1": -0.2}, np.array([[0.0, 0.04], [0.04, 0.0]], complex)),
    "SIAM_SPU1": ("SIAM", "SPU1", "nambu", 0.1 * np.eye(2),
                  {"U1": 0.5, "eps1": -0.2, "B1": 0.02}, np.array([[0.0, 0.04], [0.04, 0.0]], complex)),
    "2orb-UJ_SPSU2": ("2orb-UJ", "SPSU2", "nambu", np.kron(np.eye(2), np.array([[0.1, 0.02], [0.02, 0.08]])),
                      {"U1": 0.5, "U2": 0.5, "U12": 0.3, "J12": 0.1, "eps1": -0.3, "eps2": -0.25},
                      nambu(np.array([[-0.02, 0.03 + 0.01j], [0.03 - 0.01j, 0.01]]),
                            np.array([[-0.02, 0.03 + 0.01j], [0.03 - 0.01j, 0.01]]),
                            np.array([[0.04, 0.02], [0.02, 0.03]], complex)),
                      dict(Nz=1, T=1e-2, Tmin=1e-2, keep=100)),
}


def solve(model, symtype, block, gamma, parameters, h_loc, solve_params={}):
    S = Solver(model=model, symtype=symtype, mesh_max=1.0, mesh_min=1e-3, mesh_ratio=1.1)
    S.set_nrg_params(bins=50, density_interpolation="steffen")  # as in the reference, for every symmetry type
    S.Delta_w[block] << SemiCircular(1.0) * gamma
    S.solve(model_parameters=parameters, h_loc={block: h_loc}, **dict(SOLVE, **solve_params))
    return S


class test_matrix_blocks(unittest.TestCase):

    def test_matrix_blocks(self):
        with HDFArchive("25_matrix_blocks.out.h5", 'w') as arch:
            for case, args in CASES.items():
                S = solve(*args)
                results = {name: getattr(S, name) for name in RESULTS if getattr(S, name, None) is not None}
                arch[case] = dict(results, expv=dict(S.expv))
        compare_to_reference("25_matrix_blocks.out.h5", "25_matrix_blocks.ref.h5")


if __name__ == '__main__':
    unittest.main()
