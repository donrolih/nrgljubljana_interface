#!/usr/bin/env python3

import unittest

from nrgljubljana_interface import Solver, Flat

from h5 import HDFArchive
from ref_compare import compare_to_reference


class test_Holstein(unittest.TestCase):

    def test_holstein_qs_solver(self):
        # Construct Parameters
        cp = {}
        cp["model"] = "Holstein"
        cp["symtype"] = "QS"
        cp["mesh_max"] = 2.0
        cp["mesh_min"] = 1e-3
        cp["mesh_ratio"] = 1.1

        # Set up the Solver
        S = Solver(**cp)

        # Solve Parameters
        sp = {}
        sp["T"] = 1e-3
        sp["Lambda"] = 4.0
        sp["Nz"] = 2
        sp["Tmin"] = 1e-4
        sp["keep"] = 100
        sp["keepenergy"] = 6.0
        sp["bandrescale"] = 1.0

        # Model Parameters, as doc/guide/holstein.py: particle-hole symmetric, U = 0
        mp = {}
        mp["U1"] = 0.0
        mp["eps1"] = 0.0
        mp["omega"] = 0.2
        mp["g1"] = 0.2
        mp["n1"] = 1.0
        mp["Nph"] = 10
        sp["model_parameters"] = mp

        # Low-level NRG Parameters
        np = {}
        np["bins"] = 50
        S.set_nrg_params(**np)

        # Initialize hybridization function
        S.Delta_w['imp'] << 0.2**2 * Flat(1.0)

        # Solve the impurity model
        S.solve(**sp)

        # Store the Result
        with HDFArchive("18_Holstein.out.h5", 'w') as arch:
            arch["A_w"] = S.A_w
            arch["G_w"] = S.G_w
            arch["F_l_w"] = S.F_l_w
            arch["F_r_w"] = S.F_r_w
            arch["I_w"] = S.I_w
            arch["Sigma_w"] = S.Sigma_w

        # Compare against reference result
        compare_to_reference("18_Holstein.out.h5", "18_Holstein.ref.h5")

if __name__ == '__main__':
    unittest.main()
