#!/usr/bin/env python3

import unittest

from nrgljubljana_interface import Solver, SemiCircular

from h5 import HDFArchive
from ref_compare import compare_to_reference


class test_SIAM(unittest.TestCase):

    def test_siam_iso_solver(self):
        # Construct Parameters
        cp = {}
        cp["model"] = "SIAM"
        cp["symtype"] = "ISO"
        cp["mesh_max"] = 1.0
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
        sp["keep"] = 50
        sp["keepenergy"] = 6.0

        # Model Parameters: particle-hole symmetric by construction, no level
        mp = {}
        mp["U1"] = 0.5
        sp["model_parameters"] = mp

        # Low-level NRG Parameters
        np = {}
        np["bins"] = 50
        S.set_nrg_params(**np)

        # Initialize hybridization function
        S.Delta_w['imp'] << 0.1 * SemiCircular(1.0)

        # Solve the impurity model
        S.solve(**sp)

        # Store the Result; chi_SS is left out, the template's spin operator is empty
        with HDFArchive("17_SIAM_ISO.out.h5", 'w') as arch:
            arch["A_w"] = S.A_w
            arch["G_w"] = S.G_w
            arch["F_l_w"] = S.F_l_w
            arch["F_r_w"] = S.F_r_w
            arch["I_w"] = S.I_w
            arch["Sigma_w"] = S.Sigma_w
            arch["chi_NN_w"] = S.chi_NN_w

        # Compare against reference result
        compare_to_reference("17_SIAM_ISO.out.h5", "17_SIAM_ISO.ref.h5")

if __name__ == '__main__':
    unittest.main()
