#!/usr/bin/env python3

# The shipped SIAM in U1 and SPSU2 against the template routes of NRG Ljubljana (test/mixchain+nrgrun: mixchain_u1,
# mixchain_u1_rotated, mixchain_spsu2), on their own chains. The reference holds each chain, G of each spectrum at
# complex z from the raw FDM bins, and the FDM expectation values; the chain replaces the one of discretize, so the
# two routes solve the same Hamiltonian and agree to rounding.
#
# The template routes take Gamma as a density and V as the coupling; the model route takes Gamma = pi rho |v|^2 and
# the coupling V/sqrt(pi) (as mixchain_u1_chain_file there), so V enters larger by sqrt(pi). The field of the U1
# cases, Bz1 spinz + Bx1 spinx, is h_loc of ud. In SPSU2 the spin-averaged Hartree terms of the template (SigmaHdAvg)
# are the diagonal ones, its SigmaHd12 = U <pair_d> the anomalous one; its other operators are not spin singlets.

import unittest

import numpy as np
from h5 import HDFArchive

from nrgljubljana_interface import Solver, SemiCircular
from ref_compare import reference_tolerance

REF = "24_perl_routes.ref.h5"
TOL = reference_tolerance(REF)["precision"]
U, EPS = 0.1, -0.05


def field(Bz, Bx):
    return np.array([[EPS + Bz / 2, Bx / 2], [Bx / 2, EPS - Bz / 2]], complex)


CASES = {
    "mixchain_u1": ("U1", "ud", {"B1": 0.0}, field(0.02, 0.0), 1e-4,
                    {"n_d": "n_d", "n_d^2": "n_d^2", "n_d_u": "n_d_u", "n_d_d": "n_d_d", "SZd": "SZd", "hop0": "hop0",
                     "SigmaHartree_d_u": "SigmaHartree-uu", "SigmaHartree_d_d": "SigmaHartree-dd",
                     "SigmaHartree_d_u_d_d": "SigmaHartree-ud"}),
    "mixchain_u1_rotated": ("U1", "ud", {"B1": 0.0}, field(0.01, 0.017320508075688773), 1e-4,
                            {"n_d": "n_d", "n_d^2": "n_d^2", "n_d_u": "n_d_u", "n_d_d": "n_d_d", "SZd": "SZd",
                             "hop0": "hop0", "SigmaHartree_d_u": "SigmaHartree-uu",
                             "SigmaHartree_d_d": "SigmaHartree-dd", "SigmaHartree_d_u_d_d": "SigmaHartree-ud"}),
    "mixchain_spsu2": ("SPSU2", "nambu", {}, np.diag([EPS, -EPS]).astype(complex), 1e-5,
                       {"n_d": "n_d", "n_d^2": "n_d^2", "SigmaHartree_d": "SigmaHdAvg11",
                        "SigmaHartree_dc": "SigmaHdAvg22", "SigmaHartree_d_dc": "SigmaHd12"}),
}


def at(bins, z):
    w = np.array(bins.weight) + (1j * np.array(bins.weight_imag) if bins.is_complex else 0)
    return np.array([np.sum(w / (x - np.array(bins.frequency))) for x in z])


def solve(case, ref):
    symtype, block, parameters, h_loc, T, _ = CASES[case]
    S = Solver(model="SIAM", symtype=symtype, mesh_min=1e-3, mesh_max=1.0, mesh_ratio=1.05)
    S.Delta_w[block] << 0.1 * SemiCircular(1.0) * np.eye(2)
    S.set_nrg_params(fdm=True, fdmexpv=True)
    nmax = len(ref["E"]) - 1
    sp = dict(T=T, Lambda=2.0, Nz=1, Tmin=T, keep=1000, keepenergy=8.0, model_parameters=dict(U1=U, eps1=0.0, **parameters),
              h_loc={block: h_loc})
    sp["Tmin"] = T * 2 ** ((S.discretize(**sp)[0].chain.nmax - nmax) / 2)  # the chain of the reference: sites 0..nmax
    tc = S.discretize(**sp)[0]
    c = tc.chain
    assert c.nmax == nmax, (c.nmax, nmax)
    c.V, c.E, c.T = ref["V"] * np.sqrt(np.pi), list(ref["E"]), list(ref["T"])
    tc.chain = c
    return S.solve_chain(tc, **sp)


class test_perl_routes(unittest.TestCase):

    def check(self, case):
        with HDFArchive(REF, 'r') as ar:
            z, ref = ar["z"], ar[case]
        r = solve(case, ref)
        for name, G in ref["G"].items():
            self.assertLess(np.abs(at(r.spectra[name], z) - G).max(), TOL, msg=name)
        for mine, theirs in CASES[case][5].items():
            self.assertAlmostEqual(r.customfdm[mine], ref["customfdm"][theirs], delta=TOL, msg=mine)
        return r, ref

    def test_u1(self):
        r, _ = self.check("mixchain_u1")
        self.assertGreater(abs(r.customfdm["SZd"]), 1e-3)  # the field acts

    def test_u1_rotated(self):
        r, _ = self.check("mixchain_u1_rotated")
        self.assertGreater(abs(r.customfdm["SigmaHartree_d_u_d_d"]), 1e-4)  # the spins mix

    def test_spsu2(self):
        r, ref = self.check("mixchain_spsu2")
        self.assertGreater(abs(r.customfdm["SigmaHartree_d_dc"]), 1e-3)  # the pairing acts
        self.assertAlmostEqual(r.customfdm["SigmaHartree_d_dc"], U * ref["customfdm"]["pair_d"], delta=TOL)


if __name__ == '__main__':
    unittest.main()
