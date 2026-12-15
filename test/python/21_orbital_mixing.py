#!/usr/bin/env python3

# Orbital mixing in QS against the same bath rotated to diagonal: two orbitals with an interaction that a rotation
# of the orbitals leaves unchanged, Hint = U/2 (N^2 - 4N) - J S_tot^2, and a bath Γ_d of two different semicircles with
# diagonal levels h_d. Solved once as given and once rotated by a complex unitary R (Δ = R Δ_d R†, h_loc = R h_d R†):
# the two chains describe the same Hamiltonian up to the rotation, so NRG keeps the same states, and G, F_l, F_r, I
# and Σ (from the bins at complex frequencies), Σ_H and the occupations of the rotated solve are those of the diagonal
# one rotated. Re G on the mesh is not compared: the Kramers-Kronig transform is not linear in its data.

import os
import shutil
import unittest

import numpy as np

from nrgljubljana_interface import Solver, SemiCircular

MODEL = """def2ch[2];
impuritybasis = {d[1], d[2]};
Ntot = number[d[1]] + number[d[2]];
Stot2 = Sum[spinspin[d[i], d[j]], {i, 1, 2}, {j, 1, 2}];
Hint = Uint/2 (nc[Ntot, Ntot] - 4 Ntot) - Jh Stot2;
"""

KW = dict(T=0.02, Lambda=4.0, Nz=1, Tmin=1e-2, keep=300, keepenergy=8.0, bandrescale=1.0,
          model_parameters={"Uint": 0.8, "Jh": 0.2})
Z = [0.02 + 0.05j, 0.15 + 0.2j, -0.3 + 0.1j]


def rotation():
    a = np.array([[0.3 + 0.8j, -0.5 + 0.1j], [0.2 - 0.4j, 0.9 + 0.3j]])
    R, _ = np.linalg.qr(a)
    return R


def at(S, result, name, z):
    """The block of a correlator at z from the bins of the twist, each element its sign times its function"""
    n = S.gf_struct[0][1]
    m = np.zeros((n, n), complex)
    spectra = result.twists[0].spectra
    for e in result.correlator_table.correlators[name]:
        b = spectra[e.nrg_name]
        w = np.asarray(b.weight) + (1j * np.asarray(b.weight_imag) if b.is_complex else 0)
        m[e.element.i, e.element.j] = e.sign * np.sum(w / (z - np.asarray(b.frequency)))
    return m


def hartree(S):
    e, n = S.expv, S.gf_struct[0][1]
    M = np.zeros((n, n), complex)
    for i in range(n):
        M[i, i] = e["SigmaHartree_d%d" % (i + 1)]
        for j in range(i + 1, n):
            v = e["SigmaHartree_d%d_d%d" % (i + 1, j + 1)] + 1j * e.get("SigmaHartree_d%d_d%d_im" % (i + 1, j + 1), 0.0)
            M[i, j], M[j, i] = v, np.conj(v)
    return M


class test_orbital_mixing(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.model_dir = os.path.abspath("orbital_mixing_model")
        shutil.rmtree(cls.model_dir, ignore_errors=True)
        os.makedirs(cls.model_dir)
        with open(os.path.join(cls.model_dir, "model.m"), "w") as f:
            f.write(MODEL)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.model_dir, ignore_errors=True)

    def solve(self, R):
        S = Solver(model=self.model_dir, symtype="QS", mesh_min=1e-4, mesh_max=2.0, mesh_ratio=1.05)
        D = S.Delta_w['imp']
        D.zero()
        for i, (g, w) in enumerate([(0.2, 1.0), (0.15, 0.8)]):
            D[i, i] << g * w**2 / 4 * SemiCircular(w)
        D.data[:] = np.einsum("ij,wjk,lk->wil", R, D.data, R.conj())
        S.solve(h_loc={"imp": R @ np.diag([-0.6, -0.45]) @ R.conj().T}, **KW)
        return S, S.last_result()

    def test_rotated_bath(self):
        R = rotation()
        Sd, rd = self.solve(np.eye(2))
        Sr, rr = self.solve(R)
        rot = lambda m: R @ m @ R.conj().T
        for z in Z:
            G = {}
            for name in ["G", "F_l", "F_r", "I"]:
                d, r = at(Sd, rd, name, z), at(Sr, rr, name, z)
                np.testing.assert_allclose(r, rot(d), atol=1e-8 * max(1.0, np.abs(d).max()), err_msg="%s at %s" % (name, z))
                G[name] = (d, r)
            # Σ = Σ_H + I - F_l G^-1 F_r
            Sigma = [hartree(S) + G["I"][k] - G["F_l"][k] @ np.linalg.inv(G["G"][k]) @ G["F_r"][k] for k, S in enumerate([Sd, Sr])]
            np.testing.assert_allclose(Sigma[1], rot(Sigma[0]), atol=1e-8, err_msg="Sigma at %s" % z)
        np.testing.assert_allclose(hartree(Sr), rot(hartree(Sd)), atol=1e-8)
        n_d = np.diag([Sd.expv["n_d1"], Sd.expv["n_d2"]]) / 2
        np.testing.assert_allclose([Sr.expv["n_d1"], Sr.expv["n_d2"]], 2 * np.real(np.diag(rot(n_d))), atol=1e-8)
        # The rotated solve mixes the orbitals: complex off-diagonal elements of G and Σ_H
        self.assertGreater(abs(hartree(Sr)[0, 1].imag), 1e-3)
        self.assertGreater(abs(at(Sr, rr, "G", Z[1])[0, 1].imag), 1e-3)


if __name__ == '__main__':
    unittest.main()
