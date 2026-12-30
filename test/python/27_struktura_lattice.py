#!/usr/bin/env python3

# The struktura lattice against the built-in lattices, closed forms and a k-sum, at fixed Σ and μ (no NRG run).
# Skipped (exit code 77) without struktura.

import sys
import unittest

import numpy as np

from triqs.gfs import Gf, BlockGf
from nrgljubljana_interface import MeshReFreqLog
from nrgljubljana_interface.dmft import BetheLattice, StrukturaLattice

try:
    import struktura as st
except ImportError:
    print("struktura is not available: skipped")
    sys.exit(77)

T = 0.01
MU = 0.4
TOL = 1e-9


def matrix_sigma(w):
    """A causal matrix Σ: a pole in the diagonal, a Hermitian off-diagonal part and a positive definite damping"""
    s = 0.05 - 0.02j + 0.09 / (w - 0.3 + 0.2j)
    return (s[:, None, None] * np.eye(2) + np.array([[0.0, 0.04], [0.04, 0.1]])
            - 1j * np.array([[0.05, 0.01], [0.01, 0.03]]))


def nambu_sigma(w, pairing):
    """A causal Σ of a Nambu block (d_up, d_dn^dag) without a relation between the particle and the hole"""
    s = np.zeros((len(w), 2, 2), dtype=complex)
    s[:, 0, 0] = 0.3 + 0.09 / (w - 0.3 + 0.2j) - 0.15j
    s[:, 1, 1] = -0.2 + 0.04 / (w + 0.5 + 0.3j) - 0.12j
    s[:, 0, 1] = pairing
    s[:, 1, 0] = np.conj(pairing)
    return s


class test_struktura_lattice(unittest.TestCase):

    def setUp(self):
        self.mesh = MeshReFreqLog(eps=1e-3, w_max=4.0, ratio=1.05)
        self.w = np.asarray(self.mesh.values())

    def block_gf(self, data, name='imp'):
        g = Gf(mesh=self.mesh, target_shape=list(data.shape[1:]))
        g.data[...] = data
        return BlockGf(name_list=[name], block_list=[g], make_copies=False)

    def two_orbitals(self, eps=(0.2, -0.3)):
        E = np.array([[eps[0], 0.15], [0.15, eps[1]]])
        Tn = np.array([[-0.25, 0.05], [0.05, -0.15]])
        hops = [st.hopping([0], a, b, E[a, b]) for a in range(2) for b in range(2)]
        hops += [st.hopping([1], a, b, Tn[a, b]) for a in range(2) for b in range(2)]
        hops += [st.hopping([-1], b, a, Tn[a, b]) for a in range(2) for b in range(2)]
        model = st.models.from_hoppings(np.array([[1.0]]), [st.orbital("a", [0.0]), st.orbital("b", [0.0])], hops,
                                        impurity_blocks=[[0, 1]])
        return model, E, Tn

    def test_bethe(self):
        Sigma = self.block_gf((0.1 * self.w - 0.2j)[:, None, None])
        lattice = StrukturaLattice(st.models.bethe(half_bandwidth=1.0), Sigma, T=T, name="bethe D=1")
        G, Delta = lattice.self_consistency(Sigma, MU)
        G_ref, Delta_ref = BetheLattice(1.0).self_consistency(Sigma, MU)
        np.testing.assert_allclose(G['imp'].data, G_ref['imp'].data, atol=TOL)
        np.testing.assert_allclose(Delta['imp'].data, Delta_ref['imp'].data, atol=TOL)
        np.testing.assert_allclose(lattice.local_gf(Sigma, MU)['imp'].data, G_ref['imp'].data, atol=TOL)
        np.testing.assert_allclose(lattice.onsite_energy([('imp', 1)])[0], np.zeros((1, 1)), atol=0)
        self.assertIn("struktura", lattice.description())
        self.assertIn("bethe D=1", lattice.description())

    def test_chain_onsite(self):
        # H(k) = eps0 - 2t cos k: G0 = 1/sqrt((ζ - eps0)² - 4t²), Δ = ζ - 1/G0 -> eps0 at high frequency
        eps0, t = 0.3, 0.25
        Sigma = self.block_gf((0.05 - 0.02j + 0.09 / (self.w - 0.3 + 0.2j))[:, None, None])
        lattice = StrukturaLattice(st.models.chain(t=t, onsite=eps0), Sigma, T=T)
        G, Delta = lattice.self_consistency(Sigma, MU)
        zeta = self.w + MU - Sigma['imp'].data[:, 0, 0]
        g0 = 1 / (np.sqrt(zeta - eps0 - 2 * t) * np.sqrt(zeta - eps0 + 2 * t))
        np.testing.assert_allclose(G['imp'].data[:, 0, 0], g0, atol=TOL)
        np.testing.assert_allclose(Delta['imp'].data[:, 0, 0], zeta - 1 / g0, atol=TOL)
        np.testing.assert_allclose(lattice.onsite_energy([('imp', 1)])[0], [[eps0]], atol=0)

    def test_two_orbitals(self):
        model, E, Tn = self.two_orbitals()
        Sigma = self.block_gf(matrix_sigma(self.w))
        lattice = StrukturaLattice(model, Sigma, T=T)

        # the reference: a k-sum of H(k) = E + 2 cos(k) Tn
        nk = 2048
        k = 2 * np.pi * np.arange(nk) / nk
        Hk = E[None] + 2 * np.cos(k)[:, None, None] * Tn[None]
        zeta = (self.w + MU)[:, None, None] * np.eye(2) - Sigma['imp'].data
        R = np.linalg.inv(zeta[:, None] - Hk[None])
        G0 = R.mean(axis=1)
        G1 = np.einsum("kij,wkjl->wil", Hk, R) / nk
        Delta_ref = G1 @ np.linalg.inv(G0)

        G, Delta = lattice.self_consistency(Sigma, MU)
        np.testing.assert_allclose(G['imp'].data, G0, atol=TOL)
        np.testing.assert_allclose(Delta['imp'].data, Delta_ref, atol=TOL)
        np.testing.assert_allclose(lattice.local_gf(Sigma, MU)['imp'].data, G0, atol=TOL)
        np.testing.assert_allclose(lattice.onsite_energy([('imp', 2)])[0], E, atol=0)

        # the orbitals of a block in another order
        P = np.array([[0, 1], [1, 0]])
        swapped = self.block_gf(P @ Sigma['imp'].data @ P)
        lattice_sw = StrukturaLattice(model, swapped, T=T, blocks={'imp': [1, 0]})
        G_sw, _ = lattice_sw.self_consistency(swapped, MU)
        np.testing.assert_allclose(G_sw['imp'].data, P @ G0 @ P, atol=TOL)
        np.testing.assert_allclose(lattice_sw.onsite_energy([('imp', 2)])[0], P @ E @ P, atol=0)

    def test_low_damping(self):
        # a Fermi-liquid Σ, Im Σ → −5e-4 at ω = 0, on a mesh as dense as in a DMFT loop
        self.mesh = MeshReFreqLog(eps=1e-7, w_max=40.0, ratio=1.02)
        self.w = np.asarray(self.mesh.values())
        model, E, Tn = self.two_orbitals()
        s = 0.85 - 0.3 * self.w - 0.5j * (self.w**2 + (np.pi * T)**2) / (1 + self.w**2)
        Sigma = self.block_gf(s[:, None, None] * np.eye(2) + np.array([[0.0, 0.04], [0.04, 0.1]]))
        G, Delta = StrukturaLattice(model, Sigma, T=T).self_consistency(Sigma, MU)

        # the k-sum on a part of the mesh, with the ends
        nk = 2**17
        k = 2 * np.pi * np.arange(nk) / nk
        Hk = E[None] + 2 * np.cos(k)[:, None, None] * Tn[None]
        for i in [*range(0, len(self.w), 60), len(self.w) - 1]:
            z = (self.w[i] + MU) * np.eye(2) - Sigma['imp'].data[i]
            R = np.linalg.inv(z - Hk)
            G0 = R.mean(axis=0)
            G1 = (Hk @ R).mean(axis=0)
            np.testing.assert_allclose(G['imp'].data[i], G0, rtol=0, atol=TOL)
            np.testing.assert_allclose(Delta['imp'].data[i], G1 @ np.linalg.inv(G0), rtol=0, atol=TOL)

    def test_nambu_bethe(self):
        # with and without pairing, damped and close to the real axis, the hole second and first
        bethe = st.models.bethe(half_bandwidth=1.0)
        static = np.array([[0.2 - 1e-4j, 0.3], [0.3, -0.2 - 1e-4j]]) * np.ones((len(self.w), 1, 1))
        for data in (nambu_sigma(self.w, 0.0), nambu_sigma(self.w, 0.2 + 0.1j), static):
            for hole, order in ((1, [0, 1]), (0, [1, 0])):
                Sigma = self.block_gf(data[:, order][:, :, order], 'nambu')
                holes = {'nambu': [hole]}
                lattice = StrukturaLattice(bethe, Sigma, T=T, holes=holes)
                G, Delta = lattice.self_consistency(Sigma, MU, holes=holes)
                G_ref, Delta_ref = BetheLattice(1.0).self_consistency(Sigma, MU, holes=holes)
                np.testing.assert_allclose(G['nambu'].data, G_ref['nambu'].data, rtol=0, atol=TOL)
                np.testing.assert_allclose(Delta['nambu'].data, Delta_ref['nambu'].data, rtol=0, atol=TOL)
                np.testing.assert_allclose(lattice.local_gf(Sigma, MU, holes=holes)['nambu'].data, G_ref['nambu'].data, rtol=0, atol=TOL)

    def test_nambu_normal(self):
        # without pairing: the particle is that of the normal lattice, the hole -conj of it at -w
        Sigma = self.block_gf((0.3 + 0.09 / (self.w - 0.3 + 0.2j) - 0.02j)[:, None, None])
        model = st.models.chain(t=0.25, onsite=0.3)
        G, Delta = StrukturaLattice(model, Sigma, T=T).self_consistency(Sigma, MU)
        s = Sigma['imp'].data[:, 0, 0]
        data = np.zeros((len(self.w), 2, 2), dtype=complex)
        data[:, 0, 0], data[:, 1, 1] = s, -np.conj(s[::-1])
        Nambu, holes = self.block_gf(data, 'nambu'), {'nambu': [1]}
        lattice = StrukturaLattice(model, Nambu, T=T, holes=holes)
        for ref, res in zip((G, Delta), lattice.self_consistency(Nambu, MU, holes=holes)):
            ref, res = ref['imp'].data[:, 0, 0], res['nambu'].data
            np.testing.assert_allclose(res[:, 0, 0], ref, rtol=0, atol=TOL)
            np.testing.assert_allclose(res[:, 1, 1], -np.conj(ref[::-1]), rtol=0, atol=TOL)
            np.testing.assert_array_equal(res[:, 0, 1], 0)
            np.testing.assert_array_equal(res[:, 1, 0], 0)
        np.testing.assert_allclose(lattice.onsite_energy([('nambu', 2)], holes=holes)[0], np.diag([0.3, -0.3]), atol=0)

    def test_nambu_k_sum(self):
        # a square lattice with t', a shifted band and a complex pairing against the k-sum of the 2x2 matrix
        eps0, t, tp = 0.1, 0.25, -0.07
        hops = [st.hopping([0, 0], 0, 0, eps0)]
        hops += [st.hopping(R, 0, 0, -t) for R in ([1, 0], [-1, 0], [0, 1], [0, -1])]
        hops += [st.hopping(R, 0, 0, -tp) for R in ([1, 1], [-1, -1], [1, -1], [-1, 1])]
        model = st.models.from_hoppings(np.eye(2), [st.orbital("a", [0.0, 0.0])], hops, impurity_blocks=[[0]])
        k = 2 * np.pi * np.arange(400) / 400
        cx, cy = np.cos(k)[:, None], np.cos(k)[None, :]
        eps = (eps0 - 2 * t * (cx + cy) - 4 * tp * cx * cy).ravel()

        Sigma, holes = self.block_gf(nambu_sigma(self.w, 0.2 + 0.1j), 'nambu'), {'nambu': [1]}
        lattice = StrukturaLattice(model, Sigma, T=T, holes=holes)
        G, Delta = lattice.self_consistency(Sigma, MU, holes=holes)
        tau = np.diag([1.0, -1.0])
        for i in range(0, len(self.w), 10):
            zeta = self.w[i] * np.eye(2) + MU * tau - Sigma['nambu'].data[i]
            R = np.linalg.inv(zeta - eps[:, None, None] * tau)
            G0, G1 = R.mean(axis=0), (eps[:, None, None] * (tau @ R)).mean(axis=0)
            np.testing.assert_allclose(G['nambu'].data[i], G0, rtol=0, atol=TOL)
            np.testing.assert_allclose(Delta['nambu'].data[i], G1 @ np.linalg.inv(G0), rtol=0, atol=TOL)
        np.testing.assert_allclose(lattice.onsite_energy([('nambu', 2)], holes=holes)[0], eps0 * tau, atol=0)

    def test_nambu_refused(self):
        Sigma, holes = self.block_gf(nambu_sigma(self.w, 0.2), 'nambu'), {'nambu': [1]}
        chain = st.models.chain(t=0.25)
        current = st.models.from_hoppings(np.eye(1), [st.orbital("a", [0.0])],
                                          [st.hopping([1], 0, 0, 0.2j), st.hopping([-1], 0, 0, -0.2j)], impurity_blocks=[[0]])
        for model, h, message in ((self.two_orbitals()[0], holes, "one orbital"), (st.bdg_model(chain), holes, "BdG model"),
                                  (current, holes, "complex hoppings"), (chain, {'nambu': [0, 1]}, "one hole component"),
                                  (chain, {'imp': [1]}, "not in Sigma")):
            with self.assertRaisesRegex(ValueError, message):
                StrukturaLattice(model, Sigma, T=T, holes=h)
        # a call without the holes the lattice is made for
        with self.assertRaisesRegex(Exception, "the lattice is made for"):
            StrukturaLattice(chain, Sigma, T=T, holes=holes).local_gf(Sigma, MU)

    def test_description(self):
        # the same lattice gives the same description, another lattice another one
        Sigma = self.block_gf(matrix_sigma(self.w))
        first = StrukturaLattice(self.two_orbitals()[0], Sigma, T=T).description()
        self.assertEqual(StrukturaLattice(self.two_orbitals()[0], Sigma, T=T).description(), first)
        self.assertNotEqual(StrukturaLattice(self.two_orbitals(eps=(0.2, -0.31))[0], Sigma, T=T).description(), first)

    def test_refused(self):
        Sigma = self.block_gf((0.1 * self.w - 0.2j)[:, None, None])
        bethe = st.models.bethe(half_bandwidth=1.0)
        with self.assertRaisesRegex(ValueError, "sets mu itself"):
            StrukturaLattice(bethe, Sigma, T=T, mu=0.1)
        with self.assertRaises(TypeError):  # not a control of struktura.gloc
            StrukturaLattice(bethe, Sigma, T=T, preset="loop")
        # an accuracy that is not reached: an error
        starved = StrukturaLattice(self.two_orbitals()[0], self.block_gf(matrix_sigma(self.w)), T=T, max_evaluations=3000)
        low = self.block_gf(np.full(len(self.w), -1e-4j)[:, None, None] * np.eye(2))
        with self.assertRaisesRegex(Exception, "did not reach the accuracy"):
            starved.local_gf(low, MU)
        # a Nambu block: the lattice is made without holes
        nambu = BlockGf(name_list=['nambu'], block_list=[Gf(mesh=self.mesh, target_shape=[2, 2])])
        nambu['nambu'].data[:, 0, 0] = Sigma['imp'].data[:, 0, 0]
        nambu['nambu'].data[:, 1, 1] = -np.conj(Sigma['imp'].data[::-1, 0, 0])
        lattice = StrukturaLattice(self.two_orbitals()[0], self.block_gf(matrix_sigma(self.w)), T=T)
        with self.assertRaisesRegex(Exception, "the lattice is made for"):
            lattice.local_gf(nambu, MU, holes={'nambu': [1]})


if __name__ == '__main__':
    unittest.main()
