// From Δ to the Wilson chain (solver/chains.hpp, solver_core::discretize): Γ over the modes of the chain, its part with
// the symmetry of the symmetry type, the side-coupled orbitals, and the chains of QS, QSZ, U1 and the Nambu blocks of
// SPSU2 and SPU1. No NRG run; the discretization is NRG Ljubljana's mixchain.

#include <nrgljubljana_interface/solver/calculation.hpp>
#include <nrgljubljana_interface/solver/chains.hpp>
#include <nrgljubljana_interface/solver_core.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <h5/h5.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <string>
#include <tuple>
#include <vector>

using namespace nrgljubljana_interface;
namespace fs = std::filesystem;
using dcomplex = std::complex<double>;

namespace {

  template <typename F> std::string error_of(F &&f) {
    try {
      f();
    } catch (std::exception const &e) { return e.what(); }
    return {};
  }

  bool contains(std::string const &s, std::string const &part) { return s.find(part) != std::string::npos; }

  refreq_log test_mesh() { return {1e-3, 2.0, 1.1}; }

  // Δ with the blocks of G, constant -i Γ inside the band |ω| < band and zero outside: Γ[b] the matrix of block b
  g_w_t flat(models::block_structure_t const &blocks, std::vector<nda::matrix<dcomplex>> const &Gamma, double band = 1.0) {
    g_w_t Delta{test_mesh(), models::gf_struct(blocks)};
    for (long b = 0; b < long(blocks.size()); ++b) {
      auto &d = Delta[b].data();
      d       = 0;
      long k  = 0;
      for (auto w : Delta[b].mesh()) {
        if (std::abs(double(w)) < band)
          for (long i = 0; i < d.extent(1); ++i)
            for (long j = 0; j < d.extent(2); ++j) d(k, i, j) = -1i * Gamma[b](i, j);
        ++k;
      }
    }
    return Delta;
  }

  nda::matrix<dcomplex> m1(dcomplex a) {
    nda::matrix<dcomplex> m(1, 1);
    m(0, 0) = a;
    return m;
  }

  nda::matrix<dcomplex> m2(dcomplex a, dcomplex b, dcomplex c, dcomplex d) {
    nda::matrix<dcomplex> m(2, 2);
    m(0, 0) = a;
    m(0, 1) = b;
    m(1, 0) = c;
    m(1, 1) = d;
    return m;
  }
  // The Nambu matrix of the orbitals of ε, the components d↑ of each orbital and then d↓† of each: [[ε↑, D], [D†, −ε↓ᵀ]]
  nda::matrix<dcomplex> nambu(nda::matrix<dcomplex> const &eps_up, nda::matrix<dcomplex> const &eps_dn, nda::matrix<dcomplex> const &D) {
    auto const n = eps_up.extent(0);
    nda::matrix<dcomplex> h(2 * n, 2 * n);
    for (long i = 0; i < n; ++i)
      for (long j = 0; j < n; ++j) {
        h(i, j)         = eps_up(i, j);
        h(i, n + j)     = D(i, j);
        h(n + i, j)     = std::conj(D(j, i));
        h(n + i, n + j) = -eps_dn(j, i);
      }
    return h;
  }

  // The largest |element| of an array
  template <typename A> double largest_abs(A const &a) {
    double m = 0;
    for (auto const &x : nda::array<dcomplex, 3>(a)) m = std::max(m, std::abs(x));
    return m;
  }

  // Δ(ω) = v² (ω + iη − h)⁻¹ in every block: a bath of one level per component, the one-body matrix h
  g_w_t bath(models::block_structure_t const &blocks, nda::matrix<dcomplex> const &h, double v = 0.3, double eta = 0.05) {
    g_w_t Delta{test_mesh(), models::gf_struct(blocks)};
    auto const n = h.extent(0);
    for (long b = 0; b < long(blocks.size()); ++b) {
      auto &d = Delta[b].data();
      long k  = 0;
      for (auto w : Delta[b].mesh()) {
        nda::matrix<dcomplex> z = -h;
        for (long i = 0; i < n; ++i) z(i, i) += double(w) + 1i * eta;
        auto const g = nda::linalg::inv(z);
        for (long i = 0; i < n; ++i)
          for (long j = 0; j < n; ++j) d(k, i, j) = v * v * g(i, j);
        ++k;
      }
    }
    return Delta;
  }


  // The index of a mesh point inside the band
  long inside(nrg::hybridization_t const &g) {
    return long(std::find_if(g.omega.begin(), g.omega.end(), [](double w) { return std::abs(w) < 0.5 and w > 0; }) - g.omega.begin());
  }

  void expect_near(nda::matrix<dcomplex> const &a, nda::matrix<dcomplex> const &b, double tol, std::string const &what) {
    ASSERT_EQ(a.shape(), b.shape()) << what;
    for (long i = 0; i < a.extent(0); ++i)
      for (long j = 0; j < a.extent(1); ++j) EXPECT_LE(std::abs(a(i, j) - b(i, j)), tol) << what << " (" << i << "," << j << ")";
  }

  // The element (p, q) of every matrix of a chain, as a 1x1 chain matrix sequence
  nda::matrix<dcomplex> element(nda::matrix<dcomplex> const &m, long p, long q) { return m1(m(p, q)); }

  solver_core make_solver(std::string const &model, std::string const &symtype) {
    constr_params_t cp;
    cp.model      = model;
    cp.symtype    = symtype;
    cp.mesh_max   = 2.0;
    cp.mesh_min   = 1e-3;
    cp.mesh_ratio = 1.1;
    return solver_core{cp};
  }

  solve_params_t chain_params() {
    solve_params_t sp;
    sp.Lambda = 2.0;
    sp.Nz     = 2;
    sp.Tmin   = 1e-3;
    return sp;
  }

  // The part (p, q) of chain a equals the 1-mode chain b
  void expect_part(nrg::wilson_chain_t const &a, long p, long q, nrg::wilson_chain_t const &b, bool diagonal, std::string const &what) {
    double const tol = 1e-12;
    auto const zero  = m1(0);
    expect_near(element(a.V, p, q), diagonal ? b.V : zero, tol, what + " V");
    ASSERT_EQ(a.E.size(), b.E.size()) << what;
    for (std::size_t n = 0; n < a.E.size(); ++n) {
      expect_near(element(a.E[n], p, q), diagonal ? b.E[n] : zero, tol, what + " E" + std::to_string(n));
      expect_near(element(a.T[n], p, q), diagonal ? b.T[n] : zero, tol, what + " T" + std::to_string(n));
    }
  }

  // Element (p, p) of every matrix of chain a is that of the 1-mode chain b, and for a hole -1 times it: the hole of a
  // normal bath is the chain of Γ(-ω) (E -> -E) in the nambu gauge (V -> -V, T -> -T)
  void expect_channel(nrg::wilson_chain_t const &a, long p, nrg::wilson_chain_t const &b, bool hole, std::string const &what) {
    double const tol = 1e-10, sign = hole ? -1 : 1;
    EXPECT_LE(std::abs(a.V(p, p) - sign * b.V(0, 0)), tol) << what << " V";
    ASSERT_EQ(a.E.size(), b.E.size()) << what;
    for (std::size_t n = 0; n < a.E.size(); ++n) {
      EXPECT_LE(std::abs(a.E[n](p, p) - sign * b.E[n](0, 0)), tol) << what << " E" << n;
      EXPECT_LE(std::abs(a.T[n](p, p) - sign * b.T[n](0, 0)), tol) << what << " T" << n;
    }
  }

  // The off-diagonal elements of every matrix of the 2-mode chain a are zero
  void expect_diagonal(nrg::wilson_chain_t const &a, std::string const &what) {
    double const tol = 1e-10;
    EXPECT_LE(std::abs(a.V(0, 1)) + std::abs(a.V(1, 0)), tol) << what << " V";
    for (std::size_t n = 0; n < a.E.size(); ++n) {
      EXPECT_LE(std::abs(a.E[n](0, 1)) + std::abs(a.E[n](1, 0)), tol) << what << " E" << n;
      EXPECT_LE(std::abs(a.T[n](0, 1)) + std::abs(a.T[n](1, 0)), tol) << what << " T" << n;
    }
  }

} // namespace

// ---- Γ over the modes ----

TEST(ChainGamma, QsTwoOrbitals) {
  auto const blocks = models::block_structure("QS", 2);
  auto const modes  = models::mode_map(blocks, 2);
  auto const Gamma  = m2(0.3, 0.1 + 0.05i, 0.1 - 0.05i, 0.2);
  auto const r      = chain_gamma(flat(blocks, {Gamma}), blocks, modes, 0.0);
  ASSERT_EQ(r.gamma.gamma.size(), r.gamma.omega.size());
  expect_near(r.gamma.gamma[inside(r.gamma)], Gamma, 1e-14, "Γ inside the band");
  EXPECT_EQ(r.projection.projected_points, 0);
}

TEST(ChainGamma, QszSpinModes) {
  auto const blocks = models::block_structure("QSZ", 1);
  auto const modes  = models::mode_map(blocks, 1);
  auto const r      = chain_gamma(flat(blocks, {m1(0.1), m1(0.2)}), blocks, modes, 0.0);
  // Mode 0 is up, mode 1 dn; nothing between the spins
  expect_near(r.gamma.gamma[inside(r.gamma)], m2(0.1, 0, 0, 0.2), 1e-14, "Γ in spin modes");
}

TEST(ChainGamma, FloorOutsideTheBand) {
  auto const blocks = models::block_structure("QS", 1);
  auto const r      = chain_gamma(flat(blocks, {m1(0.1)}), blocks, models::mode_map(blocks, 1), 1e-6);
  EXPECT_GT(r.projection.projected_points, 0);
  auto const outside = long(std::find_if(r.gamma.omega.begin(), r.gamma.omega.end(), [](double w) { return w > 1.5; }) - r.gamma.omega.begin());
  EXPECT_NEAR(r.gamma.gamma[outside](0, 0).real(), 1e-6, 1e-15);
}

TEST(ChainGamma, SideCoupledOrbital) {
  auto const blocks = models::block_structure("QS", 2);
  auto const modes  = models::mode_map(blocks, 1);
  // Zero rows and columns of the side-coupled orbital pass, also with a floor (the projection is on the coupled part)
  auto const r = chain_gamma(flat(blocks, {m2(0.1, 0, 0, 0)}), blocks, modes, 1e-6);
  expect_near(r.gamma.gamma[inside(r.gamma)], m1(0.1), 1e-14, "Γ of the coupled orbital");
  // A nonzero element in its row or column is refused, never dropped
  for (auto const &[i, j] : {std::pair{0, 1}, std::pair{1, 0}, std::pair{1, 1}}) {
    auto G  = m2(0.1, 0, 0, 0);
    G(i, j) = 1e-9;
    auto const e = error_of([&] { chain_gamma(flat(blocks, {G}), blocks, modes, 0.0); });
    EXPECT_TRUE(contains(e, "Δ of imp[" + std::to_string(i) + "," + std::to_string(j) + "] is nonzero")) << e;
    EXPECT_TRUE(contains(e, "imp[1] is a side-coupled orbital")) << e;
  }
}

TEST(ChainGamma, Refused) {
  auto const blocks = models::block_structure("QSZ", 1);
  auto const modes  = models::mode_map(blocks, 1);
  auto const Delta  = flat(models::block_structure("QS", 1), {m1(0.1)});
  EXPECT_TRUE(contains(error_of([&] { chain_gamma(Delta, blocks, modes, 0.0); }), "does not have the blocks of G"));
  auto const good = flat(blocks, {m1(0.1), m1(0.1)});
  EXPECT_TRUE(contains(error_of([&] { chain_gamma(good, blocks, modes, -1.0); }), "floor must be finite"));
}

// ---- The symmetry of the symmetry type ----

TEST(SymmetricPart, SpinSymmetric) {
  // A level with pairing, complex in one orbital (a gauge): Δ as given, up to rounding
  auto const one   = models::block_structure("SPSU2", 1);
  auto const Delta = bath(one, nambu(m1(-0.2), m1(-0.2), m1(dcomplex(0.1, 0.05))));
  auto const s     = symmetric_part(Delta, one, "SPSU2", 1e-10);
  EXPECT_LE(s.deviation, 1e-14);
  EXPECT_GT(largest_abs(Delta[0].data()), 1.0);
  EXPECT_LE(largest_abs(s.Delta[0].data() - Delta[0].data()), 1e-14);
  // Two orbitals with complex hopping and singlet pairing (D symmetric)
  auto const two = models::block_structure("SPSU2", 2);
  auto const eps = m2(-0.2, dcomplex(0.03, 0.01), dcomplex(0.03, -0.01), 0.1);
  EXPECT_LE(symmetric_part(bath(two, nambu(eps, eps, m2(0.1, 0.04, 0.04, 0.07))), two, "SPSU2", 1e-10).deviation, 1e-14);
  // Only Γ is checked: a real part of Δ without the symmetry does not enter the chain
  auto shifted = Delta;
  for (long k = 0; k < shifted[0].data().extent(0); ++k) shifted[0].data()(k, 0, 0) += 0.01;
  EXPECT_LE(symmetric_part(shifted, one, "SPSU2", 1e-10).deviation, 1e-14);
  // Other symmetry types have nothing to check: Δ as given
  auto const qs = models::block_structure("QS", 1);
  auto const q  = symmetric_part(flat(qs, {m1(0.1)}), qs, "QS", 1e-10);
  EXPECT_EQ(q.deviation, 0.0);
  EXPECT_EQ(largest_abs(q.Delta[0].data() - flat(qs, {m1(0.1)})[0].data()), 0.0);
  auto const field = bath(one, nambu(m1(-0.2), m1(-0.1), m1(0.1)));
  EXPECT_EQ(symmetric_part(field, one, "SPU1", 1e-10).deviation, 0.0);
}

TEST(SymmetricPart, BelowTheTolerance) {
  // Γ of the particle off by 1e-12 at one frequency: within the tolerance, the deviation recorded, the part symmetric
  auto const one = models::block_structure("SPSU2", 1);
  auto Delta     = bath(one, nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  Delta[0].data()(5, 0, 0) += 1e-12i;
  auto const s = symmetric_part(Delta, one, "SPSU2", 1e-10);
  EXPECT_GT(s.deviation, 1e-14);
  EXPECT_LT(s.deviation, 1e-12);
  EXPECT_LE(symmetric_part(s.Delta, one, "SPSU2", 1e-15).deviation, 1e-15);
  // Half of the deviation moved to each of the two elements
  auto const N = Delta[0].data().extent(0);
  EXPECT_NEAR(std::abs(s.Delta[0].data()(5, 0, 0) - Delta[0].data()(5, 0, 0)), 5e-13, 1e-17);
  EXPECT_NEAR(std::abs(s.Delta[0].data()(N - 6, 1, 1) - Delta[0].data()(N - 6, 1, 1)), 5e-13, 1e-17);
}

TEST(SymmetricPart, Refused) {
  auto const one   = models::block_structure("SPSU2", 1);
  auto const field = bath(one, nambu(m1(-0.2), m1(-0.1), m1(0.1)));
  auto e           = error_of([&] { symmetric_part(field, one, "SPSU2", 1e-10); });
  EXPECT_TRUE(contains(e, "Δ: symtype=SPSU2 is spin symmetric, so Γ of nambu[0,0] at ω = -2 is conj(Γ of nambu[1,1] at ω = 2), but they "
                          "differ by "))
     << e;
  EXPECT_TRUE(contains(e, "of the largest element of Γ of nambu (symmetry_tolerance 1e-10)")) << e;

  // Triplet pairing between two orbitals (D antisymmetric)
  auto const two = models::block_structure("SPSU2", 2);
  auto const eps = m2(-0.2, 0, 0, -0.2);
  e              = error_of([&] { symmetric_part(bath(two, nambu(eps, eps, m2(0, 0.05, -0.05, 0))), two, "SPSU2", 1e-10); });
  EXPECT_TRUE(contains(e, "Δ: symtype=SPSU2 is spin symmetric, so Γ of nambu[0,3] at ω = -2 is -conj(Γ of nambu[2,1] at ω = 2)")) << e;

  // The tolerance, relative to the largest element of Γ over all frequencies
  auto Delta = bath(one, nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  Delta[0].data()(5, 0, 0) += 1e-12i;
  e = error_of([&] { symmetric_part(Delta, one, "SPSU2", 1e-14); });
  EXPECT_TRUE(contains(e, "so Γ of nambu[0,0] at ω = ")) << e;
  EXPECT_TRUE(contains(e, "(symmetry_tolerance 1e-14)")) << e;
  e = error_of([&] { symmetric_part(Delta, one, "QS", -1); });
  EXPECT_TRUE(contains(e, "Δ: symmetry_tolerance must be finite and >= 0")) << e;
  e = error_of([&] { symmetric_part(Delta, two, "SPSU2", 1e-10); });
  EXPECT_TRUE(contains(e, "Δ: Δ does not have the blocks of G")) << e;
}

TEST(SolveParams, SymmetryToleranceInH5) {
  solve_params_t sp;
  EXPECT_EQ(sp.symmetry_tolerance, 1e-10);
  sp.symmetry_tolerance = 1e-8;
  {
    h5::file f("solve_params.h5", 'w');
    h5_write(f, "sp", sp);
  }
  {
    h5::file f("solve_params.h5", 'r');
    EXPECT_EQ(h5::read<solve_params_t>(f, "sp"), sp);
  }
  // A file without it (written before it existed) reads as the default
  {
    h5::file f("solve_params.h5", 'a');
    h5::group(f).open_group("sp").unlink("symmetry_tolerance");
  }
  h5::file f("solve_params.h5", 'r');
  EXPECT_EQ(h5::read<solve_params_t>(f, "sp").symmetry_tolerance, 1e-10);
}

// ---- The chains of the solver ----

TEST(Discretize, SiamQs) {
  auto S    = make_solver("SIAM", "QS");
  S.Delta_w = flat(S.blocks(), {m1(0.1)}, 10.0); // Γ constant on the whole mesh, |ω| <= 2
  auto const chains = S.discretize(chain_params());
  ASSERT_EQ(chains.size(), 2u);
  for (std::size_t k = 0; k < chains.size(); ++k) {
    auto const &c = chains[k].chain;
    EXPECT_EQ(chains[k].modes, (std::vector<models::chain_mode_t>{{"imp", 0}}));
    EXPECT_EQ(c.z, 0.5 * double(k + 1));
    EXPECT_EQ(c.Lambda, 2.0);
    EXPECT_EQ(c.modes, 1);
    EXPECT_FALSE(c.complex);
    EXPECT_EQ(long(c.E.size()), c.nmax + 1);
    // V V† = ∫Γ dω: 0.1 over the mesh, of width 4 (constant continuation below mesh_min)
    EXPECT_NEAR(std::norm(c.V(0, 0)), 0.4, 1e-10);
  }
}

TEST(Discretize, QszEqualSpinsIsQs) {
  auto Q    = make_solver("SIAM", "QS");
  Q.Delta_w = flat(Q.blocks(), {m1(0.1)});
  auto Z    = make_solver("SIAM", "QSZ");
  Z.Delta_w = flat(Z.blocks(), {m1(0.1), m1(0.1)});
  auto const qs = Q.discretize(chain_params()), qsz = Z.discretize(chain_params());
  ASSERT_EQ(qs.size(), qsz.size());
  for (std::size_t k = 0; k < qs.size(); ++k) {
    EXPECT_EQ(qsz[k].modes, (std::vector<models::chain_mode_t>{{"up", 0}, {"dn", 0}}));
    EXPECT_EQ(qsz[k].chain.modes, 2);
    for (long p = 0; p < 2; ++p)
      for (long q = 0; q < 2; ++q) expect_part(qsz[k].chain, p, q, qs[k].chain, p == q, "z=" + std::to_string(qs[k].chain.z));
  }
}

TEST(Discretize, QszDifferentSpins) {
  auto Z    = make_solver("SIAM", "QSZ");
  Z.Delta_w = flat(Z.blocks(), {m1(0.1), m1(0.2)});
  auto const qsz = Z.discretize(chain_params());
  for (auto const &[p, g] : {std::pair{0l, 0.1}, std::pair{1l, 0.2}}) {
    auto Q    = make_solver("SIAM", "QS");
    Q.Delta_w = flat(Q.blocks(), {m1(g)});
    auto const qs = Q.discretize(chain_params());
    for (std::size_t k = 0; k < qs.size(); ++k) {
      expect_part(qsz[k].chain, p, p, qs[k].chain, true, "spin " + std::to_string(p));
      expect_part(qsz[k].chain, p, 1 - p, qs[k].chain, false, "between the spins");
    }
  }
}

TEST(Discretize, SideCoupledOrbital) {
  auto const dir = fs::absolute("chains-side");
  fs::remove_all(dir);
  fs::create_directories(dir);
  std::ofstream(dir / "model.m") << "def1ch[2];\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n";
  auto S = make_solver(dir.string(), "QS");
  EXPECT_EQ(S.gf_struct, (gf_struct_t{{"imp", 2}}));
  EXPECT_EQ(S.chain_modes(), (std::vector<models::chain_mode_t>{{"imp", 0}}));
  S.Delta_w = flat(S.blocks(), {m2(0.1, 0, 0, 0)});
  auto const chains = S.discretize(chain_params());
  ASSERT_EQ(chains.size(), 2u);
  EXPECT_EQ(chains[0].chain.modes, 1);
  S.Delta_w = flat(S.blocks(), {m2(0.1, 0.01, 0.01, 0)});
  auto const e = error_of([&] { S.discretize(chain_params()); });
  EXPECT_TRUE(contains(e, "Δ of imp[1,0] is nonzero")) << e;
  fs::remove_all(dir);
}

TEST(Discretize, NambuOfANormalBath) {
  // A normal bath in a Nambu block: the particle is the chain of spin up, the hole that of spin down, mirrored and in
  // the nambu gauge, with Γ interpolated alike. SPSU2 without a field, SPU1 with one.
  auto const qs = [](double eps, std::string const &symtype) {
    auto Q    = make_solver("SIAM", "QS");
    Q.Delta_w = bath(Q.blocks(), m1(eps));
    nrg_params_t np;
    np.density_interpolation = resolved_interpolation("auto", symtype);
    Q.set_nrg_params(np);
    return Q.discretize(chain_params());
  };
  for (auto const &[symtype, up, dn] : {std::tuple{"SPSU2", -0.2, -0.2}, std::tuple{"SPU1", -0.2, -0.1}}) {
    auto S    = make_solver("SIAM", symtype);
    S.Delta_w = bath(S.blocks(), nambu(m1(up), m1(dn), m1(0)));
    auto const chains = S.discretize(chain_params());
    auto const u = qs(up, symtype), d = qs(dn, symtype);
    ASSERT_EQ(chains.size(), u.size());
    for (std::size_t k = 0; k < chains.size(); ++k) {
      auto const &c          = chains[k].chain;
      std::string const what = std::string(symtype) + " z=" + std::to_string(c.z);
      EXPECT_EQ(chains[k].modes, (std::vector<models::chain_mode_t>{{"nambu", 0}, {"nambu", 1}})) << what;
      EXPECT_EQ(c.gauge, "nambu") << what;
      EXPECT_EQ(c.modes, 2) << what;
      EXPECT_FALSE(c.complex) << what;
      EXPECT_LE(c.anomalous_coupling, 1e-10) << what;
      expect_channel(c, 0, u[k].chain, false, what + " particle");
      expect_channel(c, 1, d[k].chain, true, what + " hole");
      expect_diagonal(c, what);
    }
  }
}

TEST(Discretize, NambuWithPairing) {
  auto S    = make_solver("SIAM", "SPSU2");
  S.Delta_w = bath(S.blocks(), nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  for (auto const &t : S.discretize(chain_params())) {
    auto const &c = t.chain;
    EXPECT_EQ(c.gauge, "nambu");
    EXPECT_FALSE(c.complex);
    // The pairing of the bath on site 0 (E_0 is the mean of its one-body matrix), the particle-hole part of V left out
    EXPECT_GT(std::abs(c.E[0](0, 1)), 0.05);
    EXPECT_EQ(c.V(0, 1), 0.0);
    EXPECT_EQ(c.V(1, 0), 0.0);
    EXPECT_TRUE(std::isfinite(c.anomalous_coupling));
  }
}

TEST(Discretize, Interpolation) {
  EXPECT_EQ(resolved_interpolation("auto", "SPSU2"), "linear");
  for (auto const *symtype : {"QS", "QSZ", "ISO", "U1", "SPU1"}) EXPECT_EQ(resolved_interpolation("auto", symtype), "steffen") << symtype;
  EXPECT_EQ(resolved_interpolation("steffen", "SPSU2"), "steffen");
  EXPECT_EQ(resolved_interpolation("linear", "QS"), "linear");
  EXPECT_TRUE(contains(error_of([&] { resolved_interpolation("cubic", "QS"); }), "auto, linear or steffen, got cubic"));

  // The chain by default is that of the choice for the symmetry type, and not that of the other one
  auto const last_site = [](std::string const &symtype, nda::matrix<dcomplex> const &V, std::string const &interpolation) {
    auto S    = make_solver("SIAM", symtype);
    S.Delta_w = bath(S.blocks(), V);
    nrg_params_t np;
    if (not interpolation.empty()) np.density_interpolation = interpolation;
    S.set_nrg_params(np);
    return S.discretize(chain_params()).front().chain.T[2](0, 0);
  };
  for (auto const &[symtype, V, used, other] : {std::tuple{"SPSU2", nambu(m1(-0.2), m1(-0.2), m1(0.1)), "linear", "steffen"},
                                                std::tuple{"QS", m1(-0.2), "steffen", "linear"}}) {
    auto const T = last_site(symtype, V, "");
    EXPECT_EQ(T, last_site(symtype, V, used)) << symtype;
    EXPECT_NE(T, last_site(symtype, V, other)) << symtype;
  }
}

TEST(Discretize, SpinMixingU1) {
  auto S    = make_solver("SIAM", "U1");
  S.Delta_w = bath(S.blocks(), m2(-0.2, dcomplex(0.05, 0.03), dcomplex(0.05, -0.03), -0.1));
  for (auto const &t : S.discretize(chain_params())) {
    EXPECT_EQ(t.modes, (std::vector<models::chain_mode_t>{{"ud", 0}, {"ud", 1}}));
    EXPECT_EQ(t.chain.gauge, "polar");
    EXPECT_EQ(t.chain.modes, 2);
    EXPECT_TRUE(t.chain.complex);
    // The spin mixing of the bath on site 0
    EXPECT_GT(std::abs(t.chain.E[0](0, 1)), 0.03);
  }
}

TEST(Discretize, SymmetricPart) {
  // The chain of a Δ off the spin symmetry within the tolerance is that of its symmetric part; beyond it, refused
  auto S     = make_solver("SIAM", "SPSU2");
  auto Delta = bath(S.blocks(), nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  Delta[0].data()(5, 0, 0) += 1e-12i;
  S.Delta_w            = symmetric_part(Delta, S.blocks(), "SPSU2", 1e-10).Delta;
  auto const expected  = S.discretize(chain_params());
  S.Delta_w            = Delta;
  auto const chains    = S.discretize(chain_params());
  ASSERT_EQ(chains.size(), expected.size());
  for (std::size_t k = 0; k < chains.size(); ++k) {
    auto const &a = chains[k].chain, &b = expected[k].chain;
    expect_near(a.V, b.V, 1e-13, "V");
    ASSERT_EQ(a.E.size(), b.E.size());
    for (std::size_t n = 0; n < a.E.size(); ++n) {
      expect_near(a.E[n], b.E[n], 1e-13, "E" + std::to_string(n));
      expect_near(a.T[n], b.T[n], 1e-13, "T" + std::to_string(n));
    }
  }
  S.Delta_w    = bath(S.blocks(), nambu(m1(-0.2), m1(-0.1), m1(0.1)));
  auto const e = error_of([&] { S.discretize(chain_params()); });
  EXPECT_TRUE(contains(e, "Δ: symtype=SPSU2 is spin symmetric")) << e;
}

// The result records how far Γ and h_loc are from the symmetry, as symmetric_part and checked_h_loc find it, and the
// anomalous coupling of each twist's chain
TEST(SymmetricPart, RecordedInTheResult) {
  auto S     = make_solver("SIAM", "SPSU2");
  auto Delta = bath(S.blocks(), nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  Delta[0].data()(5, 0, 0) += 1e-12i;
  S.Delta_w = Delta;
  auto sp   = chain_params();
  sp.h_loc  = {{"nambu", m2(-0.1, 0.05, 0.05, 0.1 + 1e-12)}};
  options_t opts;
  opts.broaden = false;
  twist_result_t t;
  t.z                  = 1;
  t.param              = "[param]\n";
  t.anomalous_coupling = 2e-11;
  auto const r         = S.process({t}, sp, opts);
  auto const Gamma     = symmetric_part(Delta, S.blocks(), "SPSU2", sp.symmetry_tolerance).deviation;
  auto const h         = checked_h_loc(sp.h_loc, S.blocks(), "SPSU2", sp.symmetry_tolerance).deviation;
  EXPECT_GT(Gamma, 0.0);
  EXPECT_GT(h, 0.0);
  EXPECT_EQ(r.Gamma_symmetry_deviation, Gamma);
  EXPECT_EQ(r.h_loc_symmetry_deviation, h);
  EXPECT_EQ(r.twists.at(0).anomalous_coupling, 2e-11);

  // Symmetric: no deviation
  S.Delta_w    = bath(S.blocks(), nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  sp.h_loc     = {{"nambu", m2(-0.1, 0.05, 0.05, 0.1)}};
  auto const s = S.process({t}, sp, opts);
  EXPECT_LT(s.Gamma_symmetry_deviation, 1e-14);
  EXPECT_EQ(s.h_loc_symmetry_deviation, 0.0);
}

TEST(Discretize, H5RoundTrip) {
  auto S    = make_solver("SIAM", "SPSU2");
  S.Delta_w = bath(S.blocks(), nambu(m1(-0.2), m1(-0.2), m1(0.1)));
  auto chains = S.discretize(chain_params());
  chains[0].chain.anomalous_coupling = 2.5e-3;
  {
    h5::file f("chains.h5", 'w');
    h5_write(f, "chain", chains[0]);
  }
  h5::file f("chains.h5", 'r');
  auto const read = h5::read<twist_chain_t>(f, "chain");
  auto const &a = chains[0].chain, &b = read.chain;
  EXPECT_EQ(read.modes, chains[0].modes);
  EXPECT_EQ(b.z, a.z);
  EXPECT_EQ(b.Lambda, a.Lambda);
  EXPECT_EQ(b.bandrescale, a.bandrescale);
  EXPECT_EQ(b.modes, a.modes);
  EXPECT_EQ(b.nmax, a.nmax);
  EXPECT_EQ(b.gauge, "nambu");
  EXPECT_EQ(b.complex, a.complex);
  EXPECT_EQ(b.anomalous_coupling, 2.5e-3);
  EXPECT_EQ(b.blocks, a.blocks);
  expect_near(b.V, a.V, 0.0, "V");
  ASSERT_EQ(b.E.size(), a.E.size());
  ASSERT_EQ(b.T.size(), a.T.size());
  for (std::size_t n = 0; n < a.E.size(); ++n) {
    expect_near(b.E[n], a.E[n], 0.0, "E");
    expect_near(b.T[n], a.T[n], 0.0, "T");
  }
}

MAKE_MAIN
