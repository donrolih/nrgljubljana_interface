// From Δ to the Wilson chain (solver/chains.hpp, solver_core::discretize): Γ over the modes of the chain, the
// side-coupled orbitals, and the chains of QS and QSZ. No NRG run; the discretization is NRG Ljubljana's mixchain.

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

TEST(Discretize, H5RoundTrip) {
  auto S    = make_solver("SIAM", "QSZ");
  S.Delta_w = flat(S.blocks(), {m1(0.1), m1(0.2)});
  auto const chains = S.discretize(chain_params());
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
  EXPECT_EQ(b.gauge, a.gauge);
  EXPECT_EQ(b.complex, a.complex);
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
