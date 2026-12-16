// One twist through the calculation directory, the seed and NRG Ljubljana (solve_chain): the expectation values of
// the SIAM at particle-hole symmetry, with the level in the model's Heps or in h_loc; at U = 0 G from the bins against
// the exact resolvent of the chain, also for the matrix blocks of U1, SPSU2 and SPU1; at U != 0 Σ from the
// correlators against Σ from Dyson's equation; the Hartree terms against identities of the expectation values; a
// side-coupled model at U != 0 against NRG Ljubljana's built-in model SIDE.

#include <nrgljubljana_interface/nrg/chain.hpp>
#include <nrgljubljana_interface/solver/calculation.hpp>
#include <nrgljubljana_interface/solver/collect.hpp>
#include <nrgljubljana_interface/solver_core.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <nda/linalg.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;
using dcomplex = std::complex<double>;
using cmatrix  = nda::matrix<dcomplex>;

namespace {

  solver_core siam() {
    constr_params_t cp;
    cp.model      = "SIAM";
    cp.symtype    = "QS";
    cp.mesh_max   = 2.0;
    cp.mesh_min   = 1e-3;
    cp.mesh_ratio = 1.1;
    solver_core S{cp};
    // Γ = 0.1 for |ω| < 1
    auto &d = S.Delta_w[0].data();
    d       = 0;
    long k  = 0;
    for (auto w : S.Delta_w[0].mesh()) {
      if (std::abs(double(w)) < 1.0) d(k, 0, 0) = std::complex<double>(0, -0.1);
      ++k;
    }
    return S;
  }

  solve_params_t params(double eps1, double h) {
    solve_params_t sp;
    sp.Lambda           = 3.0;
    sp.Tmin             = 1e-3;
    sp.T                = 1e-3;
    sp.keep             = 200;
    sp.model_parameters = {{"U1", 0.5}, {"eps1", eps1}};
    if (h != 0) {
      nda::matrix<std::complex<double>> m(1, 1);
      m(0, 0)          = h;
      sp.h_loc["imp"] = m;
    }
    return sp;
  }

  cmatrix cmat(std::vector<std::vector<dcomplex>> const &rows) {
    cmatrix m(long(rows.size()), long(rows.size()));
    for (long i = 0; i < m.extent(0); ++i)
      for (long j = 0; j < m.extent(1); ++j) m(i, j) = rows[i][j];
    return m;
  }

  // The chain coefficients of a test: V, E_0..E_N and T_0..T_N (T_N is not used by sites 0..N)
  struct coefficients_t {
    cmatrix V;
    std::vector<cmatrix> E, T;
  };

  twist_chain_t chain(solver_core const &S, coefficients_t const &c, std::vector<std::vector<long>> const &blocks, bool complex,
                      std::string const &gauge = "polar") {
    nrg::wilson_chain_t w;
    w.z           = 1;
    w.Lambda      = 2;
    w.bandrescale = 1;
    w.modes       = c.V.extent(0);
    w.nmax        = long(c.E.size()) - 1;
    w.gauge       = gauge;
    w.complex     = complex;
    w.V           = c.V;
    w.E           = c.E;
    w.T           = c.T;
    w.blocks      = blocks;
    return {w, S.chain_modes()};
  }

  // Sites 0..Nmax, all states kept, raw bins at 1000 per decade
  solve_params_t u0_params(std::map<std::string, double> const &model_parameters, h_loc_t const &h_loc) {
    solve_params_t sp;
    sp.Lambda           = 2;
    sp.Tmin             = 0;
    sp.T                = 0.01;
    sp.bandrescale      = 1;
    sp.keep             = 100000;
    sp.keepenergy       = -1;
    sp.model_parameters = model_parameters;
    sp.h_loc            = h_loc;
    return sp;
  }

  // [(z - h)^-1] on the impurity components of a block: h the impurity levels himp, the coupling V/√π of each mode of
  // the block (d_i† f_0j between the component of mode i and the site-0 mode j) and the chain's E_n, T_n on sites 0..N
  cmatrix resolvent(dcomplex z, cmatrix const &himp, std::vector<models::chain_mode_t> const &modes, std::string const &block,
                    coefficients_t const &c, long N) {
    std::vector<long> m; // the modes of the block
    for (long k = 0; k < long(modes.size()); ++k)
      if (modes[k].block == block) m.push_back(k);
    long const n = himp.extent(0), M = long(m.size()), size = n + (N + 1) * M;
    cmatrix h    = cmatrix::zeros({size, size});
    h(nda::range(n), nda::range(n)) = himp;
    auto const site = [&](long s, long p) { return n + s * M + p; };
    for (long p = 0; p < M; ++p)
      for (long q = 0; q < M; ++q) {
        auto const v                       = c.V(m[p], m[q]) / std::sqrt(std::numbers::pi);
        h(modes[m[p]].index, site(0, q)) += v;
        h(site(0, q), modes[m[p]].index) += std::conj(v);
        for (long s = 0; s <= N; ++s) h(site(s, p), site(s, q)) = c.E[s](m[p], m[q]);
        for (long s = 0; s < N; ++s) {
          h(site(s + 1, p), site(s, q)) = c.T[s](m[p], m[q]);
          h(site(s, q), site(s + 1, p)) = std::conj(c.T[s](m[p], m[q]));
        }
      }
    cmatrix a = -h;
    for (long k = 0; k < size; ++k) a(k, k) += z;
    auto const g = nda::linalg::inv(a);
    return cmatrix(g(nda::range(n), nda::range(n)));
  }

  dcomplex from_bins(nrg::spectrum_bins_t const &b, dcomplex z) {
    dcomplex g = 0;
    for (std::size_t k = 0; k < b.frequency.size(); ++k)
      g += dcomplex(b.weight[k], b.is_complex ? b.weight_imag[k] : 0.0) / (z - b.frequency[k]);
    return g;
  }

  // G of every element of every block (its sign times the function of its bins) against the resolvent; F_l, F_r and
  // I zero
  void expect_resolvent(solver_core &S, twist_result_t const &t, std::map<std::string, cmatrix> const &himp, coefficients_t const &c,
                        std::string const &label) {
    long const N = long(c.E.size()) - 1;
    for (auto const z : {dcomplex(0.3, 0.2), dcomplex(-0.5, 0.1), dcomplex(0.05, 0.3), dcomplex(1.0, 0.5)}) {
      std::map<std::string, cmatrix> exact;
      for (auto const &[block, h] : himp) exact[block] = resolvent(z, h, S.chain_modes(), block, c, N);
      for (auto const &e : S.correlator_table().correlators.at("G"))
        EXPECT_LT(std::abs(double(e.sign) * from_bins(t.spectra.at(e.nrg_name), z) - exact.at(e.element.block)(e.element.i, e.element.j)), 1e-4)
           << label << " " << e.nrg_name << " at z=" << z;
    }
    for (auto const *name : {"F_l", "F_r", "I"})
      for (auto const &e : S.correlator_table().correlators.at(name)) {
        auto const &b = t.spectra.at(e.nrg_name);
        for (std::size_t k = 0; k < b.weight.size(); ++k) {
          EXPECT_LT(std::abs(b.weight[k]), 1e-12) << label << " " << e.nrg_name;
          if (b.is_complex) EXPECT_LT(std::abs(b.weight_imag[k]), 1e-12) << label << " " << e.nrg_name;
        }
      }
  }

  // Bins down to 1e-8: NRG Ljubljana moves a peak below its lowest bin into that bin, and by default the lowest is
  // SCALE(Nmax)/100, about 0.007 on these short chains
  solver_core make_solver(std::string const &model, std::string const &symtype, int Nmax) {
    constr_params_t cp;
    cp.model   = model;
    cp.symtype = symtype;
    solver_core S{cp};
    S.nrg_params.Nmax = Nmax;
    S.nrg_params.emin = 1e-8;
    return S;
  }

  cmatrix diagonal(std::vector<dcomplex> const &d) {
    cmatrix m = cmatrix::zeros({long(d.size()), long(d.size())});
    for (long k = 0; k < long(d.size()); ++k) m(k, k) = d[k];
    return m;
  }

  cmatrix m1(dcomplex a) { return cmat({{a}}); }

  double largest_abs(cmatrix const &m) {
    double r = 0;
    for (auto const &x : m) r = std::max(r, std::abs(x));
    return r;
  }

  // The chain of one orbital on sites 0..2
  coefficients_t siam_chain() {
    return {m1(0.3), {m1(0.01), m1(-0.02), m1(0.005)}, {m1(0.4), m1(0.2), m1(0.1)}};
  }

  // The chain of two mixed modes on sites 0..1, complex
  coefficients_t mixed_chain() {
    return {cmat({{0.3, {0.05, 0.02}}, {{-0.04, 0.01}, 0.25}}),
            {cmat({{0.01, {0.02, 0.01}}, {{0.02, -0.01}, -0.03}}), cmat({{-0.02, {0.015, -0.01}}, {{0.015, 0.01}, 0.01}})},
            {cmat({{0.4, {0, 0.03}}, {0.01, 0.35}}), cmat({{0.2, 0.01}, {{0, 0.02}, 0.18}})}};
  }

  // A Hermitian matrix with the diagonal d and fixed off-diagonal elements of about the size off, real or complex
  cmatrix hermitian(std::vector<double> const &d, double off, bool complex) {
    long const n = long(d.size());
    cmatrix m    = cmatrix::zeros({n, n});
    for (long i = 0; i < n; ++i) {
      m(i, i) = d[i];
      for (long j = i + 1; j < n; ++j) {
        double const size = off * (1 + 0.3 * double(i + j));
        m(i, j)           = complex ? std::polar(size, 0.7 * double(i) + 1.3 * double(j)) : dcomplex((i + j) % 2 ? -size : size);
        m(j, i)           = std::conj(m(i, j));
      }
    }
    return m;
  }

  // Minus the complex conjugate: the hole block of the spin-down V, T_n, E_n or h (E(h, h) = -E(down, down)^T, the
  // same for a Hermitian matrix)
  cmatrix minus_conj(cmatrix m) {
    for (auto &x : m) x = -std::conj(x);
    return m;
  }

  // A matrix over the modes of Nambu pairs (2k the particle, 2k + 1 the hole of pair k): pp between the particles, hh
  // between the holes, ph(i, j) from particle i to hole j and its conjugate from hole j to particle i
  cmatrix pairs(cmatrix const &pp, cmatrix const &hh, cmatrix const &ph) {
    long const n = pp.extent(0);
    cmatrix m    = cmatrix::zeros({2 * n, 2 * n});
    for (long i = 0; i < n; ++i)
      for (long j = 0; j < n; ++j) {
        m(2 * i, 2 * j)         = pp(i, j);
        m(2 * i + 1, 2 * j + 1) = hh(i, j);
        m(2 * i, 2 * j + 1)     = ph(i, j);
        m(2 * j + 1, 2 * i)     = std::conj(ph(i, j));
      }
    return m;
  }

  // The same over the components of a Nambu block: the n particles, then the n holes
  cmatrix spinor(cmatrix const &pp, cmatrix const &hh, cmatrix const &ph) {
    long const n = pp.extent(0);
    cmatrix m    = cmatrix::zeros({2 * n, 2 * n});
    for (long i = 0; i < n; ++i)
      for (long j = 0; j < n; ++j) {
        m(i, j)         = pp(i, j);
        m(n + i, n + j) = hh(i, j);
        m(i, n + j)     = ph(i, j);
        m(n + j, i)     = std::conj(ph(i, j));
      }
    return m;
  }

  // The chain of Nambu pairs from the chains of spin up and spin down and the pairing Δ_n on each site
  coefficients_t nambu(coefficients_t const &up, coefficients_t const &dn, std::vector<cmatrix> const &Delta) {
    long const n       = up.V.extent(0);
    cmatrix const zero = cmatrix::zeros({n, n});
    coefficients_t c{pairs(up.V, minus_conj(dn.V), zero), {}, {}};
    for (std::size_t s = 0; s < up.E.size(); ++s) {
      c.E.push_back(pairs(up.E[s], minus_conj(dn.E[s]), Delta[s]));
      c.T.push_back(pairs(up.T[s], minus_conj(dn.T[s]), zero));
    }
    return c;
  }

  // A model in a symmetry type with its chain and h_loc: the levels (model parameters) and the interaction (model
  // parameters set to 0 at U = 0); himp the one-body part of the impurity, h_loc and the levels
  struct case_t {
    std::string label, model, symtype;
    int Nmax;
    coefficients_t c;
    std::vector<std::vector<long>> blocks;
    bool nambu_gauge, complex;
    std::map<std::string, double> levels, interaction;
    h_loc_t h_loc;
    std::map<std::string, cmatrix> himp;
  };

  // U1, SPSU2 and SPU1 with one and two orbitals; with normal, also QS with two orbitals and QSZ
  std::vector<case_t> matrix_cases(bool normal) {
    std::map<std::string, double> const two_levels{{"eps1", 0.02}, {"eps2", -0.03}};
    std::map<std::string, double> const two_interaction{{"U1", 0.5}, {"U2", 0.4}, {"U12", 0.2}, {"J12", 0.1}};
    auto const h2 = cmat({{0.1, {0.04, 0.03}}, {{0.04, -0.03}, -0.05}});
    std::vector<case_t> cases;
    // U1: one orbital with spin mixing everywhere, a field B1 spinz = diag(B1/2, -B1/2)
    cases.push_back({"SIAM U1 complex", "SIAM", "U1", 1, mixed_chain(), {{0, 1}}, false, true, {{"eps1", 0.02}, {"B1", 0.04}}, {{"U1", 0.5}},
                     {{"ud", h2}}, {{"ud", cmatrix(h2 + diagonal({0.04, 0.0}))}}});
    // U1: two orbitals
    {
      coefficients_t c{hermitian({0.3, 0.25, 0.28, 0.22}, 0.03, true), {}, {}};
      for (int n = 0; n < 2; ++n) {
        double const s = std::pow(2.0, -0.5 * n);
        c.E.push_back(hermitian({0.01 - 0.01 * n, -0.03, 0.02, -0.01 + 0.01 * n}, 0.02, true));
        c.T.push_back(hermitian({0.4 * s, 0.35 * s, 0.38 * s, 0.33 * s}, 0.02 * s, true));
      }
      auto const h = hermitian({0.1, -0.05, 0.08, -0.02}, 0.03, true);
      cases.push_back({"2orb-UJ U1 complex", "2orb-UJ", "U1", 1, c, {{0, 1, 2, 3}}, false, true, two_levels, two_interaction, {{"ud", h}},
                       {{"ud", cmatrix(h + diagonal({0.02, -0.03, 0.02, -0.03}))}}});
    }
    // SPSU2: one orbital, real, pairing on the impurity and on every site
    {
      auto const h = spinor(m1(-0.05), m1(0.05), m1(0.04));
      cases.push_back({"SIAM SPSU2 real", "SIAM", "SPSU2", 2, nambu(siam_chain(), siam_chain(), {m1(0.03), m1(0.02), m1(0.01)}), {{0, 1}},
                       true, false, {{"eps1", -0.1}}, {{"U1", 0.5}}, {{"nambu", h}}, {{"nambu", cmatrix(h + diagonal({-0.1, 0.1}))}}});
    }
    // SPSU2: two orbitals, complex, singlet pairing (Δ symmetric)
    {
      auto const D = cmat({{std::polar(0.03, 0.5), std::polar(0.015, 1.1)}, {std::polar(0.015, 1.1), std::polar(0.02, 0.5)}});
      auto const h = spinor(h2, minus_conj(h2), cmat({{0.05, {0.02, 0.01}}, {{0.02, 0.01}, 0.03}}));
      cases.push_back({"2orb-UJ SPSU2 complex", "2orb-UJ", "SPSU2", 1, nambu(mixed_chain(), mixed_chain(), {D, cmatrix(0.5 * D)}),
                       {{0, 1, 2, 3}}, true, true, two_levels, two_interaction, {{"nambu", h}},
                       {{"nambu", cmatrix(h + diagonal({0.02, -0.03, -0.02, 0.03}))}}});
    }
    // SPU1: one orbital, a field on the impurity (B1 and h_loc) and the chain, complex pairing; B1 spinz gives B1/2 to
    // the particle and to the hole
    {
      auto dn = siam_chain();
      for (auto &E : dn.E) E(0, 0) += 0.012;
      auto const h = spinor(m1(0.1), m1(0.05), m1({0.04, 0.02}));
      cases.push_back({"SIAM SPU1 complex", "SIAM", "SPU1", 2, nambu(siam_chain(), dn, {m1({0.03, 0.01}), m1({0.02, -0.01}), m1({0.01, 0.005})}),
                       {{0, 1}}, true, true, {{"eps1", -0.1}, {"B1", 0.06}}, {{"U1", 0.5}}, {{"nambu", h}},
                       {{"nambu", cmatrix(h + diagonal({-0.07, 0.13}))}}});
    }
    // SPU1: two orbitals, complex, a field, a pairing that is not a singlet
    {
      auto dn = mixed_chain();
      for (auto &E : dn.E) {
        E(0, 0) += 0.012;
        E(1, 1) -= 0.008;
      }
      auto const D = cmat({{std::polar(0.03, 0.5), std::polar(0.015, 1.1)}, {std::polar(0.008, -0.6), 0.02}});
      cmatrix h_dn = h2;
      h_dn(0, 0) -= 0.03;
      h_dn(1, 1) += 0.02;
      auto const h = spinor(h2, minus_conj(h_dn), cmat({{0.05, {0.02, 0.01}}, {{-0.01, 0.015}, 0.03}}));
      cases.push_back({"2orb-UJ SPU1 complex", "2orb-UJ", "SPU1", 1, nambu(mixed_chain(), dn, {D, cmatrix(0.5 * D)}), {{0, 1, 2, 3}}, true,
                       true, two_levels, two_interaction, {{"nambu", h}}, {{"nambu", cmatrix(h + diagonal({0.02, -0.03, -0.02, 0.03}))}}});
    }
    if (normal) {
      cases.push_back({"2orb-UJ QS complex", "2orb-UJ", "QS", 1, mixed_chain(), {{0, 1}}, false, true, two_levels, two_interaction,
                       {{"imp", h2}}, {{"imp", cmatrix(h2 + diagonal({0.02, -0.03}))}}});
      coefficients_t const c{diagonal({0.3, 0.25}),
                             {diagonal({0.01, -0.01}), diagonal({-0.02, 0.03}), diagonal({0.005, 0.0})},
                             {diagonal({0.4, 0.38}), diagonal({0.2, 0.21}), diagonal({0.1, 0.1})}};
      // spinz = (n_up - n_dn)/2
      cases.push_back({"SIAM QSZ", "SIAM", "QSZ", 2, c, {{0}, {1}}, false, false, {{"eps1", 0}, {"B1", 0.06}}, {{"U1", 0.5}},
                       {{"up", m1(0.1)}, {"dn", m1(-0.05)}}, {{"up", m1(0.1 + 0.03)}, {"dn", m1(-0.05 - 0.03)}}});
    }
    return cases;
  }

  // The twist of a case, with its interaction or at U = 0
  twist_result_t run(solver_core &S, case_t const &k, bool interacting) {
    auto parameters = k.levels;
    for (auto const &[name, value] : k.interaction) parameters[name] = interacting ? value : 0.0;
    return S.solve_chain(chain(S, k.c, k.blocks, k.complex, k.nambu_gauge ? "nambu" : "polar"), u0_params(parameters, k.h_loc));
  }

  // The blocks of a correlator at z from the bins, each element its sign times the function of its spectrum
  std::map<std::string, cmatrix> blocks_at(solver_core const &S, twist_result_t const &t, std::string const &name, dcomplex z) {
    std::map<std::string, cmatrix> result;
    for (auto const &[block, size] : S.correlator_table().gf) result[block] = cmatrix::zeros({size, size});
    for (auto const &e : S.correlator_table().correlators.at(name))
      result.at(e.element.block)(e.element.i, e.element.j) = double(e.sign) * from_bins(t.spectra.at(e.nrg_name), z);
    return result;
  }

  // Σ_H from the expectation values of the Hartree singlets, (j, i) the conjugate of (i, j)
  std::map<std::string, cmatrix> hartree(solver_core const &S, twist_result_t const &t) {
    bool const complex = is_complex_run(t.param);
    std::map<std::string, cmatrix> result;
    for (auto const &[block, size] : S.correlator_table().gf) result[block] = cmatrix::zeros({size, size});
    for (auto const &h : S.correlator_table().hartree) {
      dcomplex v = t.customfdm.at(h.op);
      if (complex and not h.op_imag.empty()) v += dcomplex(0, t.customfdm.at(h.op_imag));
      auto &m                     = result.at(h.element.block);
      m(h.element.i, h.element.j) = v;
      if (h.element.i != h.element.j) m(h.element.j, h.element.i) = std::conj(v);
    }
    return result;
  }

  // The test's full name with only letters, digits and _, e.g. for a path of its own
  std::string test_name() {
    auto const *info = ::testing::UnitTest::GetInstance()->current_test_info();
    std::string s    = std::string(info->test_suite_name()) + "." + info->name();
    for (auto &ch : s)
      if (not std::isalnum(static_cast<unsigned char>(ch)) and ch != '.') ch = '_';
    return s;
  }

  // A fresh directory under the working directory, of this test and name, removed at the end of the test
  struct scratch_dir {
    std::filesystem::path path;
    explicit scratch_dir(std::string const &name) : path(std::filesystem::absolute("solve_chain-" + test_name() + "-" + name)) {
      std::filesystem::remove_all(path);
      std::filesystem::create_directories(path);
    }
    ~scratch_dir() { std::filesystem::remove_all(path); }
  };

  // The name of a test of case i of matrix_cases(normal): its label with only letters, digits and _
  auto case_name(bool normal) {
    return [normal](::testing::TestParamInfo<long> const &info) {
      std::string s = matrix_cases(normal).at(info.param).label;
      for (auto &ch : s)
        if (not std::isalnum(static_cast<unsigned char>(ch))) ch = '_';
      return s;
    };
  }

} // namespace

TEST(SolveChain, SiamExpectationValues) {
  auto S        = siam();
  options_t const opts{.correlators = std::vector<std::string>{}};
  auto const sp = params(-0.25, 0);
  auto const chains = S.discretize(sp, opts);
  ASSERT_EQ(chains.size(), 1u);
  auto const in_model = S.solve_chain(chains[0], sp, opts);
  EXPECT_NEAR(in_model.customfdm.at("n_d"), 1.0, 1e-8);

  // The same level through h_loc
  auto const in_h_loc = S.solve_chain(chains[0], params(0, -0.25), opts);
  for (auto const &[name, value] : in_model.customfdm) EXPECT_NEAR(in_h_loc.customfdm.at(name), value, 1e-10) << name;

  // Away from particle-hole symmetry the occupancy changes
  auto const shifted = S.solve_chain(chains[0], params(-0.25, -0.1), opts);
  EXPECT_GT(shifted.customfdm.at("n_d"), 1.0 + 1e-3);
}

// U = 0: one orbital in QS, two mixed orbitals in QS (complex and real), QSZ with a field and different spins, and a
// side-coupled orbital
TEST(SolveChain, NonInteracting) {
  {
    auto S       = make_solver("SIAM", "QS", 2);
    auto const c = siam_chain();
    auto const t = S.solve_chain(chain(S, c, {{0}}, false), u0_params({{"U1", 0}, {"eps1", -0.1}}, {{"imp", cmat({{0.05}})}}));
    expect_resolvent(S, t, {{"imp", cmat({{-0.05}})}}, c, "SIAM QS");
  }
  auto const mixed = mixed_chain();
  std::map<std::string, double> const two{{"U1", 0}, {"U2", 0}, {"U12", 0}, {"J12", 0}, {"eps1", 0.02}, {"eps2", -0.03}};
  {
    auto S             = make_solver("2orb-UJ", "QS", 1);
    auto const h_loc   = cmat({{0.1, {0.04, 0.03}}, {{0.04, -0.03}, -0.05}});
    auto const t       = S.solve_chain(chain(S, mixed, {{0, 1}}, true), u0_params(two, {{"imp", h_loc}}));
    expect_resolvent(S, t, {{"imp", cmatrix(h_loc + diagonal({0.02, -0.03}))}}, mixed, "2orb-UJ QS complex");
  }
  {
    auto S      = make_solver("2orb-UJ", "QS", 1);
    auto real   = mixed;
    auto re     = [](cmatrix m) {
      for (auto &x : m) x = x.real();
      return m;
    };
    real.V      = re(mixed.V);
    for (auto &m : real.E) m = re(m);
    for (auto &m : real.T) m = re(m);
    auto const h_loc = cmat({{0.1, 0.04}, {0.04, -0.05}});
    auto const t     = S.solve_chain(chain(S, real, {{0, 1}}, false), u0_params(two, {{"imp", h_loc}}));
    expect_resolvent(S, t, {{"imp", cmatrix(h_loc + diagonal({0.02, -0.03}))}}, real, "2orb-UJ QS real");
  }
  {
    auto S = make_solver("SIAM", "QSZ", 2);
    coefficients_t const c{diagonal({0.3, 0.25}),
                           {diagonal({0.01, -0.01}), diagonal({-0.02, 0.03}), diagonal({0.005, 0.0})},
                           {diagonal({0.4, 0.38}), diagonal({0.2, 0.21}), diagonal({0.1, 0.1})}};
    auto const t = S.solve_chain(chain(S, c, {{0}, {1}}, false),
                                 u0_params({{"U1", 0}, {"eps1", 0}, {"B1", 0.06}}, {{"up", cmat({{0.1}})}, {"dn", cmat({{-0.05}})}}));
    // spinz = (n_up - n_dn)/2
    expect_resolvent(S, t, {{"up", cmat({{0.1 + 0.03}})}, {"dn", cmat({{-0.05 - 0.03}})}}, c, "SIAM QSZ");
  }
  {
    scratch_dir const models("models");
    std::ofstream(models.path / "side.m") << "def1ch[2];\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n";
    auto S       = make_solver((models.path / "side.m").string(), "QS", 2);
    auto const c = siam_chain();
    auto const h_loc = cmat({{-0.1, {0.08, 0.03}}, {{0.08, -0.03}, 0.05}});
    auto const t     = S.solve_chain(chain(S, c, {{0}}, false), u0_params({{"U1", 0}, {"Ua", 0}}, {{"imp", h_loc}}));
    expect_resolvent(S, t, {{"imp", h_loc}}, c, "side-coupled");
  }
}

// A dot a[] side-coupled to d[], at U != 0: the model Hint = U1 hubbard[d[]] + Ua hubbard[a[]] with h_loc against
// the built-in model SIDE (delta n + U/2 (n - 1)^2 on each dot, t hop[d[], a[]]), solved from the same chain and
// param. U/2 (n - 1)^2 = U hubbard - U/2 n + U/2, so h_loc has delta - U/2 on the diagonal and t off it; the energies
// differ by the constant. The expectation values and G of every element from the bins must agree.
// U = 0 in the matrix blocks of U1, SPSU2 and SPU1 (one and two orbitals, real and complex) and a side-coupled orbital
// in SPSU2: each element of G is its sign times the function of its spectrum
class NonInteractingMatrixBlocks : public ::testing::TestWithParam<long> {};

TEST_P(NonInteractingMatrixBlocks, Case) {
  auto const k = matrix_cases(false).at(GetParam());
  auto S       = make_solver(k.model, k.symtype, k.Nmax);
  expect_resolvent(S, run(S, k, false), k.himp, k.c, k.label);
}

INSTANTIATE_TEST_SUITE_P(SolveChain, NonInteractingMatrixBlocks, ::testing::Range(0L, long(matrix_cases(false).size())), case_name(false));

TEST(SolveChain, NonInteractingSideCoupledNambu) {
  scratch_dir const models("models-nambu");
  std::ofstream(models.path / "side.m") << "def1ch[2];\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n";
  auto S           = make_solver((models.path / "side.m").string(), "SPSU2", 2);
  auto const c     = nambu(siam_chain(), siam_chain(), {m1(0.03), m1(0.02), m1(0.01)});
  auto const h     = cmat({{-0.1, 0.08}, {0.08, 0.05}});
  auto const h_loc = spinor(h, minus_conj(h), cmat({{0, 0.02}, {0.02, 0.04}}));
  auto twist       = chain(S, c, {{0, 1}}, false, "nambu");
  twist.chain.anomalous_coupling = 3e-11;
  auto const t     = S.solve_chain(twist, u0_params({{"U1", 0}, {"Ua", 0}}, {{"nambu", h_loc}}));
  expect_resolvent(S, t, {{"nambu", h_loc}}, c, "side-coupled SPSU2");
  EXPECT_EQ(t.anomalous_coupling, 3e-11); // that of the chain
}

// U != 0: Σ = Σ_H + I - F_l G⁻¹ F_r from the bins (each element its sign times its spectrum) and the Hartree
// singlets against Σ = G₀⁻¹ - G⁻¹, G₀ the resolvent without Hint; both exact on a short chain with every state kept
class SelfEnergy : public ::testing::TestWithParam<long> {};

TEST_P(SelfEnergy, Case) {
  auto const k       = matrix_cases(true).at(GetParam());
  auto S             = make_solver(k.model, k.symtype, k.Nmax);
  auto const t       = run(S, k, true);
  long const N       = long(k.c.E.size()) - 1;
  auto const Sigma_H = hartree(S, t);
  double largest     = 0;
  for (auto const z : {dcomplex(0.3, 0.2), dcomplex(-0.5, 0.15), dcomplex(0.05, 0.3)}) {
    auto const G   = blocks_at(S, t, "G", z);
    auto const F_l = blocks_at(S, t, "F_l", z);
    auto const F_r = blocks_at(S, t, "F_r", z);
    auto const I   = blocks_at(S, t, "I", z);
    for (auto const &[block, g] : G) {
      cmatrix const g_inv = nda::linalg::inv(g);
      cmatrix const IFG   = Sigma_H.at(block) + I.at(block) - F_l.at(block) * g_inv * F_r.at(block);
      cmatrix const Dyson = nda::linalg::inv(resolvent(z, k.himp.at(block), S.chain_modes(), block, k.c, N)) - g_inv;
      largest             = std::max(largest, largest_abs(Dyson));
      EXPECT_LT(largest_abs(cmatrix(IFG - Dyson)), 1e-4 * (1 + largest_abs(Dyson))) << k.label << " " << block << " at z=" << z;
    }
  }
  EXPECT_GT(largest, 0.05) << k.label; // the interaction acts
}

INSTANTIATE_TEST_SUITE_P(SolveChain, SelfEnergy, ::testing::Range(0L, long(matrix_cases(true).size())), case_name(true));

TEST(SolveChain, SideCoupledAgainstSide) {
  scratch_dir const dir("side");
  std::ofstream(dir.path / "side.m") << "def1ch[2];\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n";
  auto S = make_solver((dir.path / "side.m").string(), "QS", 4);
  double const U = 0.3, delta = -0.12, t = 0.07;
  coefficients_t c{cmat({{0.31}}), {}, {}};
  for (int n = 0; n <= 4; ++n) {
    c.E.push_back(cmat({{std::pow(2.0, -0.5 * n) * 0.1 * std::cos(n + 1.0)}}));
    c.T.push_back(cmat({{std::pow(2.0, -0.5 * n) * 0.5}}));
  }
  auto const twist = chain(S, c, {{0}}, false);
  auto sp          = u0_params({{"U1", U}, {"Ua", U}}, {{"imp", cmat({{delta - U / 2, t}, {t, delta - U / 2}})}});
  sp.keep          = 1500;
  sp.keepenergy    = 8;
  auto const model = S.solve_chain(twist, sp);

  // The same param with model=SIDE and its parameters; without the operators of the model's Hint
  auto files = S.calculation(twist, sp);
  std::istringstream in(files.param.substr(files.param.find("[param]")));
  std::string param = "[extra]\nU=" + std::to_string(U) + "\ndelta=" + std::to_string(delta) + "\nt=" + std::to_string(t) + "\n", line;
  auto const uses_hint = [](std::string const &name) { return name.starts_with("self_") or name.starts_with("SigmaHartree"); };
  while (std::getline(in, line)) {
    if (line == "model=model.m") line = "model=SIDE";
    for (auto const *key : {"ops=", "specd="})
      if (line.starts_with(key)) {
        std::istringstream words(line.substr(std::string(key).size()));
        std::string word, kept = key;
        while (words >> word)
          if (not uses_hint(word) and word.find("-self_") == std::string::npos) kept += word + " ";
        line = kept;
      }
    param += line + "\n";
  }
  files.param = param;
  std::istringstream ops(files.operators);
  files.operators.clear();
  while (std::getline(ops, line))
    if (line.find("Hint") == std::string::npos) files.operators += line + "\n";
  auto const side = (dir.path / "builtin").string();
  std::filesystem::create_directories(side);
  write_calculation(side, files, twist.chain);
  nrg::generate_seed(side, side + "/seed.log");
  nrg::solve(side, side, side + "/solve.log");
  std::map<std::string, std::string> spectra;
  for (auto const &[name, file] : selected_spectra(options_t{}, S.correlator_table()))
    if (name.starts_with("A_") and name.find("-A_") != std::string::npos) spectra[name] = file;
  auto const builtin = read_twist(side, 1, spectra, true, false);

  for (auto const *name : {"n_d", "n_a", "n_d^2", "n_a^2", "hop0"})
    EXPECT_NEAR(model.customfdm.at(name), builtin.customfdm.at(name), 1e-8) << name;
  EXPECT_EQ(spectra.size(), 4u);
  for (auto const &[name, file] : spectra)
    for (auto const z : {dcomplex(0.02, 0.05), dcomplex(0.15, 0.2), dcomplex(-0.3, 0.1)}) {
      auto const a = from_bins(model.spectra.at(name), z), b = from_bins(builtin.spectra.at(name), z);
      EXPECT_LT(std::abs(a - b), 1e-8 * std::abs(b)) << name << " at z=" << z;
    }
}

// Σ_H from the Hartree singlets: for Hint = U12 n_d1 n_d2, Σ_H[0,0] = U12 <n_d2>, Σ_H[1,1] = U12 <n_d1> and
// Σ_H[0,1] = -(U12/2) Σ_σ <d2σ† d1σ>, with its imaginary part from a complex h_loc
TEST(SolveChain, Hartree) {
  scratch_dir const dir("hartree");
  std::ofstream(dir.path / "model.m") << "def2ch[2];\nimpuritybasis = {d[1], d[2]};\nHint = U12 nc[number[d[1]], number[d[2]]];\n";
  std::ofstream(dir.path / "modeloperators.m")
     << "X = hoppingElement[d[2], d[1], UP, UP] + hoppingElement[d[2], d[1], DO, DO];\n"
        "mtSingletOp[\"X_re\", Expand[(X + conj[X]) / 2]];\n"
        "mtSingletOp[\"X_im\", Expand[(X - conj[X]) / (2 I)]];\n";
  auto S = make_solver(dir.path.string(), "QS", 1);
  coefficients_t const c{diagonal({0.3, 0.25}), {diagonal({0.01, -0.02}), diagonal({0.0, 0.01})}, {diagonal({0.4, 0.35}), diagonal({0.2, 0.18})}};
  double const U12 = 0.5;
  auto const t     = S.solve_chain(chain(S, c, {{0}, {1}}, false),
                               u0_params({{"U12", U12}}, {{"imp", cmat({{-0.1, {0.05, 0.04}}, {{0.05, -0.04}, 0.02}})}}));
  auto const &v = t.customfdm;
  EXPECT_NEAR(v.at("SigmaHartree_d1"), U12 * v.at("n_d2"), 1e-10);
  EXPECT_NEAR(v.at("SigmaHartree_d2"), U12 * v.at("n_d1"), 1e-10);
  EXPECT_NEAR(v.at("SigmaHartree_d1_d2"), -U12 / 2 * v.at("X_re"), 1e-10);
  EXPECT_NEAR(v.at("SigmaHartree_d1_d2_im"), -U12 / 2 * v.at("X_im"), 1e-10);
  EXPECT_GT(std::abs(v.at("X_im")), 1e-3);
}

MAKE_MAIN
