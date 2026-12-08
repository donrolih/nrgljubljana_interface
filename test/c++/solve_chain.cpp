// One twist through the calculation directory, the seed and NRG Ljubljana (solve_chain): the expectation values of
// the SIAM at particle-hole symmetry, with the level in the model's Heps or in h_loc; at U = 0 G from the bins against
// the exact resolvent of the chain; the Hartree terms against identities of the expectation values; a side-coupled
// model at U != 0 against NRG Ljubljana's built-in model SIDE.

#include <nrgljubljana_interface/nrg/chain.hpp>
#include <nrgljubljana_interface/solver/calculation.hpp>
#include <nrgljubljana_interface/solver/collect.hpp>
#include <nrgljubljana_interface/solver_core.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <nda/linalg.hpp>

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

  twist_chain_t chain(solver_core const &S, coefficients_t const &c, std::vector<std::vector<long>> const &blocks, bool complex) {
    nrg::wilson_chain_t w;
    w.z           = 1;
    w.Lambda      = 2;
    w.bandrescale = 1;
    w.modes       = c.V.extent(0);
    w.nmax        = long(c.E.size()) - 1;
    w.gauge       = "polar";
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

  // G of every element of every block from the bins against the resolvent; F_l, F_r and I zero
  void expect_resolvent(solver_core &S, twist_result_t const &t, std::map<std::string, cmatrix> const &himp, coefficients_t const &c,
                        std::string const &label) {
    long const N = long(c.E.size()) - 1;
    for (auto const z : {dcomplex(0.3, 0.2), dcomplex(-0.5, 0.1), dcomplex(0.05, 0.3), dcomplex(1.0, 0.5)}) {
      std::map<std::string, cmatrix> exact;
      for (auto const &[block, h] : himp) exact[block] = resolvent(z, h, S.chain_modes(), block, c, N);
      for (auto const &e : S.correlator_table().correlators.at("G"))
        EXPECT_LT(std::abs(from_bins(t.spectra.at(e.nrg_name), z) - exact.at(e.element.block)(e.element.i, e.element.j)), 1e-4)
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

  solver_core make_solver(std::string const &model, std::string const &symtype, int Nmax) {
    constr_params_t cp;
    cp.model   = model;
    cp.symtype = symtype;
    solver_core S{cp};
    S.nrg_params.Nmax = Nmax;
    return S;
  }

  cmatrix diagonal(std::vector<dcomplex> const &d) {
    cmatrix m = cmatrix::zeros({long(d.size()), long(d.size())});
    for (long k = 0; k < long(d.size()); ++k) m(k, k) = d[k];
    return m;
  }

  // A fresh directory under the working directory, removed at the end of the test
  struct scratch_dir {
    std::filesystem::path path;
    explicit scratch_dir(std::string const &name) : path(std::filesystem::absolute("solve_chain-" + name)) {
      std::filesystem::remove_all(path);
      std::filesystem::create_directories(path);
    }
    ~scratch_dir() { std::filesystem::remove_all(path); }
  };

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
    auto S = make_solver("SIAM", "QS", 2);
    coefficients_t const c{cmat({{0.3}}), {cmat({{0.01}}), cmat({{-0.02}}), cmat({{0.005}})}, {cmat({{0.4}}), cmat({{0.2}}), cmat({{0.1}})}};
    auto const t = S.solve_chain(chain(S, c, {{0}}, false), u0_params({{"U1", 0}, {"eps1", -0.1}}, {{"imp", cmat({{0.05}})}}));
    expect_resolvent(S, t, {{"imp", cmat({{-0.05}})}}, c, "SIAM QS");
  }
  coefficients_t const mixed{cmat({{0.3, {0.05, 0.02}}, {{-0.04, 0.01}, 0.25}}),
                             {cmat({{0.01, {0.02, 0.01}}, {{0.02, -0.01}, -0.03}}), cmat({{-0.02, {0.015, -0.01}}, {{0.015, 0.01}, 0.01}})},
                             {cmat({{0.4, {0, 0.03}}, {0.01, 0.35}}), cmat({{0.2, 0.01}, {{0, 0.02}, 0.18}})}};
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
    auto S = make_solver((models.path / "side.m").string(), "QS", 2);
    coefficients_t const c{cmat({{0.3}}), {cmat({{0.01}}), cmat({{-0.02}}), cmat({{0.005}})}, {cmat({{0.4}}), cmat({{0.2}}), cmat({{0.1}})}};
    auto const h_loc = cmat({{-0.1, {0.08, 0.03}}, {{0.08, -0.03}, 0.05}});
    auto const t     = S.solve_chain(chain(S, c, {{0}}, false), u0_params({{"U1", 0}, {"Ua", 0}}, {{"imp", h_loc}}));
    expect_resolvent(S, t, {{"imp", h_loc}}, c, "side-coupled");
  }
}

// A dot a[] side-coupled to d[], at U != 0: the model Hint = U1 hubbard[d[]] + Ua hubbard[a[]] with h_loc against
// the built-in model SIDE (delta n + U/2 (n - 1)^2 on each dot, t hop[d[], a[]]), solved from the same chain and
// param. U/2 (n - 1)^2 = U hubbard - U/2 n + U/2, so h_loc has delta - U/2 on the diagonal and t off it; the energies
// differ by the constant. The expectation values and G of every element from the bins must agree.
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
