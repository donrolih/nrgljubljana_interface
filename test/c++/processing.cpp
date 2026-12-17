// From the bins and expectation values of a result to its Green's functions (solver/process.hpp), with constructed
// bins: where each element lands, the scaling of the spectrum types, complex bins, the sign of an entry, and the
// Hartree terms. No NRG run.

#include <nrgljubljana_interface/nrg/broadening.hpp>
#include <nrgljubljana_interface/solver/collect.hpp>
#include <nrgljubljana_interface/solver/process.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <complex>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;
using dcomplex = std::complex<double>;

namespace {

  correlator_entry_t entry(long i, long j, std::string const &op1, std::string const &op2, std::string const &type) {
    return {{"imp", i, j}, op1 + "-" + op2, op1, op2, "", type};
  }

  // A 2x2 block: G, F_l, F_r, I of every element, chi_NN of one, the Hartree terms of (0, 0), (0, 1), (1, 1)
  correlator_table_t table() {
    correlator_table_t t;
    t.gf = {{"imp", 2}};
    std::pair<char const *, char const *> const ops[] = {{"A", "A"}, {"self", "A"}, {"A", "self"}, {"self", "self"}};
    for (int k = 0; k < 4; ++k)
      for (long i = 0; i < 2; ++i)
        for (long j = 0; j < 2; ++j)
          t.correlators[gf_correlators[k]].push_back(
             entry(i, j, ops[k].first + std::to_string(i + 1), ops[k].second + std::to_string(j + 1), "d"));
    t.correlators["chi_NN"] = {entry(0, 0, "n1", "n1", "s")};
    t.hartree               = {{{"imp", 0, 0}, "SH1", ""}, {{"imp", 0, 1}, "SH12", "SH12_im"}, {{"imp", 1, 1}, "SH2", ""}};
    return t;
  }

  nrg::spectrum_bins_t bins(double frequency, dcomplex weight, bool complex) {
    if (complex) return {{frequency}, {weight.real()}, {weight.imag()}, true};
    return {{frequency}, {weight.real()}, {}, false};
  }

  // A result of one twist: G with Hermitian weights (G(0,0) at 0.1, G(1,1) at -0.1, G(0,1) = c at 0.1), F_l, F_r and
  // I zero, chi_NN 0.5 at 0.2; the expectation values of the Hartree terms
  result_t result(dcomplex c, bool complex, std::map<std::string, double> const &customfdm) {
    result_t r;
    r.options.correlators = std::vector<std::string>{"G", "F_l", "F_r", "I", "chi_NN"};
    r.correlator_table    = table();
    r.mesh                = triqs::mesh::refreq_log{1e-3, 1.0, 1.3};
    r.z                   = {1};
    twist_result_t t;
    t.z     = 1;
    t.param = complex ? "[param]\noptions=COMPLEX\nreim=true\n" : "[param]\n";
    t.spectra["A1-A1"] = bins(0.1, 0.5, complex);
    t.spectra["A2-A2"] = bins(-0.1, 0.5, complex);
    t.spectra["A1-A2"] = bins(0.1, c, complex);
    t.spectra["A2-A1"] = bins(0.1, std::conj(c), complex);
    for (auto const *name : {"F_l", "F_r", "I"})
      for (auto const &e : r.correlator_table.correlators.at(name)) t.spectra[e.nrg_name] = bins(0.1, 0, complex);
    t.spectra["n1-n1"] = bins(0.2, 0.5, complex);
    t.customfdm        = customfdm;
    r.twists.push_back(t);
    return r;
  }

  std::map<std::string, double> const hartree_values{{"SH1", 0.2}, {"SH12", 0.3}, {"SH12_im", 0.1}, {"SH2", -0.1}};

  dcomplex at(g_w_t const &g, long k, long i, long j) { return g[0].data()(k, i, j); }

} // namespace

TEST(Processing, IsComplexRun) {
  EXPECT_TRUE(is_complex_run("[param]\noptions=COMPLEX\n"));
  EXPECT_TRUE(is_complex_run("[param]\n  options=FOO COMPLEX\nreim=true\n"));
  EXPECT_FALSE(is_complex_run("[param]\noptions=COMPLEXX\n"));
  EXPECT_FALSE(is_complex_run("[param]\n# options=COMPLEX\n"));
  EXPECT_FALSE(is_complex_run("[param]\nreim=true\n"));
}

// The elements land in their places; fermionic Im = -π A, bosonic Im = A; a complex weight c gives c times the
// function of a real weight 1
TEST(Processing, Elements) {
  dcomplex const c{0.3, 0.4};
  auto r = result(c, true, hartree_values);
  process(r);
  auto const &G      = r.processed.at("G");
  auto const points  = r.mesh.points();
  nrg::broadening_t const b{r.solve_params.alpha, r.solve_params.T, r.solve_params.gamma};
  auto const at01    = bins(0.1, 1, false);
  auto const at_m01  = bins(-0.1, 1, false);
  auto const density = nrg::broaden({&at01}, points, b);
  auto const neg     = nrg::broaden({&at_m01}, points, b);
  for (long k = 0; k < long(points.size()); ++k) {
    auto const g01 = at(G, k, 0, 0) / 0.5; // the function of weight 1 at 0.1
    EXPECT_NEAR(at(G, k, 0, 0).imag(), -std::numbers::pi * 0.5 * density[k], 1e-10);
    EXPECT_NEAR(at(G, k, 1, 1).imag(), -std::numbers::pi * 0.5 * neg[k], 1e-10);
    EXPECT_COMPLEX_NEAR(at(G, k, 0, 1), c * g01, 1e-10);
    EXPECT_COMPLEX_NEAR(at(G, k, 1, 0), std::conj(c) * g01, 1e-10);
  }
  auto const &chi    = r.processed.at("chi_NN");
  auto const at02    = bins(0.2, 1, false);
  auto const chi_ref = nrg::broaden({&at02}, points, b);
  for (long k = 0; k < long(points.size()); ++k) EXPECT_NEAR(chi[0].data()(k, 0, 0).imag(), 0.5 * chi_ref[k], 1e-10);

  // The same weights, real, give the same G(0,0)
  auto s = result(c.real(), false, {{"SH1", 0.2}, {"SH12", 0.3}, {"SH2", -0.1}});
  process(s);
  for (long k = 0; k < long(points.size()); ++k) EXPECT_COMPLEX_NEAR(at(s.processed.at("G"), k, 0, 0), at(G, k, 0, 0), 1e-10);
}

// An entry with the sign -1 gives minus the element of the same bins (between a particle and a hole of a Nambu block)
TEST(Processing, Sign) {
  dcomplex const c{0.3, 0.4};
  auto r = result(c, true, hartree_values);
  auto s = r;
  for (auto &e : s.correlator_table.correlators.at("G"))
    if (e.element.i != e.element.j) e.sign = -1;
  process(r);
  process(s);
  auto const &G = r.processed.at("G");
  auto const &H = s.processed.at("G");
  for (long k = 0; k < long(r.mesh.size()); ++k) {
    EXPECT_COMPLEX_NEAR(at(H, k, 0, 0), at(G, k, 0, 0), 1e-14);
    EXPECT_COMPLEX_NEAR(at(H, k, 1, 1), at(G, k, 1, 1), 1e-14);
    EXPECT_COMPLEX_NEAR(at(H, k, 0, 1), -at(G, k, 0, 1), 1e-14);
    EXPECT_COMPLEX_NEAR(at(H, k, 1, 0), -at(G, k, 1, 0), 1e-14);
  }
}

// Σ_H from the expectation values: (0, 1) with its imaginary part in a complex run, (1, 0) its conjugate; with F_l,
// F_r and I zero, Σ = Σ_H
TEST(Processing, Hartree) {
  auto r = result({0.3, 0.4}, true, hartree_values);
  process(r);
  auto const &H     = r.processed.at("SigmaHartree");
  auto const &Sigma = r.processed.at("Sigma");
  for (long k : {0L, long(r.mesh.size()) / 2}) {
    EXPECT_COMPLEX_NEAR(at(H, k, 0, 0), 0.2, 1e-14);
    EXPECT_COMPLEX_NEAR(at(H, k, 0, 1), dcomplex(0.3, 0.1), 1e-14);
    EXPECT_COMPLEX_NEAR(at(H, k, 1, 0), dcomplex(0.3, -0.1), 1e-14);
    EXPECT_COMPLEX_NEAR(at(H, k, 1, 1), -0.1, 1e-14);
    for (long i = 0; i < 2; ++i)
      for (long j = 0; j < 2; ++j) EXPECT_COMPLEX_NEAR(at(Sigma, k, i, j), at(H, k, i, j), 1e-12);
  }

  // A real run has no imaginary part and needs no _im value
  auto s = result(0.3, false, {{"SH1", 0.2}, {"SH12", 0.3}, {"SH2", -0.1}});
  process(s);
  EXPECT_COMPLEX_NEAR(at(s.processed.at("SigmaHartree"), 0, 0, 1), 0.3, 1e-14);
  EXPECT_COMPLEX_NEAR(at(s.processed.at("SigmaHartree"), 0, 1, 0), 0.3, 1e-14);

  // A complex run without it is an error
  auto t = result({0.3, 0.4}, true, {{"SH1", 0.2}, {"SH12", 0.3}, {"SH2", -0.1}});
  try {
    process(t);
    ADD_FAILURE() << "no error without SH12_im";
  } catch (std::runtime_error const &e) { EXPECT_NE(std::string(e.what()).find("SH12_im"), std::string::npos) << e.what(); }
}

// The Hermiticity of the spectral matrix of G: 0 for Hermitian weights; G(1, 0) at half the conjugate of G(0, 1)
// departs by |c| / 4 relative to the largest element 0.5, an imaginary weight on the diagonal by its size relative
// to the largest element; with symmetrize_spectra the elements are those of the Hermitian part, and the result
// records the departure before it
TEST(Processing, SpectralHermiticity) {
  dcomplex const c{0.3, 0.4}; // |c| = 0.5
  auto r = result(c, true, hartree_values);
  process(r);
  EXPECT_LT(r.spectral_hermiticity_deviation, 1e-15);

  auto s = result(c, true, hartree_values);
  s.twists[0].spectra["A2-A1"] = bins(0.1, 0.5 * std::conj(c), true);
  auto t = s;
  process(s);
  EXPECT_NEAR(s.spectral_hermiticity_deviation, 0.25, 1e-12);
  t.options.symmetrize_spectra = true;
  process(t);
  EXPECT_NEAR(t.spectral_hermiticity_deviation, 0.25, 1e-12);
  auto const &G = r.processed.at("G"), &H = t.processed.at("G");
  for (long k = 0; k < long(r.mesh.size()); ++k) {
    auto const g = at(G, k, 0, 1) / c; // the function of weight 1 at 0.1
    EXPECT_COMPLEX_NEAR(at(H, k, 0, 1), 0.75 * c * g, 1e-12);
    EXPECT_COMPLEX_NEAR(at(H, k, 1, 0), 0.75 * std::conj(c) * g, 1e-12);
    EXPECT_COMPLEX_NEAR(at(H, k, 0, 0), at(G, k, 0, 0), 1e-12);
  }
  EXPECT_BLOCK_GF_NEAR(broaden(t, "G"), t.processed.at("G"), 0.0); // broaden again follows the option of the result

  auto u = result(c, true, hartree_values);
  u.twists[0].spectra["A1-A1"] = bins(0.1, dcomplex{0.5, 0.05}, true);
  auto v = u;
  process(u);
  EXPECT_NEAR(u.spectral_hermiticity_deviation, 0.05 / std::abs(dcomplex{0.5, 0.05}), 1e-12); // the largest element is |0.5 + 0.05i|
  v.options.symmetrize_spectra = true;
  process(v);
  for (long k = 0; k < long(r.mesh.size()); ++k) EXPECT_COMPLEX_NEAR(at(v.processed.at("G"), k, 0, 0), at(G, k, 0, 0), 1e-12);
}

// The mesh check of the broadening, σ = gamma T = 2e-4: a warning for σ/2 < mesh_min < 100 σ only
TEST(Processing, BroadeningMeshWarning) {
  auto const warning = [](double mesh_min) { return broadening_mesh_warning(triqs::mesh::refreq_log{mesh_min, 1.0, 1.1}, 1e-3, 0.2); };
  EXPECT_EQ(warning(5e-5), "");
  EXPECT_NE(warning(1e-3).find("between gamma T / 2 = 0.0001 and 100 gamma T = 0.02"), std::string::npos) << warning(1e-3);
  EXPECT_NE(warning(1e-2), "");
  EXPECT_EQ(warning(3e-2), "");
}

// Complex and real bins of one correlator in different twists are refused
TEST(Processing, MixedTwists) {
  auto r = result(0.3, false, {{"SH1", 0.2}, {"SH12", 0.3}, {"SH2", -0.1}});
  auto t = result(0.3, true, hartree_values).twists[0];
  t.z    = 0.5;
  r.twists.push_back(t);
  r.z = {1, 0.5};
  try {
    process(r);
    ADD_FAILURE() << "no error";
  } catch (std::runtime_error const &e) {
    EXPECT_NE(std::string(e.what()).find("complex in some twists"), std::string::npos) << e.what();
  }
}

MAKE_MAIN
