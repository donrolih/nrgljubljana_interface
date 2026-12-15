// Orbital mixing in QS at U != 0 against an independent route: the two-orbital model of NRG Ljubljana's template
// two-orbital-qs (U1, U2, U12, J12 with spin flip and pair transfer, V12 between the orbitals) on one two-channel chain
// with off-diagonal V, E_n and T_n, solved by the interface (chain_file, the seed of nrginit++, the model's Hint and
// h_loc) and by the template with its X rungs (instantiate with rungs=true). The interface's param serves both, with
// the template's operators, so that the two runs keep the same states and bin the same way: every spectrum of the
// interface's correlator table (G, F_l, F_r, I, chi_NN, chi_SS) at complex frequencies from the bins, Σ_H against the
// template's Hartree operators and the occupations must agree to 1e-8.

#include <nrgljubljana_interface/nrg/chain.hpp>
#include <nrgljubljana_interface/nrg/output.hpp>
#include <nrgljubljana_interface/nrg/spectrum.hpp>
#include <nrgljubljana_interface/solver_core.hpp>

#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;
using dcomplex = std::complex<double>;
using cmatrix  = nda::matrix<dcomplex>;
namespace fs   = std::filesystem;

namespace {

  constexpr long nmax = 4;

  // The template's Hint, with the orbitals d[1], d[2] of the model
  std::string const model = R"(def2ch[2];
impuritybasis = {d[1], d[2]};
pairTransfer[i_, j_] := nc[d[CR, i, UP], d[CR, i, DO], d[AN, j, DO], d[AN, j, UP]];
Hint = U1 hubbard[d[1]] + U2 hubbard[d[2]] + (U12 - J12/2) nc[number[d[1]], number[d[2]]] - 2 J12 spinspin[d[1], d[2]] + J12 (pairTransfer[1, 2] + pairTransfer[2, 1]);
)";

  std::map<std::string, double> const interaction{{"U1", 0.4}, {"U2", 0.3}, {"U12", 0.2}, {"J12", 0.05}};
  double const eps1 = -0.2, eps2 = -0.1, V12 = 0.03;

  // A real symmetric 2 x 2 block
  cmatrix block(double a, double b, double off) {
    cmatrix m(2, 2);
    m(0, 0) = a;
    m(1, 1) = b;
    m(0, 1) = m(1, 0) = off;
    return m;
  }

  NRG::Workflow::ChainMatrix chain_matrix(cmatrix const &m) {
    NRG::Workflow::ChainMatrix c{2, 2, {}, {}};
    for (long i = 0; i < 2; ++i)
      for (long j = 0; j < 2; ++j) c.real.push_back(m(i, j).real());
    return c;
  }

  // Sites 0..nmax on the scale Λ^(-n/2), no symmetry between the channels
  nrg::wilson_chain_t interface_chain() {
    nrg::wilson_chain_t w;
    w.z           = 1;
    w.Lambda      = 2;
    w.bandrescale = 1;
    w.modes       = 2;
    w.nmax        = nmax;
    w.gauge       = "polar";
    w.complex     = false;
    w.V           = block(0.35, 0.21, 0.075);
    for (long n = 0; n <= nmax; ++n) {
      double const scale = std::pow(2.0, -0.5 * double(n));
      w.E.push_back(block(scale * 0.1 * std::cos(double(n) + 1.0), scale * 0.08 * std::sin(double(n) + 2.0), scale * (0.04 + 0.01 * double(n))));
      w.T.push_back(block(scale * 0.5, scale * 0.42, scale * (0.06 + 0.01 * double(n))));
    }
    w.blocks = {{0, 1}};
    return w;
  }

  NRG::Workflow::WilsonChain template_chain(nrg::wilson_chain_t const &w) {
    NRG::Workflow::WilsonChain c;
    c.channels    = 2;
    c.nmax        = unsigned(w.nmax);
    c.z           = w.z;
    c.Lambda      = w.Lambda;
    c.bandrescale = w.bandrescale;
    c.gauge       = "polar";
    c.V           = chain_matrix(w.V);
    for (auto const &E : w.E) c.E.push_back(chain_matrix(E));
    for (auto const &T : w.T) c.T.push_back(chain_matrix(T));
    return c;
  }

  // The interface's param for the template: its model, chain_file and tri lines removed, the template's operators
  // and levels, rungs=true (the energies are already unscaled, data_has_rescaled_energies=false)
  std::string template_param(std::string const &param) {
    std::istringstream in(param);
    std::ostringstream out;
    for (std::string line; std::getline(in, line);) {
      if (line.starts_with("model=") or line.starts_with("tri=") or line.starts_with("chain_file=")) continue;
      if (line.starts_with("ops=")) line = "ops=n_d1 n_d2 SigmaHartree11 SigmaHartree12 SigmaHartree21 SigmaHartree22";
      out << line << '\n';
      if (line == "[extra]") out << "eps1=" << eps1 << "\neps2=" << eps2 << "\nV12=" << V12 << '\n';
    }
    out << "rungs=true\n";
    return out.str();
  }

  dcomplex from_bins(nrg::spectrum_bins_t const &b, dcomplex z) {
    dcomplex g = 0;
    for (std::size_t k = 0; k < b.frequency.size(); ++k)
      g += dcomplex(b.weight[k], b.is_complex ? b.weight_imag[k] : 0.0) / (z - b.frequency[k]);
    return g;
  }

  // A fresh directory under the working directory, removed at the end of the test
  struct scratch_dir {
    fs::path path;
    explicit scratch_dir(std::string const &name) : path(fs::absolute("orbital_mixing-" + name)) {
      fs::remove_all(path);
      fs::create_directories(path);
    }
    ~scratch_dir() { fs::remove_all(path); }
  };

} // namespace

TEST(OrbitalMixing, TwoOrbitalsAgainstRungs) {
  scratch_dir const dir("rungs");
  auto const model_dir = dir.path / "model";
  fs::create_directories(model_dir);
  std::ofstream(model_dir / "model.m") << model;

  constr_params_t cp;
  cp.model   = model_dir.string();
  cp.symtype = "QS";
  solver_core S{cp};
  S.nrg_params.Nmax = nmax;
  S.nrg_params.emin = 1e-8;

  solve_params_t sp;
  sp.Lambda           = 2;
  sp.Tmin             = 0;
  sp.T                = 0.05;
  sp.bandrescale      = 1;
  sp.keep             = 400;
  sp.keepenergy       = 8;
  sp.model_parameters = interaction;
  sp.h_loc["imp"]     = block(eps1, eps2, V12);

  auto const w = interface_chain();
  twist_chain_t const chain{w, S.chain_modes()};
  auto const t = S.solve_chain(chain, sp);

  // The template route in its own directory
  auto const route = dir.path / "template";
  fs::create_directories(route / "scratch");
  std::ofstream(route / "param") << template_param(S.calculation(chain, sp).param);
  NRG::Workflow::instantiate({route.string(), "param", NRG_TEMPLATE_DIR "/two-orbital-qs", unsigned(nmax)}, template_chain(w), (route / "instantiate.log").string());
  NRG::Workflow::solve(route.string(), (route / "scratch").string(), (route / "solve.log").string());
  ASSERT_TRUE(fs::exists(route / "DONE"));

  // Every spectrum of the correlator table
  long compared = 0;
  for (auto const &[name, entries] : S.correlator_table().correlators)
    for (auto const &e : entries) {
      auto const file = route / nrg::spectrum_file(e.op1, e.op2, e.suffix, e.type.at(0));
      auto const reference = nrg::load_spectrum(file.string(), false);
      for (auto const z : {dcomplex(0.02, 0.05), dcomplex(0.15, 0.2), dcomplex(-0.3, 0.1)}) {
        auto const a = from_bins(t.spectra.at(e.nrg_name), z), b = from_bins(reference, z);
        EXPECT_LT(std::abs(a - b), 1e-8 * std::max(1.0, std::abs(b))) << name << " " << e.nrg_name << " at z=" << z;
      }
      ++compared;
    }
  EXPECT_GE(compared, 16);

  // Σ_H and the occupations
  auto const v = nrg::parse_final_values(nrg::read_text_file((route / "customfdm").string()));
  auto const &u = t.customfdm;
  EXPECT_NEAR(u.at("SigmaHartree_d1"), v.at("SigmaHartree11"), 1e-8);
  EXPECT_NEAR(u.at("SigmaHartree_d2"), v.at("SigmaHartree22"), 1e-8);
  EXPECT_NEAR(u.at("SigmaHartree_d1_d2"), v.at("SigmaHartree12"), 1e-8);
  EXPECT_NEAR(u.at("SigmaHartree_d1_d2"), v.at("SigmaHartree21"), 1e-8);
  EXPECT_NEAR(u.at("n_d1"), v.at("n_d1"), 1e-8);
  EXPECT_NEAR(u.at("n_d2"), v.at("n_d2"), 1e-8);
  // The orbitals mix: the off-diagonal Hartree term is not small
  EXPECT_GT(std::abs(u.at("SigmaHartree_d1_d2")), 1e-3);
}

MAKE_MAIN
