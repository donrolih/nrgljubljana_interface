// The NRG parameter file of a solve and how the options set it (solver/param_file.hpp)

#include <gtest/gtest.h>

#include <nrgljubljana_interface/nrg/parameter_file.hpp>
#include <nrgljubljana_interface/solver/param_file.hpp>

#include <iterator>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;

namespace {

  correlator_entry_t entry(std::string const &block, std::string const &op1, std::string const &op2, std::string const &suffix,
                           std::string const &type) {
    return {{block, 0, 0}, op1 + "-" + op2 + (suffix.empty() ? "" : "-" + suffix), op1, op2, suffix, type};
  }

  // The correlators of the SIAM in QS
  correlator_table_t siam_qs() {
    return {{{"imp", 1}},
            {"n_d", "n_d^2", "hop0"},
            {{"G", {entry("imp", "A_d", "A_d", "", "d")}},
             {"F_l", {entry("imp", "self_d", "A_d", "", "d")}},
             {"F_r", {entry("imp", "A_d", "self_d", "", "d")}},
             {"I", {entry("imp", "self_d", "self_d", "", "d")}},
             {"chi_NN", {entry("imp", "n_d", "n_d", "", "s")}},
             {"chi_SS", {entry("imp", "sigma_d", "sigma_d", "", "t")}}},
            {{{"imp", 0, 0}, "SigmaHartree"}}};
  }

  // The correlators of the SIAM in QSZ: the doublet spectra per spin
  correlator_table_t siam_qsz() {
    return {{{"up", 1}, {"dn", 1}},
            {"n_d", "SZd"},
            {{"G", {entry("dn", "A_d", "A_d", "d", "d"), entry("up", "A_d", "A_d", "u", "d")}},
             {"chi_NN", {entry("imp", "n_d", "n_d", "", "s")}},
             {"chi_SS", {entry("imp", "SZd", "SZd", "", "s")}}},
            {{{"up", 0, 0}, "SigmaHartree-u"}, {{"dn", 0, 0}, "SigmaHartree-d"}}};
  }

  // The names of a list value, without their order (NRG matches list entries by name)
  std::set<std::string> names(std::string const &list) {
    std::istringstream ss(list);
    return {std::istream_iterator<std::string>{ss}, std::istream_iterator<std::string>{}};
  }

  struct rendered_t {
    constr_params_t cp;
    nrg_params_t np;
    nrg::parameter_sections_t file; // the rendered parameter file, parsed
  };

  rendered_t render(correlator_table_t const &t, options_t const &r, nrg_params_t np = {}, std::optional<chain_file_route_t> route = {}) {
    constr_params_t cp;
    solve_params_t sp;
    sp.model_parameters = {{"U1", 0.5}, {"eps1", -0.25}};
    auto const lists    = apply_options(r, t, np);
    return {cp, np, nrg::read_parameter_sections(render_param_file(cp, sp, np, lists, route), "param")};
  }

} // namespace

TEST(ParamRendering, DefaultOptions) {
  auto const t = siam_qs();
  auto const r = render(t, {});
  auto const &p = r.file.at("param");
  EXPECT_EQ(names(p.at("specd")), names("A_d-A_d self_d-A_d A_d-self_d self_d-self_d"));
  EXPECT_EQ(names(p.at("specs")), names("n_d-n_d"));
  EXPECT_EQ(names(p.at("spect")), names("sigma_d-sigma_d"));
  EXPECT_EQ(p.at("specq"), "");
  EXPECT_EQ(p.at("specot"), "");
  EXPECT_EQ(p.at("fdm"), "true");
  EXPECT_EQ(p.at("fdmexpv"), "true");
  EXPECT_EQ(p.at("dmnrg"), "false");
  EXPECT_EQ(p.at("cfs"), "false");
  EXPECT_EQ(p.at("savebins"), "true");
  EXPECT_EQ(p.at("dumpannotated"), "0");
  EXPECT_EQ(names(p.at("ops")), names("n_d n_d^2 hop0 A_d self_d sigma_d SigmaHartree"));
  EXPECT_EQ(p.at("model"), "SIAM");
  EXPECT_EQ(p.at("symtype"), "QS");
  EXPECT_EQ(r.file.at("extra").at("U1"), "0.5");
  EXPECT_EQ(r.file.at("extra").at("eps1"), "-0.25");
}

TEST(ParamRendering, ForwardOnly) {
  auto const t = siam_qs();
  nrg_params_t np;
  np.dmnrg = true;
  np.cfs   = true;
  options_t req;
  req.fdm      = false;
  req.energies = 20;
  auto const p = render(t, req, np).file.at("param");
  for (auto const *key : {"fdm", "fdmexpv", "dmnrg", "cfs", "savebins"}) EXPECT_EQ(p.at(key), "false") << key;
  for (auto const *key : {"specs", "specd", "spect", "specq", "specot"}) EXPECT_EQ(p.at(key), "") << key;
  EXPECT_EQ(p.at("dumpannotated"), "20");
}

TEST(ParamRendering, SubsetOfCorrelators) {
  auto const t = siam_qs();
  options_t req;
  req.correlators = std::vector<std::string>{"G", "chi_NN"};
  auto const p    = render(t, req).file.at("param");
  EXPECT_EQ(p.at("specd"), "A_d-A_d");
  EXPECT_EQ(p.at("specs"), "n_d-n_d");
  EXPECT_EQ(p.at("spect"), "");
  EXPECT_EQ(p.at("savebins"), "true");
  // The operators of G and the expectation values; no Hartree singlet without Σ
  EXPECT_EQ(names(p.at("ops")), names("n_d n_d^2 hop0 A_d"));
}

// The imaginary part of an off-diagonal Hartree term is requested only in a complex run
TEST(ParamRendering, HartreeImaginaryPart) {
  auto t = siam_qs();
  t.hartree.push_back({{"imp", 0, 1}, "SigmaHartree_d_a", "SigmaHartree_d_a_im"});
  nrg_params_t np;
  EXPECT_EQ(names(apply_options({}, t, np).ops), names("n_d n_d^2 hop0 A_d self_d sigma_d SigmaHartree SigmaHartree_d_a"));
  EXPECT_EQ(names(apply_options({}, t, np, true).ops),
            names("n_d n_d^2 hop0 A_d self_d sigma_d SigmaHartree SigmaHartree_d_a SigmaHartree_d_a_im"));
  options_t req;
  req.correlators = std::vector<std::string>{"G"};
  EXPECT_EQ(names(apply_options(req, t, np, true).ops), names("n_d n_d^2 hop0 A_d"));
}

TEST(ParamRendering, FdmWithoutCorrelators) {
  auto const t = siam_qs();
  nrg_params_t np;
  np.fdmexpv = false; // the options decide
  options_t req;
  req.correlators = std::vector<std::string>{};
  auto const p    = render(t, req, np).file.at("param");
  EXPECT_EQ(p.at("fdm"), "true");
  EXPECT_EQ(p.at("fdmexpv"), "true");
  EXPECT_EQ(p.at("savebins"), "false");
  EXPECT_EQ(p.at("specd"), "");
  EXPECT_EQ(names(p.at("ops")), names("n_d n_d^2 hop0"));
}

TEST(ParamRendering, ChainFileRoute) {
  auto const t     = siam_qs();
  auto const plain = render(t, {}).file.at("param");
  EXPECT_FALSE(plain.contains("chain_file"));
  EXPECT_FALSE(plain.contains("options"));

  auto const real = render(t, {}, {}, chain_file_route_t{}).file.at("param");
  EXPECT_EQ(real.at("model"), "model.m");
  EXPECT_EQ(real.at("tri"), "none");
  EXPECT_EQ(real.at("chain_file"), "chain.dat");
  EXPECT_FALSE(real.contains("options"));
  EXPECT_EQ(real.at("reim"), "false");

  auto const complex = render(t, {}, {}, chain_file_route_t{.complex = true}).file.at("param");
  EXPECT_EQ(complex.at("options"), "COMPLEX");
  EXPECT_EQ(complex.at("reim"), "true");
}

TEST(ParamRendering, EnergiesZeroKeepsLowLevelValue) {
  auto const t = siam_qs();
  nrg_params_t np;
  np.dumpannotated = 5;
  EXPECT_EQ(render(t, {}, np).file.at("param").at("dumpannotated"), "5");
}

TEST(ParamRendering, PolarizedSpectra) {
  auto const t = siam_qsz();
  options_t req;
  req.correlators = std::vector<std::string>{"G", "chi_SS"};
  auto const p    = render(t, req).file.at("param");
  EXPECT_EQ(names(p.at("specd")), names("A_d-A_d-u A_d-A_d-d"));
  EXPECT_EQ(p.at("specs"), "SZd-SZd");
}

TEST(ParamRendering, TwistValues) {
  EXPECT_EQ(twist_values({}, 4), (std::vector<double>{0.25, 0.5, 0.75, 1.0}));
  EXPECT_EQ(twist_values({.z = {1.0}}, 4), (std::vector<double>{1.0}));
  EXPECT_TRUE(complete_z_average(twist_values({}, 4), 4));
  EXPECT_TRUE(complete_z_average({1.0, 0.5}, 2));
  EXPECT_FALSE(complete_z_average({1.0}, 2));
  EXPECT_FALSE(complete_z_average({0.25, 1.0}, 2));
  EXPECT_TRUE(complete_z_average({1.0}, 1));
}

TEST(ParamRendering, Method) {
  solve_params_t sp;
  EXPECT_FALSE(check_method(sp, {}));
  sp.method = "fdm";
  EXPECT_TRUE(check_method(sp, {}));
  EXPECT_THROW(check_method(sp, {.fdm = false}), std::invalid_argument);
  sp.method = "dmnrg";
  EXPECT_THROW(check_method(sp, {}), std::invalid_argument);
}
