// Solve options and results (solver/options.hpp, solver/result.hpp): validation and HDF5 round trips

#include <nrgljubljana_interface/solver/options.hpp>
#include <nrgljubljana_interface/solver/result.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <h5/h5.hpp>

#include <stdexcept>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;

namespace {

  correlator_entry_t entry(std::string const &op1, std::string const &op2, std::string const &type) {
    return {{"imp", 0, 0}, op1 + "-" + op2, op1, op2, "", type};
  }

  // The SIAM in QS: G, F_l, F_r, I and chi_NN
  correlator_table_t const table{{{"imp", 1}},
                                 {"n_d", "A_d", "self_d", "sigma_d", "SigmaHartree"},
                                 {{"G", {entry("A_d", "A_d", "d")}},
                                  {"F_l", {entry("self_d", "A_d", "d")}},
                                  {"F_r", {entry("A_d", "self_d", "d")}},
                                  {"I", {entry("self_d", "self_d", "d")}},
                                  {"chi_NN", {entry("n_d", "n_d", "s")}}},
                                 {{{"imp", 0, 0}, "SigmaHartree"}}};

  // The error message of validate_options, or "" if the options are valid
  std::string error_of(options_t const &r) {
    try {
      validate_options(r, table);
    } catch (std::invalid_argument const &e) { return e.what(); }
    return {};
  }

  bool contains(std::string const &s, std::string const &part) { return s.find(part) != std::string::npos; }

  using names = std::vector<std::string>;

} // namespace

// ---- Validation ----

TEST(Options, DefaultsAreValid) {
  EXPECT_EQ(error_of({}), "");
  EXPECT_EQ(selected_correlators({}, table), (names{"F_l", "F_r", "G", "I", "chi_NN"}));
}

TEST(Options, UnsetCorrelatorsFollowFdm) {
  options_t r;
  r.fdm = false;
  EXPECT_EQ(error_of(r), "");
  EXPECT_TRUE(selected_correlators(r, table).empty());
  r.correlators = names{};
  EXPECT_EQ(error_of(r), "");
}

TEST(Options, CorrelatorsNeedFdm) {
  options_t r;
  r.fdm         = false;
  r.correlators = names{"G"};
  EXPECT_TRUE(contains(error_of(r), "correlators require fdm=true"));
}

TEST(Options, Correlators) {
  options_t r;
  r.correlators = names{"G", "chi_NN"};
  EXPECT_EQ(error_of(r), "");
  EXPECT_EQ(selected_correlators(r, table), (names{"G", "chi_NN"}));
  r.correlators = names{"G", "chi_SS"};
  EXPECT_TRUE(contains(error_of(r), "unknown correlator \"chi_SS\""));
  r.correlators = names{"G", "G"};
  EXPECT_TRUE(contains(error_of(r), "correlator \"G\" given twice"));
  r.correlators = names{"A_d-A_d"}; // NRG correlator strings are not correlator names
  EXPECT_TRUE(contains(error_of(r), "unknown correlator"));
}

TEST(Options, BroadenAndBins) {
  options_t r;
  r.broaden = false;
  EXPECT_EQ(error_of(r), "");
  r.keep_bins = false;
  EXPECT_TRUE(contains(error_of(r), "broaden=false requires keep_bins=true"));
  r.broaden = true;
  EXPECT_EQ(error_of(r), "");
}

TEST(Options, EnergiesAndZ) {
  options_t r;
  r.energies = -1;
  EXPECT_TRUE(contains(error_of(r), "energies must not be negative"));
  r.energies = 10;
  r.z        = {1.0};
  EXPECT_EQ(error_of(r), "");
  r.z = {0.25, 0.5, 1.0};
  EXPECT_EQ(error_of(r), "");
  for (double z : {0.0, -0.5, 1.5}) {
    r.z = {0.5, z};
    EXPECT_TRUE(contains(error_of(r), "is outside (0, 1]")) << z;
  }
  r.z = {0.5, 0.5};
  EXPECT_TRUE(contains(error_of(r), "given twice"));
}

// ---- HDF5 ----

TEST(Options, H5RoundTrip) {
  options_t r;
  r.fdm          = true;
  r.correlators  = names{"G", "chi_NN"};
  r.broaden      = false;
  r.energies     = 7;
  r.z            = {0.5, 1.0};
  r.keep_workdir = true;
  {
    h5::file f("options.h5", 'w');
    h5_write(f, "r", r);
    h5_write(f, "default", options_t{});
    h5_write(f, "none", options_t{.correlators = names{}});
  }
  h5::file f("options.h5", 'r');
  EXPECT_EQ(h5::read<options_t>(f, "r"), r);
  EXPECT_EQ(h5::read<options_t>(f, "default"), options_t{}); // unset correlators stay unset
  EXPECT_EQ(h5::read<options_t>(f, "none"), options_t{.correlators = names{}});
}

namespace {

  result_t sample_result() {
    result_t r;
    r.options.correlators = names{"G"};
    r.options.energies    = 2;
    r.solve_params.T      = 1e-3;
    r.solve_params.Nz     = 2;
    r.solve_params.model_parameters = {{"U1", 0.5}, {"eps1", -0.25}};
    r.nrg_params.bins     = 50;
    r.model               = "SIAM";
    r.symtype             = "QS";
    r.correlator_table    = table;
    r.nrg_revision        = "donrolih/nrgljubljana@c928cc55";
    r.z                   = {0.5, 1.0};
    r.complete_z_average  = true;
    r.Gamma_projected_points   = 3;
    r.Gamma_largest_violation  = 2e-3;
    r.Gamma_symmetry_deviation = 4e-12;
    r.h_loc_symmetry_deviation = 5e-13;
    for (double z : r.z) {
      twist_result_t t;
      t.z     = z;
      t.param = "[param]\nz=" + std::to_string(z) + "\n";
      t.spectra["A_d-A_d"] = nrg::spectrum_bins_t{{-0.1, 0.1}, {0.4, 0.6 * z}, {}, false};
      t.spectra["x-x"]     = nrg::spectrum_bins_t{{0.2}, {1.0}, {-0.5}, true};
      t.custom             = {{"T", "<n_d>"}, nda::array<double, 2>{{1.0, 0.9}, {0.5, 1.0 * z}}};
      t.td                 = {{"T", "E"}, nda::array<double, 2>{{1.0, -0.3}}};
      t.customfdm          = {{"n_d", z}};
      t.tdfdm              = {{"F", -z}};
      t.energy_flow        = {{{0.0, {{0, 1}}, 1}, {0.4, {{-1, 2}, {1, 2}}, 4}}, {}, {{0.1, {{0, 3}}, 3}}};
      t.anomalous_coupling = 1e-11 * z;
      r.twists.push_back(t);
    }
    r.expv  = {{"n_d", 0.75}};
    r.tdfdm = {{"F", -0.75}};
    auto mesh = triqs::mesh::refreq_log{1e-3, 1.0, 1.5};
    r.mesh    = mesh;
    g_w_t g{mesh, {{"imp", 1}}};
    for (auto w : mesh) g[0][w](0, 0) = 1.0 / (double(w) + 0.1i);
    r.processed["G"]     = g;
    r.processed["Sigma"] = g;
    return r;
  }

  void expect_same(result_t const &a, result_t const &b, bool with_bins) {
    EXPECT_EQ(a.options, b.options);
    EXPECT_EQ(a.solve_params.T, b.solve_params.T);
    EXPECT_EQ(a.solve_params.Nz, b.solve_params.Nz);
    EXPECT_EQ(a.solve_params.model_parameters, b.solve_params.model_parameters);
    EXPECT_EQ(a.nrg_params.bins, b.nrg_params.bins);
    EXPECT_EQ(a.model, b.model);
    EXPECT_EQ(a.symtype, b.symtype);
    EXPECT_EQ(a.correlator_table, b.correlator_table);
    EXPECT_EQ(a.nrg_revision, b.nrg_revision);
    EXPECT_EQ(a.mesh, b.mesh);
    EXPECT_EQ(a.z, b.z);
    EXPECT_EQ(a.complete_z_average, b.complete_z_average);
    EXPECT_EQ(a.Gamma_projected_points, b.Gamma_projected_points);
    EXPECT_EQ(a.Gamma_largest_violation, b.Gamma_largest_violation);
    EXPECT_EQ(a.Gamma_symmetry_deviation, b.Gamma_symmetry_deviation);
    EXPECT_EQ(a.h_loc_symmetry_deviation, b.h_loc_symmetry_deviation);
    ASSERT_EQ(a.twists.size(), b.twists.size());
    for (std::size_t k = 0; k < a.twists.size(); ++k) {
      auto const &s = a.twists[k], &t = b.twists[k];
      EXPECT_EQ(s.z, t.z);
      EXPECT_EQ(s.param, t.param);
      if (with_bins)
        EXPECT_EQ(s.spectra, t.spectra);
      else
        EXPECT_TRUE(t.spectra.empty());
      EXPECT_EQ(s.custom.columns, t.custom.columns);
      EXPECT_ARRAY_EQ(s.custom.values, t.custom.values);
      EXPECT_EQ(s.td.columns, t.td.columns);
      EXPECT_ARRAY_EQ(s.td.values, t.td.values);
      EXPECT_EQ(s.customfdm, t.customfdm);
      EXPECT_EQ(s.tdfdm, t.tdfdm);
      EXPECT_EQ(s.energy_flow, t.energy_flow);
      EXPECT_EQ(s.anomalous_coupling, t.anomalous_coupling);
    }
    EXPECT_EQ(a.expv, b.expv);
    EXPECT_EQ(a.tdfdm, b.tdfdm);
    ASSERT_EQ(a.processed.size(), b.processed.size());
    for (auto const &[name, g] : a.processed) EXPECT_BLOCK_GF_NEAR(g, b.processed.at(name), 0.0);
  }

} // namespace

TEST(CorrelatorTable, H5RoundTrip) {
  auto polarized = table;
  polarized.correlators["G"].push_back({{"dn", 0, 0}, "A_d-A_d-d", "A_d", "A_d", "d", "d"});
  polarized.correlators["G"].push_back({{"nambu", 0, 1}, "A_d-Ac_d", "A_d", "Ac_d", "", "d", -1});
  polarized.hartree.push_back({{"imp", 0, 1}, "SigmaHartree_d1_d2", "SigmaHartree_d1_d2_im"});
  {
    h5::file f("correlator_table.h5", 'w');
    h5_write(f, "table", polarized);
    h5_write(f, "empty", correlator_table_t{});
    // A table written before the signs existed
    h5_write(f, "unsigned", polarized);
    h5::group(f).open_group("unsigned").open_group("correlators").unlink("sign");
  }
  h5::file f("correlator_table.h5", 'r');
  EXPECT_EQ(h5::read<correlator_table_t>(f, "table"), polarized);
  EXPECT_EQ(h5::read<correlator_table_t>(f, "empty"), correlator_table_t{});
  auto with_plus = polarized;
  for (auto &[name, entries] : with_plus.correlators)
    for (auto &e : entries) e.sign = 1;
  EXPECT_EQ(h5::read<correlator_table_t>(f, "unsigned"), with_plus);
}

TEST(Result, H5RoundTrip) {
  auto const r = sample_result();
  {
    h5::file f("result.h5", 'w');
    h5_write(f, "with", r);
    h5_write(f, "without", r, false);
  }
  h5::file f("result.h5", 'r');
  expect_same(r, h5::read<result_t>(f, "with"), true);
  expect_same(r, h5::read<result_t>(f, "without"), false);
}

// A result written before the deviations and the anomalous coupling existed reads them as 0
TEST(Result, H5WithoutTheRecordOfTheSymmetricParts) {
  auto r = sample_result();
  {
    h5::file f("result_old.h5", 'w');
    h5_write(f, "r", r);
    auto g = h5::group(f).open_group("r");
    g.unlink("Gamma_symmetry_deviation");
    g.unlink("h_loc_symmetry_deviation");
    for (std::size_t k = 0; k < r.twists.size(); ++k) g.open_group("twists").open_group(std::to_string(k)).unlink("anomalous_coupling");
  }
  h5::file f("result_old.h5", 'r');
  r.Gamma_symmetry_deviation = 0;
  r.h_loc_symmetry_deviation = 0;
  for (auto &t : r.twists) t.anomalous_coupling = 0;
  expect_same(r, h5::read<result_t>(f, "r"), true);
}

MAKE_MAIN
