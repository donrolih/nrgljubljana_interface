// One twist through the calculation directory, the seed and NRG Ljubljana (solve_chain): the expectation values of
// the SIAM at particle-hole symmetry, with the level in the model's Heps or in h_loc.

#include <nrgljubljana_interface/solver_core.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <cmath>
#include <complex>
#include <string>

using namespace nrgljubljana_interface;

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

MAKE_MAIN
