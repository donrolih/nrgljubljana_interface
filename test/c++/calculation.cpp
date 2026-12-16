// The calculation directory of a twist: the texts the interface writes (model.m, modeloperators.m, param) and the
// seed nrginit++ makes from them. No NRG run.

#include <nrgljubljana_interface/nrg/parameter_file.hpp>
#include <nrgljubljana_interface/solver/collect.hpp>
#include <nrgljubljana_interface/solver/calculation.hpp>
#include <nrgljubljana_interface/solver_core.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;
namespace fs   = std::filesystem;
using dcomplex = std::complex<double>;
using cmatrix  = nda::matrix<dcomplex>;

namespace {

  template <typename F> std::string error_of(F &&f) {
    try {
      f();
    } catch (std::exception const &e) { return e.what(); }
    return {};
  }

  bool contains(std::string const &s, std::string const &part) { return s.find(part) != std::string::npos; }

  // The chain length from Nmax = 6 (Tmin = 0 in the solve parameters)
  solver_core make_solver(std::string const &model, std::string const &symtype) {
    constr_params_t cp;
    cp.model   = model;
    cp.symtype = symtype;
    solver_core S{cp};
    S.nrg_params.Nmax = 6;
    return S;
  }

  // A fresh directory under the working directory, removed at the end of the test
  struct scratch_dir {
    fs::path path;
    explicit scratch_dir(std::string const &name) : path(fs::absolute("calculation-" + name)) {
      fs::remove_all(path);
      fs::create_directories(path);
    }
    ~scratch_dir() { fs::remove_all(path); }
  };

  std::string read(fs::path const &file) {
    std::ifstream in(file);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  // A chain of the given modes, each its own block: V = 0.3, E = 0, T_n = 0.5 Λ^(-n/2), Λ = 2, z = 1, bandrescale 1
  twist_chain_t test_chain(std::vector<models::chain_mode_t> const &modes, long nmax = 6) {
    nrg::wilson_chain_t c;
    c.z           = 1;
    c.Lambda      = 2;
    c.bandrescale = 1;
    c.modes       = long(modes.size());
    c.nmax        = nmax;
    c.gauge       = "polar";
    auto const diagonal = [&](double x) {
      cmatrix m = cmatrix::zeros({c.modes, c.modes});
      for (long i = 0; i < c.modes; ++i) m(i, i) = x;
      return m;
    };
    c.V = diagonal(0.3);
    for (long n = 0; n <= nmax; ++n) {
      c.E.push_back(diagonal(0));
      c.T.push_back(diagonal(0.5 * std::pow(2.0, -n / 2.0)));
    }
    for (long i = 0; i < c.modes; ++i) c.blocks.push_back({i});
    return {c, modes};
  }

  // test_chain in the nambu gauge, the modes (2k, 2k + 1) the particle and the hole of a pair: a normal bath, V and
  // T_n negated in the hole modes
  twist_chain_t nambu_chain(std::vector<models::chain_mode_t> const &modes, long nmax = 6) {
    auto t  = test_chain(modes, nmax);
    auto &c = t.chain;
    c.gauge = "nambu";
    c.blocks.clear();
    for (long k = 0; 2 * k < c.modes; ++k) {
      c.blocks.push_back({2 * k, 2 * k + 1});
      c.V(2 * k + 1, 2 * k + 1) *= -1;
      for (auto &T : c.T) T(2 * k + 1, 2 * k + 1) *= -1;
    }
    return t;
  }

  bool has_holes(solver_core const &S) {
    for (auto const &b : S.blocks())
      for (auto const &c : b.components)
        if (c.hole) return true;
    return false;
  }

  solve_params_t params(std::map<std::string, double> const &model_parameters, h_loc_t const &h_loc = {}) {
    solve_params_t sp;
    sp.Lambda           = 2;
    sp.Tmin             = 0;
    sp.bandrescale      = 1;
    sp.keep             = 50;
    sp.model_parameters = model_parameters;
    sp.h_loc            = h_loc;
    return sp;
  }

  cmatrix m1(dcomplex a) {
    cmatrix m(1, 1);
    m(0, 0) = a;
    return m;
  }

  cmatrix m2(dcomplex a, dcomplex b, dcomplex c, dcomplex d) {
    cmatrix m(2, 2);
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


  // The files of the solver for the chain of its modes, with every operator of modeloperators.m requested (so that
  // each definition is evaluated; the imaginary parts of the Hartree terms only in a complex run, as a real one
  // refuses them), written to dir and seeded; the text of data
  std::string seed(solver_core &S, solve_params_t const &sp, fs::path const &dir) {
    auto const chain = has_holes(S) ? nambu_chain(S.chain_modes()) : test_chain(S.chain_modes());
    auto files       = S.calculation(chain, sp);
    std::string ops;
    bool const complex = contains(files.param, "\noptions=COMPLEX\n");
    for (auto const &name : defined_operators(files.operators))
      if (complex or not name.ends_with("_im")) ops += (ops.empty() ? "" : " ") + name;
    auto const at = files.param.find("\nops=") + 1;
    files.param.replace(at, files.param.find('\n', at) - at, "ops=" + ops);
    write_calculation(dir.string(), files, chain.chain);
    nrg::generate_seed(dir.string(), (dir / "seed.log").string());
    return read(dir / "data");
  }

  // Whether the seed holds the operator: a line with its tensor tag (s, d, t) and name
  bool has_operator(std::string const &data, std::string const &name) {
    return contains(data, "\ns" + name + "\n") or contains(data, "\nd" + name + "\n") or contains(data, "\nt" + name + "\n");
  }

} // namespace

TEST(Syntax, WlNumber) {
  EXPECT_EQ(wl_number(0.0), "(0)");
  EXPECT_EQ(wl_number(-0.25), "(-0.25)");
  EXPECT_EQ(wl_number(1e-5), "(1*^-05)");
  EXPECT_EQ(wl_number(-1.5e20), "(-1.5*^20)");
  EXPECT_EQ(wl_number(dcomplex(0.01, 0.02)), "(0.01 + 0.02 I)");
  EXPECT_EQ(wl_number(dcomplex(0.01, -0.02)), "(0.01 - 0.02 I)");
  EXPECT_EQ(wl_number(dcomplex(0, -1)), "(-1 I)");
}

TEST(Syntax, Comments) {
  EXPECT_EQ(without_comments("a (* x (* y *) z *) b"), "a   b");
  EXPECT_EQ(without_comments("s = \"(* kept *)\"; (* gone *)"), "s = \"(* kept *)\";  ");
  EXPECT_EQ(terminated("x = 1"), "x = 1\n;\n");
  EXPECT_EQ(terminated("x = 1;\n"), "x = 1;\n");
  EXPECT_EQ(terminated("x = 1; (* note *)"), "x = 1; (* note *)\n");
  EXPECT_EQ(terminated("x = 1 (* note *)\n"), "x = 1 (* note *)\n;\n");
  EXPECT_EQ(terminated(""), "");
}

TEST(Syntax, AssignsAndNames) {
  EXPECT_TRUE(assigns("Heps = eps1 number[d[]];", "Heps"));
  EXPECT_TRUE(assigns("Heps := 0;", "Heps"));
  EXPECT_FALSE(assigns("If[Heps == 0, 1];", "Heps"));
  EXPECT_FALSE(assigns("(* Heps = 0 *)", "Heps"));
  EXPECT_FALSE(assigns("Hint = U1 hubbard[d[]];", "H"));
  EXPECT_TRUE(assigns("Hint = 0;\nH = H0 + Hint;", "H"));
  EXPECT_TRUE(names_symbol("Hint = U1 hubbard[d[]];", "U1"));
  EXPECT_FALSE(names_symbol("Hint = U12 hubbard[d[]];", "U1"));
  EXPECT_FALSE(names_symbol("Hint = 0; (* U1 *)", "U1"));
}

TEST(Syntax, OperatorNames) {
  EXPECT_EQ(operator_suffix("d[]"), "d");
  EXPECT_EQ(operator_suffix("d[1]"), "d1");
  EXPECT_EQ(operator_suffix("a[]"), "a");
  EXPECT_EQ(defined_operators("mtSingletOp[\"x\", 1];\n(* mtSingletOp[\"y\", 1]; *)\nmtDoubletOp[ \"A\", d[]];\nmtSingletOp[\"x\", 2];\n"),
            (std::vector<std::string>{"x", "A"}));
}

TEST(HLoc, Checked) {
  auto const qs = models::block_structure("QS", 2);
  auto h        = checked_h_loc({}, qs, "QS", 1e-10).h_loc;
  ASSERT_EQ(h.at("imp").shape(), (std::array<long, 2>{2, 2}));
  for (long i = 0; i < 2; ++i)
    for (long j = 0; j < 2; ++j) EXPECT_EQ(h.at("imp")(i, j), 0.0);
  // The Hermitian part, within the tolerance, and the deviation relative to the largest element
  auto const c = checked_h_loc({{"imp", m2(-0.1, dcomplex(0.02, 0.01), dcomplex(0.02, -0.01 + 1e-13), 0.3)}}, qs, "QS", 1e-10);
  EXPECT_NEAR(c.deviation, 1e-13 / 0.3, 1e-16);
  h = c.h_loc;
  EXPECT_NEAR(std::abs(h.at("imp")(1, 0) - dcomplex(0.02, -0.01 + 5e-14)), 0, 1e-16);
  EXPECT_EQ(h.at("imp")(0, 1), std::conj(h.at("imp")(1, 0)));
  EXPECT_TRUE(is_complex(h));
  EXPECT_FALSE(is_complex(checked_h_loc({{"imp", m2(-0.1, 0.02, 0.02, 0.3)}}, qs, "QS", 1e-10).h_loc));
  EXPECT_EQ(checked_h_loc({{"imp", m2(-0.1, 0.02, 0.02, 0.3)}}, qs, "QS", 1e-10).deviation, 0.0);

  auto e = error_of([&] { checked_h_loc({{"up", m1(0)}}, qs, "QS", 1e-10); });
  EXPECT_TRUE(contains(e, "h_loc: up is not a block (blocks: imp)")) << e;
  e = error_of([&] { checked_h_loc({{"imp", m1(0)}}, qs, "QS", 1e-10); });
  EXPECT_TRUE(contains(e, "imp is 1x1, the block is 2x2")) << e;
  e = error_of([&] { checked_h_loc({{"imp", m2(0, 0.1, 0.2, 0)}}, qs, "QS", 1e-10); });
  EXPECT_TRUE(contains(e, "imp is not Hermitian: imp[0,1] and imp[1,0]")) << e;
  e = error_of([&] { checked_h_loc({{"imp", m1(-0.5)}}, models::block_structure("ISO", 1), "ISO", 1e-10); });
  EXPECT_TRUE(contains(e, "symtype=ISO admits no one-body term")) << e;
  EXPECT_EQ(checked_h_loc({{"imp", m1(0)}}, models::block_structure("ISO", 1), "ISO", 1e-10).h_loc.at("imp")(0, 0), 0.0);
}

TEST(HLoc, SpinSymmetry) {
  auto const one = models::block_structure("SPSU2", 1);
  // A level with pairing, complex in one orbital (a gauge)
  auto const h = checked_h_loc({{"nambu", m2(-0.1, dcomplex(0.05, 0.02), dcomplex(0.05, -0.02), 0.1)}}, one, "SPSU2", 1e-10).h_loc;
  EXPECT_EQ(h.at("nambu")(1, 1), 0.1);
  // A field: ε↑ = -0.1, ε↓ = -0.08 (the hole part is -ε↓)
  auto const field = m2(-0.1, 0.05, 0.05, 0.08);
  auto e           = error_of([&] { checked_h_loc({{"nambu", field}}, one, "SPSU2", 1e-10); });
  EXPECT_TRUE(contains(e, "h_loc: symtype=SPSU2 is spin symmetric (no field, singlet pairing), so nambu[0,0] = -conj(nambu[1,1]), but they "
                          "differ by 0.02, 0.2 of the largest element of nambu (symmetry_tolerance 1e-10)"))
     << e;
  // SPU1 admits the field, U1 any Hermitian matrix
  EXPECT_EQ(checked_h_loc({{"nambu", field}}, models::block_structure("SPU1", 1), "SPU1", 1e-10).h_loc.at("nambu")(1, 1), 0.08);
  EXPECT_EQ(checked_h_loc({{"ud", m2(-0.1, 0.02, 0.02, 0.08)}}, models::block_structure("U1", 1), "U1", 1e-10).h_loc.at("ud")(1, 1), 0.08);

  // Two orbitals with complex hopping: singlet pairing (D symmetric), not triplet (D antisymmetric), no field
  auto const two = models::block_structure("SPSU2", 2);
  auto const eps = m2(-0.2, dcomplex(0.03, 0.01), dcomplex(0.03, -0.01), 0.1);
  EXPECT_NO_THROW(checked_h_loc({{"nambu", nambu(eps, eps, m2(0.1, 0.04, 0.04, 0.07))}}, two, "SPSU2", 1e-10));
  e = error_of([&] { checked_h_loc({{"nambu", nambu(eps, eps, m2(0, 0.04, -0.04, 0))}}, two, "SPSU2", 1e-10); });
  EXPECT_TRUE(contains(e, "so nambu[0,3] = conj(nambu[2,1]), but they differ by 0.08")) << e;
  e = error_of([&] { checked_h_loc({{"nambu", nambu(eps, m2(-0.2, 0, 0, 0.1), m2(0.1, 0.04, 0.04, 0.07))}}, two, "SPSU2", 1e-10); });
  EXPECT_TRUE(contains(e, "so nambu[0,1] = -conj(nambu[2,3])")) << e;

  // The tolerance, relative to the largest element; below it the spin-symmetric part, half of the deviation moved to
  // each element of the pair
  auto const nearly = m2(-0.1, 0.05, 0.05, 0.1 + 1e-12);
  auto const s      = checked_h_loc({{"nambu", nearly}}, one, "SPSU2", 1e-10);
  EXPECT_NEAR(s.deviation, 1e-12 / (0.1 + 1e-12), 1e-15);
  EXPECT_NEAR(s.h_loc.at("nambu")(0, 0).real(), -0.1 - 5e-13, 1e-16);
  EXPECT_EQ(s.h_loc.at("nambu")(0, 0), -std::conj(s.h_loc.at("nambu")(1, 1)));
  EXPECT_EQ(s.h_loc.at("nambu")(0, 1), 0.05);
  EXPECT_EQ(checked_h_loc({{"nambu", nearly}}, models::block_structure("SPU1", 1), "SPU1", 1e-10).deviation, 0.0);
  e = error_of([&] { checked_h_loc({{"nambu", nearly}}, one, "SPSU2", 1e-12); });
  EXPECT_TRUE(contains(e, "so nambu[0,0] = -conj(nambu[1,1])")) << e;
  EXPECT_TRUE(contains(e, "(symmetry_tolerance 1e-12)")) << e;
  e = error_of([&] { checked_h_loc({}, one, "SPSU2", -1); });
  EXPECT_TRUE(contains(e, "h_loc: symmetry_tolerance must be finite and >= 0")) << e;
  e = error_of([&] { checked_h_loc({}, one, "QS", std::nan("")); });
  EXPECT_TRUE(contains(e, "h_loc: symmetry_tolerance must be finite and >= 0")) << e;
}

TEST(HLoc, Text) {
  std::vector<std::string> const two{"d[1]", "d[2]"};
  auto const qs = models::block_structure("QS", 2);
  EXPECT_EQ(hloc_text(checked_h_loc({{"imp", m2(-0.2, dcomplex(0.01, 0.02), dcomplex(0.01, -0.02), 0)}}, qs, "QS", 1e-10).h_loc, qs, two),
            "Hloc = (-0.2) number[d[1]]\n"
            "  + withAdjoint[(0.01 + 0.02 I), hoppingElement[d[1], d[2], UP, UP]]\n"
            "  + withAdjoint[(0.01 + 0.02 I), hoppingElement[d[1], d[2], DO, DO]];\n");
  auto const qsz = models::block_structure("QSZ", 1);
  EXPECT_EQ(hloc_text(checked_h_loc({{"up", m1(-0.2)}, {"dn", m1(1e-5)}}, qsz, "QSZ", 1e-10).h_loc, qsz, {"d[]"}),
            "Hloc = (-0.2) number[d[], UP]\n  + (1*^-05) number[d[], DO];\n");
  EXPECT_EQ(hloc_text(checked_h_loc({}, qsz, "QSZ", 1e-10).h_loc, qsz, {"d[]"}), "Hloc = 0;\n");

  // U1: spin-flip terms
  auto const u1 = models::block_structure("U1", 1);
  EXPECT_EQ(hloc_text({{"ud", m2(-0.2, dcomplex(0.01, 0.02), dcomplex(0.01, -0.02), 0.1)}}, u1, {"d[]"}),
            "Hloc = (-0.2) number[d[], UP]\n"
            "  + withAdjoint[(0.01 + 0.02 I), hoppingElement[d[], d[], UP, DO]]\n"
            "  + (0.1) number[d[], DO];\n");
  // Nambu: the hole part -ε↓^T, the pairing D (ε↑ = ε↓ = eps, D symmetric)
  auto const nambu2 = models::block_structure("SPSU2", 2);
  EXPECT_EQ(hloc_text({{"nambu", nambu(m2(-0.2, 0.03, 0.03, 0.1), m2(-0.2, 0.03, 0.03, 0.1), m2(0.05, 0.04, 0.04, 0))}}, nambu2, two),
            "Hloc = (-0.2) number[d[1], UP]\n"
            "  + withAdjoint[(0.03), hoppingElement[d[1], d[2], UP, UP]]\n"
            "  + withAdjoint[(0.05), pairCreation[d[1], d[1], UP, DO]]\n"
            "  + withAdjoint[(0.04), pairCreation[d[1], d[2], UP, DO]]\n"
            "  + (0.1) number[d[2], UP]\n"
            "  + withAdjoint[(0.04), pairCreation[d[2], d[1], UP, DO]]\n"
            "  + (-0.2) number[d[1], DO]\n"
            "  + withAdjoint[(0.03), hoppingElement[d[2], d[1], DO, DO]]\n"
            "  + (0.1) number[d[2], DO];\n");
  // A hole before a particle in the block: the same operators
  models::block_structure_t const reversed{{"x", 1, {{0, models::spin_t::down, true}, {0, models::spin_t::up, false}}}};
  EXPECT_EQ(hloc_text({{"x", m2(0.1, dcomplex(0.05, 0.02), dcomplex(0.05, -0.02), -0.2)}}, reversed, {"d[]"}),
            "Hloc = (-0.1) number[d[], DO]\n"
            "  + withAdjoint[(0.05 - 0.02 I), pairCreation[d[], d[], UP, DO]]\n"
            "  + (-0.2) number[d[], UP];\n");
}

// The correlators of every element of every block, and χ of every pair of orbitals
TEST(Table, Correlators) {
  auto const qs = model_correlator_table(models::block_structure("QS", 2), {"d[1]", "d[2]"}, "QS", std::nullopt);
  EXPECT_EQ(qs.gf, (block_sizes_t{{"imp", 2}}));
  for (auto const *name : {"G", "F_l", "F_r", "I", "chi_NN", "chi_SS"}) EXPECT_EQ(qs.correlators.at(name).size(), 4u) << name;
  EXPECT_EQ(qs.correlators.at("G")[1], (correlator_entry_t{{"imp", 0, 1}, "A_d1-A_d2", "A_d1", "A_d2", "", "d"}));
  EXPECT_EQ(qs.correlators.at("F_l")[2], (correlator_entry_t{{"imp", 1, 0}, "self_d2-A_d1", "self_d2", "A_d1", "", "d"}));
  EXPECT_EQ(qs.correlators.at("F_r")[1], (correlator_entry_t{{"imp", 0, 1}, "A_d1-self_d2", "A_d1", "self_d2", "", "d"}));
  EXPECT_EQ(qs.correlators.at("I")[3], (correlator_entry_t{{"imp", 1, 1}, "self_d2-self_d2", "self_d2", "self_d2", "", "d"}));
  EXPECT_EQ(qs.correlators.at("chi_NN")[1], (correlator_entry_t{{"imp", 0, 1}, "n_d1-n_d2", "n_d1", "n_d2", "", "s"}));
  EXPECT_EQ(qs.correlators.at("chi_SS")[2], (correlator_entry_t{{"imp", 1, 0}, "sigma_d2-sigma_d1", "sigma_d2", "sigma_d1", "", "t"}));
  EXPECT_TRUE(qs.has_self_energy());

  auto const qsz = model_correlator_table(models::block_structure("QSZ", 1), {"d[]"}, "QSZ", std::nullopt);
  EXPECT_EQ(qsz.correlators.at("G"), (std::vector<correlator_entry_t>{{{"up", 0, 0}, "A_d-A_d-u", "A_d", "A_d", "u", "d"},
                                                                       {{"dn", 0, 0}, "A_d-A_d-d", "A_d", "A_d", "d", "d"}}));
  EXPECT_EQ(qsz.correlators.at("chi_SS"), (std::vector<correlator_entry_t>{{{"imp", 0, 0}, "SZd-SZd", "SZd", "SZd", "", "s"}}));
  EXPECT_EQ(qsz.hartree, (std::vector<hartree_term_t>{{{"up", 0, 0}, "SigmaHartree_d-u", ""}, {{"dn", 0, 0}, "SigmaHartree_d-d", ""}}));

  auto const iso = model_correlator_table(models::block_structure("ISO", 1), {"d[]"}, "ISO", std::nullopt);
  EXPECT_EQ(iso.correlators.at("G").size(), 1u);
  EXPECT_EQ(iso.correlators.at("chi_NN").size(), 1u);
  EXPECT_FALSE(iso.correlators.contains("chi_SS"));
  EXPECT_TRUE(iso.hartree.empty());

  // U1: one doublet per spin
  auto const u1 = model_correlator_table(models::block_structure("U1", 1), {"d[]"}, "U1", std::nullopt);
  EXPECT_EQ(u1.gf, (block_sizes_t{{"ud", 2}}));
  EXPECT_EQ(u1.correlators.at("G"), (std::vector<correlator_entry_t>{{{"ud", 0, 0}, "A_d_u-A_d_u", "A_d_u", "A_d_u", "", "d", 1},
                                                                      {{"ud", 0, 1}, "A_d_u-A_d_d", "A_d_u", "A_d_d", "", "d", 1},
                                                                      {{"ud", 1, 0}, "A_d_d-A_d_u", "A_d_d", "A_d_u", "", "d", 1},
                                                                      {{"ud", 1, 1}, "A_d_d-A_d_d", "A_d_d", "A_d_d", "", "d", 1}}));
  EXPECT_EQ(u1.correlators.at("F_l")[1], (correlator_entry_t{{"ud", 0, 1}, "self_d_u-A_d_d", "self_d_u", "A_d_d", "", "d", 1}));
  EXPECT_EQ(u1.correlators.at("chi_SS"), (std::vector<correlator_entry_t>{{{"imp", 0, 0}, "SZd-SZd", "SZd", "SZd", "", "s", 1}}));
  EXPECT_EQ(u1.hartree, (std::vector<hartree_term_t>{{{"ud", 0, 0}, "SigmaHartree_d_u", ""},
                                                     {{"ud", 0, 1}, "SigmaHartree_d_u_d_d", "SigmaHartree_d_u_d_d_im"},
                                                     {{"ud", 1, 1}, "SigmaHartree_d_d", ""}}));
  EXPECT_EQ(u1.ops, (std::vector<std::string>{"n_d", "n_d^2", "SZd", "n_d_u", "n_d_d", "hop0"}));
  EXPECT_TRUE(u1.has_self_energy());

  // SPSU2: the hole from Ac_d and selfc_d, the sign -1 between particle and hole
  auto const spsu2 = model_correlator_table(models::block_structure("SPSU2", 1), {"d[]"}, "SPSU2", std::nullopt);
  EXPECT_EQ(spsu2.correlators.at("G"), (std::vector<correlator_entry_t>{{{"nambu", 0, 0}, "A_d-A_d", "A_d", "A_d", "", "d", 1},
                                                                         {{"nambu", 0, 1}, "A_d-Ac_d", "A_d", "Ac_d", "", "d", -1},
                                                                         {{"nambu", 1, 0}, "Ac_d-A_d", "Ac_d", "A_d", "", "d", -1},
                                                                         {{"nambu", 1, 1}, "Ac_d-Ac_d", "Ac_d", "Ac_d", "", "d", 1}}));
  EXPECT_EQ(spsu2.correlators.at("I")[1], (correlator_entry_t{{"nambu", 0, 1}, "self_d-selfc_d", "self_d", "selfc_d", "", "d", -1}));
  EXPECT_EQ(spsu2.correlators.at("chi_SS"), (std::vector<correlator_entry_t>{{{"imp", 0, 0}, "sigma_d-sigma_d", "sigma_d", "sigma_d", "", "t", 1}}));
  EXPECT_EQ(spsu2.hartree, (std::vector<hartree_term_t>{{{"nambu", 0, 0}, "SigmaHartree_d", ""},
                                                        {{"nambu", 0, 1}, "SigmaHartree_d_dc", "SigmaHartree_d_dc_im"},
                                                        {{"nambu", 1, 1}, "SigmaHartree_dc", ""}}));
  EXPECT_EQ(spsu2.ops, (std::vector<std::string>{"n_d", "n_d^2", "hop0"}));

  // SPU1: the -u spectra
  auto const spu1 = model_correlator_table(models::block_structure("SPU1", 1), {"d[]"}, "SPU1", std::nullopt);
  EXPECT_EQ(spu1.correlators.at("F_r")[1], (correlator_entry_t{{"nambu", 0, 1}, "A_d-selfc_d-u", "A_d", "selfc_d", "u", "d", -1}));
  EXPECT_EQ(spu1.correlators.at("G")[3].nrg_name, "Ac_d-Ac_d-u");
  EXPECT_EQ(spu1.correlators.at("chi_SS")[0].nrg_name, "SZd-SZd");
}

// The operators of U1 and of a Nambu block
TEST(Table, Operators) {
  auto const u1 = interface_operators(models::block_structure("U1", 1), {"d[]"}, "U1").text;
  for (auto const *line : {"mtDoubletOp[\"A_d_u\", creation[d[], UP]];\n", "mtDoubletOp[\"A_d_d\", creation[d[], DO]];\n",
                           "mtDoubletOp[\"self_d_d\", Chop @ Expand @ komutator[Hint /. params, d[CR, DO]]];\n",
                           "mtSingletOp[\"SigmaHartree_d_u_d_d\", Expand[(antikomutator[komutator[d[AN, UP], Hint /. params], d[CR, DO]] + "
                           "conj[antikomutator[komutator[d[AN, UP], Hint /. params], d[CR, DO]]]) / 2]];\n"})
    EXPECT_TRUE(contains(u1, line)) << line << u1;
  EXPECT_FALSE(contains(u1, "\"A_d\""));
  EXPECT_FALSE(contains(u1, "sigma_d"));

  auto const two = interface_operators(models::block_structure("SPSU2", 2), {"d[1]", "d[2]"}, "SPSU2").text;
  for (auto const *line : {"mtDoubletOp[\"Ac_d1\", ((-1)^#2 d[1-#1, 1, 1-#2])&];\n",
                           "mtDoubletOp[\"selfc_d2\", (Chop @ Expand @ komutator[Hint /. params, (-1)^#2 d[1-#1, 2, 1-#2]])&];\n",
                           "mtTripletOp[\"sigma_d1\", d[1]];\n",
                           // the particle diagonal with its spin partner, the hole diagonal: the average over the spins of QS
                           "mtSingletOp[\"SigmaHartree_d1\", Expand[(antikomutator[komutator[d[AN, 1, UP], Hint /. params], d[CR, 1, UP]] - "
                           "conj[antikomutator[komutator[d[CR, 1, DO], Hint /. params], d[AN, 1, DO]]]) / 2]];\n"})
    EXPECT_TRUE(contains(two, line)) << line << two;
  EXPECT_FALSE(contains(two, "SZd1"));
  EXPECT_FALSE(contains(two, "n_d1_u"));
}

TEST(Files, SiamQs) {
  auto S           = make_solver("SIAM", "QS");
  auto const files = S.calculation(test_chain(S.chain_modes()), params({{"U1", 0.5}, {"eps1", -0.25}}, {{"imp", m1(-0.1)}}));
  EXPECT_EQ(files.model,
            "def1ch[1];\n"
            "Heps = eps1 number[d[]];\n"
            "Hint = U1 hubbard[d[]];\n"
            "Hloc = (-0.1) number[d[]];\n"
            "H = H0 + Heps + Hloc + Hint + Hc;\n");
  EXPECT_EQ(files.operators,
            "mtDoubletOp[\"A_d\", d[]];\n"
            "mtDoubletOp[\"self_d\", (Chop @ Expand @ komutator[Hint /. params, d[#1, #2]])&];\n"
            "mtSingletOp[\"n_d\", number[d[]]];\n"
            "mtSingletOp[\"n_d^2\", pow[number[d[]], 2]];\n"
            "mtTripletOp[\"sigma_d\", d[]];\n"
            "mtSingletOp[\"hop0\", hop[f[0], d[]]];\n"
            "mtSingletOp[\"SigmaHartree_d\", Expand[(antikomutator[komutator[d[AN, UP], Hint /. params], d[CR, UP]] + "
            "antikomutator[komutator[d[AN, DO], Hint /. params], d[CR, DO]]) / 2]];\n");
  auto const sections = nrg::read_parameter_sections(files.param, "param");
  auto const &p       = sections.at("param");
  EXPECT_EQ(p.at("model"), "model.m");
  EXPECT_EQ(p.at("symtype"), "QS");
  EXPECT_EQ(p.at("tri"), "none");
  EXPECT_EQ(p.at("chain_file"), "chain.dat");
  EXPECT_EQ(p.at("Nmax"), "6");
  EXPECT_EQ(p.at("z"), "1");
  EXPECT_EQ(p.at("Lambda"), "2");
  EXPECT_EQ(p.at("bandrescale"), "1");
  EXPECT_FALSE(p.contains("options"));
  // The expectation values, the operators of every correlator, the Hartree singlet
  EXPECT_EQ(p.at("ops"), "n_d n_d^2 hop0 self_d A_d sigma_d SigmaHartree_d");
  EXPECT_EQ(p.at("specd"), "self_d-A_d A_d-self_d A_d-A_d self_d-self_d");
  EXPECT_EQ(p.at("specs"), "n_d-n_d");
  EXPECT_EQ(p.at("spect"), "sigma_d-sigma_d");
  EXPECT_EQ(sections.at("extra").at("U1"), "0.5");
  EXPECT_EQ(sections.at("extra").at("eps1"), "-0.25");
  EXPECT_EQ(S.correlator_table().hartree, (std::vector<hartree_term_t>{{{"imp", 0, 0}, "SigmaHartree_d"}}));

  // A longer chain is solved to the twist's length; a shorter one is refused
  auto const longer = S.calculation(test_chain(S.chain_modes(), 10), params({{"U1", 0.5}, {"eps1", -0.25}}));
  EXPECT_EQ(nrg::read_parameter_sections(longer.param, "param").at("param").at("Nmax"), "6");
  auto const e = error_of([&] { S.calculation(test_chain(S.chain_modes(), 4), params({{"U1", 0.5}, {"eps1", -0.25}})); });
  EXPECT_TRUE(contains(e, "the chain has sites 0..4, the twist z=1 needs 0..6")) << e;

  // Without h_loc
  EXPECT_TRUE(contains(S.calculation(test_chain(S.chain_modes()), params({{"U1", 0.5}, {"eps1", -0.25}})).model, "Hloc = 0;\n"));
}

TEST(Files, SiamQsz) {
  auto S           = make_solver("SIAM", "QSZ");
  auto const files = S.calculation(test_chain(S.chain_modes()), params({{"U1", 0.5}, {"eps1", -0.25}, {"B1", 0.1}}, {{"up", m1(0.05)}}));
  EXPECT_EQ(files.model,
            "def1ch[1];\n"
            "Heps = eps1 number[d[]] + B1 spinz[d[]];\n"
            "Hint = U1 hubbard[d[]];\n"
            "Hloc = (0.05) number[d[], UP];\n"
            "H = H0 + Heps + Hloc + Hint + Hc;\n");
  for (auto const *line : {"mtSingletOp[\"SZd\", spinz[d[]]];\n", "mtSingletOp[\"n_d_u\", number[d[], UP]];\n",
                           "mtSingletOp[\"SigmaHartree_d-u\", Expand[antikomutator[komutator[d[AN, UP], Hint /. params], d[CR, UP]]]];\n",
                           "mtSingletOp[\"SigmaHartree_d-d\", Expand[antikomutator[komutator[d[AN, DO], Hint /. params], d[CR, DO]]]];\n"})
    EXPECT_TRUE(contains(files.operators, line)) << line;
  EXPECT_FALSE(contains(files.operators, "sigma_d"));
  EXPECT_EQ(S.correlator_table().ops, (std::vector<std::string>{"n_d", "n_d^2", "SZd", "n_d_u", "n_d_d", "hop0"}));
}

TEST(Files, SiamIso) {
  auto S           = make_solver("SIAM", "ISO");
  auto const files = S.calculation(test_chain(S.chain_modes()), params({{"U1", 0.5}}));
  EXPECT_TRUE(contains(files.model, "Hloc = 0;\n"));
  EXPECT_TRUE(contains(files.model, "Heps = 0;\n")); // the ISO model has none
  EXPECT_TRUE(contains(files.operators, "mtDoubletOp[\"self_d\", (Chop @ Expand @ komutator[Hint /. params, d[#1, #2]])&, nnop[d[]]];\n"));
  EXPECT_FALSE(contains(files.operators, "SigmaHartree"));
  EXPECT_FALSE(contains(files.operators, "sigma_d"));
  EXPECT_TRUE(S.correlator_table().hartree.empty());
  EXPECT_TRUE(S.correlator_table().correlators.contains("chi_NN"));
  EXPECT_FALSE(S.correlator_table().correlators.contains("chi_SS"));
}

TEST(Files, TwoOrbitals) {
  auto S           = make_solver("2orb-UJ", "QS");
  auto const files = S.calculation(test_chain(S.chain_modes()), params({{"U1", 0.5}, {"U2", 0.5}, {"U12", 0.3}, {"J12", 0.1}, {"eps1", 0}, {"eps2", 0}},
                                                                       {{"imp", m2(0, dcomplex(0.01, 0.02), dcomplex(0.01, -0.02), 0)}}));
  // The model's operators first, then the interface's
  EXPECT_EQ(files.operators.find("mtSingletOp[\"S_d1S_d2\""), 0u);
  for (auto const *name : {"A_d1", "self_d2", "n_d2^2", "sigma_d1", "SigmaHartree_d1", "SigmaHartree_d1_d2", "SigmaHartree_d1_d2_im", "SigmaHartree_d2"})
    EXPECT_TRUE(contains(files.operators, "\"" + std::string(name) + "\"")) << name;
  EXPECT_FALSE(contains(files.operators, "SigmaHartree_d2_d1"));
  EXPECT_TRUE(contains(files.operators,
                       "mtSingletOp[\"SigmaHartree_d1_d2_im\", Expand[((antikomutator[komutator[d[AN, 1, UP], Hint /. params], d[CR, 2, UP]] + "
                       "antikomutator[komutator[d[AN, 1, DO], Hint /. params], d[CR, 2, DO]]) / 2 - conj[(antikomutator[komutator[d[AN, 1, UP], "
                       "Hint /. params], d[CR, 2, UP]] + antikomutator[komutator[d[AN, 1, DO], Hint /. params], d[CR, 2, DO]]) / 2]) / (2 I)]];\n"))
     << files.operators;
  EXPECT_TRUE(contains(files.operators, "komutator[Hint /. params, d[#1, 1, #2]]"));
  EXPECT_FALSE(contains(files.operators, "hop0"));
  EXPECT_EQ(S.correlator_table().ops, (std::vector<std::string>{"n_d1", "n_d1^2", "n_d2", "n_d2^2", "S_d1S_d2", "n_d1n_d2"}));
  EXPECT_EQ(S.correlator_table().hartree,
            (std::vector<hartree_term_t>{{{"imp", 0, 0}, "SigmaHartree_d1", ""},
                                         {{"imp", 0, 1}, "SigmaHartree_d1_d2", "SigmaHartree_d1_d2_im"},
                                         {{"imp", 1, 1}, "SigmaHartree_d2", ""}}));
  // A complex h_loc makes a complex run, which needs the imaginary parts of the Hartree terms
  auto const p = nrg::read_parameter_sections(files.param, "param").at("param");
  EXPECT_EQ(p.at("options"), "COMPLEX");
  EXPECT_EQ(p.at("reim"), "true");
  EXPECT_TRUE(contains(" " + p.at("ops") + " ", " SigmaHartree_d1_d2_im ")) << p.at("ops");
  auto const real = S.calculation(test_chain(S.chain_modes()), params({{"U1", 0.5}, {"U2", 0.5}, {"U12", 0.3}, {"J12", 0.1}, {"eps1", 0}, {"eps2", 0}},
                                                                      {{"imp", m2(0, 0.01, 0.01, 0)}}));
  auto const q    = nrg::read_parameter_sections(real.param, "param").at("param");
  EXPECT_FALSE(q.contains("options"));
  EXPECT_TRUE(contains(" " + q.at("ops") + " ", " SigmaHartree_d1_d2 ")) << q.at("ops");
  EXPECT_FALSE(contains(q.at("ops"), "_im")) << q.at("ops");
}

// SPSU2: Hloc of the spin-symmetric part of h_loc, chain.dat in spin modes
TEST(Files, Nambu) {
  auto S           = make_solver("SIAM", "SPSU2");
  auto const chain = nambu_chain(S.chain_modes());
  auto const files = S.calculation(chain, params({{"U1", 0.5}, {"eps1", -0.25}}, {{"nambu", m2(-0.1, 0.05, 0.05, 0.1 + 2e-12)}}));
  auto const x     = (-0.1 - (0.1 + 2e-12)) / 2;
  EXPECT_TRUE(contains(files.model,
                       "Hloc = " + wl_number(x) + " number[d[], UP]\n  + withAdjoint[(0.05), pairCreation[d[], d[], UP, DO]]\n  + " + wl_number(x)
                          + " number[d[], DO];\n"))
     << files.model;
  auto const p = nrg::read_parameter_sections(files.param, "param").at("param");
  EXPECT_EQ(p.at("symtype"), "SPSU2");
  EXPECT_EQ(p.at("chain_file"), "chain.dat");
  EXPECT_FALSE(p.contains("options"));
  scratch_dir const scratch("nambu-files");
  write_calculation(scratch.path.string(), files, chain.chain);
  auto const text = read(scratch.path / "chain.dat");
  EXPECT_TRUE(contains(text, "version=2")) << text;

  auto const e = error_of([&] { S.calculation(chain, params({{"U1", 0.5}, {"eps1", -0.25}}, {{"nambu", m2(-0.1, 0.05, 0.05, 0.08)}})); });
  EXPECT_TRUE(contains(e, "h_loc: symtype=SPSU2 is spin symmetric")) << e;

  // SPU1 admits the field; U1 with a complex spin-flip term is a complex run
  auto T = make_solver("SIAM", "SPU1");
  auto const spu1 = T.calculation(nambu_chain(T.chain_modes()), params({{"U1", 0.5}, {"eps1", -0.25}}, {{"nambu", m2(-0.1, 0.05, 0.05, 0.08)}}));
  EXPECT_TRUE(contains(spu1.model, "(-0.08) number[d[], DO]")) << spu1.model;
  EXPECT_EQ(nrg::read_parameter_sections(spu1.param, "param").at("param").at("symtype"), "SPU1");
  auto U = make_solver("SIAM", "U1");
  auto const u1 = U.calculation(test_chain(U.chain_modes()), params({{"U1", 0.5}, {"eps1", -0.25}}, {{"ud", m2(-0.1, dcomplex(0, 0.02), dcomplex(0, -0.02), -0.1)}}));
  EXPECT_TRUE(contains(u1.model, "withAdjoint[(0.02 I), hoppingElement[d[], d[], UP, DO]]")) << u1.model;
  auto const q = nrg::read_parameter_sections(u1.param, "param").at("param");
  EXPECT_EQ(q.at("symtype"), "U1");
  EXPECT_EQ(q.at("options"), "COMPLEX");
}

TEST(Files, Refused) {
  auto S           = make_solver("SIAM", "QS");
  auto const chain = test_chain(S.chain_modes());
  auto e           = error_of([&] { S.calculation(chain, params({{"U1", 0.5}, {"eps1", 0}, {"Uu", 1}})); });
  EXPECT_TRUE(contains(e, "the model parameter Uu is not a parameter of the model")) << e;
  e = error_of([&] { S.calculation(chain, params({{"U1", 0.5}, {"eps1", 0}}, {{"imp", m1(dcomplex(0, 1))}})); });
  EXPECT_TRUE(contains(e, "imp is not Hermitian")) << e;
  auto sp   = params({{"U1", 0.5}, {"eps1", 0}});
  sp.Lambda = 3;
  e         = error_of([&] { S.calculation(chain, sp); });
  EXPECT_TRUE(contains(e, "the chain was discretized with Lambda=2")) << e;
  sp             = params({{"U1", 0.5}, {"eps1", 0}});
  sp.bandrescale = 2;
  e              = error_of([&] { S.calculation(chain, sp); });
  EXPECT_TRUE(contains(e, "bandrescale=1")) << e;
  auto const Z = make_solver("SIAM", "QSZ");
  e            = error_of([&] { S.calculation(test_chain(Z.chain_modes()), params({{"U1", 0.5}, {"eps1", 0}})); });
  EXPECT_TRUE(contains(e, "the chain's modes are not those")) << e;

  scratch_dir const scratch("assigns-H");
  std::ofstream(scratch.path / "model.m") << "def1ch[1];\nHint = U1 hubbard[d[]];\nH = H0 + Hint + Hc;\n";
  auto T = make_solver((scratch.path / "model.m").string(), "QS");
  e      = error_of([&] { T.calculation(test_chain(T.chain_modes()), params({{"U1", 0.5}})); });
  EXPECT_TRUE(contains(e, "assigns H")) << e;
}

// Every shipped model, a model without a final ";" and a side-coupled one seed from the directory the interface writes
TEST(Seed, Models) {
  struct case_t {
    std::string model, symtype;
    std::map<std::string, double> parameters;
    h_loc_t h_loc;
    std::vector<std::string> operators; // some that data must hold
  };
  // A U1 block of two orbitals, (d1↑, d2↑, d1↓, d2↓): the orbitals hop within a spin, and a spin flip on each
  auto ud2 = [] {
    cmatrix h(4, 4);
    h()     = 0;
    h(0, 0) = h(2, 2) = -0.02;
    h(1, 1) = h(3, 3) = 0.01;
    h(0, 1) = h(2, 3) = dcomplex(0.03, 0.01);
    h(0, 2) = dcomplex(0.02, -0.01);
    h(1, 3) = dcomplex(0.01, 0.02);
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < i; ++j) h(i, j) = std::conj(h(j, i));
    return h;
  };
  std::vector<case_t> const cases = {
     {"SIAM", "QS", {{"U1", 0.5}, {"eps1", -0.25}}, {{"imp", m1(0.01)}}, {"n_d", "hop0", "SigmaHartree_d"}},
     {"SIAM", "QSZ", {{"U1", 0.5}, {"eps1", -0.25}, {"B1", 0.01}}, {{"up", m1(0.01)}, {"dn", m1(-0.01)}}, {"n_d", "SZd", "n_d_u", "n_d_d"}},
     {"SIAM", "ISO", {{"U1", 0.5}}, {}, {"n_d", "n_d^2", "self_d"}},
     {"2orb-UJ", "QS",
      {{"U1", 0.5}, {"U2", 0.5}, {"U12", 0.3}, {"J12", 0.1}, {"eps1", -0.4}, {"eps2", -0.4}},
      {{"imp", m2(0, dcomplex(0.01, 0.02), dcomplex(0.01, -0.02), 0)}},
      {"n_d1", "n_d2^2", "S_d1S_d2", "n_d1n_d2", "SigmaHartree_d1_d2", "SigmaHartree_d1_d2_im"}},
     {"Holstein", "QS", {{"U1", 0.5}, {"eps1", -0.25}, {"omega", 0.1}, {"g1", 0.05}, {"n1", 1}, {"Nph", 4}}, {}, {"n_d", "nph", "displ", "aan"}},
     {"SIAM", "U1", {{"U1", 0.5}, {"eps1", -0.25}, {"B1", 0.01}}, {{"ud", m2(0.01, dcomplex(0.02, 0.01), dcomplex(0.02, -0.01), -0.01)}},
      {"n_d", "A_d_u", "self_d_d", "SZd", "SigmaHartree_d_u_d_d", "SigmaHartree_d_u_d_d_im", "hop0"}},
     {"2orb-UJ", "U1", {{"U1", 0.5}, {"U2", 0.5}, {"U12", 0.3}, {"J12", 0.1}, {"eps1", -0.4}, {"eps2", -0.4}}, {{"ud", ud2()}},
      {"n_d1_u", "SZd1", "S_d1S_d2", "A_d2_d", "SigmaHartree_d1_u_d2_d", "SigmaHartree_d1_u_d2_d_im"}},
     {"SIAM", "SPSU2", {{"U1", 0.5}, {"eps1", -0.25}}, {{"nambu", m2(0.01, 0.05, 0.05, -0.01)}},
      {"n_d", "A_d", "Ac_d", "selfc_d", "sigma_d", "SigmaHartree_d", "SigmaHartree_d_dc", "SigmaHartree_dc", "hop0"}},
     {"SIAM", "SPU1", {{"U1", 0.5}, {"eps1", -0.25}, {"B1", 0.01}}, {{"nambu", m2(0.01, 0.05, 0.05, 0.02)}},
      {"n_d", "Ac_d", "selfc_d", "SZd", "SigmaHartree_d_dc", "hop0"}},
     {"2orb-UJ", "SPSU2",
      {{"U1", 0.5}, {"U2", 0.5}, {"U12", 0.3}, {"J12", 0.1}, {"eps1", -0.4}, {"eps2", -0.4}},
      {{"nambu", nambu(m2(-0.02, dcomplex(0.03, 0.01), dcomplex(0.03, -0.01), 0.01), m2(-0.02, dcomplex(0.03, 0.01), dcomplex(0.03, -0.01), 0.01),
                       m2(0.05, 0.04, 0.04, 0.02))}},
      {"n_d1", "A_d2", "Ac_d2", "selfc_d1", "S_d1S_d2", "SigmaHartree_d1_d2c", "SigmaHartree_d1_d2c_im"}},
  };
  for (auto const &c : cases) {
    auto const label = c.model + " " + c.symtype;
    scratch_dir const scratch(c.model + "-" + c.symtype);
    auto S = make_solver(c.model, c.symtype);
    std::string data;
    auto const e = error_of([&] { data = seed(S, params(c.parameters, c.h_loc), scratch.path); });
    ASSERT_EQ(e, "") << label << ": " << read(scratch.path / "seed.log");
    for (auto const &op : c.operators) EXPECT_TRUE(has_operator(data, op)) << label << ": " << op;
  }

  scratch_dir const models("models");
  std::ofstream(models.path / "open.m") << "def1ch[1];\nHint = U1 hubbard[d[]] (* no final semicolon *)";
  std::ofstream(models.path / "side.m") << "def1ch[2];\nHint = U1 hubbard[d[]] + Ua hubbard[a[]];\n";
  {
    scratch_dir const scratch("open");
    auto S = make_solver((models.path / "open.m").string(), "QS");
    EXPECT_EQ(error_of([&] { seed(S, params({{"U1", 0.5}}, {{"imp", m1(-0.25)}}), scratch.path); }), "") << read(scratch.path / "seed.log");
  }
  {
    scratch_dir const scratch("side");
    auto S = make_solver((models.path / "side.m").string(), "QS");
    std::string data;
    auto const e = error_of([&] { data = seed(S, params({{"U1", 0.5}, {"Ua", 0.3}}, {{"imp", m2(-0.25, 0.1, 0.1, -0.15)}}), scratch.path); });
    ASSERT_EQ(e, "") << read(scratch.path / "seed.log");
    for (auto const *op : {"n_a", "self_a", "SigmaHartree_d_a"}) EXPECT_TRUE(has_operator(data, op)) << op;
  }
}

// A SIAM in U1, SPSU2 and SPU1 through nrginit++ and NRG Ljubljana, from the files the interface writes: every
// spectrum of the table has its bins, each of G the weight 1 on the diagonal and 0 off it, every Hartree singlet its
// expectation value, the diagonal ones those of the Hubbard Hint
TEST(Seed, RunNewSymmetryTypes) {
  struct case_t {
    std::string symtype;
    h_loc_t h_loc;
  };
  std::vector<case_t> const cases = {
     {"U1", {{"ud", m2(0.01, dcomplex(0.02, 0.01), dcomplex(0.02, -0.01), -0.01)}}},
     {"SPSU2", {{"nambu", m2(0.01, 0.05, 0.05, -0.01)}}},
     {"SPU1", {{"nambu", m2(0.01, 0.05, 0.05, 0.02)}}},
  };
  for (auto const &c : cases) {
    scratch_dir const scratch("run-" + c.symtype);
    auto S  = make_solver("SIAM", c.symtype);
    std::map<std::string, double> parameters{{"U1", 0.5}, {"eps1", -0.25}};
    if (c.symtype != "SPSU2") parameters["B1"] = 0.0; // the field of the SIAM in U1 and SPU1
    auto sp = params(parameters, c.h_loc);
    sp.T    = 0.1;
    auto const chain = has_holes(S) ? nambu_chain(S.chain_modes()) : test_chain(S.chain_modes());
    auto e           = error_of([&] {
      write_calculation(scratch.path.string(), S.calculation(chain, sp), chain.chain);
      nrg::generate_seed(scratch.path.string(), (scratch.path / "seed.log").string());
    });
    ASSERT_EQ(e, "") << c.symtype << ": " << read(scratch.path / "seed.log");
    e = error_of([&] { nrg::solve(scratch.path.string(), scratch.path.string(), (scratch.path / "solve.log").string()); });
    ASSERT_EQ(e, "") << c.symtype << ": " << read(scratch.path / "solve.log");
    auto const &table  = S.correlator_table();
    auto const spectra = selected_spectra(options_t{}, table);
    twist_result_t t;
    e = error_of([&] { t = read_twist(scratch.path.string(), 1, spectra, true, false); });
    ASSERT_EQ(e, "") << c.symtype;
    for (auto const &[name, file] : spectra) EXPECT_FALSE(t.spectra.at(name).weight.empty()) << c.symtype << ": " << name;
    for (auto const &g : table.correlators.at("G")) {
      double total = 0;
      for (auto const w : t.spectra.at(g.nrg_name).weight) total += w;
      EXPECT_NEAR(total, g.element.i == g.element.j ? 1.0 : 0.0, 1e-6) << c.symtype << ": " << g.nrg_name;
    }
    bool const complex = c.symtype == "U1";
    for (auto const &h : table.hartree) {
      EXPECT_TRUE(t.customfdm.contains(h.op)) << c.symtype << ": " << h.op;
      if (complex and not h.op_imag.empty()) EXPECT_TRUE(t.customfdm.contains(h.op_imag)) << c.symtype << ": " << h.op_imag;
    }
    // Σ_H of Hint = U n↑n↓: U<n↓> for d↑ and -U<n↑> for the hole d↓†, in SPSU2 averaged over the spins
    auto const &v  = t.customfdm;
    double const U = 0.5;
    if (c.symtype == "U1") {
      EXPECT_NEAR(v.at("SigmaHartree_d_u"), U * v.at("n_d_d"), 1e-10);
      EXPECT_NEAR(v.at("SigmaHartree_d_d"), U * v.at("n_d_u"), 1e-10);
    } else if (c.symtype == "SPU1") {
      EXPECT_NEAR(v.at("SigmaHartree_d"), U * v.at("n_d_d"), 1e-10);
      EXPECT_NEAR(v.at("SigmaHartree_dc"), -U * v.at("n_d_u"), 1e-10);
    } else {
      EXPECT_NEAR(v.at("SigmaHartree_d"), U / 2 * v.at("n_d"), 1e-10);
      EXPECT_NEAR(v.at("SigmaHartree_dc"), -U / 2 * v.at("n_d"), 1e-10);
    }
    if (c.symtype != "SPSU2") EXPECT_GT(std::abs(v.at("n_d_u") - v.at("n_d_d")), 1e-3) << c.symtype; // the spins told apart
  }
}

// A parameter of the model that model_parameters does not give is named, with NRG Ljubljana's error and the twist
TEST(Seed, UnboundParameter) {
  auto S     = make_solver("SIAM", "QS");
  auto const e = error_of([&] { S.solve_chain(test_chain(S.chain_modes()), params({{"eps1", -0.25}})); });
  EXPECT_TRUE(contains(e, "the seed of the twist z=1")) << e;
  EXPECT_TRUE(contains(e, "SIAM/model.m uses the parameter U1, which model_parameters does not give")) << e;
  EXPECT_TRUE(contains(e, "Unresolved symbol U1")) << e;
  auto const at = e.find("(the files are in ");
  ASSERT_NE(at, std::string::npos) << e;
  fs::remove_all(e.substr(at + 18, e.find(')', at) - at - 18));
}

// Only an unresolved symbol of the model's files that is not given is explained
TEST(Seed, ExplainedError) {
  models::model_files_t const files{"/m/model.m", "def1ch[1];\nHeps = eps1 number[d[]];\nHint = U1 hubbard[d[]];\n",
                                    "mtSingletOp[\"x\", g2 number[d[]]];\n"};
  EXPECT_EQ(explain_seed_error("model.m:2:8: Unresolved symbol eps1", files, {{"U1", 1}}),
            "the model /m/model.m uses the parameter eps1, which model_parameters does not give (model.m:2:8: Unresolved symbol eps1)");
  EXPECT_TRUE(contains(explain_seed_error("modeloperators.m:1:20: Unresolved symbol g2", files, {}), "uses the parameter g2,"));
  EXPECT_EQ(explain_seed_error("x: Unresolved symbol eps", files, {}), "x: Unresolved symbol eps");
  EXPECT_EQ(explain_seed_error("x: Unresolved symbol eps1", files, {{"eps1", 0}}), "x: Unresolved symbol eps1");
  EXPECT_EQ(explain_seed_error("something else", files, {}), "something else");
}

MAKE_MAIN
