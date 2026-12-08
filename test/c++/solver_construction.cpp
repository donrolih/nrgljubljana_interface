// Constructing the solver from a model (no NRG run): the lookup of the model, NRG Ljubljana's description of it, and
// the block structure. On several ranks, rank 0 describes the model and every rank gets the same solver.

#include <nrgljubljana_interface/solver_core.hpp>

#include <triqs/test_tools/gfs.hpp>

#include <h5/h5.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <vector>

using namespace nrgljubljana_interface;
namespace fs = std::filesystem;

namespace {

  solver_core make_solver(std::string const &model, std::string const &symtype, std::map<std::string, std::string> const &block_names = {},
                          std::string const &modeldir = {}) {
    constr_params_t cp;
    cp.model       = model;
    cp.symtype     = symtype;
    cp.block_names = block_names;
    cp.modeldir    = modeldir;
    return solver_core{cp};
  }

  template <typename F> std::string error_of(F &&f) {
    try {
      f();
    } catch (std::exception const &e) { return e.what(); }
    return {};
  }

  bool contains(std::string const &s, std::string const &part) { return s.find(part) != std::string::npos; }

  fs::path shipped_models() {
    auto const *dir = std::getenv("NRGIF_MODEL_DIR");
    if (dir == nullptr) throw std::runtime_error("NRGIF_MODEL_DIR is not set");
    return dir;
  }

  // A fresh directory under the working directory, removed at the end of the test
  struct scratch_dir {
    fs::path path;
    explicit scratch_dir(std::string const &name) : path(fs::absolute("solver_construction-" + name)) {
      fs::remove_all(path);
      fs::create_directories(path);
    }
    ~scratch_dir() { fs::remove_all(path); }
  };

  void write(fs::path const &file, std::string const &text) {
    fs::create_directories(file.parent_path());
    std::ofstream(file) << text;
  }

  std::vector<std::string> names(gf_struct_t const &s) {
    std::vector<std::string> result;
    for (auto const &[name, size] : s) result.push_back(name);
    return result;
  }

  struct expected_t {
    std::string model, symtype;
    gf_struct_t gf;
    long chi;
    std::map<std::string, long> degeneracy;
  };

  // The structures the templates of these models had (gf, chi and degeneracy of their manifests at templates-final)
  std::vector<expected_t> const expected = {
     {"SIAM", "QS", {{"imp", 1}}, 1, {{"imp", 2}}},
     {"SIAM", "QSZ", {{"up", 1}, {"dn", 1}}, 1, {{"up", 1}, {"dn", 1}}},
     {"SIAM", "ISO", {{"imp", 1}}, 1, {{"imp", 2}}},
     {"2orb-UJ", "QS", {{"imp", 2}}, 2, {{"imp", 2}}},
     {"Holstein", "QS", {{"imp", 1}}, 1, {{"imp", 2}}},
  };

} // namespace

TEST(SolverConstruction, ShippedModels) {
  for (auto const &e : expected) {
    auto const S     = make_solver(e.model, e.symtype);
    auto const label = e.model + " " + e.symtype;
    EXPECT_EQ(S.gf_struct, e.gf) << label;
    EXPECT_EQ(S.Delta_struct, e.gf) << label;
    EXPECT_EQ(S.chi_struct, (gf_struct_t{{"imp", e.chi}})) << label;
    EXPECT_EQ(S.degeneracy(), e.degeneracy) << label;
    EXPECT_EQ(S.Delta_w.block_names(), names(e.gf)) << label;
    ASSERT_TRUE(S.G_w) << label;
    EXPECT_EQ(S.G_w->block_names(), names(e.gf)) << label;
    EXPECT_TRUE(S.correlator_table().correlators.empty()) << label;
  }
}

TEST(SolverConstruction, Description) {
  auto const siam = make_solver("SIAM", "QSZ");
  EXPECT_EQ(siam.model_description(), (nrg::model_description_t{1, {"d[]"}}));
  EXPECT_TRUE(siam.model_files().model_file.ends_with("/SIAM/QSZ/model.m"));
  EXPECT_EQ(siam.blocks()[1], (models::block_t{"dn", 1, {{0, models::spin_t::down}}}));

  auto const two = make_solver("2orb-UJ", "QS");
  EXPECT_EQ(two.model_description(), (nrg::model_description_t{2, {"d[1]", "d[2]"}}));
  EXPECT_EQ(two.blocks(), (models::block_structure_t{{"imp", 2, {{0, models::spin_t::both}, {1, models::spin_t::both}}}}));

  EXPECT_TRUE(make_solver("SIAM", "ISO").model_files().model_file.ends_with("/SIAM/ISO/model.m"));
}

TEST(SolverConstruction, NameDirectoryAndFile) {
  for (auto const &[model, symtype] : std::vector<std::pair<std::string, std::string>>{{"SIAM", "QS"}, {"SIAM", "ISO"}, {"2orb-UJ", "QS"}}) {
    auto const by_name = make_solver(model, symtype);
    auto const by_dir  = make_solver((shipped_models() / model).string(), symtype);
    auto const by_file = make_solver(by_name.model_files().model_file, symtype);
    for (auto const *S : {&by_dir, &by_file}) {
      EXPECT_EQ(S->model_files().model_file, by_name.model_files().model_file) << model << " " << symtype;
      EXPECT_EQ(S->model_files().model_text, by_name.model_files().model_text) << model << " " << symtype;
      EXPECT_EQ(S->model_description(), by_name.model_description()) << model << " " << symtype;
      EXPECT_EQ(S->blocks(), by_name.blocks()) << model << " " << symtype;
    }
  }
}

TEST(SolverConstruction, ModelDir) {
  scratch_dir const scratch("modeldir");
  write(scratch.path / "Mine" / "model.m", "def2ch[2];\nimpuritybasis = {d[2], d[1]};\nHint = U1 hubbard[d[1]] + U2 hubbard[d[2]];\n");
  auto const S = make_solver("Mine", "QSZ", {}, scratch.path.string());
  EXPECT_EQ(S.model_description(), (nrg::model_description_t{2, {"d[2]", "d[1]"}}));
  EXPECT_EQ(S.gf_struct, (gf_struct_t{{"up", 2}, {"dn", 2}}));
}

TEST(SolverConstruction, BlockNames) {
  auto const S = make_solver("SIAM", "QSZ", {{"up", "u"}, {"dn", "d"}});
  EXPECT_EQ(S.gf_struct, (gf_struct_t{{"u", 1}, {"d", 1}}));
  EXPECT_EQ(S.Delta_struct, S.gf_struct);
  EXPECT_EQ(S.degeneracy(), (std::map<std::string, long>{{"u", 1}, {"d", 1}}));
  EXPECT_EQ(S.Delta_w.block_names(), (std::vector<std::string>{"u", "d"}));
  EXPECT_EQ(S.chi_struct, (gf_struct_t{{"imp", 1}}));

  auto const T = make_solver("SIAM", "QS", {{"imp", "up_0"}});
  EXPECT_EQ(T.gf_struct, (gf_struct_t{{"up_0", 1}}));
  EXPECT_EQ(T.degeneracy(), (std::map<std::string, long>{{"up_0", 2}}));

  auto const e = error_of([] { make_solver("SIAM", "QSZ", {{"imp", "x"}}); });
  EXPECT_TRUE(contains(e, "imp is not a block (blocks: up, dn)")) << e;
}

TEST(SolverConstruction, Refused) {
  auto e = error_of([] { make_solver("NoSuchModel", "QS"); });
  EXPECT_TRUE(contains(e, "no model directory")) << e;
  e = error_of([] { make_solver("SIAM", "U1"); });
  EXPECT_TRUE(contains(e, "symtype=U1")) << e;
}

TEST(SolverConstruction, ModelErrorFromNrgLjubljana) {
  scratch_dir const scratch("bad");
  auto const file = scratch.path / "bad.m";
  write(file, "def1ch[2];\nimpuritybasis = {d[], d[]};\nHint = U1 hubbard[d[]];\n");
  auto const e = error_of([&] { make_solver(file.string(), "QSZ"); });
  EXPECT_TRUE(contains(e, "impuritybasis must not repeat an orbital")) << e;
  EXPECT_TRUE(contains(e, file.string())) << e;
}

TEST(SolverConstruction, SolveRefused) {
  auto S       = make_solver("SIAM", "QS");
  auto const e = error_of([&] { S.solve(solve_params_t{}); });
  EXPECT_TRUE(contains(e, "not implemented yet")) << e;
}

TEST(SolverConstruction, H5RoundTripWithoutModelFiles) {
  std::string const model     = "def1ch[1];\nHint = U1 hubbard[d[]];\n";
  std::string const operators = "(* no operators *)\n";
  {
    scratch_dir const scratch("h5");
    write(scratch.path / "Mine" / "model.m", model);
    write(scratch.path / "Mine" / "modeloperators.m", operators);
    auto S = make_solver((scratch.path / "Mine").string(), "QSZ", {{"dn", "down"}});
    S.Delta_w[1].data() = 0.25i;
    h5::file f("solver_construction.h5", 'w');
    h5_write(f, "S", S);
  } // the model files are removed here
  h5::file f("solver_construction.h5", 'r');
  auto const T = solver_core::h5_read_construct(f, "S");
  EXPECT_EQ(T.model_files().model_text, model);
  EXPECT_EQ(T.model_files().operators_text, operators);
  EXPECT_EQ(T.model_description(), (nrg::model_description_t{1, {"d[]"}}));
  EXPECT_EQ(T.constr_params.block_names, (std::map<std::string, std::string>{{"dn", "down"}}));
  EXPECT_EQ(T.gf_struct, (gf_struct_t{{"up", 1}, {"down", 1}}));
  EXPECT_EQ(T.Delta_w[1].data()(0, 0, 0), 0.25i);
}

TEST(SolverConstruction, ArchiveWithoutModelTextsRefused) {
  {
    h5::file f("solver_construction_old.h5", 'w');
    auto g = h5::group(f).create_group("S");
    h5_write(g, "constr_params", constr_params_t{});
  }
  h5::file f("solver_construction_old.h5", 'r');
  auto const e = error_of([&] { (void)solver_core::h5_read_construct(f, "S"); });
  EXPECT_TRUE(contains(e, "stored without the texts of its model")) << e;
}

MAKE_MAIN
