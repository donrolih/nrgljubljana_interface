// Models (models/model.hpp): finding the files of a model, and the block structure

#include <gtest/gtest.h>

#include <nrgljubljana_interface/models/model.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <tuple>

using namespace nrgljubljana_interface::models;
namespace fs = std::filesystem;

namespace {

  // A fresh directory under the working directory, removed at the end of the test
  struct scratch_dir {
    fs::path path;
    explicit scratch_dir(std::string const &name) : path(fs::absolute("models-" + name)) {
      fs::remove_all(path);
      fs::create_directories(path);
    }
    ~scratch_dir() { fs::remove_all(path); }
  };

  void write(fs::path const &file, std::string const &text) {
    fs::create_directories(file.parent_path());
    std::ofstream(file) << text;
  }

  template <typename F> std::string error_of(F &&f) {
    try {
      f();
    } catch (std::invalid_argument const &e) { return e.what(); }
    return {};
  }

} // namespace

TEST(Models, BlockStructureQsIso) {
  for (std::string symtype : {"QS", "ISO"}) {
    auto const blocks = block_structure(symtype, 2);
    ASSERT_EQ(blocks.size(), 1u);
    EXPECT_EQ(blocks[0].name, "imp");
    EXPECT_EQ(blocks[0].degeneracy, 2);
    EXPECT_EQ(blocks[0].components, (std::vector<component_t>{{0, spin_t::both}, {1, spin_t::both}}));
  }
  EXPECT_EQ(gf_struct(block_structure("QS", 1)), (gf_struct_t{{"imp", 1}}));
  EXPECT_EQ(degeneracy(block_structure("ISO", 1)), (std::map<std::string, long>{{"imp", 2}}));
}

TEST(Models, BlockStructureQsz) {
  auto const blocks = block_structure("QSZ", 2);
  ASSERT_EQ(blocks.size(), 2u);
  EXPECT_EQ(blocks[0], (block_t{"up", 1, {{0, spin_t::up}, {1, spin_t::up}}}));
  EXPECT_EQ(blocks[1], (block_t{"dn", 1, {{0, spin_t::down}, {1, spin_t::down}}}));
  EXPECT_EQ(gf_struct(block_structure("QSZ", 1)), (gf_struct_t{{"up", 1}, {"dn", 1}}));
  EXPECT_EQ(degeneracy(blocks), (std::map<std::string, long>{{"up", 1}, {"dn", 1}}));
}

TEST(Models, BlockStructureU1) {
  auto const blocks = block_structure("U1", 2);
  ASSERT_EQ(blocks.size(), 1u);
  EXPECT_EQ(blocks[0], (block_t{"ud", 1, {{0, spin_t::up}, {1, spin_t::up}, {0, spin_t::down}, {1, spin_t::down}}}));
  EXPECT_EQ(gf_struct(block_structure("U1", 1)), (gf_struct_t{{"ud", 2}}));
  EXPECT_EQ(degeneracy(blocks), (std::map<std::string, long>{{"ud", 1}}));
}

TEST(Models, BlockStructureNambu) {
  for (std::string symtype : {"SPSU2", "SPU1"}) {
    auto const blocks = block_structure(symtype, 2);
    ASSERT_EQ(blocks.size(), 1u);
    EXPECT_EQ(blocks[0], (block_t{"nambu", 1, {{0, spin_t::up}, {1, spin_t::up}, {0, spin_t::down, true}, {1, spin_t::down, true}}}))
       << symtype;
    EXPECT_EQ(gf_struct(block_structure(symtype, 1)), (gf_struct_t{{"nambu", 2}})) << symtype;
    EXPECT_EQ(degeneracy(blocks), (std::map<std::string, long>{{"nambu", 1}})) << symtype;
  }
}

TEST(Models, Holes) {
  using holes_t = std::map<std::string, std::vector<long>>;
  EXPECT_EQ(holes(block_structure("QS", 2)), holes_t{});
  EXPECT_EQ(holes(block_structure("U1", 2)), holes_t{});
  EXPECT_EQ(holes(block_structure("SPSU2", 1)), (holes_t{{"nambu", {1}}}));
  EXPECT_EQ(holes(block_structure("SPU1", 2)), (holes_t{{"nambu", {2, 3}}}));
}

TEST(Models, ComponentLabels) {
  using labels_t = std::vector<std::tuple<std::string, std::string, std::string>>;
  EXPECT_EQ(component_labels(block_structure("QS", 1), {"d"}), (component_labels_t{{"imp", labels_t{{"d", "both", "particle"}}}}));
  EXPECT_EQ(component_labels(block_structure("QSZ", 1), {"d"}),
            (component_labels_t{{"up", labels_t{{"d", "up", "particle"}}}, {"dn", labels_t{{"d", "dn", "particle"}}}}));
  EXPECT_EQ(component_labels(block_structure("U1", 2), {"d1", "d2"}),
            (component_labels_t{{"ud", labels_t{{"d1", "up", "particle"}, {"d2", "up", "particle"}, {"d1", "dn", "particle"}, {"d2", "dn", "particle"}}}}));
  EXPECT_EQ(component_labels(renamed(block_structure("SPSU2", 2), {{"nambu", "sc"}}), {"d", "a"}),
            (component_labels_t{{"sc", labels_t{{"d", "up", "particle"}, {"a", "up", "particle"}, {"d", "dn", "hole"}, {"a", "dn", "hole"}}}}));
  EXPECT_NE(error_of([] { component_labels(block_structure("QS", 2), {"d"}); }).find("orbital 1 has no label"), std::string::npos);
}

TEST(Models, SpinPartner) {
  auto const expect = [](spin_partner_t p, long i, long j, double sign) {
    EXPECT_EQ(p.i, i);
    EXPECT_EQ(p.j, j);
    EXPECT_EQ(p.sign, sign);
  };
  // One orbital: the particle 0, the hole 1
  expect(spin_partner(0, 0, 1), 1, 1, -1);
  expect(spin_partner(1, 1, 1), 0, 0, -1);
  expect(spin_partner(0, 1, 1), 1, 0, 1);
  expect(spin_partner(1, 0, 1), 0, 1, 1);
  // Two orbitals: the particles 0, 1, the holes 2, 3
  expect(spin_partner(0, 1, 2), 2, 3, -1);
  expect(spin_partner(0, 3, 2), 2, 1, 1);
  expect(spin_partner(3, 0, 2), 1, 2, 1);
  EXPECT_THROW(spin_partner(2, 0, 1), std::invalid_argument);
  EXPECT_THROW(spin_partner(0, 0, 0), std::invalid_argument);
}

TEST(Models, BlockStructureRefused) {
  EXPECT_NE(error_of([] { block_structure("P", 1); }).find("symtype=P"), std::string::npos);
  EXPECT_NE(error_of([] { block_structure("QS", 0); }).find("at least one impurity orbital"), std::string::npos);
}

TEST(Models, Renamed) {
  EXPECT_EQ(gf_struct(renamed(block_structure("QS", 2), {{"imp", "up_0"}})), (gf_struct_t{{"up_0", 2}}));
  EXPECT_EQ(gf_struct(renamed(block_structure("QSZ", 1), {{"dn", "down"}})), (gf_struct_t{{"up", 1}, {"down", 1}}));
  EXPECT_EQ(gf_struct(renamed(block_structure("QSZ", 1), {{"up", "dn"}, {"dn", "up"}})), (gf_struct_t{{"dn", 1}, {"up", 1}}));
  EXPECT_NE(error_of([] { renamed(block_structure("QS", 1), {{"up", "a"}}); }).find("up is not a block (blocks: imp)"), std::string::npos);
  EXPECT_NE(error_of([] { renamed(block_structure("QSZ", 1), {{"up", "dn"}}); }).find("two blocks named dn"), std::string::npos);
  EXPECT_NE(error_of([] { renamed(block_structure("QS", 1), {{"imp", ""}}); }).find("an empty name"), std::string::npos);
}

TEST(Models, ModeMap) {
  for (std::string symtype : {"QS", "ISO"}) {
    EXPECT_EQ(mode_map(block_structure(symtype, 1), 1), (std::vector<chain_mode_t>{{"imp", 0}}));
    EXPECT_EQ(mode_map(block_structure(symtype, 2), 2), (std::vector<chain_mode_t>{{"imp", 0}, {"imp", 1}}));
  }
  EXPECT_EQ(mode_map(block_structure("QSZ", 1), 1), (std::vector<chain_mode_t>{{"up", 0}, {"dn", 0}}));
  EXPECT_EQ(mode_map(block_structure("QSZ", 2), 2), (std::vector<chain_mode_t>{{"up", 0}, {"dn", 0}, {"up", 1}, {"dn", 1}}));
  EXPECT_EQ(mode_map(block_structure("U1", 2), 2), (std::vector<chain_mode_t>{{"ud", 0}, {"ud", 2}, {"ud", 1}, {"ud", 3}}));
  EXPECT_EQ(mode_map(block_structure("U1", 2), 1), (std::vector<chain_mode_t>{{"ud", 0}, {"ud", 2}}));
  for (std::string symtype : {"SPSU2", "SPU1"}) {
    EXPECT_EQ(mode_map(block_structure(symtype, 1), 1), (std::vector<chain_mode_t>{{"nambu", 0}, {"nambu", 1}})) << symtype;
    EXPECT_EQ(mode_map(block_structure(symtype, 2), 2), (std::vector<chain_mode_t>{{"nambu", 0}, {"nambu", 2}, {"nambu", 1}, {"nambu", 3}}))
       << symtype;
  }
  // A side-coupled orbital (n = 2, K = 1) has no mode
  EXPECT_EQ(mode_map(block_structure("QS", 2), 1), (std::vector<chain_mode_t>{{"imp", 0}}));
  EXPECT_EQ(mode_map(block_structure("QSZ", 2), 1), (std::vector<chain_mode_t>{{"up", 0}, {"dn", 0}}));
  // Renamed blocks keep their modes
  EXPECT_EQ(mode_map(renamed(block_structure("QSZ", 1), {{"up", "u"}}), 1), (std::vector<chain_mode_t>{{"u", 0}, {"dn", 0}}));
  EXPECT_NE(error_of([] { mode_map(block_structure("QS", 1), 2); }).find("between 1 and"), std::string::npos);
  EXPECT_NE(error_of([] { mode_map(block_structure("QS", 1), 0); }).find("between 1 and"), std::string::npos);
}

TEST(Models, ModeOf) {
  auto const blocks = block_structure("QSZ", 2);
  auto const modes  = mode_map(blocks, 2);
  // There and back
  for (long m = 0; m < long(modes.size()); ++m) EXPECT_EQ(mode_of(modes, blocks, modes[m].block, modes[m].index), m);
  auto const side = mode_map(blocks, 1);
  EXPECT_EQ(mode_of(side, blocks, "dn", 0), 1);
  EXPECT_EQ(mode_of(side, blocks, "up", 1), -1);
  EXPECT_NE(error_of([&] { mode_of(side, blocks, "imp", 0); }).find("imp[0] is not a component"), std::string::npos);
  EXPECT_NE(error_of([&] { mode_of(side, blocks, "up", 2); }).find("up[2] is not a component"), std::string::npos);
}

TEST(Models, ShippedModels) {
  // The tests point $NRGIF_MODEL_DIR at the repository's models
  auto const siam = find_model("SIAM", "QS", "");
  EXPECT_TRUE(siam.model_file.ends_with("/SIAM/model.m"));
  EXPECT_NE(siam.model_text.find("Hint = U1 hubbard[d[]];"), std::string::npos);
  EXPECT_FALSE(siam.operators_text);
  EXPECT_TRUE(find_model("SIAM", "QSZ", "").model_file.ends_with("/SIAM/QSZ/model.m"));
  EXPECT_TRUE(find_model("SIAM", "ISO", "").model_file.ends_with("/SIAM/ISO/model.m"));
  EXPECT_NE(find_model("2orb-UJ", "QS", "").model_text.find("impuritybasis = {d[1], d[2]};"), std::string::npos);
  EXPECT_NE(find_model("Holstein", "QS", "").model_text.find("phononnumber[Nph]"), std::string::npos);
}

TEST(Models, DirectoryAndOverrides) {
  scratch_dir const scratch("directory");
  auto const dir = scratch.path / "mine";
  write(dir / "model.m", "base");
  write(dir / "modeloperators.m", "base operators");
  write(dir / "QSZ" / "modeloperators.m", "qsz operators");
  write(dir / "ISO" / "model.m", "iso");

  auto const qs = find_model(dir.string(), "QS", "");
  EXPECT_EQ(qs.model_file, (dir / "model.m").string());
  EXPECT_EQ(qs.model_text, "base");
  EXPECT_EQ(qs.operators_text, "base operators");

  auto const qsz = find_model(dir.string(), "QSZ", "");
  EXPECT_EQ(qsz.model_text, "base");
  EXPECT_EQ(qsz.operators_text, "qsz operators");

  auto const iso = find_model(dir.string(), "ISO", "");
  EXPECT_EQ(iso.model_file, (dir / "ISO" / "model.m").string());
  EXPECT_EQ(iso.model_text, "iso");
  EXPECT_EQ(iso.operators_text, "base operators");

  // A name is looked up in modeldir, which takes precedence over $NRGIF_MODEL_DIR
  EXPECT_EQ(find_model("mine", "QSZ", scratch.path.string()).operators_text, "qsz operators");
}

TEST(Models, File) {
  scratch_dir const scratch("file");
  write(scratch.path / "a" / "my.m", "a model");
  write(scratch.path / "b" / "my.m", "b model");
  write(scratch.path / "b" / "modeloperators.m", "b operators");

  auto const a = find_model((scratch.path / "a" / "my.m").string(), "QS", "");
  EXPECT_EQ(a.model_file, (scratch.path / "a" / "my.m").string());
  EXPECT_EQ(a.model_text, "a model");
  EXPECT_FALSE(a.operators_text);
  EXPECT_EQ(find_model((scratch.path / "b" / "my.m").string(), "QS", "").operators_text, "b operators");
}

TEST(Models, NotFound) {
  scratch_dir const scratch("missing");
  fs::create_directories(scratch.path / "empty");
  EXPECT_NE(error_of([&] { find_model("NoSuchModel", "QS", scratch.path.string()); }).find("no model directory"), std::string::npos);
  EXPECT_NE(error_of([&] { find_model((scratch.path / "empty").string(), "QS", ""); }).find("no model.m in"), std::string::npos);
  EXPECT_NE(error_of([&] { find_model((scratch.path / "none.m").string(), "QS", ""); }).find("no file"), std::string::npos);
  EXPECT_NE(error_of([] { find_model("", "QS", ""); }).find("model: empty"), std::string::npos);
}
