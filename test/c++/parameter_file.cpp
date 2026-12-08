// Parameter-file text through nrg/parameter_file.hpp (NRG Ljubljana's reader)

#include <gtest/gtest.h>

#include <nrgljubljana_interface/nrg/parameter_file.hpp>

#include <stdexcept>
#include <string>
#include <vector>

using namespace nrgljubljana_interface::nrg;

namespace {

  // The error message of read_parameter_sections(text, source), or "" if it parses
  std::string error_of(std::string const &text, std::string const &source = {}) {
    try {
      read_parameter_sections(text, source);
    } catch (std::invalid_argument const &e) { return e.what(); }
    return {};
  }

  bool contains(std::string const &s, std::string const &part) { return s.find(part) != std::string::npos; }

} // namespace

// ---- Valid input ----

TEST(ParameterFile, SectionsAndKeys) {
  auto s = read_parameter_sections("[a]\nx=1\ny=two words\n[b]\nx=3\n");
  ASSERT_EQ(s.size(), 2u);
  EXPECT_EQ(s.at("a").at("x"), "1");
  EXPECT_EQ(s.at("a").at("y"), "two words");
  EXPECT_EQ(s.at("b").at("x"), "3"); // the same key in another section is a different key
}

TEST(ParameterFile, WhitespaceCommentsAndBlankLines) {
  auto s = read_parameter_sections("# leading comment\n\n[sec]\n\t key  =  value \t\n   # indented comment\n\nk2=v2\r\n");
  ASSERT_EQ(s.size(), 1u);
  auto const &sec = s.at("sec");
  EXPECT_EQ(sec.size(), 2u);
  EXPECT_EQ(sec.at("key"), "value");
  EXPECT_EQ(sec.at("k2"), "v2"); // Windows line ending
}

TEST(ParameterFile, SplitAtFirstEquals) {
  auto s = read_parameter_sections("[c]\na key[0,1]=x:y-z\nexpr=a=b\n");
  EXPECT_EQ(s.at("c").at("a key[0,1]"), "x:y-z"); // keys may contain spaces and brackets
  EXPECT_EQ(s.at("c").at("expr"), "a=b");
}

TEST(ParameterFile, EmptyValuesAndSections) {
  auto s = read_parameter_sections("[a]\nempty=\nspaces=   \n[b]\n");
  EXPECT_EQ(s.at("a").at("empty"), "");
  EXPECT_EQ(s.at("a").at("spaces"), "");
  EXPECT_TRUE(s.at("b").empty());
  EXPECT_TRUE(read_parameter_sections("").empty());
  EXPECT_TRUE(read_parameter_sections("# only a comment\n\n").empty());
}

TEST(ParameterFile, HashAfterValueIsPartOfValue) {
  // Comments are whole lines only, as in NRG Ljubljana
  auto s = read_parameter_sections("[a]\nx=1 # not a comment\n");
  EXPECT_EQ(s.at("a").at("x"), "1 # not a comment");
}

TEST(ParameterFile, NoFinalNewline) {
  auto s = read_parameter_sections("[a]\nx=1");
  EXPECT_EQ(s.at("a").at("x"), "1");
}

TEST(ParameterFile, NrgParameterFile) {
  // A parameter file as the solver renders it: model parameters in [extra], NRG Ljubljana's in [param]
  auto s = read_parameter_sections(R"([extra]
U1=0.5
eps1=-0.25

[param]
# the model and its symmetry type
model=model.m
symtype=QS
Lambda=2
T=0.001
ops=n_d A_d self_d SigmaHartree
specd=A_d-A_d self_d-A_d
specs=
)",
                                   "calc/1/param");
  EXPECT_EQ(s.size(), 2u);
  EXPECT_EQ(s.at("extra").size(), 2u);
  EXPECT_EQ(s.at("extra").at("eps1"), "-0.25");
  EXPECT_EQ(s.at("param").at("model"), "model.m");
  EXPECT_EQ(s.at("param").at("symtype"), "QS");
  EXPECT_EQ(split_list(s.at("param").at("ops")).size(), 4u);
  EXPECT_EQ(split_list(s.at("param").at("specd")), (std::vector<std::string>{"A_d-A_d", "self_d-A_d"}));
  EXPECT_TRUE(split_list(s.at("param").at("specs")).empty());
}

// ---- Lists ----

TEST(ParameterFile, SplitList) {
  EXPECT_EQ(split_list("U1 eps1"), (std::vector<std::string>{"U1", "eps1"}));
  EXPECT_EQ(split_list("  up:1 \t dn:1  "), (std::vector<std::string>{"up:1", "dn:1"}));
  EXPECT_EQ(split_list("one"), (std::vector<std::string>{"one"}));
  EXPECT_TRUE(split_list("").empty());
  EXPECT_TRUE(split_list(" \t ").empty());
}

// ---- Invalid input: each error names the line ----

TEST(ParameterFile, LineWithoutEquals) {
  auto e = error_of("[a]\nx=1\ntypo line\n");
  EXPECT_TRUE(contains(e, "line 3")) << e;
  EXPECT_TRUE(contains(e, "typo line")) << e;
}

TEST(ParameterFile, MalformedSectionHeader) {
  EXPECT_TRUE(contains(error_of("[a\nx=1\n"), "line 1: malformed section header"));
  EXPECT_TRUE(contains(error_of("[a] trailing\n"), "malformed section header"));
  EXPECT_TRUE(contains(error_of("[]\n"), "empty section name"));
  EXPECT_TRUE(contains(error_of("[  ]\n"), "whitespace in a section header"));
}

TEST(ParameterFile, HeaderExactlyName) {
  // As the solver reads its parameter files: no whitespace around or inside the brackets, no \r on a header line
  EXPECT_TRUE(contains(error_of("  [sec]\nx=1\n"), "line 1: whitespace in a section header"));
  EXPECT_TRUE(contains(error_of("[ sec ]\nx=1\n"), "whitespace in a section header"));
  EXPECT_TRUE(contains(error_of("[sec]\r\nx=1\n"), "whitespace in a section header"));
}

TEST(ParameterFile, DuplicateSection) {
  auto e = error_of("[a]\nx=1\n[b]\n[a]\ny=2\n");
  EXPECT_TRUE(contains(e, "line 4")) << e;
  EXPECT_TRUE(contains(e, "[a] given twice")) << e;
}

TEST(ParameterFile, KeyBeforeSection) {
  auto e = error_of("# comment\nx=1\n[a]\n");
  EXPECT_TRUE(contains(e, "line 2: key before the first section")) << e;
}

TEST(ParameterFile, EmptyKey) {
  auto e = error_of("[a]\n=value\n");
  EXPECT_TRUE(contains(e, "line 2: empty key")) << e;
  EXPECT_TRUE(contains(error_of("[a]\n  = value\n"), "empty key"));
}

TEST(ParameterFile, DuplicateKey) {
  auto e = error_of("[a]\nx=1\n x = 2\n");
  EXPECT_TRUE(contains(e, "line 3")) << e;
  EXPECT_TRUE(contains(e, "\"x\" given twice")) << e;
}

TEST(ParameterFile, SourceInMessage) {
  auto e = error_of("[a]\nbad\n", "calc/1/param");
  EXPECT_EQ(e.rfind("calc/1/param: line 2:", 0), 0u) << e;
  // Without a source the message starts with the line
  EXPECT_EQ(error_of("[a]\nbad\n").rfind("line 2:", 0), 0u);
}
