#include "./model.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace nrgljubljana_interface::models {

  namespace {

    namespace fs = std::filesystem;

    std::string read_text(fs::path const &file) {
      std::ifstream in(file);
      if (not in) throw std::invalid_argument("Cannot read " + file.string());
      std::ostringstream text;
      text << in.rdbuf();
      return text.str();
    }

    std::optional<std::string> read_if_present(fs::path const &file) {
      if (not fs::is_regular_file(file)) return std::nullopt;
      return read_text(file);
    }

    std::string names(block_structure_t const &blocks) {
      std::string text;
      for (auto const &b : blocks) text += (text.empty() ? "" : ", ") + b.name;
      return text;
    }

  } // namespace

  std::string default_model_dir() {
    if (char const *dir = std::getenv("NRGIF_MODEL_DIR")) return dir;
    return NRGIF_MODEL_DIR;
  }

  model_files_t find_model(std::string const &model, std::string const &symtype, std::string const &modeldir) {
    if (model.empty()) throw std::invalid_argument("model: empty");
    if (model.ends_with(".m")) {
      auto const file = fs::absolute(model);
      if (not fs::is_regular_file(file)) throw std::invalid_argument("model=" + model + ": no file " + file.string());
      return {file.string(), read_text(file), read_if_present(file.parent_path() / "modeloperators.m")};
    }
    auto const directory = fs::absolute(model.find('/') == std::string::npos ? fs::path(modeldir.empty() ? default_model_dir() : modeldir) / model : fs::path(model));
    if (not fs::is_directory(directory)) throw std::invalid_argument("model=" + model + ": no model directory " + directory.string());
    auto const pick = [&](std::string const &name) -> std::optional<fs::path> {
      for (auto const &dir : {directory / symtype, directory})
        if (fs::is_regular_file(dir / name)) return dir / name;
      return std::nullopt;
    };
    auto const file = pick("model.m");
    if (not file)
      throw std::invalid_argument("model=" + model + ": no model.m in " + (directory / symtype).string() + " or " + directory.string());
    auto const operators = pick("modeloperators.m");
    return {file->string(), read_text(*file), operators ? std::optional(read_text(*operators)) : std::nullopt};
  }

  block_structure_t block_structure(std::string const &symtype, long orbitals) {
    if (orbitals < 1) throw std::invalid_argument("A model needs at least one impurity orbital");
    auto const components = [orbitals](spin_t spin) {
      std::vector<component_t> result;
      for (long i = 0; i < orbitals; ++i) result.push_back({i, spin});
      return result;
    };
    if (symtype == "QS" or symtype == "ISO") return {{"imp", 2, components(spin_t::both)}};
    if (symtype == "QSZ") return {{"up", 1, components(spin_t::up)}, {"dn", 1, components(spin_t::down)}};
    if (symtype == "U1" or symtype == "SPSU2" or symtype == "SPU1") {
      auto const nambu = symtype != "U1";
      auto result      = components(spin_t::up);
      for (auto c : components(spin_t::down)) {
        c.hole = nambu;
        result.push_back(c);
      }
      return {{nambu ? "nambu" : "ud", 1, result}};
    }
    throw std::invalid_argument("symtype=" + symtype + ": models support QS, QSZ, ISO, U1, SPSU2 and SPU1");
  }

  block_structure_t renamed(block_structure_t blocks, std::map<std::string, std::string> const &block_names) {
    for (auto const &[from, to] : block_names) {
      auto block = std::find_if(blocks.begin(), blocks.end(), [&from](auto const &b) { return b.name == from; });
      if (block == blocks.end()) throw std::invalid_argument("block_names: " + from + " is not a block (blocks: " + names(blocks) + ")");
      if (to.empty()) throw std::invalid_argument("block_names: an empty name for block " + from);
    }
    for (auto &b : blocks)
      if (auto const entry = block_names.find(b.name); entry != block_names.end()) b.name = entry->second;
    std::set<std::string> seen;
    for (auto const &b : blocks)
      if (not seen.insert(b.name).second) throw std::invalid_argument("block_names: two blocks named " + b.name);
    return blocks;
  }

  gf_struct_t gf_struct(block_structure_t const &blocks) {
    gf_struct_t result;
    for (auto const &b : blocks) result.emplace_back(b.name, static_cast<long>(b.components.size()));
    return result;
  }

  std::map<std::string, long> degeneracy(block_structure_t const &blocks) {
    std::map<std::string, long> result;
    for (auto const &b : blocks) result[b.name] = b.degeneracy;
    return result;
  }

  std::map<std::string, std::vector<long>> holes(block_structure_t const &blocks) {
    std::map<std::string, std::vector<long>> result;
    for (auto const &b : blocks)
      for (long i = 0; i < long(b.components.size()); ++i)
        if (b.components[i].hole) result[b.name].push_back(i);
    return result;
  }

  spin_partner_t spin_partner(long i, long j, long n) {
    if (n < 1 or i < 0 or j < 0 or i >= 2 * n or j >= 2 * n)
      throw std::invalid_argument("spin_partner: (" + std::to_string(i) + ", " + std::to_string(j) + ") is not in a Nambu block of "
                                  + std::to_string(2 * n));
    auto const other = [n](long k) { return k < n ? k + n : k - n; };
    return {other(i), other(j), (i < n ? 1.0 : -1.0) * (j < n ? -1.0 : 1.0)};
  }

  component_labels_t component_labels(block_structure_t const &blocks, std::vector<std::string> const &labels) {
    component_labels_t result;
    for (auto const &b : blocks) {
      auto &list = result[b.name];
      for (auto const &c : b.components) {
        if (c.orbital < 0 or c.orbital >= long(labels.size()))
          throw std::invalid_argument("component_labels: orbital " + std::to_string(c.orbital) + " has no label");
        auto const spin = c.spin == spin_t::up ? "up" : c.spin == spin_t::down ? "dn" : "both";
        list.emplace_back(labels[c.orbital], spin, c.hole ? "hole" : "particle");
      }
    }
    return result;
  }

  std::vector<chain_mode_t> mode_map(block_structure_t const &blocks, long channels) {
    long orbitals = 0;
    for (auto const &b : blocks)
      for (auto const &c : b.components) orbitals = std::max(orbitals, c.orbital + 1);
    if (channels < 1 or channels > orbitals)
      throw std::invalid_argument("The model has " + std::to_string(channels) + " channels and " + std::to_string(orbitals)
                                  + " impurity orbitals; it needs between 1 and that many channels");
    struct entry_t {
      long orbital;
      int spin;
      chain_mode_t mode;
    };
    std::vector<entry_t> entries;
    for (auto const &b : blocks)
      for (long i = 0; i < long(b.components.size()); ++i) {
        auto const &c = b.components[i];
        if (c.orbital < channels) entries.push_back({c.orbital, c.spin == spin_t::down ? 1 : 0, {b.name, i}});
      }
    std::stable_sort(entries.begin(), entries.end(), [](auto const &a, auto const &b) { return std::tie(a.orbital, a.spin) < std::tie(b.orbital, b.spin); });
    std::vector<chain_mode_t> result;
    for (auto const &e : entries) result.push_back(e.mode);
    return result;
  }

  long mode_of(std::vector<chain_mode_t> const &modes, block_structure_t const &blocks, std::string const &block, long index) {
    auto const b = std::find_if(blocks.begin(), blocks.end(), [&block](auto const &x) { return x.name == block; });
    if (b == blocks.end() or index < 0 or index >= long(b->components.size()))
      throw std::invalid_argument(block + "[" + std::to_string(index) + "] is not a component of the blocks (" + names(blocks) + ")");
    auto const m = std::find(modes.begin(), modes.end(), chain_mode_t{block, index});
    return m == modes.end() ? -1 : long(m - modes.begin());
  }

} // namespace nrgljubljana_interface::models
