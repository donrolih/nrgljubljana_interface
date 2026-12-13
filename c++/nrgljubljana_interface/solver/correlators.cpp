#include "./correlators.hpp"

#include <algorithm>
#include <stdexcept>

namespace nrgljubljana_interface {

  std::string to_string(block_element_t const &e) { return e.block + "[" + std::to_string(e.i) + "," + std::to_string(e.j) + "]"; }

  bool has_gf_structure(std::string_view name) {
    return std::any_of(std::begin(gf_correlators), std::end(gf_correlators), [&](char const *s) { return name == s; });
  }

  bool correlator_table_t::has_self_energy() const {
    return std::all_of(std::begin(gf_correlators), std::end(gf_correlators), [this](char const *s) { return correlators.contains(s); });
  }

  block_sizes_t correlator_table_t::correlator_structure(std::string const &name) const {
    if (has_gf_structure(name)) return gf;
    std::map<std::string, long> sizes;
    if (auto it = correlators.find(name); it != correlators.end())
      for (auto const &entry : it->second) {
        auto &size = sizes[entry.element.block];
        size       = std::max({size, entry.element.i + 1, entry.element.j + 1});
      }
    return {sizes.begin(), sizes.end()};
  }

  // Stored as columns: the blocks of gf; one row per correlator entry; one row per Hartree term
  void h5_write(h5::group g, std::string const &name, correlator_table_t const &t) {
    auto grp = g.create_group(name);
    std::vector<std::string> gf_names;
    std::vector<long> gf_sizes;
    for (auto const &[block, size] : t.gf) {
      gf_names.push_back(block);
      gf_sizes.push_back(size);
    }
    h5_write(grp, "gf_names", gf_names);
    h5_write(grp, "gf_sizes", gf_sizes);
    h5_write(grp, "ops", t.ops);

    std::vector<std::string> correlator, block, nrg_name, op1, op2, suffix, type;
    std::vector<long> i, j, sign;
    for (auto const &[c, entries] : t.correlators)
      for (auto const &e : entries) {
        correlator.push_back(c);
        sign.push_back(e.sign);
        block.push_back(e.element.block);
        i.push_back(e.element.i);
        j.push_back(e.element.j);
        nrg_name.push_back(e.nrg_name);
        op1.push_back(e.op1);
        op2.push_back(e.op2);
        suffix.push_back(e.suffix);
        type.push_back(e.type);
      }
    auto c = grp.create_group("correlators");
    h5_write(c, "correlator", correlator);
    h5_write(c, "block", block);
    h5_write(c, "i", i);
    h5_write(c, "j", j);
    h5_write(c, "nrg_name", nrg_name);
    h5_write(c, "op1", op1);
    h5_write(c, "op2", op2);
    h5_write(c, "suffix", suffix);
    h5_write(c, "type", type);
    h5_write(c, "sign", sign);

    std::vector<std::string> h_block, h_op, h_op_imag;
    std::vector<long> h_i, h_j;
    for (auto const &[e, op, op_imag] : t.hartree) {
      h_block.push_back(e.block);
      h_i.push_back(e.i);
      h_j.push_back(e.j);
      h_op.push_back(op);
      h_op_imag.push_back(op_imag);
    }
    auto h = grp.create_group("hartree");
    h5_write(h, "block", h_block);
    h5_write(h, "i", h_i);
    h5_write(h, "j", h_j);
    h5_write(h, "op", h_op);
    h5_write(h, "op_imag", h_op_imag);
  }

  void h5_read(h5::group g, std::string const &name, correlator_table_t &t) {
    auto grp     = g.open_group(name);
    auto const corrupt = [&] { throw std::runtime_error("Corrupt correlator table in HDF5 group " + name); };
    t            = {};
    std::vector<std::string> gf_names;
    std::vector<long> gf_sizes;
    h5_read(grp, "gf_names", gf_names);
    h5_read(grp, "gf_sizes", gf_sizes);
    if (gf_names.size() != gf_sizes.size()) corrupt();
    for (std::size_t k = 0; k < gf_names.size(); ++k) t.gf.emplace_back(gf_names[k], gf_sizes[k]);
    h5_read(grp, "ops", t.ops);

    std::vector<std::string> correlator, block, nrg_name, op1, op2, suffix, type;
    std::vector<long> i, j, sign;
    auto c = grp.open_group("correlators");
    h5_read(c, "correlator", correlator);
    h5_read(c, "block", block);
    h5_read(c, "i", i);
    h5_read(c, "j", j);
    h5_read(c, "nrg_name", nrg_name);
    h5_read(c, "op1", op1);
    h5_read(c, "op2", op2);
    h5_read(c, "suffix", suffix);
    h5_read(c, "type", type);
    auto const n = correlator.size();
    if (c.has_key("sign"))
      h5_read(c, "sign", sign);
    else
      sign.assign(n, 1);
    for (auto const *v : {&block, &nrg_name, &op1, &op2, &suffix, &type})
      if (v->size() != n) corrupt();
    if (i.size() != n or j.size() != n or sign.size() != n) corrupt();
    for (long const s : sign)
      if (s != 1 and s != -1) corrupt();
    for (std::size_t k = 0; k < n; ++k)
      t.correlators[correlator[k]].push_back({{block[k], i[k], j[k]}, nrg_name[k], op1[k], op2[k], suffix[k], type[k], int(sign[k])});

    std::vector<std::string> h_block, h_op, h_op_imag;
    std::vector<long> h_i, h_j;
    auto h = grp.open_group("hartree");
    h5_read(h, "block", h_block);
    h5_read(h, "i", h_i);
    h5_read(h, "j", h_j);
    h5_read(h, "op", h_op);
    h5_read(h, "op_imag", h_op_imag);
    if (h_i.size() != h_block.size() or h_j.size() != h_block.size() or h_op.size() != h_block.size() or h_op_imag.size() != h_block.size())
      corrupt();
    for (std::size_t k = 0; k < h_block.size(); ++k) t.hartree.push_back({{h_block[k], h_i[k], h_j[k]}, h_op[k], h_op_imag[k]});
  }

} // namespace nrgljubljana_interface
