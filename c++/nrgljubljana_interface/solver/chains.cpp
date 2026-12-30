#include "./chains.hpp"
#include "./correlators.hpp"
#include "../dmft/common.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nrgljubljana_interface {

  namespace {

    // Delta has the blocks of G: their names, in order, and sizes
    bool has_blocks(g_w_t const &Delta, models::block_structure_t const &blocks) {
      auto const structure = models::gf_struct(blocks);
      bool same            = long(Delta.size()) == long(structure.size());
      for (long b = 0; same and b < long(structure.size()); ++b)
        same = Delta.block_names()[b] == structure[b].first and Delta[b].target_shape()[0] == structure[b].second;
      return same;
    }

  } // namespace

  void h5_write(h5::group g, std::string const &name, twist_chain_t const &c) {
    auto grp = g.create_group(name);
    h5::write_hdf5_format(grp, c);
    nrg::h5_write(grp, "chain", c.chain);
    std::vector<std::string> blocks;
    std::vector<long> indices;
    for (auto const &m : c.modes) {
      blocks.push_back(m.block);
      indices.push_back(m.index);
    }
    h5::write(grp, "mode_blocks", blocks);
    h5::write(grp, "mode_indices", indices);
  }

  void h5_read(h5::group g, std::string const &name, twist_chain_t &c) {
    auto grp = g.open_group(name);
    nrg::h5_read(grp, "chain", c.chain);
    std::vector<std::string> blocks;
    std::vector<long> indices;
    h5::read(grp, "mode_blocks", blocks);
    h5::read(grp, "mode_indices", indices);
    if (blocks.size() != indices.size()) throw std::runtime_error("Corrupt chain modes in HDF5 group " + name);
    c.modes.clear();
    for (std::size_t k = 0; k < blocks.size(); ++k) c.modes.push_back({blocks[k], indices[k]});
  }

  chain_gamma_t chain_gamma(g_w_t const &Delta, models::block_structure_t const &blocks, std::vector<models::chain_mode_t> const &modes, double floor) {
    std::string const pre = "Δ to the chain: ";
    if (not(std::isfinite(floor) and floor >= 0)) throw std::invalid_argument(pre + "the floor must be finite and >= 0");
    if (not has_blocks(Delta, blocks)) throw std::invalid_argument(pre + "Δ does not have the blocks of G");

    // The bath-coupled components of each block, and the side-coupled ones zero
    std::vector<std::vector<long>> coupled(blocks.size());
    for (long b = 0; b < long(blocks.size()); ++b) {
      auto const &d = Delta[b].data();
      for (long i = 0; i < long(blocks[b].components.size()); ++i) {
        if (models::mode_of(modes, blocks, blocks[b].name, i) >= 0) {
          coupled[b].push_back(i);
          continue;
        }
        for (long j = 0; j < d.extent(1); ++j)
          for (auto const &[r, c] : {std::pair{i, j}, std::pair{j, i}}) {
            double largest = 0;
            for (long k = 0; k < d.extent(0); ++k) largest = std::max(largest, std::abs(d(k, r, c)));
            if (largest > 0)
              throw std::invalid_argument(pre + "Δ of " + blocks[b].name + "[" + std::to_string(r) + "," + std::to_string(c) + "] is nonzero (largest "
                                          + std::to_string(largest) + "), but " + blocks[b].name + "[" + std::to_string(i)
                                          + "] is a side-coupled orbital: its rows and columns of Δ must be zero");
          }
      }
    }

    // The causal bath-coupled sub-blocks, and their Γ
    std::vector<std::string> names;
    std::vector<g_w_t::g_t> sub;
    for (long b = 0; b < long(blocks.size()); ++b) {
      auto const n = long(coupled[b].size());
      gf<refreq_log, matrix_valued> s{Delta[b].mesh(), {n, n}};
      for (long k = 0; k < Delta[b].data().extent(0); ++k)
        for (long i = 0; i < n; ++i)
          for (long j = 0; j < n; ++j) s.data()(k, i, j) = Delta[b].data()(k, coupled[b][i], coupled[b][j]);
      names.push_back(blocks[b].name);
      sub.push_back(std::move(s));
    }
    auto const [projected, report] = dmft::causal_projection(g_w_t{names, sub}, floor);
    auto const Gamma               = dmft::spectral_part(projected);

    chain_gamma_t result;
    result.projection = report;
    auto const &pts   = Gamma[0].mesh().points();
    result.gamma.omega.assign(pts.begin(), pts.end());
    auto const D = long(modes.size());
    // The block of each mode and its place among the bath-coupled components of the block
    std::vector<std::pair<long, long>> place;
    for (auto const &m : modes) {
      auto const b = long(std::find_if(blocks.begin(), blocks.end(), [&m](auto const &x) { return x.name == m.block; }) - blocks.begin());
      place.emplace_back(b, long(std::find(coupled[b].begin(), coupled[b].end(), m.index) - coupled[b].begin()));
    }
    for (long k = 0; k < long(pts.size()); ++k) {
      nda::matrix<std::complex<double>> g(D, D);
      g = 0;
      for (long p = 0; p < D; ++p)
        for (long q = 0; q < D; ++q)
          if (place[p].first == place[q].first) g(p, q) = Gamma[place[p].first].data()(k, place[p].second, place[q].second);
      result.gamma.gamma.push_back(std::move(g));
    }
    return result;
  }

  symmetric_part_t symmetric_part(g_w_t const &Delta, models::block_structure_t const &blocks, std::string const &symtype, double tolerance) {
    std::string const pre = "Δ: ";
    if (not(std::isfinite(tolerance) and tolerance >= 0)) throw std::invalid_argument(pre + "symmetry_tolerance must be finite and >= 0");
    symmetric_part_t result{Delta, 0.0};
    if (symtype != "SPSU2") return result;
    if (not has_blocks(Delta, blocks)) throw std::invalid_argument(pre + "Δ does not have the blocks of G");
    for (long b = 0; b < long(blocks.size()); ++b) {
      auto const &name = blocks[b].name;
      auto const &d    = Delta[b].data();
      auto const &pts  = Delta[b].mesh().points();
      auto const N     = d.extent(0);
      auto const n     = d.extent(1);
      for (long k = 0; k < N; ++k)
        if (std::abs(pts[k] + pts[N - 1 - k]) > 1e-12 * std::abs(pts[k]))
          throw std::invalid_argument(pre + "the mesh of " + name + " is not symmetric in ω, which the check of spin symmetry needs");
      auto const Gamma = [&d](long k, long i, long j) { return (std::conj(d(k, j, i)) - d(k, i, j)) / std::complex<double>(0, 2); };
      double largest   = 0;
      for (long k = 0; k < N; ++k)
        for (long i = 0; i < n; ++i)
          for (long j = 0; j < n; ++j) largest = std::max(largest, std::abs(Gamma(k, i, j)));
      for (long k = 0; k < N; ++k)
        for (long i = 0; i < n; ++i)
          for (long j = 0; j < n; ++j) {
            auto const p         = models::spin_partner(i, j, n / 2);
            auto const sign      = -p.sign;
            auto const deviation = std::abs(Gamma(k, i, j) - sign * std::conj(Gamma(N - 1 - k, p.i, p.j)));
            if (deviation > tolerance * largest)
              throw std::invalid_argument(pre + "symtype=SPSU2 is spin symmetric, so Γ of " + to_string(block_element_t{name, i, j}) + " at ω = "
                                          + dmft::detail::number(pts[k]) + " is " + (sign < 0 ? "-" : "") + "conj(Γ of "
                                          + to_string(block_element_t{name, p.i, p.j}) + " at ω = " + dmft::detail::number(pts[N - 1 - k])
                                          + "), but they differ by " + dmft::detail::number(deviation) + ", "
                                          + dmft::detail::number(deviation / largest) + " of the largest element of Γ of " + name
                                          + " (symmetry_tolerance " + dmft::detail::number(tolerance) + ")");
            if (deviation > 0) result.deviation = std::max(result.deviation, deviation / largest);
          }
      auto &s = result.Delta[b].data();
      for (long k = 0; k < N; ++k)
        for (long i = 0; i < n; ++i)
          for (long j = 0; j < n; ++j) {
            auto const p = models::spin_partner(i, j, n / 2);
            s(k, i, j)   = (d(k, i, j) + p.sign * std::conj(d(N - 1 - k, p.i, p.j))) / 2.0;
          }
    }
    return result;
  }

  std::string resolved_interpolation(std::string const &interpolation, std::string const &symtype) {
    if (interpolation == "auto") return symtype == "SPSU2" ? "linear" : "steffen";
    if (interpolation != "linear" and interpolation != "steffen")
      throw std::invalid_argument("density_interpolation must be auto, linear or steffen, got " + interpolation);
    return interpolation;
  }

} // namespace nrgljubljana_interface
