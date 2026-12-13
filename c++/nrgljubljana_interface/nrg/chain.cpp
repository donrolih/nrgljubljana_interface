#include "./chain.hpp"

#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_preparation.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include <nda/h5.hpp>

#include <exception>
#include <stdexcept>

namespace nrgljubljana_interface::nrg {

  namespace {

    using matrix_t = nda::matrix<std::complex<double>>;

    matrix_t convert(NRG::Workflow::ChainMatrix const &m) {
      if (m.real.size() != std::size_t(m.rows) * m.cols or not(m.imaginary.empty() or m.imaginary.size() == m.real.size()))
        throw std::runtime_error("discretize: a chain matrix of inconsistent size");
      matrix_t result(m.rows, m.cols);
      for (unsigned i = 0; i < m.rows; ++i)
        for (unsigned j = 0; j < m.cols; ++j) {
          auto const k = std::size_t(i) * m.cols + j;
          result(i, j) = {m.real[k], m.imaginary.empty() ? 0.0 : m.imaginary[k]};
        }
      return result;
    }

    wilson_chain_t convert(NRG::Workflow::WilsonChain const &c, bool complex) {
      wilson_chain_t result;
      result.z                  = c.z;
      result.Lambda             = c.Lambda;
      result.bandrescale        = c.bandrescale;
      result.modes              = c.channels;
      result.nmax               = c.nmax;
      result.gauge              = c.gauge;
      result.complex            = complex;
      result.anomalous_coupling = c.anomalous_coupling;
      result.V                  = convert(c.V);
      for (auto const &m : c.E) result.E.push_back(convert(m));
      for (auto const &m : c.T) result.T.push_back(convert(m));
      for (auto const &b : c.blocks) result.blocks.emplace_back(b.begin(), b.end());
      return result;
    }

    NRG::Workflow::ChainMatrix convert(matrix_t const &m, bool complex) {
      NRG::Workflow::ChainMatrix result;
      result.rows = unsigned(m.extent(0));
      result.cols = unsigned(m.extent(1));
      for (long i = 0; i < m.extent(0); ++i)
        for (long j = 0; j < m.extent(1); ++j) {
          result.real.push_back(m(i, j).real());
          if (complex) result.imaginary.push_back(m(i, j).imag());
        }
      return result;
    }

    void write_matrices(h5::group g, std::string const &name, std::vector<matrix_t> const &v) {
      auto grp = g.create_group(name);
      for (std::size_t k = 0; k < v.size(); ++k) h5::write(grp, std::to_string(k), v[k]);
    }

    void read_matrices(h5::group g, std::string const &name, std::vector<matrix_t> &v) {
      auto grp = g.open_group(name);
      v.clear();
      for (std::size_t k = 0; grp.has_key(std::to_string(k)); ++k) h5::read(grp, std::to_string(k), v.emplace_back());
    }

  } // namespace

  void h5_write(h5::group g, std::string const &name, wilson_chain_t const &c) {
    auto grp = g.create_group(name);
    h5::write_hdf5_format(grp, c);
    h5::write(grp, "z", c.z);
    h5::write(grp, "Lambda", c.Lambda);
    h5::write(grp, "bandrescale", c.bandrescale);
    h5::write(grp, "modes", c.modes);
    h5::write(grp, "nmax", c.nmax);
    h5::write(grp, "gauge", c.gauge);
    h5::write(grp, "complex", long(c.complex));
    h5::write(grp, "anomalous_coupling", c.anomalous_coupling);
    h5::write(grp, "V", c.V);
    write_matrices(grp, "E", c.E);
    write_matrices(grp, "T", c.T);
    std::vector<long> block_sizes, block_modes;
    for (auto const &b : c.blocks) {
      block_sizes.push_back(long(b.size()));
      block_modes.insert(block_modes.end(), b.begin(), b.end());
    }
    h5::write(grp, "block_sizes", block_sizes);
    h5::write(grp, "block_modes", block_modes);
  }

  void h5_read(h5::group g, std::string const &name, wilson_chain_t &c) {
    auto grp = g.open_group(name);
    h5::read(grp, "z", c.z);
    h5::read(grp, "Lambda", c.Lambda);
    h5::read(grp, "bandrescale", c.bandrescale);
    h5::read(grp, "modes", c.modes);
    h5::read(grp, "nmax", c.nmax);
    h5::read(grp, "gauge", c.gauge);
    long complex = 0;
    h5::read(grp, "complex", complex);
    c.complex            = complex != 0;
    c.anomalous_coupling = 0; // absent in files written before it existed, which hold no Nambu chains
    if (grp.has_key("anomalous_coupling")) h5::read(grp, "anomalous_coupling", c.anomalous_coupling);
    h5::read(grp, "V", c.V);
    read_matrices(grp, "E", c.E);
    read_matrices(grp, "T", c.T);
    std::vector<long> block_sizes, block_modes;
    h5::read(grp, "block_sizes", block_sizes);
    h5::read(grp, "block_modes", block_modes);
    c.blocks.clear();
    std::size_t k = 0;
    for (auto const size : block_sizes) {
      if (size < 0 or k + size > block_modes.size()) throw std::runtime_error("Corrupt Wilson chain in HDF5 group " + name);
      c.blocks.emplace_back(block_modes.begin() + long(k), block_modes.begin() + long(k + size));
      k += size;
    }
    if (k != block_modes.size()) throw std::runtime_error("Corrupt Wilson chain in HDF5 group " + name);
  }

  unsigned chain_length(param_section_t const &param) { return NRG::Workflow::resolve_chain_length(param); }

  void validate_chain_parameters(param_section_t const &param) {
    NRG::Workflow::validate_preparation_parameters(param, NRG::Workflow::ChainSource::mixchain);
  }

  std::vector<wilson_chain_t> discretize(hybridization_t const &gamma, param_section_t const &param, std::vector<double> const &twists,
                                         unsigned nmax, std::string const &diagnostic_file) {
    if (gamma.gamma.size() != gamma.omega.size()) throw std::invalid_argument("discretize: Γ and the mesh differ in size");
    if (gamma.gamma.empty()) throw std::invalid_argument("discretize: an empty Γ");
    auto const n = gamma.gamma.front().extent(0);
    NRG::Workflow::HybridizationFunction h;
    h.channels = unsigned(n);
    h.omega    = gamma.omega;
    h.real.assign(gamma.omega.size() * n * n, 0.0);
    std::vector<double> imaginary(h.real.size(), 0.0);
    bool complex = false;
    for (std::size_t k = 0; k < gamma.omega.size(); ++k) {
      auto const &g = gamma.gamma[k];
      if (g.extent(0) != n or g.extent(1) != n) throw std::invalid_argument("discretize: Γ has another shape at mesh point " + std::to_string(k));
      for (long i = 0; i < n; ++i)
        for (long j = 0; j < n; ++j) {
          auto const idx = (k * n + i) * n + j;
          h.real[idx]    = g(i, j).real();
          imaginary[idx] = g(i, j).imag();
          complex        = complex or g(i, j).imag() != 0;
        }
    }
    if (complex) h.imaginary = std::move(imaginary);
    std::vector<NRG::Workflow::WilsonChain> chains;
    try {
      chains = NRG::Workflow::discretize_hybridization(h, param, twists, nmax, diagnostic_file);
    } catch (std::exception const &e) { throw std::runtime_error(e.what()); }
    std::vector<wilson_chain_t> result;
    for (auto const &c : chains) result.push_back(convert(c, complex));
    return result;
  }

  void write_chain_file(wilson_chain_t const &chain, std::string const &path) {
    NRG::Workflow::WilsonChain c;
    c.z                  = chain.z;
    c.Lambda             = chain.Lambda;
    c.bandrescale        = chain.bandrescale;
    c.channels           = unsigned(chain.modes);
    c.nmax               = unsigned(chain.nmax);
    c.gauge              = chain.gauge;
    c.anomalous_coupling = chain.anomalous_coupling;
    c.V                  = convert(chain.V, chain.complex);
    for (auto const &m : chain.E) c.E.push_back(convert(m, chain.complex));
    for (auto const &m : chain.T) c.T.push_back(convert(m, chain.complex));
    for (auto const &b : chain.blocks) c.blocks.emplace_back(b.begin(), b.end());
    try {
      NRG::Workflow::write_chain_file(c, path);
    } catch (std::exception const &e) { throw std::runtime_error(e.what()); }
  }

  void generate_seed(std::string const &directory, std::string const &diagnostic_file) {
    NRG::Workflow::SeedOptions options;
    options.calculation_directory = directory;
    try {
      if (diagnostic_file.empty())
        NRG::Workflow::generate_seed(options);
      else
        NRG::Workflow::generate_seed(options, diagnostic_file);
    } catch (std::exception const &e) { throw std::runtime_error(e.what()); }
  }

  void solve(std::string const &directory, std::string const &scratch_directory, std::string const &diagnostic_file) {
    if (diagnostic_file.empty())
      NRG::Workflow::solve(directory, scratch_directory);
    else
      NRG::Workflow::solve(directory, scratch_directory, diagnostic_file);
  }

} // namespace nrgljubljana_interface::nrg
