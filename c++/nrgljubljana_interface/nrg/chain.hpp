// A solve through NRG Ljubljana's workflow library: the Wilson chains of Γ (mixchain), the chain length, the checks of
// the parameters, and the solve of one twist.

#pragma once

#include <h5/h5.hpp>
#include <nda/nda.hpp>

#include <complex>
#include <map>
#include <string>
#include <vector>

namespace nrgljubljana_interface::nrg {

  /// Γ(ω) over the modes of the chain, tabulated: gamma[k] is the Hermitian matrix at omega[k]
  struct hybridization_t {
    std::vector<double> omega = {};
    std::vector<nda::matrix<std::complex<double>>> gamma = {};
  };

  /// The Wilson chain of one twist, as mixchain builds it: the coupling V of the impurity modes to site 0, the
  /// on-site matrices E_0..E_nmax and the hoppings T_0..T_nmax (the last one out of the chain), in the units of the
  /// input (bandrescale included); blocks are the modes discretized together
  struct wilson_chain_t {
    double z = 0, Lambda = 0, bandrescale = 1;
    long modes = 0, nmax = 0;
    std::string gauge = {};
    /// Whether the chain has imaginary parts (a complex Γ)
    bool complex = false;
    /// In the nambu gauge: the largest particle-hole element of V, relative to its largest element, left out of V (the
    /// error of the star; an anomalous hybridization of Γ is refused by mixchain)
    double anomalous_coupling = 0;
    nda::matrix<std::complex<double>> V = {};
    std::vector<nda::matrix<std::complex<double>>> E = {}, T = {};
    std::vector<std::vector<long>> blocks = {};

    static std::string hdf5_format() { return "NRGLJUBLJANA_INTERFACE_WilsonChain"; }
  };

  void h5_write(h5::group g, std::string const &name, wilson_chain_t const &c);
  void h5_read(h5::group g, std::string const &name, wilson_chain_t &c);

  /// The keys of the [param] section of a parameter file: key -> value
  using param_section_t = std::map<std::string, std::string>;

  /// Nmax of a [param] section (resolve_chain_length: from Tmin and bandrescale, or Nmax as given)
  unsigned chain_length(param_section_t const &param);

  /// Static checks of a [param] section for the mixchain route (validate_preparation_parameters)
  void validate_chain_parameters(param_section_t const &param);

  /**
   * The Wilson chain of Γ for each twist (discretize_hybridization: one chain per z, sites 0..nmax). The [param]
   * section gives mixchain's keys. Γ is passed as complex exactly when one of its imaginary parts is nonzero. With a
   * non-empty diagnostic_file the log goes there. Throws std::invalid_argument for a Γ of inconsistent shape and
   * std::runtime_error with NRG Ljubljana's message.
   */
  std::vector<wilson_chain_t> discretize(hybridization_t const &gamma, param_section_t const &param, std::vector<double> const &twists,
                                         unsigned nmax, std::string const &diagnostic_file = {});

  /// Write the chain as the chain_file of NRG Ljubljana (write_chain_file); imaginary parts only for a complex chain
  void write_chain_file(wilson_chain_t const &chain, std::string const &path);

  /// The seed of the calculation directory (generate_seed: data from param and the files it names); with a non-empty
  /// diagnostic_file the log goes there. Throws std::runtime_error with NRG Ljubljana's message.
  void generate_seed(std::string const &directory, std::string const &diagnostic_file = {});

  /// Solve the initialized calculation directory, with scratch files in scratch_directory (absolute)
  void solve(std::string const &directory, std::string const &scratch_directory, std::string const &diagnostic_file = {});

} // namespace nrgljubljana_interface::nrg
