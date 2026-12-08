// Reading the raw results of solved twists from their directories.

#pragma once

#include "./options.hpp"
#include "./result.hpp"

#include <map>
#include <string>

namespace nrgljubljana_interface {

  /// The NRG correlators the options select, with the file of their bins
  std::map<std::string, std::string> selected_spectra(options_t const &r, correlator_table_t const &t);

  /// Whether a param file is that of a complex run: a line options= with COMPLEX among its words
  bool is_complex_run(std::string const &param);

  /**
   * Read the raw results of one twist from its directory.
   *
   * Always param and td; custom if present (NRG Ljubljana writes it only for models with singlet operators).
   * With fdm, customfdm and tdfdm. The bins of every given NRG correlator from its file, complex if the param file is that of a complex run. With energy_flow,
   * annotated.dat. A missing file is an error (std::runtime_error naming the file).
   */
  twist_result_t read_twist(std::string const &dir, double z, std::map<std::string, std::string> const &spectra, bool fdm, bool energy_flow);

} // namespace nrgljubljana_interface
