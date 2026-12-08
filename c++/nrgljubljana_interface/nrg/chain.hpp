// A solve through NRG Ljubljana's workflow library: the chain length, the checks of the parameters, and the solve of
// one twist.

#pragma once

#include <map>
#include <string>

namespace nrgljubljana_interface::nrg {

  /// The keys of the [param] section of a parameter file: key -> value
  using param_section_t = std::map<std::string, std::string>;

  /// Nmax of a [param] section (resolve_chain_length: from Tmin and bandrescale, or Nmax as given)
  unsigned chain_length(param_section_t const &param);

  /// Static checks of a [param] section for the mixchain route (validate_preparation_parameters)
  void validate_chain_parameters(param_section_t const &param);

  /// Solve the initialized calculation directory, with scratch files in scratch_directory (absolute)
  void solve(std::string const &directory, std::string const &scratch_directory, std::string const &diagnostic_file = {});

} // namespace nrgljubljana_interface::nrg
