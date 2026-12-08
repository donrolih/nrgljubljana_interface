#include "./chain.hpp"

#include <nrgljubljana/solver_preparation.hpp>
#include <nrgljubljana/solver_workflow.hpp>

namespace nrgljubljana_interface::nrg {

  unsigned chain_length(param_section_t const &param) { return NRG::Workflow::resolve_chain_length(param); }

  void validate_chain_parameters(param_section_t const &param) {
    NRG::Workflow::validate_preparation_parameters(param, NRG::Workflow::ChainSource::mixchain);
  }

  void solve(std::string const &directory, std::string const &scratch_directory, std::string const &diagnostic_file) {
    if (diagnostic_file.empty())
      NRG::Workflow::solve(directory, scratch_directory);
    else
      NRG::Workflow::solve(directory, scratch_directory, diagnostic_file);
  }

} // namespace nrgljubljana_interface::nrg
