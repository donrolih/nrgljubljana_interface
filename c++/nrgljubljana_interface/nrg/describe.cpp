#include "./describe.hpp"

#include <nrgljubljana/solver_workflow.hpp>

#include <exception>
#include <stdexcept>

namespace nrgljubljana_interface::nrg {

  model_description_t describe_model(std::string const &directory, std::string const &diagnostic_file) {
    NRG::Workflow::ModelDescriptionOptions options;
    options.calculation_directory = directory;
    NRG::Workflow::ModelDescription d;
    try {
      d = diagnostic_file.empty() ? NRG::Workflow::describe_model(options) : NRG::Workflow::describe_model(options, diagnostic_file);
    } catch (std::exception const &e) { throw std::runtime_error(e.what()); }
    return {static_cast<long>(d.channels), d.impurity_orbitals};
  }

} // namespace nrgljubljana_interface::nrg
