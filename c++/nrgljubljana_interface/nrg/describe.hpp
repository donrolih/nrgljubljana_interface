// The description of a model by NRG Ljubljana (nrginit++): its conduction channels and its impurity orbitals.

#pragma once

#include <string>
#include <vector>

namespace nrgljubljana_interface::nrg {

  /// What nrginit++ reads from a model without solving it
  struct model_description_t {
    /// The conduction channels of the band declaration
    long channels = 0;
    /// The impurity orbitals in the order of the seed ("d[]", "d[1]", "a[]", ...)
    std::vector<std::string> impurity_orbitals = {};
    bool operator==(model_description_t const &) const = default;
  };

  /**
   * Describe the model of a calculation directory: its param names symtype and the model file (model=). With a
   * non-empty diagnostic_file the output of NRG Ljubljana goes there. Throws std::runtime_error with NRG Ljubljana's
   * message.
   */
  model_description_t describe_model(std::string const &directory, std::string const &diagnostic_file = {});

} // namespace nrgljubljana_interface::nrg
