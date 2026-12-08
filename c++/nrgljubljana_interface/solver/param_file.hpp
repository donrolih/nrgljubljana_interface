// The NRG Ljubljana parameter file of a solve, and how the options set it.

#pragma once

#include "./options.hpp"
#include "../params.hpp"

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace nrgljubljana_interface {

  /// The operator and spectrum lists of a solve, as NRG Ljubljana names them in [param]
  struct param_lists_t {
    std::string ops, specs, specd, spect, specq, specot;
    bool operator==(param_lists_t const &) const = default;
  };

  /// The seed from chain.dat and model.m (the route of every solve): whether the run is complex
  struct chain_file_route_t {
    bool complex = false;
  };

  /**
   * The parameter file ([extra] model parameters and [param]) for the given parameters. With a chain_file route:
   * model=model.m, tri=none, chain_file=chain.dat, and for a complex run options=COMPLEX and reim=true.
   */
  std::string render_param_file(constr_params_t const &cp, solve_params_t const &sp, nrg_params_t const &np, param_lists_t const &lists,
                                std::optional<chain_file_route_t> const &route = {});

  /**
   * Set the parameters the options decide, and return the operator and spectrum lists.
   *
   * ops: the expectation values of the table, the operators of the selected correlators, and the Hartree singlets
   * when G, F_l, F_r and I are all selected (those of the imaginary parts only if complex). Spectrum lists (specs, specd, spect, specq, specot): the NRG correlators of the
   * selected correlators, by type; savebins on if any are selected. fdm=false: fdm, fdmexpv, dmnrg and cfs off. fdm=true: fdm and fdmexpv
   * on. energies > 0: dumpannotated=energies; otherwise dumpannotated is left as is.
   */
  param_lists_t apply_options(options_t const &r, correlator_table_t const &t, nrg_params_t &np, bool complex = false);

  /// The twist values the options solve: their z, or i/Nz for i = 1..Nz
  std::vector<double> twist_values(options_t const &r, int Nz);

  /// Whether z is the full set i/Nz, i = 1..Nz (in any order)
  bool complete_z_average(std::vector<double> const &z, int Nz);

  /**
   * Check the deprecated solve_params_t::method against the options.
   *
   * "" (not set) and "fdm" are accepted; "fdm" with options without fdm is an error, as is any other value.
   * Returns true if method was set, so that the caller can warn that it is deprecated.
   */
  bool check_method(solve_params_t const &sp, options_t const &r);

} // namespace nrgljubljana_interface
