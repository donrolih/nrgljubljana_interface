// From Δ to the Γ of the modes of the Wilson chain, and the chain of a twist with its modes.

#pragma once

#include "../dmft/causality.hpp"
#include "../models/model.hpp"
#include "../nrg/chain.hpp"
#include "../types.hpp"

#include <h5/h5.hpp>

#include <string>
#include <vector>

namespace nrgljubljana_interface {

  /// The Wilson chain of one twist, and the block component of G each of its modes couples to
  struct twist_chain_t {
    nrg::wilson_chain_t chain = {};
    std::vector<models::chain_mode_t> modes = {};

    static std::string hdf5_format() { return "NRGLJUBLJANA_INTERFACE_TwistChain"; }
  };

  void h5_write(h5::group g, std::string const &name, twist_chain_t const &c);
  void h5_read(h5::group g, std::string const &name, twist_chain_t &c);

  /// Γ of the modes of the chain, and what the causal projection changed
  struct chain_gamma_t {
    nrg::hybridization_t gamma;
    dmft::causality_report_t projection;
  };

  /**
   * Γ of the chain modes from Δ, which has the blocks of G.
   *
   * The rows and columns of Δ of a side-coupled component (one without a mode) must be exactly zero; a nonzero element
   * is refused (std::invalid_argument naming it and its largest value), never dropped. In each block the sub-block of
   * the bath-coupled components is made causal (causal_projection with the floor) and Γ = (Δ† − Δ)/2i taken from it.
   * The matrix at each mesh point is over the modes, in their order; elements between modes of different blocks are
   * zero. Throws std::invalid_argument for Δ without the blocks of G and for a negative or non-finite floor.
   */
  chain_gamma_t chain_gamma(g_w_t const &Delta, models::block_structure_t const &blocks, std::vector<models::chain_mode_t> const &modes, double floor);

} // namespace nrgljubljana_interface
