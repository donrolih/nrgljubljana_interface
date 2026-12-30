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

  /// Δ with the symmetry of the symmetry type, and how far the given Δ departs from it
  struct symmetric_part_t {
    g_w_t Delta;
    /// The largest deviation of Γ from the symmetry, relative to the largest element of Γ in its block
    double deviation = 0;
  };

  /**
   * The part of Δ with the symmetry the symmetry type implies, checked on its spectrum Γ = (Δ† − Δ)/2i, which the
   * chain is made of. SPSU2: spin symmetric, Δ(ω) = J conj(Δ(−ω)) J in each Nambu block, so that
   * Γ(ω) = −J conj(Γ(−ω)) J (models::spin_partner: Γ of the holes at ω is Γ of the particles at −ω, transposed, and the
   * anomalous part that of singlet pairing); the symmetric part is (Δ(ω) + J conj(Δ(−ω)) J)/2. The other symmetry types
   * have nothing to check here: Δ as given, deviation 0. A deviation of Γ beyond the tolerance, relative to the largest
   * element of Γ in its block (over all frequencies), is refused. Throws std::invalid_argument naming the element, the
   * frequency and the deviation, for Δ without the blocks, on a mesh not symmetric in ω, or for a tolerance that is
   * negative or not finite.
   */
  symmetric_part_t symmetric_part(g_w_t const &Delta, models::block_structure_t const &blocks, std::string const &symtype, double tolerance);

  /**
   * The interpolation of Γ in the discretization for nrg_params_t::density_interpolation: linear and steffen as given;
   * auto is linear for SPSU2 and steffen otherwise. With steffen the levels of the star at ω and −ω differ by the error
   * of its quadrature, and the chain of SPSU2, which must be the same for both spins, amplifies the difference beyond
   * what NRG Ljubljana accepts. Throws std::invalid_argument for another value.
   */
  std::string resolved_interpolation(std::string const &interpolation, std::string const &symtype);

} // namespace nrgljubljana_interface
