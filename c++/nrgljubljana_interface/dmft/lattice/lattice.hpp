// The lattice of the DMFT self-consistency: from the local self-energy to the local lattice Green's function and the
// hybridization for which the impurity reproduces it.

#pragma once

#include "../common.hpp"

#include <complex>
#include <map>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace nrgljubljana_interface::dmft {

  /**
   * The lattice protocol. With z = ω + μ − Σ(ω) and a local Σ, the moments are G_n = (1/N) Σ_k h_kⁿ (z − h_k)⁻¹ for
   * n = 0, 1, in the block structure and mesh of Σ. G0 is the local lattice Green's function, and
   * Δ = ω + μ − Σ − G0⁻¹ = G1 G0⁻¹. The on-site energy ⟨h⟩ = (1/N) Σ_k h_k is the high-frequency limit of Δ.
   *
   * holes names the hole components of each block (the components d↓† of a Nambu block, as models::holes gives
   * them). In such a block h_k and μ enter with τ₃ = diag(±1), −1 on the holes: with ζ = ω + μτ₃ − Σ and Z = τ₃ζ,
   * H_n = (1/N) Σ_k h_kⁿ (Z − h_k)⁻¹, G0 = H_0 τ₃ and G1 = τ₃ H_1 τ₃, so that Δ = ζ − G0⁻¹ = G1 G0⁻¹ still, and
   * the on-site energy is τ₃⟨h⟩. Without holes τ₃ = 1 and this is the above.
   */
  class lattice_t {
   public:
    virtual ~lattice_t() = default;

    /// (G0, G1)
    virtual std::pair<g_w_t, g_w_t> moments(g_w_t const &Sigma, double mu, holes_t const &holes = {}) const = 0;

    /// G0 alone; by default the first of moments
    virtual g_w_t local_gf(g_w_t const &Sigma, double mu, holes_t const &holes = {}) const;

    /// ⟨h⟩ per block of the given structure (τ₃⟨h⟩ in a block with holes)
    virtual block_matrices_t onsite_energy(triqs::gfs::gf_struct_t const &structure, holes_t const &holes = {}) const = 0;

    /// The type and the parameters, e.g. to check on resume that the lattice is the same
    [[nodiscard]] virtual std::string description() const = 0;

    /**
     * (G_loc, Δ) with G_loc = G0 and Δ = G1 G0⁻¹, which avoids subtracting two large numbers where G0 is small.
     * Throws std::invalid_argument for a singular G0, naming the block and the frequency.
     */
    std::pair<g_w_t, g_w_t> self_consistency(g_w_t const &Sigma, double mu, holes_t const &holes = {}) const;
  };

  namespace detail {

    /// The scalar transform H_n(z) = ∫ εⁿ ρ(ε) / (z − ε) dε of the DOS of one component, at each z (either half-plane)
    using scalar_moment_t =
       std::function<std::vector<std::complex<double>>(std::string const &block, long component, std::vector<std::complex<double>> const &z, unsigned moment)>;

    /**
     * The moments 0 .. max_moment of a lattice given by the scalar transform of each component, with τ₃ from holes
     * (see lattice_t).
     *
     * Z = τ₃(ω + μτ₃ − Σ) at each point. A block whose off-diagonal Σ is zero is transformed element by element.
     * Otherwise, if shared_orbitals (one DOS for all components of the block), Z = U diag(z_m) U⁻¹ at each point and
     * H_n = U diag(H_n(z_m)) U⁻¹; an eigenvector matrix with a condition number above 1e8 is an error. Without
     * shared_orbitals an off-diagonal Σ is an error. Σ must be finite.
     *
     * The floor: Im z_m is at least floor in magnitude, on the side of the real axis given by the sign of v_m† τ₃ v_m
     * (v_m the eigenvector; τ₃ alone element by element), which for a causal Σ is the side z_m is on (+ without
     * holes: Im z = max(−Im σ, floor)). An eigenvector with v† τ₃ v = 0 is an error.
     */
    std::vector<g_w_t> lattice_moments(g_w_t const &Sigma, double mu, holes_t const &holes, unsigned max_moment, scalar_moment_t const &scalar,
                                       bool shared_orbitals, double floor, std::string const &function);

    /// Throws std::invalid_argument unless the floor of Im Σ is finite and at least what NRG Ljubljana accepts
    void check_Sigma_floor(double floor, std::string const &function);

  } // namespace detail

} // namespace nrgljubljana_interface::dmft
