// From the raw results of the twists to Green's functions on the solver mesh.

#pragma once

#include "./result.hpp"

#include <triqs/mesh.hpp>

#include <optional>
#include <string>

namespace nrgljubljana_interface {

  /// Parameters of a broadening of stored bins; T is that of the solve
  struct broadening_params_t {

    /// Width of the log-Gaussian kernel; unset: alpha of the solve
    std::optional<double> alpha = {};

    /// Width of the final derivative-of-Fermi pass, in units of T; unset: gamma of the solve
    std::optional<double> gamma = {};

    /// omega0 = omega0_ratio * T
    double omega0_ratio = 1e-9;

    bool operator==(broadening_params_t const &) const = default;
  };

  /**
   * Fill the averaged and processed parts of a result from its twists and its correlator table, on the mesh of the
   * result.
   *
   * Averages: expv and tdfdm, the mean over the twists of customfdm and tdfdm (without T).
   *
   * Processed (if the options broaden): each selected correlator, as broaden(r, name) with the parameters
   * of the solve. With G, F_l, F_r and I also "SigmaHartree", the twist average of the expectation values of the Hartree terms
   * (0 where none, constant in frequency; in a complex run the imaginary part from op_imag, (j, i) the conjugate of
   * (i, j)), and "Sigma" = SigmaHartree + I - F_l G^-1 F_r.
   */
  void process(result_t &r);

  /**
   * Broaden the stored bins of a correlator of a result into a Green's function, without running NRG
   * Ljubljana.
   *
   * The Green's function has the structure from the correlator table of the result. Each listed element is the broadened spectral density
   * A of its NRG correlator, averaged over the twists of the result, as Im = -pi A for fermionic types (d, q) and
   * Im = A for bosonic types (s, t, o), with the real part by Kramers-Kronig; unlisted elements are zero. Complex bins
   * A' + i A'' give the sum of the function of A' and i times the function of A''.
   *
   * The mesh defaults to the mesh of the result. Throws std::invalid_argument for a name not in the table (Sigma
   * and SigmaHartree are not correlators) and std::runtime_error if the result holds no bins of the correlator.
   */
  g_w_t broaden(result_t const &r, std::string const &correlator, broadening_params_t const &b = {},
                std::optional<triqs::mesh::refreq_log> const &mesh = {});

  /**
   * Whether broadening onto the mesh distorts the spectrum near ω = 0: the final convolution of the broadening (with
   * the derivative of the Fermi function, of width σ = gamma T) weights each mesh point by its cell, and on a
   * logarithmic mesh the cell of the innermost points spans the gap across ω = 0, of the size of the smallest
   * frequency. For σ/2 < mesh_min < 100 σ (beyond 100 σ the convolution leaves those points) the innermost points
   * are overweighted, by up to an order of magnitude, and the integral of the spectrum grows. Returns the warning, or
   * an empty string if the mesh is safe.
   */
  std::string broadening_mesh_warning(triqs::mesh::refreq_log const &mesh, double T, double gamma);

} // namespace nrgljubljana_interface
