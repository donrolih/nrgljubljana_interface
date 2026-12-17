// What a solve computes and returns.

#pragma once

#include "./correlators.hpp"

#include <h5/h5.hpp>

#include <optional>
#include <string>
#include <vector>

namespace nrgljubljana_interface {

  /// Options of a solve: what NRG Ljubljana computes and what the solver returns
  struct options_t {

    /// Run the FDM sweep after the forward sweep (FDM expectation values, thermodynamics and spectra)
    bool fdm = true;

    /// Correlators to compute (G, F_l, F_r, I, chi_SS, ...: names from the correlator table).
    /// Unset: all the model provides if fdm, none otherwise. Empty: none.
    std::optional<std::vector<std::string>> correlators = {};

    /// Broaden the selected spectra in the solve; without it the result holds only the bins
    bool broaden = true;

    /// Keep the raw spectral bins in the result; required if not broaden
    bool keep_bins = true;

    /// Lowest levels per NRG step returned in the energy flow; 0 for none
    long energies = 0;

    /// Twist values in (0, 1] to solve; empty for i/Nz, i = 1..Nz
    std::vector<double> z = {};

    /// Keep the working directory after the solve
    bool keep_workdir = false;

    /// Take the Hermitian part (ρ + ρ†)/2 of the spectral matrices of G and I before the Kramers-Kronig transform. It
    /// removes the departure from Hermiticity that FDM leaves in a truncated solve (see
    /// solve_params_t::spectral_hermiticity_tolerance): each such term then counts half at the energy of either kept
    /// state, an assignment no more exact than FDM's own, but with the symmetry of the exact spectral matrix. The
    /// deviation the result records is the one before it.
    bool symmetrize_spectra = false;

    bool operator==(options_t const &) const = default;
  };

  /**
   * Check options against the correlator table of a model.
   *
   * Throws std::invalid_argument for correlators selected without fdm, broaden=false without keep_bins, an unknown
   * correlator or one given twice, energies < 0, and a z value outside (0, 1] or given twice.
   */
  void validate_options(options_t const &r, correlator_table_t const &t);

  /// The correlators the options select: as listed, or by default all of the table's if fdm, else none
  std::vector<std::string> selected_correlators(options_t const &r, correlator_table_t const &t);

  /// Write options_t to HDF5
  void h5_write(h5::group g, std::string const &name, options_t const &r);

  /// Read options_t from HDF5
  void h5_read(h5::group g, std::string const &name, options_t &r);

} // namespace nrgljubljana_interface
