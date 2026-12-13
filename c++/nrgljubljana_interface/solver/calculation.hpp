// The calculation directory of one twist, as nrginit++ reads it: model.m (the model and the assembled Hamiltonian),
// modeloperators.m (the model's operators and the interface's), param and chain.dat.

#pragma once

#include "./correlators.hpp"
#include "../models/model.hpp"
#include "../nrg/chain.hpp"

#include <nda/nda.hpp>

#include <complex>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace nrgljubljana_interface {

  /// A local one-body term: block name to a matrix of the block's size
  using h_loc_t = std::map<std::string, nda::matrix<std::complex<double>>>;

  /// The text without its comments (* ... *), nested ones included; strings are kept as they are
  std::string without_comments(std::string const &text);

  /// The text with ";" added after its last statement if that has none (nrginit++ reads a line break as a product)
  std::string terminated(std::string const &text);

  /// Whether the text (comments removed) assigns the symbol with = or :=
  bool assigns(std::string const &text, std::string const &symbol);

  /// Whether the text (comments removed) names the symbol
  bool names_symbol(std::string const &text, std::string const &symbol);

  /// A number in the syntax of nrginit++: the shortest digits that read back the same, the exponent as *^, in
  /// parentheses, a complex one as (a + b I)
  std::string wl_number(std::complex<double> x);

  /// The suffix of the operator names of an orbital: d[] gives d, d[1] gives d1, a[] gives a
  std::string operator_suffix(std::string const &orbital);

  /// The operators a modeloperators.m defines (each mt...Op["name", ...], comments removed), in order, once each
  std::vector<std::string> defined_operators(std::string const &operators_text);

  /// The operators the interface defines for a model
  struct interface_operators_t {
    /// Their definitions, for modeloperators.m
    std::string text;
    /// The singlets whose expectation values every solve computes
    std::vector<std::string> expectation_values;
    /// The Hartree singlets of each element (i, j), i <= j, of each block: their expectation values are the real and
    /// imaginary parts of Σ_H there
    std::vector<hartree_term_t> hartree;
  };

  /**
   * The interface's operators for the model's orbitals (in the order of the seed) and blocks. Per orbital o: A_o,
   * self_o = [Hint, o] (from Hint alone), n_o, n_o^2; in U1 instead of A_o and self_o one doublet per spin,
   * A_o_u = o↑†, A_o_d = o↓†, self_o_u, self_o_d; in SPSU2 and SPU1 also Ac_o = ((-1)^s o[1-c, 1-s]) and its
   * selfc_o; QS and SPSU2 sigma_o; QSZ, U1 and SPU1 SZo, n_o_u, n_o_d; hop0 if the first orbital is d[]. Except in
   * ISO the Hartree singlets of every element (i, j), i <= j, of every block, from S = {[ψ_i, Hint], ψ_j†} with
   * ψ = o for a particle and o† for a hole: SigmaHartree_ti = S (i = j), SigmaHartree_ti_tj = (S + S†)/2 and
   * SigmaHartree_ti_tj_im = (S - S†)/(2i), t the component's tag (o; o_u, o_d in U1; oc for a hole), averaged over
   * the spins in QS, -u and -d per spin in QSZ, averaged with the element of its spin partner in SPSU2.
   */
  interface_operators_t interface_operators(models::block_structure_t const &blocks, std::vector<std::string> const &orbitals,
                                            std::string const &symtype);

  /**
   * The table of a model: gf, ops (the interface's expectation values, then the operators of the model's
   * modeloperators.m), the Hartree terms and the correlators. G, F_l, F_r and I of every element (i, j) of every block
   * from A_oi-A_oj, self_oi-A_oj, A_oi-self_oj and self_oi-self_oj (d spectra, -u or -d in QSZ, -u in SPU1), with the
   * doublets of the components (A_o_u in U1; Ac_o, selfc_o for a hole, and the sign -1 between a particle and a
   * hole, as Ac_o has -ψ† for its up component; see correlator_entry_t).
   * For every pair of orbitals (k, l), as imp[k,l]: chi_NN from n_ok-n_ol (s); chi_SS from sigma_ok-sigma_ol (t) in
   * QS and SPSU2, SZok-SZol (s) in QSZ, U1 and SPU1, none in ISO.
   */
  correlator_table_t model_correlator_table(models::block_structure_t const &blocks, std::vector<std::string> const &orbitals,
                                            std::string const &symtype, std::optional<std::string> const &operators_text);

  /// h_loc with the symmetry of the symmetry type, and how far the given h_loc departs from it
  struct checked_h_loc_t {
    h_loc_t h_loc;
    /// The largest deviation from Hermiticity and from the symmetry of the symmetry type, relative to the largest
    /// element of its block
    double deviation = 0;
  };

  /**
   * h_loc checked against the blocks, every block present (zero if not given), each matrix the Hermitian part of the
   * given one and in SPSU2 its spin-symmetric part, (h + J conj(h) J)/2 (models::spin_partner: no field, singlet
   * pairing). Throws std::invalid_argument for a name that is not a block, a matrix of another size, a deviation from
   * Hermiticity or, in SPSU2, from the spin symmetry beyond the tolerance relative to the largest element of the block,
   * a nonzero element in ISO, and a tolerance that is negative or not finite.
   */
  checked_h_loc_t checked_h_loc(h_loc_t const &h_loc, models::block_structure_t const &blocks, std::string const &symtype, double tolerance);

  /**
   * Hloc = Σ h_ij Φ_i† Φ_j over the components of each block, as nrginit++ text: Φ_i = c_i for a particle (both spins
   * for a component of both), Φ_i = c_i† for a hole, so that a hole pair gives -h_ij c_j† c_i (the constant left out)
   * and a particle and a hole the pairing h_ij c_i† c_j† and its conjugate.
   */
  std::string hloc_text(h_loc_t const &h_loc, models::block_structure_t const &blocks, std::vector<std::string> const &orbitals);

  /// Whether a checked h_loc has an imaginary part
  bool is_complex(h_loc_t const &h_loc);

  /// Throws std::invalid_argument if the model assigns H, or if a model parameter is named by neither of its files
  void check_model_files(models::model_files_t const &files, std::map<std::string, double> const &model_parameters);

  /// An error of the seed, explained when it is an unresolved symbol that the model's files name and model_parameters
  /// does not give; otherwise the message as it is
  std::string explain_seed_error(std::string const &message, models::model_files_t const &files,
                                 std::map<std::string, double> const &model_parameters);

  /// The texts of a calculation directory
  struct calculation_files_t {
    std::string model, operators, param;
    bool operator==(calculation_files_t const &) const = default;
  };

  /**
   * The files of a twist: model.m is the model's text, Heps = 0 if it has none, Hloc from the checked h_loc and
   * H = H0 + Heps + Hloc + Hint + Hc; modeloperators.m is the model's operators and the interface's; param is given.
   */
  calculation_files_t calculation_files(models::model_files_t const &files, models::block_structure_t const &blocks,
                                        std::vector<std::string> const &orbitals, std::string const &symtype, h_loc_t const &h_loc,
                                        std::string const &param);

  /// Write the files and chain.dat into directory (which must exist)
  void write_calculation(std::string const &directory, calculation_files_t const &files, nrg::wilson_chain_t const &chain);

} // namespace nrgljubljana_interface
