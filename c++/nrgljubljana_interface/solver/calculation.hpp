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
    /// The Hartree singlet of each element of each block: its expectation value is the complex conjugate of Σ_H there
    std::vector<hartree_term_t> hartree;
  };

  /**
   * The interface's operators for the model's orbitals (in the order of the seed) and blocks. Per orbital o: A_o,
   * self_o = [Hint, o] (from Hint alone), n_o, n_o^2; QS and ISO sigma_o; QSZ SZo, n_o_u, n_o_d; hop0 if the first
   * orbital is d[]. In QS and QSZ the Hartree singlets {[Hint, o_i†], o_j} of every element of every block,
   * SigmaHartree_oi (i = j) or SigmaHartree_oi_oj, averaged over the spins in QS, -u and -d per spin in QSZ.
   */
  interface_operators_t interface_operators(models::block_structure_t const &blocks, std::vector<std::string> const &orbitals,
                                            std::string const &symtype);

  /// The table of a model before its correlators: gf, ops (the interface's expectation values, then the operators of
  /// the model's modeloperators.m) and the Hartree terms
  correlator_table_t model_correlator_table(models::block_structure_t const &blocks, std::vector<std::string> const &orbitals,
                                            std::string const &symtype, std::optional<std::string> const &operators_text);

  /**
   * h_loc checked against the blocks, every block present (zero if not given), each matrix the Hermitian part of the
   * given one. Throws std::invalid_argument for a name that is not a block, a matrix of another size, one that is not
   * Hermitian within 1e-10 of its largest element, or a nonzero element in ISO.
   */
  h_loc_t checked_h_loc(h_loc_t const &h_loc, models::block_structure_t const &blocks, std::string const &symtype);

  /// Hloc = Σ ε_ij c_i† c_j over the components of each block (both spins for a component of both), as nrginit++ text
  std::string hloc_text(h_loc_t const &h_loc, models::block_structure_t const &blocks, std::vector<std::string> const &orbitals);

  /// Whether a checked h_loc has an imaginary part
  bool is_complex(h_loc_t const &h_loc);

  /// Throws std::invalid_argument if the model assigns H, or if a model parameter is named by neither of its files
  void check_model_files(models::model_files_t const &files, std::map<std::string, double> const &model_parameters);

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
