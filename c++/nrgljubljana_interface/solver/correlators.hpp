// What a solve can compute for a model: its correlators, element by element, the NRG correlator of each element, and
// the operators of the expectation values. The options of a solve select from it.

#pragma once

#include <h5/h5.hpp>

#include <compare>
#include <map>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace nrgljubljana_interface {

  /// Block names and sizes; the same type as triqs::hilbert_space::gf_struct_t
  using block_sizes_t = std::vector<std::pair<std::string, long>>;

  /// A block element "name[i,j]", zero-based
  struct block_element_t {
    std::string block;
    long i = 0, j = 0;
    auto operator<=>(block_element_t const &) const = default;
  };

  /// "name[i,j]"
  std::string to_string(block_element_t const &e);

  /// One block element of a correlator and the NRG correlator that gives it: the element is sign times the NRG
  /// correlator. The sign is -1 between a particle and a hole of a Nambu block, +1 otherwise: NRG Ljubljana gives the
  /// correlators of spin doublets, and the hole ψ = o↓† enters through the doublet Ac_o (its anomalousDoublet), whose
  /// components -o↓ and o↑ correspond to o↑† and o↓† of A_o. Its up component is -ψ†: the minus makes it a doublet.
  struct correlator_entry_t {
    block_element_t element;
    std::string nrg_name; // e.g. "A_d-A_d-u"
    std::string op1, op2; // its operators, e.g. "A_d" and "A_d"
    std::string suffix;   // "", "u" or "d": the spin of a polarized spectrum
    std::string type;     // its NRG spectrum list: s (specs), t (spect), o (specot), d (specd) or q (specq)
    int sign = 1;         // +1 or -1: the element is sign times the NRG correlator
    bool operator==(correlator_entry_t const &) const = default;
  };

  /// The Hartree term of an element (i, j) of G, i <= j: the Hermitian operators whose expectation values are its real
  /// and imaginary parts (op_imag empty on the diagonal); the element (j, i) is the complex conjugate
  struct hartree_term_t {
    block_element_t element;
    std::string op;
    std::string op_imag = {};
    bool operator==(hartree_term_t const &) const = default;
  };

  /// G, F_l, F_r and I: the correlators with the block structure of G; together they give Σ
  inline constexpr char const *gf_correlators[] = {"G", "F_l", "F_r", "I"};

  /// Whether the correlator name has the block structure of G (one of gf_correlators)
  bool has_gf_structure(std::string_view name);

  /// The correlators and expectation values a solve can compute
  struct correlator_table_t {
    /// The block structure of G (and of F_l, F_r, I, Σ)
    block_sizes_t gf;

    /// Operators whose expectation values are computed
    std::vector<std::string> ops;

    /// Correlator -> its entries, ordered by element
    std::map<std::string, std::vector<correlator_entry_t>> correlators;

    /// The Hartree terms of the elements (i, j), i <= j, of G
    std::vector<hartree_term_t> hartree;

    /// Whether the table gives G, F_l, F_r and I, and so the self-energy
    [[nodiscard]] bool has_self_energy() const;

    /// The block structure of a correlator: gf for G, F_l, F_r and I; otherwise the blocks its entries name, in
    /// alphabetical order, each sized by the largest index used in it
    [[nodiscard]] block_sizes_t correlator_structure(std::string const &name) const;

    bool operator==(correlator_table_t const &) const = default;
  };

  /// Write correlator_table_t to HDF5
  void h5_write(h5::group g, std::string const &name, correlator_table_t const &t);

  /// Read correlator_table_t from HDF5
  void h5_read(h5::group g, std::string const &name, correlator_table_t &t);

} // namespace nrgljubljana_interface
