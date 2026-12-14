// A model in the language of nrginit++: where its files are, and the block structure of its Green's functions.

#pragma once

#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace nrgljubljana_interface::models {

  /// Block names and sizes; the same type as triqs::hilbert_space::gf_struct_t
  using gf_struct_t = std::vector<std::pair<std::string, long>>;

  /// The files of a model and their text
  struct model_files_t {
    /// The model.m used, as an absolute path
    std::string model_file;
    std::string model_text;
    /// The text of modeloperators.m, if the model has one
    std::optional<std::string> operators_text;
  };

  /// The model directory used when none is given: $NRGIF_MODEL_DIR if set, else the installed models
  std::string default_model_dir();

  /**
   * Find the files of a model.
   *
   * model is a file ending in .m (with a modeloperators.m next to it used if present), a name without '/' (the
   * directory modeldir/model) or the path of a directory. In a directory each file is taken from its subdirectory
   * symtype if there, else from the directory itself. An empty modeldir means default_model_dir(). Throws
   * std::invalid_argument, naming the paths tried, if there is no model.m.
   */
  model_files_t find_model(std::string const &model, std::string const &symtype, std::string const &modeldir);

  /// The spin of a block component; both for a component that stands for both spins (degeneracy 2)
  enum class spin_t { up, down, both };

  /// One component of a block: an impurity orbital (an index into the model's orbitals), its spin, and whether it
  /// is the hole (creation) part of a Nambu spinor
  struct component_t {
    long orbital;
    spin_t spin;
    bool hole = false;
    bool operator==(component_t const &) const = default;
  };

  /// A block of the Green's functions: its name, its degeneracy and its components
  struct block_t {
    std::string name;
    long degeneracy;
    std::vector<component_t> components;
    bool operator==(block_t const &) const = default;
  };

  using block_structure_t = std::vector<block_t>;

  /**
   * The blocks of a symmetry type for a model with n impurity orbitals, spin-major:
   *  - QS, ISO: imp, the n orbitals for both spins (degeneracy 2);
   *  - QSZ: up and dn, the n orbitals of one spin each;
   *  - U1: ud, the n orbitals spin up, then the n orbitals spin down;
   *  - SPSU2, SPU1: nambu, the spinor (d_1↑, ..., d_n↑, d_1↓†, ..., d_n↓†), the n particle then the n hole components.
   * Throws std::invalid_argument for another symmetry type or no orbital.
   */
  block_structure_t block_structure(std::string const &symtype, long orbitals);

  /// The blocks with the names of block_names (default name to new name). Throws std::invalid_argument if a name
  /// is not a block, a new name is empty, or two blocks get the same name.
  block_structure_t renamed(block_structure_t blocks, std::map<std::string, std::string> const &block_names);

  /// Name and size of each block
  gf_struct_t gf_struct(block_structure_t const &blocks);

  /// Degeneracy of each block, by name
  std::map<std::string, long> degeneracy(block_structure_t const &blocks);

  /// The indices of the hole components of each block that has any
  std::map<std::string, std::vector<long>> holes(block_structure_t const &blocks);

  /// Each component of a block as (orbital label, spin, kind): spin up, dn or both, kind particle or hole
  using component_labels_t = std::map<std::string, std::vector<std::tuple<std::string, std::string, std::string>>>;

  /// The components of each block, with labels[k] the label of orbital k (d, a, d1, ...)
  component_labels_t component_labels(block_structure_t const &blocks, std::vector<std::string> const &labels);

  /// The element a spin rotation maps an element of a Nambu block to, and its sign
  struct spin_partner_t {
    long i, j;
    double sign;
  };

  /**
   * In a Nambu block of n particle and n hole components (SPSU2, SPU1), the rotation by π about the spin y axis maps
   * the spinor ψ = (d↑, d↓†) to J ψ*, J = [[0, 1], [-1, 0]] over (particle, hole). A spin-symmetric block X therefore
   * has X = J conj(X) J (one-body terms; for the hybridization, Δ(ω) = J conj(Δ(−ω)) J, and for its spectrum
   * Γ(ω) = −J conj(Γ(−ω)) J): element (i, j) equals sign · conj(X(i', j')), with i' the other component of the orbital
   * of i. Particle-particle elements pair with hole-hole ones with sign −1 (ε↓ = ε↑), particle-hole elements with
   * hole-particle ones with sign +1 (singlet pairing); for Γ the signs are the opposite. Throws std::invalid_argument
   * for an index outside the block.
   */
  spin_partner_t spin_partner(long i, long j, long n);

  /// A mode of the Wilson chain: the block component of G it couples to
  struct chain_mode_t {
    std::string block;
    long index = 0;
    bool operator==(chain_mode_t const &) const = default;
  };

  /**
   * The modes of the chain of a model with channels bath-coupled orbitals (the orbitals 0..channels-1; the others are
   * side-coupled): one per component of a bath-coupled orbital, ordered by orbital and, within an orbital, up before
   * down. QS and ISO: mode k is imp[k]; QSZ: mode 2k is up[k], mode 2k+1 is dn[k]; U1: mode 2k is ud[k], mode 2k+1
   * is ud[n+k]; SPSU2, SPU1: mode 2k is the particle nambu[k], mode 2k+1 the hole nambu[n+k], the (particle, hole)
   * channels of the nambu gauge. Throws std::invalid_argument if channels is not between 1 and the number of
   * orbitals.
   */
  std::vector<chain_mode_t> mode_map(block_structure_t const &blocks, long channels);

  /// The mode of a block component, or -1 if it is side-coupled; throws std::invalid_argument if it is not a component
  long mode_of(std::vector<chain_mode_t> const &modes, block_structure_t const &blocks, std::string const &block, long index);

} // namespace nrgljubljana_interface::models
