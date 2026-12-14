// What the DMFT functions share: one matrix per block, and the checks of their inputs.

#pragma once

#include "../types.hpp"

#include <nda/nda.hpp>

#include <complex>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace nrgljubljana_interface::dmft {

  /// One matrix per block, in the order of the blocks
  using block_matrices_t = std::vector<nda::matrix<std::complex<double>>>;

  /// The indices of the hole components of each block that has any (in a Nambu block the components d↓†); a block
  /// not named has none
  using holes_t = std::map<std::string, std::vector<long>>;

  namespace detail {

    /// A number for an error message
    std::string number(double x);

    /// Workers for NRG Ljubljana numerics: the OpenMP thread count, at least 1
    std::size_t workers();

    /// Throws std::invalid_argument "<function>: <what> is not finite in block B, element (i, j), at ω = x"
    void check_finite(g_w_t const &F, std::string const &function, std::string const &what = "the function");

    /// Throws std::invalid_argument unless G has the block names, block sizes and meshes of reference
    void check_same_structure(g_w_t const &G, g_w_t const &reference, std::string const &function, std::string const &what,
                              std::string const &reference_name);

    /// Throws std::invalid_argument unless there is one finite matrix per block of F, of the size of the block
    void check_block_matrices(g_w_t const &F, block_matrices_t const &matrices, std::string const &function, std::string const &what);

    /**
     * τ₃ of each block of the given names and sizes: −1 on the hole components, +1 on the others. Throws
     * std::invalid_argument "<function>: ..." for holes of a block not among the names, outside it or given twice.
     */
    std::vector<std::vector<int>> hole_signs(std::vector<std::string> const &names, std::vector<long> const &sizes, holes_t const &holes,
                                             std::string const &function);

    /// hole_signs for the blocks of F
    std::vector<std::vector<int>> hole_signs(g_w_t const &F, holes_t const &holes, std::string const &function);

    /// The Green's function with the structure and mesh of F, equal to matrices[b] at every point of block b
    g_w_t constant_gf(g_w_t const &F, block_matrices_t const &matrices);

  } // namespace detail

} // namespace nrgljubljana_interface::dmft
