// The impurity solver as the DMFT loop sees it, and the adapter over solver_core.

#pragma once

#include "../common.hpp"
#include "../../models/model.hpp"
#include "../../solver/correlators.hpp"
#include "../../solver/options.hpp"
#include "../../solver/result.hpp"

#include <mpi/mpi.hpp>

#include <map>
#include <string>

namespace nrgljubljana_interface {
  class solver_core;
}

namespace nrgljubljana_interface::dmft {

  /// What the loop needs to know of the impurity model
  struct impurity_model_t {
    /// The blocks of G, Σ and Δ, with the degeneracy of each
    models::block_structure_t blocks;
    /// The correlators a solve can give
    correlator_table_t correlators;
    /// The model parameter that holds each impurity level (a diagonal element of a block)
    std::map<block_element_t, std::string> levels;
    /// The model as stored in a checkpoint, to recognize it on resume: its texts, the symmetry type and the blocks
    std::string text;
  };

  /// The solver as the loop sees it: solve with Δ, and describe the model, the mesh and the ranks
  class impurity_solver_t {
   public:
    virtual ~impurity_solver_t() = default;

    /// Solve with the hybridization Δ; the result is valid until the next solve
    virtual result_t const &solve(g_w_t const &Delta, solve_params_t const &solve_params, options_t const &options) = 0;

    /// The impurity model
    [[nodiscard]] virtual impurity_model_t const &model() const = 0;

    /// The mesh of Δ and of the results
    [[nodiscard]] virtual triqs::mesh::refreq_log mesh() const = 0;

    /// The ranks that solve together, and run the loop together
    [[nodiscard]] virtual mpi::communicator communicator() const = 0;
  };

  /// solver_core as an impurity_solver_t; the solver must outlive the adapter
  class solver_core_adapter : public impurity_solver_t {
   public:
    explicit solver_core_adapter(solver_core &solver);

    result_t const &solve(g_w_t const &Delta, solve_params_t const &solve_params, options_t const &options) override;
    [[nodiscard]] impurity_model_t const &model() const override { return model_; }
    [[nodiscard]] triqs::mesh::refreq_log mesh() const override;
    [[nodiscard]] mpi::communicator communicator() const override;

   private:
    solver_core &solver_;
    impurity_model_t model_;
  };

} // namespace nrgljubljana_interface::dmft
