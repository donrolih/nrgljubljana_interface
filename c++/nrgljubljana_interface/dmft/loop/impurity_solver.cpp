#include "./impurity_solver.hpp"

#include "../../solver_core.hpp"

#include <stdexcept>
#include <string>

namespace nrgljubljana_interface::dmft {

  solver_core_adapter::solver_core_adapter(solver_core &solver) : solver_(solver) {
    model_.blocks      = solver.blocks();
    model_.correlators = solver.correlator_table();
    auto const &files  = solver.model_files();
    std::string blocks;
    for (auto const &[name, size] : models::gf_struct(model_.blocks)) blocks += (blocks.empty() ? "" : " ") + name + ":" + std::to_string(size);
    model_.text = "(* symtype=" + solver.constr_params.symtype + " blocks=" + blocks + " *)\n" + files.model_text
       + (files.operators_text ? "(* modeloperators.m *)\n" + *files.operators_text : "");
  }

  result_t const &solver_core_adapter::solve(g_w_t const &Delta, solve_params_t const &solve_params, options_t const &options) {
    solver_.Delta_w = Delta;
    solver_.solve(solve_params, options);
    auto const &r = solver_.last_result();
    if (not r) throw std::runtime_error("solver_core_adapter: the solve left no result");
    return *r;
  }

  triqs::mesh::refreq_log solver_core_adapter::mesh() const { return solver_.log_mesh; }

  mpi::communicator solver_core_adapter::communicator() const { return solver_.communicator(); }

} // namespace nrgljubljana_interface::dmft
