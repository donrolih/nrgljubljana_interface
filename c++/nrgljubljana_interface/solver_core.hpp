/*******************************************************************************
 *
 * nrgljubljana_interface: A TRIQS interface to the nrgljubliana impurity solver
 *
 * Copyright (c) 2019 The Simons foundation
 *   authors: Rok Zitko, Nils Wentzell
 *
 * nrgljubljana_interface is free software: you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * nrgljubljana_interface is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License along with
 * nrgljubljana_interface. If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/
#pragma once
#include "./container_set.hpp"
#include "./params.hpp"
#include "./types.hpp"
#include "./models/model.hpp"
#include "./nrg/chain.hpp"
#include "./nrg/describe.hpp"
#include "./solver/calculation.hpp"
#include "./solver/chains.hpp"
#include "./solver/correlators.hpp"
#include "./solver/options.hpp"
#include "./solver/result.hpp"
#include "./solver/process.hpp"

#include <map>
#include <optional>
#include <string>
#include <vector>

#include <triqs/gfs/hilbert_transform.hpp>
#include <triqs/utility/macros.hpp>

namespace nrgljubljana_interface {

  /**
   * @brief TRIQS interface to the NRGLjubljana numerical renormalization group impurity solver.
   *
   * @details Built from a model in the language of nrginit++ and a symmetry type, which give the block structure of
   * the Green's functions. Given a hybridization function, it computes spectral functions, Green's functions, the
   * self-energy, susceptibilities and thermodynamic/expectation values.
   */
  class solver_core : public container_set {

    private:
    // The ranks that solve together: twists are split over them, and each holds the full result
    mpi::communicator comm;

    // Barrier on comm; no MPI call for a single rank
    void sync();

    // Fill the result containers (G_w, Sigma_w, expv, ...) from a processed result
    void fill_containers(result_t const &r);

    // The files of the model as read at construction, and NRG Ljubljana's description of it
    models::model_files_t model_files_;
    nrg::model_description_t description_;

    // The blocks of G, Σ and Δ, and the block component of each mode of the chain
    models::block_structure_t blocks_;
    std::vector<models::chain_mode_t> modes_;

    // The correlators a solve can give
    correlator_table_t correlator_table_;

    // The options of the current solve
    options_t options;

    // The result of the last solve
    std::optional<result_t> result;

    // Return reference to container_set
    container_set &result_set() { return static_cast<container_set &>(*this); }
    [[nodiscard]] container_set const &result_set() const { return static_cast<container_set const &>(*this); }

    // A solver from the files of its model and their description, without reading files or calling NRG Ljubljana
    solver_core(constr_params_t cp, mpi::communicator c, models::model_files_t files, nrg::model_description_t description);

    // The block structures, the mesh and the containers, from the description
    void setup();

    // The description of the model files, in a temporary directory
    nrg::model_description_t describe(models::model_files_t const &files);

    public:
    /**
     * @brief Construct an NRGLjubljana_interface solver.
     *
     * @details The model is found as constr_params_t::model says, and NRG Ljubljana describes it (on rank 0, which
     * broadcasts the result): its impurity orbitals and the symmetry type give the block structure.
     *
     * @param cp Construction parameters.
     * @param mpi Solve on MPI_COMM_WORLD, splitting the twists over its ranks. If false, the solver makes no MPI
     * calls and solves all twists itself, so that independent solvers can run on different ranks.
     */
    explicit solver_core(constr_params_t cp, bool mpi = true);

    /**
     * @brief Construct a solver that works on the given communicator.
     *
     * @details The twists are split over its ranks. With a single rank (e.g. MPI_COMM_SELF) the solver makes no
     * collective MPI calls and solves all twists itself, so that independent solvers can run on different ranks.
     *
     * @param cp Construction parameters.
     * @param c The communicator.
     */
    C2PY_IGNORE solver_core(constr_params_t cp, mpi::communicator c);

    // Delete assignement operator because of const members
    solver_core(solver_core const &s)            = default;
    solver_core(solver_core &&s)                 = default;
    solver_core &operator=(solver_core const &s) = delete;
    solver_core &operator=(solver_core &&s)      = default;
    ~solver_core()                               = default;

    /**
     * @brief Solve the impurity problem.
     *
     * @param solve_params Parameters specific to the NRGLjubljana run.
     */
    void solve(solve_params_t const &solve_params);

    /**
     * @brief Solve the impurity problem with the given options.
     *
     * @details Discretizes Delta_w into the chains of the twists on rank 0 (discretize), solves the twists on the ranks
     * in a run directory they share (solve_chain), then every rank reads all twists and processes them.
     *
     * @param solve_params Parameters specific to the NRGLjubljana run.
     * @param options What to compute and return.
     */
    void solve(solve_params_t const &solve_params, options_t const &options);

    /**
     * @brief The Wilson chain of each twist, from Delta_w.
     *
     * @details Γ of the bath-coupled components of Delta_w (rows and columns of side-coupled orbitals must be zero),
     * of its part with the symmetry of the symmetry type (SPSU2: spin symmetric; a deviation beyond
     * symmetry_tolerance is refused), made causal with Gamma_floor, over the modes of the chain (QS, ISO: imp[k];
     * QSZ: up[k], dn[k]; U1: ud[k], ud[n + k], orbital k spin up and down; SPSU2, SPU1: nambu[k], nambu[n + k], the
     * particle and the hole of orbital k, discretized in the nambu gauge, the chain in spin modes), discretized for
     * each z of the options (i/Nz if none are given). Collective over the solver's ranks: rank 0 discretizes and
     * broadcasts the chains.
     *
     * @param solve_params Parameters of the solve (Lambda, Nz, Tmin, bandrescale, Gamma_floor, ...).
     * @param options Options of the solve (z).
     * @return The chain of each twist, with its modes.
     */
    std::vector<twist_chain_t> discretize(solve_params_t const &solve_params, options_t const &options = {});

    /**
     * @brief Solve the chain of one twist on the calling rank.
     *
     * @details In a new temporary directory: model.m (the model, Hloc from solve_params.h_loc, H assembled),
     * modeloperators.m, param and chain.dat; then the seed, NRG Ljubljana and the raw results. The parameters and
     * options are those of solve(); the chain is one of discretize() of this solver. No MPI calls.
     *
     * @param chain The chain of the twist, with its modes.
     * @param solve_params Parameters of the solve; Lambda and bandrescale must be those of the chain.
     * @param options Options of the solve.
     * @return The raw results of the twist.
     */
    twist_result_t solve_chain(twist_chain_t const &chain, solve_params_t const &solve_params, options_t const &options = {});

    /// The files solve_chain writes for the chain, without writing them
    C2PY_IGNORE calculation_files_t calculation(twist_chain_t const &chain, solve_params_t const &solve_params, options_t const &options = {});

    /**
     * @brief Process twist results into a result, as solve() does, and fill the result containers.
     *
     * @details The twists are those of the results, in their order; the parameters and options decide the
     * broadening and what is returned. No MPI calls.
     */
    result_t process(std::vector<twist_result_t> const &results, solve_params_t const &solve_params, options_t const &options = {});

    /**
     * @brief Broaden the bins of a correlator of the last result again, on the solver mesh, and update the solver.
     *
     * @details As broaden(last_result(), correlator, b), and the new Green's function is stored in the solver: it
     * replaces the correlator in last_result().processed and in its container (G_w for "G", F_l_w for "F_l", ...),
     * and the spectral density of that container is recomputed (A_w from G_w, B_l_w from F_l_w, ...). All other
     * containers are unchanged; in particular Sigma_w still comes from the broadening of the solve.
     *
     * @param correlator A correlator of the model.
     * @param b Broadening parameters; unset ones are those of the solve.
     * @return The Green's function of the correlator.
     */
    g_w_t broaden(std::string const &correlator, broadening_params_t const &b = {});

    /// The result of the last solve; std::nullopt before the first solve
    C2PY_IGNORE std::optional<result_t> const &last_result() const { return result; }

    /// The result of the last solve (a copy); None before the first solve
    C2PY_RENAME(last_result) std::optional<result_t> last_result_copy() const { return result; }

    /// The ranks that solve together
    C2PY_IGNORE mpi::communicator communicator() const { return comm; }

    /// The files of the model as read at construction
    C2PY_IGNORE models::model_files_t const &model_files() const { return model_files_; }

    /// NRG Ljubljana's description of the model
    C2PY_IGNORE nrg::model_description_t const &model_description() const { return description_; }

    /// The blocks of G, Σ and Δ, with the components and the degeneracy of each
    C2PY_IGNORE models::block_structure_t const &blocks() const { return blocks_; }

    /// The correlators a solve can give
    C2PY_IGNORE correlator_table_t const &correlator_table() const { return correlator_table_; }

    /// The block component of G each mode of the chain couples to
    [[nodiscard]] std::vector<models::chain_mode_t> const &chain_modes() const { return modes_; }

    /// The degeneracy of each block of G: the number of equivalent copies it stands for (2 for both spins in one block)
    [[nodiscard]] std::map<std::string, long> degeneracy() const { return models::degeneracy(blocks_); }

    /// The indices of the hole components of each block that has any (the components d↓† of a Nambu block)
    [[nodiscard]] std::map<std::string, std::vector<long>> holes() const { return models::holes(blocks_); }

    /**
     * @brief The components of each block, in the order of its rows and columns.
     *
     * @details Each as (orbital, spin, kind): the orbital as the operator names label it (d, a, d1, ...), the spin up,
     * dn, or both for a block that stands for both spins (degeneracy 2), and the kind particle, or hole for the
     * creation-operator part of a Nambu spinor (d↓†). For example SIAM in SPSU2: {'nambu': [('d', 'up', 'particle'),
     * ('d', 'dn', 'hole')]}.
     */
    [[nodiscard]] models::component_labels_t components() const;

    /**
     * @brief Create a temporary working directory.
     *
     * @param tempdir_ Base directory in which to create the temporary directory; empty for $NRG_TEMPDIR if set,
     * else the current directory.
     * @return Path to the created temporary directory.
     */
    std::string create_tempdir(const std::string &tempdir_);

    /**
     * @brief Adjust the advanced (low-level) NRG parameters.
     *
     * @param nrg_params Low-level NRG parameters.
     */
    void set_nrg_params(nrg_params_t const &nrg_params);

    /// Establish good defaults for the low-level NRG parameters.
    void set_params();

   private:
    // nrg_params as given before and after a call: the values resolved for each twist are in its param file
    struct restore_nrg_params_t {
      nrg_params_t &target;
      nrg_params_t saved;
      ~restore_nrg_params_t() { target = saved; }
    };

    // The options and the solve parameters of a call, checked; bandrescale resolved
    void prepare(solve_params_t const &sp, options_t const &opts);

    // What a result says was solved
    [[nodiscard]] result_t result_header(solve_params_t const &sp, std::vector<double> const &z) const;

    // Process the raw results, fill the containers and keep the result
    void finish(result_t &r);

    // The [param] section of the chain of twist z, and its chain length
    nrg::param_section_t chain_param(double z, unsigned &nmax);

    // The chains of the twists z on the calling rank, from Delta_w; the log to log_file if not empty
    std::vector<twist_chain_t> chains(std::vector<double> const &z, std::string const &log_file);

    // The files of the twist of the chain, for the prepared solve parameters and options
    calculation_files_t twist_files(twist_chain_t const &chain);

    // Solve the twist of the chain in directory dir (which must exist) and read its results
    twist_result_t run_twist(twist_chain_t const &chain, calculation_files_t const &files, std::string const &dir);

   public:
    /// Parameters used for the solver construction.
    constr_params_t constr_params;

    /// Low-level NRG parameters.
    nrg_params_t nrg_params;

    /// Parameters used for the most recent solve process.
    std::optional<solve_params_t> last_solve_params;

    /// If true, detailed output from NRGLjubljana and its tools is sent to stdout.
    bool verbose = false;

    /// Keep the temporary directories after the calculation.
    bool keep_temp_dir = false;

    /// The Green's function structure object.
    gf_struct_t gf_struct;

    /// The hybridization function structure object.
    gf_struct_t Delta_struct;

    /// The susceptibility structure object.
    gf_struct_t chi_struct;

    /// Logarithmic real-frequency mesh.
    refreq_log log_mesh;

    /// The hybridization function on the real-frequency axis.
    g_w_t Delta_w;

    /// Suppress verbose output from the NRG solver.
    void be_quiet() { verbose = false; }

    /**
     * @brief Set the verbosity (see also ``be_quiet()``).
     *
     * @param v If true, enable verbose output.
     */
    void set_verbosity(bool v) { verbose = v; }

    /// HDF5 format tag for the solver object.
    static std::string hdf5_format() { return "NRGLJUBLJANA_INTERFACE_SolverCore"; }

    /// Write a solver object to an HDF5 file, with the texts of the model files and their description.
    friend void h5_write(h5::group h5group, std::string subgroup_name, solver_core const &s);

    /// Construct a solver object from an HDF5 file, from the stored model texts (the model files are not read).
    C2PY_IGNORE
    static solver_core h5_read_construct(h5::group h5group, std::string subgroup_name);
  };

  /**
   * @brief Hilbert transform for refreq objects (scalar).
   *
   * @param gf Scalar real-frequency Green's function.
   * @param z Complex frequency at which to evaluate the transform.
   * @return Value of the Hilbert transform at \f$ z \f$.
   */
  std::complex<double> hilbert_transform_refreq(const c_w_cvt &gf, std::complex<double> z);

  /**
   * @brief Hilbert transform for refreq objects (matrix, elementwise).
   *
   * @param gf Matrix-valued real-frequency Green's function.
   * @param z Complex frequency at which to evaluate the transform.
   * @return Value of the elementwise Hilbert transform at \f$ z \f$.
   */
  matrix<std::complex<double>> hilbert_transform_elementwise(const m_w_cvt &gf, std::complex<double> z);

} // namespace nrgljubljana_interface
