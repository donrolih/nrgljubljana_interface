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
#include "./solver_core.hpp"

#include <triqs/utility/exceptions.hpp> // TRIQS_RUNTIME_ERROR

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <numbers>
#include <sstream>
#include <utility>
#include <vector>

#include <itertools/itertools.hpp>
#include <mpi/mpi.hpp>
#include <mpi/string.hpp>
#include <nda/mpi.hpp>

#include "openmp.hpp"
#include "solver/collect.hpp"
#include "solver/param_file.hpp"
#include "nrg/parameter_file.hpp"
#include "nrg/revision.hpp"

namespace nrgljubljana_interface {

  // Returns true if the GF structure is non-trivial, i.e., it has any elements at all.
  bool has_struct(const gf_struct_t &s) {
    unsigned int len = 0;
    for (const auto &[bl_name, bl_size] : s) len += bl_size;
    return len > 0;
  }

  namespace {

    // Run f on rank 0 only; an exception there is raised on every rank, so that none is left waiting in a collective
    template <typename F> void on_rank_0(mpi::communicator const &comm, F &&f) {
      std::string error;
      if (comm.rank() == 0) {
        try {
          f();
        } catch (std::exception const &e) { error = e.what(); }
      }
      if (comm.size() > 1) mpi::broadcast(error, comm, 0);
      if (not error.empty()) TRIQS_RUNTIME_ERROR << error;
    }

    // Raise the error of the lowest rank that has one on every rank, with prefix and suffix; nothing if no rank has one
    void raise_on_every_rank(std::string error, mpi::communicator const &comm, std::string const &prefix, std::string const &suffix) {
      long first = error.empty() ? long(comm.size()) : long(comm.rank());
      if (comm.size() > 1) first = mpi::all_reduce(first, comm, MPI_MIN);
      if (first == long(comm.size())) return;
      if (comm.size() > 1) mpi::broadcast(error, comm, int(first));
      TRIQS_RUNTIME_ERROR << prefix << error << suffix;
    }

    void broadcast_strings(std::vector<std::string> &v, mpi::communicator const &comm) {
      long n = long(v.size());
      mpi::broadcast(n, comm, 0);
      v.resize(n);
      for (auto &s : v) mpi::broadcast(s, comm, 0);
    }

    // The files of the model and their description from rank 0 to every rank
    void broadcast_model(models::model_files_t &files, nrg::model_description_t &description, mpi::communicator const &comm) {
      if (comm.size() == 1) return;
      mpi::broadcast(files.model_file, comm, 0);
      mpi::broadcast(files.model_text, comm, 0);
      long has_operators = files.operators_text ? 1 : 0;
      mpi::broadcast(has_operators, comm, 0);
      std::string operators = files.operators_text.value_or("");
      mpi::broadcast(operators, comm, 0);
      files.operators_text = has_operators ? std::optional(operators) : std::nullopt;
      mpi::broadcast(description.channels, comm, 0);
      broadcast_strings(description.impurity_orbitals, comm);
    }

    void broadcast_matrix(nda::matrix<std::complex<double>> &m, mpi::communicator const &comm) {
      long rows = m.extent(0), cols = m.extent(1);
      mpi::broadcast(rows, comm, 0);
      mpi::broadcast(cols, comm, 0);
      if (comm.rank() != 0) m = nda::matrix<std::complex<double>>(rows, cols);
      mpi::broadcast(m, comm, 0);
    }

    void broadcast_matrices(std::vector<nda::matrix<std::complex<double>>> &v, mpi::communicator const &comm) {
      long n = long(v.size());
      mpi::broadcast(n, comm, 0);
      v.resize(n);
      for (auto &m : v) broadcast_matrix(m, comm);
    }

    // The chains of rank 0 to every rank
    void broadcast_chains(std::vector<twist_chain_t> &chains, mpi::communicator const &comm) {
      if (comm.size() == 1) return;
      long n = long(chains.size());
      mpi::broadcast(n, comm, 0);
      chains.resize(n);
      for (auto &t : chains) {
        auto &c = t.chain;
        mpi::broadcast(c.z, comm, 0);
        mpi::broadcast(c.Lambda, comm, 0);
        mpi::broadcast(c.bandrescale, comm, 0);
        mpi::broadcast(c.modes, comm, 0);
        mpi::broadcast(c.nmax, comm, 0);
        mpi::broadcast(c.gauge, comm, 0);
        long complex = c.complex ? 1 : 0;
        mpi::broadcast(complex, comm, 0);
        c.complex = complex != 0;
        mpi::broadcast(c.anomalous_coupling, comm, 0);
        broadcast_matrix(c.V, comm);
        broadcast_matrices(c.E, comm);
        broadcast_matrices(c.T, comm);
        long blocks = long(c.blocks.size());
        mpi::broadcast(blocks, comm, 0);
        c.blocks.resize(blocks);
        for (auto &b : c.blocks) {
          long size = long(b.size());
          mpi::broadcast(size, comm, 0);
          b.resize(size);
          for (auto &m : b) mpi::broadcast(m, comm, 0);
        }
        long modes = long(t.modes.size());
        mpi::broadcast(modes, comm, 0);
        t.modes.resize(modes);
        for (auto &m : t.modes) {
          mpi::broadcast(m.block, comm, 0);
          mpi::broadcast(m.index, comm, 0);
        }
      }
    }

    std::string number(double x) {
      std::ostringstream os;
      os.precision(17);
      os << x;
      return os.str();
    }

    void write_file(std::filesystem::path const &file, std::string const &text) {
      std::ofstream out(file);
      if (not(out << text)) throw std::runtime_error("Cannot write " + file.string());
    }

  } // namespace

  solver_core::solver_core(constr_params_t cp, bool mpi)
     : solver_core(std::move(cp), mpi ? ::mpi::communicator{} : ::mpi::communicator{MPI_COMM_SELF}) {}

  solver_core::solver_core(constr_params_t cp, mpi::communicator c) : comm(c), constr_params(std::move(cp)) {
    if (comm.rank() == 0)
      report_openMP(); // important for performance, so we report the settings here for easy inspection by the user

    // The symmetry type first, on every rank: no description is needed to refuse it
    try {
      models::block_structure(constr_params.symtype, 1);
    } catch (std::invalid_argument const &e) { TRIQS_RUNTIME_ERROR << e.what(); }

    on_rank_0(comm, [&] {
      model_files_ = models::find_model(constr_params.model, constr_params.symtype, constr_params.modeldir);
      description_ = describe(model_files_);
    });
    broadcast_model(model_files_, description_, comm);
    setup();
  }

  solver_core::solver_core(constr_params_t cp, mpi::communicator c, models::model_files_t files, nrg::model_description_t description)
     : comm(c), model_files_(std::move(files)), description_(std::move(description)), constr_params(std::move(cp)) {
    setup();
  }

  nrg::model_description_t solver_core::describe(models::model_files_t const &files) {
    namespace fs = std::filesystem;
    auto const dir = fs::absolute(create_tempdir("")).string();
    nrg::model_description_t d;
    std::string error;
    try {
      write_file(fs::path(dir) / "param", "[param]\nsymtype=" + constr_params.symtype + "\nmodel=model.m\n");
      write_file(fs::path(dir) / "model.m", files.model_text);
      if (files.operators_text) write_file(fs::path(dir) / "modeloperators.m", *files.operators_text);
      d = nrg::describe_model(dir, verbose ? "" : (fs::path(dir) / "describe.log").string());
    } catch (std::exception const &e) { error = e.what(); }
    if (not keep_temp_dir) {
      std::error_code ec;
      fs::remove_all(dir, ec);
    }
    if (not error.empty()) throw std::runtime_error("model=" + constr_params.model + " (" + files.model_file + "): " + error);
    return d;
  }

  void solver_core::setup() {
    try {
      blocks_ = models::renamed(models::block_structure(constr_params.symtype, long(description_.impurity_orbitals.size())), constr_params.block_names);
    } catch (std::invalid_argument const &e) { TRIQS_RUNTIME_ERROR << e.what(); }
    try {
      modes_ = models::mode_map(blocks_, description_.channels);
    } catch (std::invalid_argument const &e) { TRIQS_RUNTIME_ERROR << e.what(); }
    gf_struct    = models::gf_struct(blocks_);
    Delta_struct = gf_struct;
    chi_struct   = {{"imp", long(description_.impurity_orbitals.size())}};
    try {
      correlator_table_ = model_correlator_table(blocks_, description_.impurity_orbitals, constr_params.symtype, model_files_.operators_text);
    } catch (std::invalid_argument const &e) { TRIQS_RUNTIME_ERROR << e.what(); }

    // Create the hybridization function on a logarithmic mesh
    log_mesh = refreq_log{constr_params.mesh_min, constr_params.mesh_max, constr_params.mesh_ratio};
    Delta_w  = g_w_t{log_mesh, Delta_struct};
    // We also construct G_w and Sigma_w here to enable their initialization in the DMFT loops
    // prior to solver calls.
    if (has_struct(gf_struct)) {
      G_w     = g_w_t{log_mesh, gf_struct};
      Sigma_w = g_w_t{log_mesh, gf_struct};
    }
  }

  // -------------------------------------------------------------------------------

  void solver_core::fill_containers(result_t const &r) {
    expv  = r.expv;
    tdfdm = r.tdfdm;
    // From the result, or zero if the model does not provide it
    auto const set = [&](std::optional<g_w_t> &member, std::string const &name, gf_struct_t const &s, bool provided) {
      member.reset();
      if (not has_struct(s)) return;
      if (auto it = r.processed.find(name); it != r.processed.end()) {
        member = it->second;
      } else if (not provided) {
        member = g_w_t{log_mesh, s};
        for (auto &b : member->data()) b.data() = 0;
      }
    };
    auto const provides = [&](std::string const &name) { return r.correlator_table.correlators.contains(name); };
    bool const self_energy = r.correlator_table.has_self_energy();
    set(G_w, "G", gf_struct, provides("G"));
    set(F_l_w, "F_l", gf_struct, provides("F_l"));
    set(F_r_w, "F_r", gf_struct, provides("F_r"));
    set(I_w, "I", gf_struct, provides("I"));
    set(SigmaHartree_w, "SigmaHartree", gf_struct, self_energy);
    set(chi_NN_w, "chi_NN", chi_struct, provides("chi_NN"));
    set(chi_SS_w, "chi_SS", chi_struct, provides("chi_SS"));

    // Spectral densities: -(X - X†)/(2πi) per frequency for G and I, -Im X / π per element for F_l and F_r
    auto const density = [](std::optional<g_w_t> &member, std::optional<g_w_t> const &g, bool hermitian) {
      member.reset();
      if (not g) return;
      member = *g;
      for (auto &b : member->data()) {
        auto &d = b.data();
        if (hermitian) {
          auto const x = nda::array<std::complex<double>, 3>(d);
          auto const c = std::complex<double>{0, 1} / (2 * std::numbers::pi);
          for (long w = 0; w < d.extent(0); ++w)
            for (long i = 0; i < d.extent(1); ++i)
              for (long j = 0; j < d.extent(2); ++j) d(w, i, j) = c * (x(w, i, j) - std::conj(x(w, j, i)));
        } else {
          for (auto &x : d) x = -x.imag() / std::numbers::pi;
        }
      }
    };
    density(A_w, G_w, true);
    density(B_l_w, F_l_w, false);
    density(B_r_w, F_r_w, false);
    density(C_w, I_w, true);

    Sigma_w.reset();
    if (auto it = r.processed.find("Sigma"); it != r.processed.end()) Sigma_w = it->second;
  }

  g_w_t solver_core::broaden(std::string const &correlator, broadening_params_t const &b) {
    if (not result) TRIQS_RUNTIME_ERROR << "broaden: no result; solve first";
    if (comm.rank() == 0)
      if (auto const w = broadening_mesh_warning(log_mesh, result->solve_params.T, b.gamma.value_or(result->solve_params.gamma)); not w.empty())
        std::cerr << "Warning: " << w << "\n";
    try {
      result->processed[correlator] = nrgljubljana_interface::broaden(*result, correlator, b, log_mesh);
    } catch (std::exception const &e) { TRIQS_RUNTIME_ERROR << "broaden: " << e.what(); }
    fill_containers(*result);
    return result->processed.at(correlator);
  }

  void solver_core::sync() {
    if (comm.size() > 1) comm.barrier();
  }

  void solver_core::solve(solve_params_t const &sp) { solve(sp, options_t{}); }

  models::component_labels_t solver_core::components() const {
    std::vector<std::string> labels;
    for (auto const &o : description_.impurity_orbitals) labels.push_back(operator_suffix(o));
    return models::component_labels(blocks_, labels);
  }

  void solver_core::prepare(solve_params_t const &sp, options_t const &opts) {
    options = opts;
    try {
      validate_options(options, correlator_table_);
      if (check_method(sp, options) and comm.rank() == 0)
        std::cerr << "Warning: solve_params.method is deprecated; FDM is the only method and always used\n";
      if (options.broaden and comm.rank() == 0)
        if (auto const w = broadening_mesh_warning(log_mesh, sp.T, sp.gamma); not w.empty()) std::cerr << "Warning: " << w << "\n";
    } catch (std::invalid_argument const &e) { TRIQS_RUNTIME_ERROR << e.what(); }
    last_solve_params = sp;
    if (last_solve_params->bandrescale < 0) last_solve_params->bandrescale = constr_params.mesh_max; // on every rank
  }

  result_t solver_core::result_header(solve_params_t const &sp, std::vector<double> const &z) const {
    // What was solved, as given (the values resolved for each twist are in its param file); the interpolation of Γ, which
    // is not in the param file, as used
    result_t r;
    r.options            = options;
    r.solve_params       = sp;
    r.nrg_params         = nrg_params;
    r.nrg_params.density_interpolation = resolved_interpolation(nrg_params.density_interpolation, constr_params.symtype);
    r.model              = constr_params.model;
    r.symtype            = constr_params.symtype;
    r.correlator_table   = correlator_table_;
    r.nrg_revision       = nrg::revision();
    r.mesh               = log_mesh;
    r.z                  = z;
    r.complete_z_average = complete_z_average(z, sp.Nz);
    // What the causal projection of Γ changed, from Delta_w as the chains are discretized, and how far Γ and h_loc
    // are from the symmetry
    auto const tolerance       = last_solve_params->symmetry_tolerance;
    auto const symmetric       = symmetric_part(Delta_w, blocks_, constr_params.symtype, tolerance);
    auto const projection      = chain_gamma(symmetric.Delta, blocks_, modes_, last_solve_params->Gamma_floor).projection;
    r.Gamma_projected_points   = projection.projected_points;
    r.Gamma_largest_violation  = projection.largest_violation;
    r.Gamma_symmetry_deviation = symmetric.deviation;
    r.h_loc_symmetry_deviation = checked_h_loc(last_solve_params->h_loc, blocks_, constr_params.symtype, tolerance).deviation;
    return r;
  }

  void solver_core::finish(result_t &r) {
    // Spectra and averages, on every rank from the same input
    try {
      nrgljubljana_interface::process(r);
    } catch (std::exception const &e) { TRIQS_RUNTIME_ERROR << "Processing the results failed: " << e.what(); }
    if (comm.rank() == 0 and r.spectral_hermiticity_deviation > r.solve_params.spectral_hermiticity_tolerance)
      std::cerr << "Warning: the spectral matrices of G and I depart from Hermiticity by " << r.spectral_hermiticity_deviation
                << " of their largest element (spectral_hermiticity_tolerance " << r.solve_params.spectral_hermiticity_tolerance
                << "). This is an artifact of FDM in NRG Ljubljana in a truncated solve with off-diagonal elements, not of the model;"
                << (r.options.symmetrize_spectra ? " the solve took the Hermitian part (symmetrize_spectra)."
                                                 : " the solve option symmetrize_spectra=True takes the Hermitian part.")
                << "\n";
    if (not options.keep_bins)
      for (auto &t : r.twists) t.spectra.clear();
    fill_containers(r);
    result = std::move(r);
  }

  void solver_core::solve(solve_params_t const &sp, options_t const &opts) {
    namespace fs = std::filesystem;
    restore_nrg_params_t const restore{nrg_params, nrg_params};
    prepare(sp, opts);
    auto const z = twist_values(options, sp.Nz);
    result.reset();
    auto r = result_header(sp, z);
    container_set::operator=(container_set{});

    // The run directory on rank 0, shared by all ranks; the chains of all twists, discretized on rank 0
    std::string work;
    std::vector<twist_chain_t> twist_chains;
    on_rank_0(comm, [&] {
      std::cout << "Starting NRG solver\n";
      work         = fs::absolute(create_tempdir("")).string();
      twist_chains = chains(z, verbose ? "" : (fs::path(work) / "discretize.log").string());
    });
    if (comm.size() > 1) mpi::broadcast(work, comm, 0);
    broadcast_chains(twist_chains, comm);
    auto const twist_dir = [&](long k) { return (fs::path(work) / std::to_string(k + 1)).string(); };

    // Each rank solves its twists; an error on any rank is raised on every rank
    std::string error;
    try {
      for (long k : mpi::chunk(itertools::range(long(z.size())), comm)) {
        fs::create_directory(twist_dir(k));
        calculation_files_t files;
        try {
          files = twist_files(twist_chains[k]);
        } catch (std::exception const &e) { throw std::runtime_error("the twist z=" + number(z[k]) + ": " + e.what()); }
        (void)run_twist(twist_chains[k], files, twist_dir(k));
      }
    } catch (std::exception const &e) { error = e.what(); }
    raise_on_every_rank(error, comm, "solve: ", " (the files are in " + work + ")");

    // Every rank reads all twists (the run directory is shared)
    try {
      for (long k = 0; k < long(z.size()); ++k) {
        r.twists.push_back(read_twist(twist_dir(k), z[k], selected_spectra(options, correlator_table_), options.fdm, options.energies > 0));
        r.twists.back().anomalous_coupling = twist_chains[k].chain.anomalous_coupling;
      }
    } catch (std::exception const &e) { error = e.what(); }
    raise_on_every_rank(error, comm, "solve: ", " (the files are in " + work + ")");

    finish(r);

    sync();
    if (comm.rank() == 0 and not keep_temp_dir and not options.keep_workdir) {
      std::error_code ec;
      fs::remove_all(work, ec);
      if (ec) std::cerr << "Warning: failed to remove the run directory " << work << ": " << ec.message() << std::endl;
    }
  }

  // -------------------------------------------------------------------------------

  void solver_core::set_params() {
    const constr_params_t &cp = constr_params;
    solve_params_t &sp        = *last_solve_params;
    nrg_params_t &np          = nrg_params; // only nrg_params allowed to be changed!

    // Test if the low-level paramerers are sensible for use with the
    // high-level interface.
    if (np.discretization != "Z") TRIQS_RUNTIME_ERROR << "Must use discretization=Z in the high-level solver interface.";

    // Automatically set (override) some low-level parameters
    if (sp.Tmin > 0) { // If Tmin is set, determine the required length of the Wilson chain.
      np.Nmax    = 0;
      auto scale = [=](int n) {
        return (1. - 1. / sp.Lambda) / std::log(sp.Lambda) * std::pow(sp.Lambda, -(np.z - 1)) * std::pow(sp.Lambda, -(n - 1) / 2.);
      };
      while (scale(np.Nmax + 1) >= sp.Tmin) np.Nmax++;
    }
    if (np.mMAX < 0) // Determine the number of sites in the star representation
      np.mMAX = std::max(80, 2 * np.Nmax);
    if (np.xmax < 0) // Length of the x-interval in the discretization=Z (ODE) approach
      np.xmax = np.Nmax / 2. + 2.;
    if (sp.bandrescale < 0) // Make the NRG energy window correspond to the extent of the frequency mesh
      sp.bandrescale = cp.mesh_max;
  }

  void solver_core::set_nrg_params(nrg_params_t const &nrg_params_) { nrg_params = nrg_params_; }

  std::string solver_core::create_tempdir(const std::string &tempdir_ = "") {
    const std::string default_tempdir = ".";
    std::string tempdir = default_tempdir;
    if (const char *env_w = std::getenv("NRG_TEMPDIR")) tempdir = env_w;
    if (!tempdir_.empty()) tempdir = tempdir_;
    const std::string tempdir_template = tempdir + "/nrg_tempdir_XXXXXX";
    size_t len = tempdir_template.length()+1;
    auto x = std::make_unique<char[]>(len); // NOLINT
    strncpy(x.get(), tempdir_template.c_str(), len);
    if (auto w = mkdtemp(x.get())) // create a unique directory
      return w;
    else
      TRIQS_RUNTIME_ERROR << "Failed to create a directory for temporary files.";
  }

  nrg::param_section_t solver_core::chain_param(double z, unsigned &nmax) {
    solve_params_t const &sp = *last_solve_params;
    // Each twist from the same nrg_params: set_params resolves defaults (xmax, mMAX) into them
    restore_nrg_params_t const restore{nrg_params, nrg_params};
    nrg_params.z = z;
    set_params();
    auto sections = nrg::read_parameter_sections(render_param_file(constr_params, sp, nrg_params, {}), "param");
    auto param    = sections.at("param");
    param["density_interpolation"] = resolved_interpolation(nrg_params.density_interpolation, constr_params.symtype);
    if (sp.Tmin > 0) {
      auto with_tmin = param;
      with_tmin.erase("Nmax");
      with_tmin["Tmin"] = number(sp.Tmin);
      nmax              = nrg::chain_length(with_tmin);
    } else {
      if (restore.saved.Nmax < 1) throw std::invalid_argument("with Tmin <= 0 the chain length needs Nmax (set_nrg_params) >= 1");
      nmax = unsigned(restore.saved.Nmax);
    }
    param["Nmax"] = std::to_string(nmax);
    return param;
  }

  std::vector<twist_chain_t> solver_core::chains(std::vector<double> const &z, std::string const &log_file) {
    auto const symmetric = symmetric_part(Delta_w, blocks_, constr_params.symtype, last_solve_params->symmetry_tolerance);
    auto const gamma     = chain_gamma(symmetric.Delta, blocks_, modes_, last_solve_params->Gamma_floor);
    unsigned longest = 0;
    nrg::param_section_t param;
    for (auto const x : z) {
      unsigned nmax = 0;
      auto p        = chain_param(x, nmax);
      if (param.empty()) param = p;
      longest = std::max(longest, nmax);
    }
    param["Nmax"] = std::to_string(longest);
    param["mMAX"] = std::to_string(std::max(80u, 2 * longest));
    // Blocks with holes are Nambu blocks: their chain is built in the nambu gauge and written in spin modes
    for (auto const &b : blocks_)
      for (auto const &c : b.components)
        if (c.hole) param["chain_gauge"] = "nambu";
    nrg::validate_chain_parameters(param);
    std::vector<twist_chain_t> result;
    for (auto &c : nrg::discretize(gamma.gamma, param, z, longest, log_file)) result.push_back({std::move(c), modes_});
    return result;
  }

  std::vector<twist_chain_t> solver_core::discretize(solve_params_t const &sp, options_t const &opts) {
    restore_nrg_params_t const restore{nrg_params, nrg_params};
    prepare(sp, opts);
    auto const z = twist_values(options, sp.Nz);
    std::vector<twist_chain_t> result;
    on_rank_0(comm, [&] { result = chains(z, ""); });
    broadcast_chains(result, comm);
    return result;
  }

  calculation_files_t solver_core::twist_files(twist_chain_t const &t) {
    solve_params_t const &sp = *last_solve_params;
    auto const &c            = t.chain;
    if (t.modes != modes_) throw std::invalid_argument("the chain's modes are not those of the solver's model");
    if (std::abs(c.Lambda - sp.Lambda) > 1e-12 * sp.Lambda)
      throw std::invalid_argument("the chain was discretized with Lambda=" + number(c.Lambda) + ", the solve has Lambda=" + number(sp.Lambda));
    if (std::abs(c.bandrescale - sp.bandrescale) > 1e-12 * std::abs(sp.bandrescale))
      throw std::invalid_argument("the chain was discretized with bandrescale=" + number(c.bandrescale) + ", the solve has bandrescale="
                                  + number(sp.bandrescale));
    check_model_files(model_files_, sp.model_parameters);
    auto const h_loc = checked_h_loc(sp.h_loc, blocks_, constr_params.symtype, sp.symmetry_tolerance).h_loc;
    // The twist's own length; the chain may be longer (discretize gives every twist the longest)
    unsigned nmax = 0;
    (void)chain_param(c.z, nmax);
    if (long(nmax) > c.nmax)
      throw std::invalid_argument("the chain has sites 0.." + std::to_string(c.nmax) + ", the twist z=" + number(c.z) + " needs 0.." + std::to_string(nmax));
    restore_nrg_params_t const restore{nrg_params, nrg_params};
    bool const complex = c.complex or is_complex(h_loc);
    auto const lists   = apply_options(options, correlator_table_, nrg_params, complex);
    nrg_params.z       = c.z;
    set_params();
    nrg_params.Nmax  = int(nmax);
    auto const param = render_param_file(constr_params, sp, nrg_params, lists, chain_file_route_t{complex});
    return calculation_files(model_files_, blocks_, description_.impurity_orbitals, constr_params.symtype, h_loc, param);
  }

  twist_result_t solver_core::run_twist(twist_chain_t const &chain, calculation_files_t const &files, std::string const &dir) {
    namespace fs   = std::filesystem;
    auto const log = [&](std::string const &name) { return verbose ? std::string{} : (fs::path(dir) / name).string(); };
    write_calculation(dir, files, chain.chain);
    try {
      nrg::generate_seed(dir, log("seed.log"));
    } catch (std::exception const &e) {
      throw std::runtime_error("the seed of the twist z=" + number(chain.chain.z) + ": "
                               + explain_seed_error(e.what(), model_files_, last_solve_params->model_parameters));
    }
    try {
      char const *workdir_env = std::getenv("NRG_WORKDIR");
      auto const scratch      = workdir_env ? fs::absolute(workdir_env).string() : dir;
      nrg::solve(dir, scratch, log("solve.log"));
      auto t               = read_twist(dir, chain.chain.z, selected_spectra(options, correlator_table_), options.fdm, options.energies > 0);
      t.anomalous_coupling = chain.chain.anomalous_coupling;
      return t;
    } catch (std::exception const &e) { throw std::runtime_error("the twist z=" + number(chain.chain.z) + ": " + e.what()); }
  }

  calculation_files_t solver_core::calculation(twist_chain_t const &chain, solve_params_t const &sp, options_t const &opts) {
    restore_nrg_params_t const restore{nrg_params, nrg_params};
    prepare(sp, opts);
    calculation_files_t files;
    try {
      files = twist_files(chain);
    } catch (std::exception const &e) { TRIQS_RUNTIME_ERROR << e.what(); }
    return files;
  }

  twist_result_t solver_core::solve_chain(twist_chain_t const &chain, solve_params_t const &sp, options_t const &opts) {
    namespace fs = std::filesystem;
    restore_nrg_params_t const restore{nrg_params, nrg_params};
    prepare(sp, opts);
    calculation_files_t files;
    try {
      files = twist_files(chain);
    } catch (std::exception const &e) { TRIQS_RUNTIME_ERROR << "solve_chain: " << e.what(); }
    auto const dir = fs::absolute(create_tempdir("")).string();
    twist_result_t t;
    try {
      t = run_twist(chain, files, dir);
    } catch (std::exception const &e) { TRIQS_RUNTIME_ERROR << "solve_chain: " << e.what() << " (the files are in " << dir << ")"; }
    if (not keep_temp_dir and not options.keep_workdir) {
      std::error_code ec;
      fs::remove_all(dir, ec);
    }
    return t;
  }

  result_t solver_core::process(std::vector<twist_result_t> const &results, solve_params_t const &sp, options_t const &opts) {
    prepare(sp, opts);
    std::vector<double> z;
    for (auto const &t : results) z.push_back(t.z);
    if (z.empty()) TRIQS_RUNTIME_ERROR << "process: no twist results";
    auto r   = result_header(sp, z);
    r.twists = results;
    container_set::operator=(container_set{});
    finish(r);
    return *result;
  }

  // -------------------------------------------------------------------------------

  // Function that writes a solver object to hdf5 file

  void h5_write(h5::group h5group, std::string subgroup_name, solver_core const &s) {
    auto grp = h5group.create_group(subgroup_name);
    h5_write_attribute(grp, "Format", solver_core::hdf5_format());
    h5_write_attribute(grp, "TRIQS_GIT_HASH", std::string(AS_STRING(TRIQS_GIT_HASH)));
    h5_write_attribute(grp, "NRGLJUBLJANA_INTERFACE_GIT_HASH", std::string(AS_STRING(NRGLJUBLJANA_INTERFACE_GIT_HASH)));
    h5_write(grp, "", s.result_set());
    h5_write(grp, "constr_params", s.constr_params);
    auto model = grp.create_group("model");
    h5_write(model, "model_file", s.model_files_.model_file);
    h5_write(model, "model_text", s.model_files_.model_text);
    if (s.model_files_.operators_text) h5_write(model, "operators_text", *s.model_files_.operators_text);
    h5_write(model, "channels", s.description_.channels);
    h5_write(model, "impurity_orbitals", s.description_.impurity_orbitals);
    h5_write(grp, "nrg_params", s.nrg_params);
    h5_write(grp, "last_solve_params", s.last_solve_params);
    h5_write(grp, "Delta_w", s.Delta_w); // !!
  }

  // Function that constructs a solver object from an hdf5 file
  solver_core solver_core::h5_read_construct(h5::group h5group, std::string subgroup_name) {
    auto grp = h5group.open_group(subgroup_name);
    if (not grp.has_key("model"))
      TRIQS_RUNTIME_ERROR << "The solver in " << subgroup_name
                          << " was stored without the texts of its model, by an earlier version of the interface; it cannot be read";
    auto constr_params = h5_read<constr_params_t>(grp, "constr_params");
    auto model         = grp.open_group("model");
    models::model_files_t files;
    nrg::model_description_t description;
    h5_read(model, "model_file", files.model_file);
    h5_read(model, "model_text", files.model_text);
    if (model.has_key("operators_text")) files.operators_text = h5_read<std::string>(model, "operators_text");
    h5_read(model, "channels", description.channels);
    h5_read(model, "impurity_orbitals", description.impurity_orbitals);
    auto s = solver_core{constr_params, ::mpi::communicator{}, std::move(files), std::move(description)};
    h5_read(grp, "", s.result_set());
    h5_read(grp, "nrg_params", s.nrg_params);
    h5_read(grp, "last_solve_params", s.last_solve_params);
    h5_read(grp, "Delta_w", s.Delta_w);
    return s;
  }

  // Hilbert transform for refreq objects
  std::complex<double> hilbert_transform_refreq(const c_w_cvt &gf, std::complex<double> z){
    return hilbert_transform(gf, z);
  }

  matrix<std::complex<double>> hilbert_transform_elementwise(const m_w_cvt &gf, std::complex<double> z) {
    return triqs::gfs::hilbert_transform_elementwise(gf, z);
  }

} // namespace nrgljubljana_interface
