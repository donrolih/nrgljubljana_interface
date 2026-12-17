#include "./process.hpp"

#include "./collect.hpp"
#include "../dmft/self_energy.hpp"
#include "../nrg/broadening.hpp"
#include "../nrg/convert.hpp"
#include "../nrg/kramers_kronig.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <map>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace nrgljubljana_interface {

  namespace {

    // Mean over the twists of a map of values, without the temperature column
    std::map<std::string, double> twist_average(std::vector<twist_result_t> const &twists, std::map<std::string, double> twist_result_t::*field) {
      std::map<std::string, double> sum;
      for (auto const &t : twists)
        for (auto const &[key, value] : t.*field)
          if (key != "T") sum[key] += value;
      for (auto &[key, value] : sum) value /= double(twists.size());
      return sum;
    }

    g_w_t zero_gf(triqs::mesh::refreq_log const &mesh, block_sizes_t const &s) {
      g_w_t g{mesh, s};
      for (auto &b : g.data()) b.data() = 0;
      return g;
    }

    long block_index(block_sizes_t const &s, std::string const &block) {
      for (long b = 0; b < long(s.size()); ++b)
        if (s[b].first == block) return b;
      throw std::logic_error("block " + block + " not in the structure");
    }

    bool is_reserved(std::string const &name) { return name == "Sigma" or name == "SigmaHartree"; }

    // The correlators whose spectral matrix is Hermitian, ρ_ij(ω) = conj ρ_ji(ω)
    bool is_hermitian(std::string const &name) { return name == "G" or name == "I"; }

    // One correlator from the bins of all twists. For G and I, *deviation (if given) gets the departure of the
    // spectral matrix from Hermiticity, and with symmetrize the spectral matrix is replaced by its Hermitian part.
    g_w_t broaden_correlator(result_t const &r, std::string const &name, nrg::broadening_t const &b,
                             triqs::mesh::refreq_log const &mesh, bool symmetrize = false, double *deviation = nullptr) {
      using dcomplex    = std::complex<double>;
      auto const points = nrg::mesh_points(mesh);
      auto const &m     = r.correlator_table;
      auto const s      = m.correlator_structure(name);
      auto const &table = m.correlators.at(name);

      // The spectral density of each element, the sign of its entry times the broadened weight A' + i A''
      std::vector<std::vector<dcomplex>> rho;
      std::map<std::tuple<std::string, long, long>, std::size_t> index;
      for (auto const &entry : table) {
        std::vector<nrg::spectrum_bins_t const *> twists;
        for (auto const &t : r.twists) {
          auto const it = t.spectra.find(entry.nrg_name);
          if (it == t.spectra.end()) throw std::runtime_error("the result holds no bins of " + entry.nrg_name + " (correlator " + name + ")");
          twists.push_back(&it->second);
        }
        bool const complex = twists.front()->is_complex;
        for (auto const *t : twists)
          if (t->is_complex != complex) throw std::runtime_error("the bins of " + entry.nrg_name + " are complex in some twists and real in others");
        auto const re = nrg::broaden(twists, points, b);
        std::vector<dcomplex> d(points.size());
        if (complex) {
          auto const im = nrg::broaden(twists, points, b, nrg::part_t::imag);
          for (std::size_t k = 0; k < points.size(); ++k) d[k] = double(entry.sign) * dcomplex{re[k], im[k]};
        } else {
          for (std::size_t k = 0; k < points.size(); ++k) d[k] = double(entry.sign) * re[k];
        }
        index[{entry.element.block, entry.element.i, entry.element.j}] = rho.size();
        rho.push_back(std::move(d));
      }

      if (is_hermitian(name) and (deviation or symmetrize)) {
        double largest = 0, departure = 0;
        for (auto const &d : rho)
          for (auto const x : d) largest = std::max(largest, std::abs(x));
        auto const original = rho;
        for (std::size_t e = 0; e < table.size(); ++e) {
          auto const &el = table[e].element;
          auto const it  = index.find({el.block, el.j, el.i});
          if (el.i == el.j or it == index.end()) continue;
          auto const &a = original[e], &t = original[it->second];
          for (std::size_t k = 0; k < points.size(); ++k) {
            departure = std::max(departure, std::abs(a[k] - std::conj(t[k])) / 2);
            if (symmetrize) rho[e][k] = (a[k] + std::conj(t[k])) / 2.0;
          }
        }
        // The diagonal: its imaginary part is the departure, and the Hermitian part is real
        for (std::size_t e = 0; e < table.size(); ++e) {
          if (table[e].element.i != table[e].element.j) continue;
          for (std::size_t k = 0; k < points.size(); ++k) {
            departure = std::max(departure, std::abs(original[e][k].imag()));
            if (symmetrize) rho[e][k] = original[e][k].real();
          }
        }
        if (deviation) *deviation = std::max(*deviation, largest > 0 ? departure / largest : 0.0);
      }

      // The correlator of a density ρ = A' + i A'' (times f = -π for a fermionic correlator, 1 otherwise):
      // Re = KK(f A') - f A'', Im = f A' + KK(f A'')
      auto g = zero_gf(mesh, s);
      for (std::size_t e = 0; e < table.size(); ++e) {
        auto const &entry    = table[e];
        bool const fermionic = entry.type == "d" or entry.type == "q";
        double const f       = fermionic ? -std::numbers::pi : 1.0;
        std::vector<double> d_re(points.size()), d_im(points.size());
        bool imaginary = false;
        for (std::size_t k = 0; k < points.size(); ++k) {
          d_re[k] = f * rho[e][k].real();
          d_im[k] = f * rho[e][k].imag();
          imaginary |= d_im[k] != 0;
        }
        auto re = nrg::kramers_kronig(points, d_re);
        auto im = d_re;
        if (imaginary) {
          auto const kk = nrg::kramers_kronig(points, d_im);
          for (std::size_t k = 0; k < points.size(); ++k) {
            re[k] -= d_im[k];
            im[k] += kk[k];
          }
        }
        auto &gb = g[block_index(s, entry.element.block)];
        nrg::from_table({points, re}, gb, entry.element.i, entry.element.j, nrg::part_t::real);
        nrg::from_table({points, im}, gb, entry.element.i, entry.element.j, nrg::part_t::imag);
      }
      return g;
    }

    // Twist average of the expectation value of one operator
    double expectation_value(result_t const &r, std::string const &op) {
      double value = 0;
      for (auto const &t : r.twists) {
        auto const it = t.customfdm.find(op);
        if (it == t.customfdm.end()) throw std::runtime_error("expectation value " + op + " of a Hartree term not in customfdm");
        value += it->second;
      }
      return value / double(r.twists.size());
    }

    // The Hartree term of each element, constant in frequency: the twist averages of the expectation values of its
    // operators, the imaginary part only in a complex run; (j, i) the complex conjugate of (i, j)
    g_w_t Hartree_term(result_t const &r, triqs::mesh::refreq_log const &mesh) {
      auto const &m = r.correlator_table;
      auto Hartree  = zero_gf(mesh, m.gf);
      bool complex  = false;
      for (auto const &t : r.twists) complex = complex or is_complex_run(t.param);
      for (auto const &[e, op, op_imag] : m.hartree) {
        dcomplex value = expectation_value(r, op);
        if (complex and not op_imag.empty()) value += dcomplex{0, expectation_value(r, op_imag)};
        auto &hb = Hartree[block_index(m.gf, e.block)];
        for (auto w : mesh) {
          hb[w](e.i, e.j) = value;
          if (e.i != e.j) hb[w](e.j, e.i) = std::conj(value);
        }
      }
      return Hartree;
    }

  } // namespace

  void process(result_t &r) {
    r.expv  = twist_average(r.twists, &twist_result_t::customfdm);
    r.tdfdm = twist_average(r.twists, &twist_result_t::tdfdm);
    r.processed.clear();
    r.spectral_hermiticity_deviation = 0;
    if (not r.options.broaden or r.twists.empty()) return;

    nrg::broadening_t const b{r.solve_params.alpha, r.solve_params.T, r.solve_params.gamma};
    for (auto const &name : selected_correlators(r.options, r.correlator_table)) {
      if (is_reserved(name)) throw std::invalid_argument("correlator name " + name + " is reserved");
      r.processed[name] = broaden_correlator(r, name, b, r.mesh, r.options.symmetrize_spectra, &r.spectral_hermiticity_deviation);
    }

    for (auto const *name : gf_correlators)
      if (not r.processed.contains(name)) return;
    auto Hartree    = Hartree_term(r, r.mesh);
    auto const &G   = r.processed.at("G");
    auto const &F_l = r.processed.at("F_l");
    auto const &F_r = r.processed.at("F_r");
    auto const &I   = r.processed.at("I");
    dmft::block_matrices_t Sigma_Hartree;
    for (long bl = 0; bl < long(Hartree.size()); ++bl) {
      auto const &d = Hartree[bl].data();
      nda::matrix<dcomplex> h(d.extent(1), d.extent(2));
      for (long i = 0; i < d.extent(1); ++i)
        for (long j = 0; j < d.extent(2); ++j) h(i, j) = d(0, i, j);
      Sigma_Hartree.push_back(std::move(h));
    }
    r.processed["Sigma"]        = dmft::Sigma_IFG(G, F_l, F_r, I, Sigma_Hartree);
    r.processed["SigmaHartree"] = std::move(Hartree);
  }

  g_w_t broaden(result_t const &r, std::string const &correlator, broadening_params_t const &b,
                std::optional<triqs::mesh::refreq_log> const &mesh) {
    if (is_reserved(correlator)) throw std::invalid_argument(correlator + " is not a correlator; it follows from G, F_l, F_r and I");
    if (not r.correlator_table.correlators.contains(correlator))
      throw std::invalid_argument("unknown correlator \"" + correlator + "\" (not in the correlator table of the result)");
    if (r.twists.empty()) throw std::runtime_error("the result holds no twists");

    nrg::broadening_t nb{b.alpha.value_or(r.solve_params.alpha), r.solve_params.T, b.gamma.value_or(r.solve_params.gamma)};
    nb.omega0_ratio = b.omega0_ratio;
    return broaden_correlator(r, correlator, nb, mesh ? *mesh : r.mesh, r.options.symmetrize_spectra);
  }

  std::string broadening_mesh_warning(triqs::mesh::refreq_log const &mesh, double T, double gamma) {
    auto const points = nrg::mesh_points(mesh);
    if (points.empty()) return {};
    double mesh_min = std::abs(points.front());
    for (auto const x : points) mesh_min = std::min(mesh_min, std::abs(x));
    double const sigma = gamma * T;
    if (not(sigma / 2 < mesh_min and mesh_min < 100 * sigma)) return {};
    std::ostringstream w;
    w << "the smallest mesh frequency " << mesh_min << " lies between gamma T / 2 = " << sigma / 2 << " and 100 gamma T = " << 100 * sigma
      << ", where the broadening overweights the points nearest to omega = 0 (a spurious peak there); choose mesh_min below gamma T / 2"
      << " (mesh_min << T) or above 100 gamma T";
    return w.str();
  }

} // namespace nrgljubljana_interface
