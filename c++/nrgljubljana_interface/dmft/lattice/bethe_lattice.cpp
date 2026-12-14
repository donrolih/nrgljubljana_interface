#include "./bethe_lattice.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace nrgljubljana_interface::dmft {

  bethe_lattice_t::bethe_lattice_t(double half_bandwidth, double Sigma_floor) : D_(half_bandwidth), floor_(Sigma_floor) {
    if (not std::isfinite(D_) or D_ <= 0)
      throw std::invalid_argument("bethe_lattice_t: the half-bandwidth must be positive and finite, got " + detail::number(D_));
    detail::check_Sigma_floor(floor_, "bethe_lattice_t");
  }

  detail::scalar_moment_t bethe_lattice_t::scalar() const {
    return [D = D_](std::string const &, long, std::vector<std::complex<double>> const &z, unsigned moment) {
      std::vector<std::complex<double>> g(z.size());
      for (std::size_t k = 0; k < z.size(); ++k) {
        std::complex<double> const g0 = 2.0 / (z[k] + std::sqrt(z[k] - D) * std::sqrt(z[k] + D));
        g[k]                          = moment == 0 ? g0 : D * D / 4 * g0 * g0;
      }
      return g;
    };
  }

  std::pair<g_w_t, g_w_t> bethe_lattice_t::moments(g_w_t const &Sigma, double mu, holes_t const &holes) const {
    auto m = detail::lattice_moments(Sigma, mu, holes, 1, scalar(), true, floor_, "bethe_lattice_t");
    return {std::move(m[0]), std::move(m[1])};
  }

  g_w_t bethe_lattice_t::local_gf(g_w_t const &Sigma, double mu, holes_t const &holes) const {
    return std::move(detail::lattice_moments(Sigma, mu, holes, 0, scalar(), true, floor_, "bethe_lattice_t")[0]);
  }

  std::string bethe_lattice_t::description() const {
    std::ostringstream os;
    os.precision(17);
    os << "bethe half_bandwidth=" << D_ << " Sigma_floor=" << floor_;
    return os.str();
  }

  block_matrices_t bethe_lattice_t::onsite_energy(triqs::gfs::gf_struct_t const &structure, holes_t const &holes) const {
    std::vector<std::string> names;
    std::vector<long> sizes;
    for (auto const &[name, n] : structure) {
      names.push_back(name);
      sizes.push_back(n);
    }
    detail::hole_signs(names, sizes, holes, "bethe_lattice_t");
    block_matrices_t result;
    for (auto const &[name, n] : structure) {
      nda::matrix<std::complex<double>> m(n, n);
      m = 0;
      result.push_back(std::move(m));
    }
    return result;
  }

} // namespace nrgljubljana_interface::dmft
