#include "./lattice.hpp"

#include <nda/linalg.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace nrgljubljana_interface::dmft {

  namespace {

    using dcomplex = std::complex<double>;
    using cmatrix  = nda::matrix<dcomplex>;

    // Largest condition number of the eigenvector matrix of Σ accepted by the matrix transform
    constexpr double max_condition = 1e8;

    cmatrix at(nda::array<dcomplex, 3> const &d, long k) {
      cmatrix m(d.extent(1), d.extent(2));
      for (long i = 0; i < d.extent(1); ++i)
        for (long j = 0; j < d.extent(2); ++j) m(i, j) = d(k, i, j);
      return m;
    }

    double frobenius(cmatrix const &m) {
      double s = 0;
      for (long i = 0; i < m.extent(0); ++i)
        for (long j = 0; j < m.extent(1); ++j) s += std::norm(m(i, j));
      return std::sqrt(s);
    }

  } // namespace

  g_w_t lattice_t::local_gf(g_w_t const &Sigma, double mu, holes_t const &holes) const { return moments(Sigma, mu, holes).first; }

  std::pair<g_w_t, g_w_t> lattice_t::self_consistency(g_w_t const &Sigma, double mu, holes_t const &holes) const {
    auto [G0, G1] = moments(Sigma, mu, holes);
    g_w_t Delta   = G1;
    for (long b = 0; b < long(G0.size()); ++b) {
      auto const &g0  = G0[b].data();
      auto const &g1  = G1[b].data();
      auto &del       = Delta[b].data();
      auto const &pts = G0[b].mesh().points();
      for (long k = 0; k < g0.extent(0); ++k) {
        cmatrix const m = at(g0, k);
        if (nda::linalg::det(m) == dcomplex{0})
          throw std::invalid_argument("self_consistency: G_loc is singular in block " + G0.block_names()[b] + " at ω = " + detail::number(pts[k]));
        cmatrix const d = at(g1, k) * nda::linalg::inv(m);
        for (long i = 0; i < d.extent(0); ++i)
          for (long j = 0; j < d.extent(1); ++j) del(k, i, j) = d(i, j);
      }
    }
    return {std::move(G0), std::move(Delta)};
  }

  namespace detail {

    void check_Sigma_floor(double floor, std::string const &function) {
      double const smallest = std::sqrt(std::numeric_limits<double>::min());
      if (not std::isfinite(floor) or floor < smallest)
        throw std::invalid_argument(function + ": the floor of Im Σ must be finite and at least " + number(smallest) + ", got " + number(floor));
    }

    std::vector<g_w_t> lattice_moments(g_w_t const &Sigma, double mu, holes_t const &holes, unsigned max_moment, scalar_moment_t const &scalar,
                                       bool shared_orbitals, double floor, std::string const &function) {
      if (not std::isfinite(mu)) throw std::invalid_argument(function + ": μ must be finite, got " + number(mu));
      check_finite(Sigma, function, "Sigma");
      auto const tau = hole_signs(Sigma, holes, function);
      std::vector<g_w_t> result(max_moment + 1, Sigma);
      for (auto &G : result)
        for (long b = 0; b < long(G.size()); ++b) G[b].data() = 0;

      // z with |Im z| at least the floor, on the side s of the real axis
      auto floored = [floor](dcomplex z, double s) { return dcomplex{z.real(), s * std::max(s * z.imag(), floor)}; };

      for (long b = 0; b < long(Sigma.size()); ++b) {
        auto const &name = Sigma.block_names()[b];
        auto const &d    = Sigma[b].data();
        auto const &mesh = Sigma[b].mesh().points();
        auto const &t    = tau[b];
        long const nw = d.extent(0), n = d.extent(1);

        // G0 = H_0 τ₃, G1 = τ₃ H_1 τ₃
        auto store = [&](unsigned moment, long k, long i, long j, dcomplex h) {
          result[moment][b].data()(k, i, j) = moment == 0 ? h * double(t[j]) : double(t[i]) * h * double(t[j]);
        };

        double off_diagonal = 0;
        for (long k = 0; k < nw; ++k)
          for (long i = 0; i < n; ++i)
            for (long j = 0; j < n; ++j)
              if (i != j) off_diagonal = std::max(off_diagonal, std::abs(d(k, i, j)));

        if (off_diagonal == 0) {
          std::vector<dcomplex> z(nw);
          for (long i = 0; i < n; ++i) {
            for (long k = 0; k < nw; ++k) z[k] = floored(double(t[i]) * (mesh[k] - d(k, i, i)) + mu, t[i]);
            for (unsigned m = 0; m <= max_moment; ++m) {
              auto const h = scalar(name, i, z, m);
              for (long k = 0; k < nw; ++k) store(m, k, i, i, h[k]);
            }
          }
          continue;
        }

        if (not shared_orbitals)
          throw std::invalid_argument(function + ": Σ has off-diagonal elements in block " + name + " (largest " + number(off_diagonal)
                                      + "), which needs one DOS shared by the orbitals of the block");

        // Z = τ₃(ω + μτ₃ − Σ) = U diag(z_m) U⁻¹ at each point
        std::vector<std::vector<dcomplex>> branches(n, std::vector<dcomplex>(nw));
        std::vector<cmatrix> U(nw), U_inv(nw);
        for (long k = 0; k < nw; ++k) {
          cmatrix Z(n, n);
          for (long i = 0; i < n; ++i)
            for (long j = 0; j < n; ++j) Z(i, j) = (i == j ? double(t[i]) * mesh[k] + mu : 0.0) - double(t[i]) * d(k, i, j);
          auto [lambda, V] = nda::linalg::eig(Z);
          U[k]             = V;
          if (nda::linalg::det(U[k]) == dcomplex{0})
            throw std::invalid_argument(function + ": Σ is not diagonalizable in block " + name + " at ω = " + number(mesh[k]));
          U_inv[k]               = nda::linalg::inv(U[k]);
          double const condition = frobenius(U[k]) * frobenius(U_inv[k]);
          if (not(condition <= max_condition))
            throw std::invalid_argument(function + ": the eigenvectors of Σ are ill-conditioned in block " + name + " at ω = " + number(mesh[k])
                                        + " (condition number " + number(condition) + ")");
          for (long m = 0; m < n; ++m) {
            double side = 0;
            for (long i = 0; i < n; ++i) side += double(t[i]) * std::norm(V(i, m));
            if (side == 0)
              throw std::invalid_argument(function + ": an eigenvector of τ₃(ω + μτ₃ − Σ) in block " + name + " at ω = " + number(mesh[k])
                                          + " has v† τ₃ v = 0, so neither side of the real axis");
            branches[m][k] = floored(lambda(m), side > 0 ? 1.0 : -1.0);
          }
        }
        for (unsigned moment = 0; moment <= max_moment; ++moment) {
          std::vector<std::vector<dcomplex>> h(n);
          for (long m = 0; m < n; ++m) h[m] = scalar(name, m, branches[m], moment);
          for (long k = 0; k < nw; ++k) {
            cmatrix diag(n, n);
            diag = 0;
            for (long m = 0; m < n; ++m) diag(m, m) = h[m][k];
            cmatrix const H = U[k] * diag * U_inv[k];
            for (long i = 0; i < n; ++i)
              for (long j = 0; j < n; ++j) store(moment, k, i, j, H(i, j));
          }
        }
      }
      return result;
    }

  } // namespace detail

} // namespace nrgljubljana_interface::dmft
