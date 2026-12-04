// Constant-opacity transfer function of the moment RT (docs/rt_moments.md
// section 7): the steady-state photon density N of the M1 and OTVET
// transport for sources L in a medium of uniform mean free path lambda, to
// compare T(k) = (P_N / P_L)^(1/2) with the exact arctan(k lambda)/(k lambda)
// (Gnedin 2025, arXiv:2504.10571, eq. 2) and with the linear theory of the
// closures.
//
// The transport is the solver's own: mk::flux_cell and mk::glf_cell of
// kernels/moment_cell.hpp in the loop of transport_group (rt_moments.cpp),
// and the OTVET tensor is otvet_fft_convolve with the normalisation of
// compute_otvet_tensor. Only the physics is replaced: every RT substep
// (moment_nsub subcycles, one cell of light travel) ends with N, F *=
// exp(-1/lambda) instead of photo_cell's fgam, and the sources inject after
// the transport (moment_inject = 1), before it (0), or after it spread over
// their first cell of travel (2, mk::inject_first_cell).
//
//   moment_transfer N lambda nsrc m1|otvet|iso nsteps out_prefix [seed] [inject] [nsub] [order] [sigma]
//                   [ball] [ballflux]
// ball = R > 0 (with sigma = 0 and inject != 0): each source's photons enter as those of a point source
// spread evenly in radius over the sphere of R cells around it (inject = 2 is R = 1), with the outward
// flux of free streaming (ballflux = 1, the default) or with no flux (0). out.L stays the point source.
//
// order = 2: moment_order = 2 (moment_transport2 of rt_moments.cpp; nsub >= 6).
// sigma > 0 (cells; docs/rt_moments.md section 10.7): each of the nsrc
// sources is a Gaussian of that rms width (periodic, cut at 5 sigma, total
// 1) instead of one cell: a source the grid resolves.
//
// lambda in cells; nsrc = 0: every cell a source, L = 1 + 0.3 g (g a unit
// Gaussian, L >= 0.05), the linear regime; nsrc > 0: that many random cells
// with L = 1. Writes out_prefix.L and out_prefix.N (float32, N^3, x
// fastest): N as radiative_physics would see it. iso = P = N I/3 (the
// linearised M1).
//
// Build (after the library): g++ -O2 -fopenmp -ffp-contract=off -Iinclude
//   tools/analysis/moment_transfer.cpp build/libradray.a -lfftw3f -o moment_transfer
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "radray/kernels/moment_cell.hpp"
#include "radray/rt_moments.hpp"

using namespace radray;

int main(int argc, char** argv) {
  if (argc < 7) {
    std::fprintf(stderr,
                 "usage: %s N lambda nsrc m1|otvet|iso nsteps out [seed] [inject] [nsub] [order] [sigma] [ball] "
                 "[ballflux]\n",
                 argv[0]);
    return 1;
  }
  const int N = std::atoi(argv[1]);
  const double lambda = std::atof(argv[2]);
  const long nsrc = std::atol(argv[3]);
  const std::string method = argv[4];
  const int nsteps = std::atoi(argv[5]);
  const std::string out = argv[6];
  const unsigned seed = argc > 7 ? std::atoi(argv[7]) : 1;
  const int inject_after = argc > 8 ? std::atoi(argv[8]) : 1;
  const int nsub = argc > 9 ? std::atoi(argv[9]) : 4;
  const int order = argc > 10 ? std::atoi(argv[10]) : 1;
  const double sigma = argc > 11 ? std::atof(argv[11]) : 0.0;
  const double ball = argc > 12 ? std::atof(argv[12]) : 0.0;
  const int ballflux = argc > 13 ? std::atoi(argv[13]) : 1;
  if (ball > 0 && (sigma > 0 || !inject_after || ball > (N - 1) / 2)) {
    std::fprintf(stderr, "ball needs sigma = 0, inject != 0 and R < N/2\n");
    return 2;
  }
  if (order == 2 && nsub < 6) {
    std::fprintf(stderr, "order 2 needs nsub >= 6\n");
    return 2;
  }
  std::vector<float> work2;
  const std::int64_t nc = static_cast<std::int64_t>(N) * N * N;
  const mk::Closure cl =
      method == "m1" ? mk::Closure::M1 : method == "otvet" ? mk::Closure::Otvet : mk::Closure::Iso;

  // sources
  std::vector<float> L(nc, 0.0f);
  std::mt19937_64 rng(seed);
  if (nsrc == 0) {
    std::normal_distribution<double> g(0.0, 1.0);
    for (std::int64_t c = 0; c < nc; ++c) L[c] = static_cast<float>(std::max(0.05, 1.0 + 0.3 * g(rng)));
  } else {
    std::uniform_int_distribution<std::int64_t> u(0, nc - 1);
    for (long s = 0; s < nsrc; ++s) {
      const std::int64_t c0 = u(rng);
      if (!(sigma > 0)) {
        L[c0] += 1.0f;
        continue;
      }
      // a Gaussian of rms width sigma around the centre of cell c0, total 1
      const int i0 = static_cast<int>(c0 % N), j0 = static_cast<int>((c0 / N) % N),
                k0 = static_cast<int>(c0 / (static_cast<std::int64_t>(N) * N));
      const int R = std::min(static_cast<int>(std::ceil(5 * sigma)), (N - 1) / 2);
      std::vector<double> w(2 * R + 1);
      double sum = 0;
      for (int a = -R; a <= R; ++a) sum += w[a + R] = std::exp(-0.5 * a * a / (sigma * sigma));
      for (double& v : w) v /= sum;
      for (int c = -R; c <= R; ++c)
        for (int b = -R; b <= R; ++b)
          for (int a = -R; a <= R; ++a) {
            const std::int64_t i = ((i0 + a) % N + N) % N, j = ((j0 + b) % N + N) % N, k = ((k0 + c) % N + N) % N;
            L[i + N * (j + N * k)] += static_cast<float>(w[a + R] * w[b + R] * w[c + R]);
          }
    }
  }

  // OTVET tensor: h = P / tr P, P = L convolved with the kernel
  std::vector<float> h;
  if (cl == mk::Closure::Otvet) {
    std::vector<double> rho(L.begin(), L.end());
    std::array<std::vector<double>, 6> P;
    otvet_fft_convolve(N, rho, P);
    h.assign(6 * nc, 0.0f);
    for (std::int64_t c = 0; c < nc; ++c) {
      const double tr = (P[0][c] + P[1][c]) + P[2][c];
      for (int m = 0; m < 6; ++m)
        h[6 * c + m] = tr > 0 ? static_cast<float>(P[m][c] / tr) : (m < 3 ? 1.0f / 3 : 0.0f);
    }
  }

  std::vector<float> n(nc, 0.0f), fx(nc, 0.0f), fy(nc, 0.0f), fz(nc, 0.0f), e(nc, 0.0f);
  std::vector<float> nn(nc), nfx(nc), nfy(nc), nfz(nc), ne(nc), P(9 * nc);
  const double C = 1.0 / nsub;
  const float surv = static_cast<float>(std::exp(-1.0 / lambda));
  const std::int64_t sj = N, sk = static_cast<std::int64_t>(N) * N;

  // inject = 2: the sources are the same every substep, so mk::inject_first_cell is applied once to an
  // empty grid and the result (d*) is added each substep. The solver adds source by source; the two
  // differ only in the rounding of the float sums (checked at 64^3: T the same to 1e-6).
  std::vector<float> dn, dfx, dfy, dfz, de;
  if (ball > 0) {
    // the cell averages of the sphere: a midpoint rule over 6 x 256^2 directions (the faces of a cube,
    // so the weights have the grid's symmetry) and 32 points per cell of radius
    const int nd = 256, nr = static_cast<int>(std::ceil(32 * ball)), R = static_cast<int>(std::ceil(ball)), S = 2 * R + 1;
    std::vector<double> w(static_cast<std::size_t>(S) * S * S, 0.0), m(3 * w.size(), 0.0);
    double tot = 0;
    for (int face = 0; face < 6; ++face)
      for (int a = 0; a < nd; ++a)
        for (int b = 0; b < nd; ++b) {
          const double u = (2 * a + 1.0) / nd - 1.0, v = (2 * b + 1.0) / nd - 1.0, r2 = 1.0 + u * u + v * v;
          const double rr = std::sqrt(r2), sg = face % 2 ? -1.0 : 1.0, dw = 1.0 / (r2 * rr);
          double d[3];
          d[face / 2] = sg / rr;
          d[(face / 2 + 1) % 3] = u / rr;
          d[(face / 2 + 2) % 3] = v / rr;
          for (int q = 0; q < nr; ++q) {
            const double r = (q + 0.5) / nr * ball;
            const int i = static_cast<int>(std::floor(r * d[0] + 0.5)) + R, j = static_cast<int>(std::floor(r * d[1] + 0.5)) + R,
                      k = static_cast<int>(std::floor(r * d[2] + 0.5)) + R;
            const std::size_t o = i + static_cast<std::size_t>(S) * (j + static_cast<std::size_t>(S) * k);
            w[o] += dw;
            for (int x = 0; x < 3; ++x) m[3 * o + x] += dw * d[x];
            tot += dw;
          }
        }
    std::fprintf(stderr, "ball R = %g, flux %d: source cell %.4f of the photons\n", ball, ballflux,
                 w[R + static_cast<std::size_t>(S) * (R + static_cast<std::size_t>(S) * R)] / tot);
    dn.assign(nc, 0.0f);
    dfx = dfy = dfz = de = dn;
    for (std::int64_t c = 0; c < nc; ++c) {
      if (!(L[c] > 0)) continue;
      const int i0 = static_cast<int>(c % N), j0 = static_cast<int>((c / N) % N), k0 = static_cast<int>(c / sk);
      for (int k = 0; k < S; ++k)
        for (int j = 0; j < S; ++j)
          for (int i = 0; i < S; ++i) {
            const std::size_t o = i + static_cast<std::size_t>(S) * (j + static_cast<std::size_t>(S) * k);
            if (!(w[o] > 0)) continue;
            const std::int64_t t = (i0 + i - R + N) % N + sj * ((j0 + j - R + N) % N) + sk * ((k0 + k - R + N) % N);
            const double q = L[c] / tot;
            dn[t] += static_cast<float>(q * w[o]);
            de[t] += static_cast<float>(q * w[o]);
            if (ballflux) {
              dfx[t] += static_cast<float>(q * m[3 * o]);
              dfy[t] += static_cast<float>(q * m[3 * o + 1]);
              dfz[t] += static_cast<float>(q * m[3 * o + 2]);
            }
          }
    }
  } else if (inject_after == 2) {
    dn.assign(nc, 0.0f);
    dfx = dfy = dfz = de = dn;
    const mk::FirstCell W = mk::first_cell_weights();
    for (std::int64_t c = 0; c < nc; ++c)
      if (L[c] > 0)
        mk::inject_first_cell(W, N, static_cast<int>(c % N), static_cast<int>((c / N) % N), static_cast<int>(c / sk),
                              L[c], 1.0, dn.data(), dfx.data(), dfy.data(), dfz.data(), de.data());
  }
  auto inject = [&]() {
    if (inject_after == 2 || ball > 0) {
#pragma omp parallel for schedule(static)
      for (std::int64_t c = 0; c < nc; ++c) {
        n[c] += dn[c];
        e[c] += de[c];
        fx[c] += dfx[c];
        fy[c] += dfy[c];
        fz[c] += dfz[c];
        mk::realizable_cell(n[c], fx[c], fy[c], fz[c], e[c]);
      }
      return;
    }
#pragma omp parallel for schedule(static)
    for (std::int64_t c = 0; c < nc; ++c) {
      n[c] += L[c];
      e[c] += L[c];
    }
  };

  for (int step = 0; step < nsteps; ++step) {
    if (!inject_after) inject();
    for (int it = 0; it < nsub; ++it) {
      if (order == 2) {
        float* U[5] = {n.data(), fx.data(), fy.data(), fz.data(), e.data()};
        moment_transport2(N, U, static_cast<int>(cl), h.empty() ? nullptr : h.data(), nullptr, 0.0, C, work2);
        continue;
      }
#pragma omp parallel for schedule(static)
      for (std::int64_t c = 0; c < nc; ++c)
        mk::flux_cell(cl, n[c], fx[c], fy[c], fz[c], e[c], h.empty() ? nullptr : &h[6 * c], 0.0, &P[9 * c]);
#pragma omp parallel for schedule(static)
      for (int k = 0; k < N; ++k) {
        const std::int64_t kl = (k == 0 ? N - 1 : k - 1) * sk, kr = (k == N - 1 ? 0 : k + 1) * sk;
        for (int j = 0; j < N; ++j) {
          const std::int64_t jl = (j == 0 ? N - 1 : j - 1) * sj, jr = (j == N - 1 ? 0 : j + 1) * sj;
          const std::int64_t row = j * sj + k * sk;
          for (int i = 0; i < N; ++i) {
            const std::int64_t c = row + i;
            const std::int64_t xl = row + (i == 0 ? N - 1 : i - 1), xr = row + (i == N - 1 ? 0 : i + 1);
            const std::int64_t yl = c - j * sj + jl, yr = c - j * sj + jr;
            const std::int64_t zl = c - k * sk + kl, zr = c - k * sk + kr;
            const std::int64_t st[7] = {c, xl, xr, yl, yr, zl, zr};
            const float* v[5] = {n.data(), fx.data(), fy.data(), fz.data(), e.data()};
            float o[5];
            mk::glf_cell([&](int q, int p) { return v[q][st[p]]; },
                         [&](int p, int m) { return P[9 * st[p] + m]; }, C, o);
            nn[c] = o[0];
            nfx[c] = o[1];
            nfy[c] = o[2];
            nfz[c] = o[3];
            ne[c] = o[4];
          }
        }
      }
      n.swap(nn);
      fx.swap(nfx);
      fy.swap(nfy);
      fz.swap(nfz);
      e.swap(ne);
    }
    if (inject_after) inject();
    if (step == nsteps - 1) break;  // n is now what radiative_physics sees
#pragma omp parallel for schedule(static)
    for (std::int64_t c = 0; c < nc; ++c) {
      n[c] *= surv;
      e[c] *= surv;
      fx[c] *= surv;
      fy[c] *= surv;
      fz[c] *= surv;
    }
    if (step % 50 == 0 || step == nsteps - 2) {
      double t = 0;
      for (std::int64_t c = 0; c < nc; ++c) t += n[c];
      std::fprintf(stderr, "step %d photons %.6g\n", step, t);
    }
  }

  auto dump = [&](const std::string& f, const std::vector<float>& v) {
    FILE* fp = std::fopen(f.c_str(), "wb");
    std::fwrite(v.data(), sizeof(float), v.size(), fp);
    std::fclose(fp);
  };
  dump(out + ".L", L);
  dump(out + ".N", n);
  return 0;
}
