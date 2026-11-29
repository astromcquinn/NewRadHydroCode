// Unit tests of the moment RT (rt_moments.hpp, docs/rt_moments.md):
// transport conservation and realizability, the M1 free-streaming beam, the
// OTVET tensor (direct sum vs FFT, single source), thread independence and
// the redshift; the alternative OTVET tensors (otvet_closure.hpp).
#include <cmath>
#include <memory>
#include <random>
#include <vector>

#include "check.hpp"
#include "radray/constants.hpp"
#include "radray/otvet_closure.hpp"
#include "radray/parallel.hpp"
#include "radray/rt.hpp"
#include "radray/kernels/moment_cell.hpp"
#include "radray/rt_moments.hpp"

using namespace radray;

namespace {

std::unique_ptr<Simulation> make_sim(int N, RTMethod m) {
  auto s = std::make_unique<Simulation>();
  init_simulation(*s, N, 4, 10.0);
  s->cfg.rt_method = m;
  s->clk.dtsec_rt = 1e12;
  moment_init(*s);
  return s;
}

double total(const std::vector<float>& v) {
  double t = 0;
  for (float x : v) t += x;
  return t;
}

bool realizable(const MomentState& M) {
  for (std::size_t i = 0; i < M.n.size(); ++i) {
    if (!(M.n[i] >= 0) || !(M.e[i] >= 0)) return false;
    const double f = std::sqrt(double(M.fx[i]) * M.fx[i] + double(M.fy[i]) * M.fy[i] +
                               double(M.fz[i]) * M.fz[i]);
    if (f > 1.000001 * M.n[i]) return false;
  }
  return true;
}

// Point "source" put directly into N (no sources in the grid): transport
// only, no physics. N, E conserved; realizable; the photons stay within the
// light cone (|x| <= substeps + numerical diffusion)
void test_vacuum(RTMethod m) {
  const int N = 16;
  auto sp = make_sim(N, m);
  Simulation& s = *sp;
  MomentState& M = *s.moments;
  const std::int64_t c0 = s.rt.cell(8, 8, 8);
  for (int g = 0; g < kNfreq; ++g) {
    M.n[g * M.ncell + c0] = 1.0f;
    M.e[g * M.ncell + c0] = static_cast<float>(cp::freq_init[g]);
  }
  moment_prep(s);
  const double n0 = total(M.n), e0 = total(M.e);
  for (int it = 0; it < 6; ++it) {
    moment_step_1(s);
    CHECK_CLOSE(total(M.n), n0, 2e-6);
    CHECK_CLOSE(total(M.e), e0, 2e-6);
    CHECK(realizable(M));
  }
  // the deposit for radiative_physics is N
  CHECK(s.rt.ngam[c0 * kNfreq] == M.n[c0]);
  // mean radius of the photons: free streaming at <= one cell per substep
  double r1 = 0;
  for (int k = 1; k <= N; ++k)
    for (int j = 1; j <= N; ++j)
      for (int i = 1; i <= N; ++i) {
        const double r = std::sqrt(double((i - 8) * (i - 8) + (j - 8) * (j - 8) + (k - 8) * (k - 8)));
        r1 += r * M.n[s.rt.cell(i, j, k)];
      }
  r1 /= total(std::vector<float>(M.n.begin(), M.n.begin() + M.ncell));
  std::printf("  %s point pulse: mean radius after 6 substeps %.3f cells\n",
              rt_method_name(m), r1);
  // a shell at c t = 6 broadened by the numerical diffusion (sigma ~ 2
  // cells after 24 subcycles of C = 1/4) has <|r|> ~ c t + sigma^2/r
  CHECK(r1 <= 7.0);
  CHECK(r1 > 5.0);
}

// M1: a plane-parallel beam (F = N along +x) moves one cell per substep
// without spreading sideways (the free-streaming limit is exact in M1)
void test_m1_beam() {
  const int N = 32;
  auto sp = make_sim(N, RTMethod::M1);
  Simulation& s = *sp;
  MomentState& M = *s.moments;
  for (int k = 1; k <= N; ++k)
    for (int j = 1; j <= N; ++j) {
      const std::int64_t c = s.rt.cell(3, j, k);
      M.n[c] = 1.0f;
      M.fx[c] = 1.0f;
      M.e[c] = static_cast<float>(cp::freq_init[0]);
    }
  moment_prep(s);
  const int nsub = 5;
  for (int it = 0; it < nsub; ++it) moment_step_1(s);
  double sn = 0, sx = 0;
  bool flat = true;
  for (int i = 1; i <= N; ++i) {
    const float v = M.n[s.rt.cell(i, 1, 1)];
    for (int k = 1; k <= N; ++k)
      for (int j = 1; j <= N; ++j) {
        const std::int64_t c = s.rt.cell(i, j, k);
        flat = flat && M.n[c] == v && M.fy[c] == 0 && M.fz[c] == 0;
        sn += M.n[c];
        sx += M.n[c] * i;
      }
  }
  CHECK(flat);
  CHECK_CLOSE(sn, N * N, 1e-6);
  CHECK_CLOSE(sx / sn, 3.0 + nsub, 1e-5);
  // nothing upstream: pure upwind for a free-streaming beam
  CHECK(M.n[s.rt.cell(2, 1, 1)] == 0);
}

void test_otvet_tensor() {
  const int N = 16;
  auto sp = make_sim(N, RTMethod::OTVET);
  Simulation& s = *sp;
  RTGrid& G = s.rt;
  // one source: h = d d^T / |d|^2 (rank 1), isotropic in the source cell
  G.sfr[G.cell(5, 6, 7)] = 1;
  G.Luv[G.cell(5, 6, 7)] = 3;
  std::vector<float> h;
  CHECK(compute_otvet_tensor(G, s.units, 1, h) == 1);
  const float* a = &h[6 * G.cell(9, 6, 7)];
  CHECK_CLOSE(a[0], 1.0, 1e-7);
  CHECK(a[1] == 0 && a[2] == 0 && a[3] == 0);
  const float* b = &h[6 * G.cell(6, 7, 8)];  // d = (1,1,1)
  for (int m = 0; m < 6; ++m) CHECK_CLOSE(b[m], 1.0 / 3, 1e-6);
  const float* c = &h[6 * G.cell(5, 6, 7)];
  CHECK_CLOSE(c[0], 1.0 / 3, 1e-7);
  CHECK(c[3] == 0);
  // the periodic image at exactly N/2: no off-diagonal term
  const float* d = &h[6 * G.cell(5 + N / 2, 7, 7)];
  CHECK(d[3] == 0);
  // random sources: trace 1; direct sum and FFT agree
  std::mt19937 rng(3);
  std::uniform_int_distribution<int> U(1, N);
  std::uniform_real_distribution<double> L(0.1, 10);
  for (int n = 0; n < 20; ++n) {
    const std::int64_t q = G.cell(U(rng), U(rng), U(rng));
    G.sfr[q] = 1;
    G.Luv[q] = static_cast<float>(L(rng));
  }
  std::vector<float> h1, h2;
  compute_otvet_tensor(G, s.units, 1, h1);
  double emax = 0;
  for (std::int64_t q = 0; q < G.ncell; ++q)
    CHECK_CLOSE(double(h1[6 * q]) + h1[6 * q + 1] + h1[6 * q + 2], 1.0, 1e-6);
  if (otvet_fft_available()) {
    CHECK(compute_otvet_tensor(G, s.units, 2, h2) == 2);
    for (std::size_t i = 0; i < h1.size(); ++i) emax = std::fmax(emax, std::fabs(h1[i] - h2[i]));
    std::printf("  OTVET tensor: max |direct - FFT| = %.2e\n", emax);
    CHECK(emax < 1e-4);
  }
}

// The transport is a Jacobi stencil: identical for any thread count
void test_threads(RTMethod m) {
  std::vector<float> ref;
  for (int nt : {1, 3}) {
    par::set_threads(nt);
    auto sp = make_sim(32, m);  // >= 32^3: the parallel loops are on
    Simulation& s = *sp;
    MomentState& M = *s.moments;
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> U(0, 1);
    for (std::size_t i = 0; i < M.n.size(); ++i) {
      M.n[i] = U(rng) < 0.05f ? U(rng) : 0.0f;
      M.fx[i] = 0.5f * M.n[i] * (U(rng) - 0.5f);
      M.e[i] = 20 * M.n[i];
    }
    s.rt.sfr[s.rt.cell(3, 4, 5)] = 1;
    s.rt.Luv[s.rt.cell(3, 4, 5)] = 1;
    moment_prep(s);
    for (int it = 0; it < 3; ++it) moment_step_1(s);
    std::vector<float> all = M.n;
    all.insert(all.end(), M.fx.begin(), M.fx.end());
    all.insert(all.end(), M.fz.begin(), M.fz.end());
    all.insert(all.end(), M.e.begin(), M.e.end());
    if (ref.empty())
      ref = all;
    else
      CHECK(all == ref);
  }
  par::set_threads(1);
}

// Redshift: the photons move down in frequency (those of the lowest group
// out of the band, counted as lost), F follows the photons, realizability
// is kept
void test_redshift() {
  auto sp = make_sim(8, RTMethod::M1);
  Simulation& s = *sp;
  MomentState& M = *s.moments;
  for (int g = 0; g < kNfreq; ++g) {
    M.n[g * M.ncell] = 1.0f;
    M.fx[g * M.ncell] = 0.5f;
    M.e[g * M.ncell] = static_cast<float>(cp::freq_init[g]);
  }
  s.clk.scalefactor = 0.1;
  s.clk.da_sim = 0.01;
  const double n0 = total(M.n);
  moment_redshift(s);
  const double n1 = total(M.n);
  CHECK(n1 < n0 && n1 > n0 - 1);
  CHECK_CLOSE(M.lost * s.cfg.nrtcr, n0 - n1, 1e-6);
  double fx = 0;
  for (float v : M.fx) fx += v;
  CHECK_CLOSE(fx, 0.5 * n1, 1e-6);
  CHECK(realizable(M));
  // group 1 keeps its frequency range
  const double nu1 = M.e[0] / M.n[0];
  CHECK(nu1 >= pc::HI_eV && nu1 <= std::sqrt(pc::HI_eV * pc::HeI_eV));
}

// otvet_closure.hpp: the pieces, the split's direct light, the screened
// kernel's budget, the cone's shadows, thread independence
OtvetClosureIn closure_input(int N) {
  OtvetClosureIn in;
  in.N = N;
  const SigmaTable sig = photoion_sigma(cp::freq_init);
  for (int g = 0; g < kNfreq; ++g) {
    in.q[g] = cp::pop2_init[g] / cp::pop2_init[0];
    in.sigma18[g] = sig[0][g] * 1e18;
  }
  return in;
}

void test_otvet_closures() {
  // HEALPix ring centres: 12 nside^2 unit vectors with sum n n^T -> npix/3 I
  // (pixel centres: <z^2> = 0.296 at nside 1)
  for (int ns : {1, 2, 4}) {
    const auto d = otvet_healpix_dirs(ns);
    CHECK(static_cast<int>(d.size()) == 12 * ns * ns);
    double S[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (const auto& n : d) {
      CHECK_CLOSE(n[0] * n[0] + n[1] * n[1] + n[2] * n[2], 1.0, 1e-12);
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) S[a][b] += n[a] * n[b];
    }
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        CHECK(std::fabs(S[a][b] / d.size() - (a == b ? 1.0 / 3 : 0.0)) < 0.04 / (ns * ns));
  }
  // smallest eigenvalue
  {
    const double a[6] = {0.5, 0.3, 0.2, 0, 0, 0};
    CHECK_CLOSE(otvet_min_eigenvalue(a), 0.2, 1e-12);
    const double b[6] = {0.5, 0.5, 0, 0.5, 0, 0};  // eigenvalues 1, 0, 0
    CHECK(std::fabs(otvet_min_eigenvalue(b)) < 1e-7);  // acos at a double root
    const double c[6] = {0.4, 0.4, 0.2, 0.6, 0, 0};  // 1.0, -0.2, 0.2
    CHECK_CLOSE(otvet_min_eigenvalue(c), -0.2, 1e-12);
  }
  // thin + split: the original h, and N_dir = sum L/(4 pi r^2)
  {
    const int N = 16;
    auto sp = make_sim(N, RTMethod::OTVET);
    Simulation& s = *sp;
    RTGrid& G = s.rt;
    G.sfr[G.cell(5, 6, 7)] = 1;
    G.Luv[G.cell(5, 6, 7)] = 3;
    G.sfr[G.cell(12, 2, 9)] = 1;
    G.Luv[G.cell(12, 2, 9)] = 1.5f;
    std::vector<float> h0;
    compute_otvet_tensor(G, s.units, 1, h0);
    OtvetClosureIn in = closure_input(N);
    in.src = {{4, 5, 6, 3.0}, {11, 1, 8, 1.5}};
    OtvetClosureParams p;
    p.split = 1;
    OtvetClosureOut out;
    otvet_closure_tensor(p, 1, in, out);
    CHECK(out.h == h0);
    const std::int64_t c = G.cell(9, 6, 7);  // 4 cells from the first source
    const double d2 = 3 * 3 + 4 * 4 + 2 * 2;  // from the second
    CHECK_CLOSE(out.ndir[c], (3.0 / 16 + 1.5 / d2) / (4 * M_PI), 1e-6);
  }
  if (!otvet_fft_available()) return;
  // screen: sum of the screened light = 4 pi lambda L (+ the source cell)
  {
    const int N = 32;
    OtvetClosureIn in = closure_input(N);
    in.src = {{3, 7, 11, 2.0}};
    OtvetClosureParams p;
    p.closure = 1;
    p.split = 1;
    p.screen_lambda = 3;
    OtvetClosureOut out;
    otvet_closure_tensor(p, 0, in, out);
    double t = 0;
    for (float v : out.ndir) t += v;
    // the lattice sum over the 27 images, the source cell and the continuum
    double lat = 4;
    for (int k = 0; k < N; ++k)
      for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i)
          for (int sc = -1; sc <= 1; ++sc)
            for (int sb = -1; sb <= 1; ++sb)
              for (int sa = -1; sa <= 1; ++sa) {
                auto m = [N](int d) { return 2 * d > N ? d - N : d; };
                const double x = m(i) + sa * N, y = m(j) + sb * N, z = m(k) + sc * N;
                const double r2 = x * x + y * y + z * z;
                if (r2 > 0) lat += std::exp(-std::sqrt(r2) / 3) / r2;
              }
    lat += 4 * M_PI * 3 * std::exp(-3.0 * N * std::cbrt(3 / (4 * M_PI)) / 3);
    const double expect = lat * 2.0 / (4 * M_PI);
    std::printf("  screen lambda 3: sum N_dir / lattice sum = %.6f (continuum 4 pi lambda: %.3f)\n",
                t / expect, (4 * M_PI * 3 + 4) / lat);
    CHECK(std::fabs(t / expect - 1) < 1e-4);
    // budget: lambda = sum N / (q_w sum L)
    std::vector<double> nw(static_cast<std::size_t>(N) * N * N, 1e-3);
    in.nw = nw.data();
    double qw = 0;
    for (int g = 0; g < kNfreq; ++g) qw += in.q[g] * in.sigma18[g];
    p.screen_lambda = 0;
    otvet_closure_tensor(p, 0, in, out);
    CHECK_CLOSE(out.lambda, 1e-3 * nw.size() / (qw * 2.0), 1e-9);
  }
  // cone: two sources 11 cells from a receiver along -x and -y; an HI
  // block in front of the first one shadows it
  {
    const int N = 32;
    OtvetClosureIn in = closure_input(N);
    in.src = {{4, 15, 15, 1.0}, {15, 4, 15, 1.0}};
    std::vector<float> col(static_cast<std::size_t>(N) * N * N, 0.0f);
    in.col = col.data();
    OtvetClosureParams p;
    p.closure = 2;
    p.cone_nside = 2;
    p.cone_coarse = 2;
    p.cone_rc = 4;
    p.cone_budget = 0;
    p.cone_blend = 0;
    OtvetClosureOut open, shadow;
    otvet_closure_tensor(p, 0, in, open);
    for (int k = 12; k <= 18; ++k)
      for (int j = 12; j <= 18; ++j)
        for (int i = 7; i <= 12; ++i) col[i + N * (j + static_cast<std::int64_t>(N) * k)] = 1e3f;
    otvet_closure_tensor(p, 0, in, shadow);
    const std::int64_t c = 15 + N * (15 + static_cast<std::int64_t>(N) * 15);
    const float* a = &open.h[6 * c];
    const float* b = &shadow.h[6 * c];
    std::printf("  cone: h_xx, h_yy open %.3f %.3f, shadowed %.3f %.3f\n", a[0], a[1], b[0], b[1]);
    CHECK(std::fabs(a[0] - a[1]) < 0.05);
    CHECK(b[1] > b[0] + 0.1);
    for (std::int64_t q = 0; q < static_cast<std::int64_t>(col.size()); ++q) {
      const float* h = &shadow.h[6 * q];
      for (int m = 0; m < 6; ++m) CHECK(std::isfinite(h[m]));
      CHECK_CLOSE(double(h[0]) + h[1] + h[2], 1.0, 1e-5);
      const double hd[6] = {h[0], h[1], h[2], h[3], h[4], h[5]};
      CHECK(otvet_min_eigenvalue(hd) > -1e-5);
    }
    // the budget brings the direct light to the photons held
    std::vector<double> nw(col.size(), 0.03);
    in.nw = nw.data();
    p.cone_budget = 1;
    p.cone_blend = 2;
    otvet_closure_tensor(p, 0, in, shadow);
    std::printf("  cone budget: lambda_x = %.2f, N_dir/N = %.4f\n", shadow.lam_x, shadow.ratio);
    CHECK(shadow.lam_x > 1 && std::fabs(shadow.ratio - 1) < 1e-6);
  }
  // screen and cone: identical for any thread count
  for (int closure : {1, 2}) {
    const int N = 32;
    std::vector<float> ref;
    for (int nt : {1, 3}) {
      par::set_threads(nt);
      OtvetClosureIn in = closure_input(N);
      std::mt19937 rng(5);
      std::uniform_int_distribution<int> U(0, N - 1);
      std::uniform_real_distribution<double> L(0.1, 10);
      for (int n = 0; n < 12; ++n) in.src.push_back({U(rng), U(rng), U(rng), L(rng)});
      std::vector<float> col(static_cast<std::size_t>(N) * N * N);
      std::vector<double> nw(col.size());
      std::uniform_real_distribution<double> V(0, 1);
      for (std::size_t q = 0; q < col.size(); ++q) {
        col[q] = V(rng) < 0.1 ? 3.0f : 0.0f;
        nw[q] = 1e-3 * V(rng);
      }
      in.col = col.data();
      in.nw = nw.data();
      OtvetClosureParams p;
      p.closure = closure;
      p.cone_nside = 2;
      p.cone_coarse = 2;
      p.cone_rc = 4;
      OtvetClosureOut out;
      otvet_closure_tensor(p, 0, in, out);
      if (ref.empty())
        ref = out.h;
      else
        CHECK(out.h == ref);
    }
    par::set_threads(1);
  }
}

// otvet_split = 1 in the solver: thread independence, realizability
void test_split_threads() {
  std::vector<float> ref;
  for (int nt : {1, 3}) {
    par::set_threads(nt);
    auto sp = make_sim(32, RTMethod::OTVET);
    Simulation& s = *sp;
    s.cfg.otvet_split = 1;
    MomentState& M = *s.moments;
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> U(0, 1);
    for (std::size_t i = 0; i < M.n.size(); ++i) {
      M.n[i] = U(rng) < 0.05f ? U(rng) : 0.0f;
      M.e[i] = 20 * M.n[i];
    }
    s.rt.sfr[s.rt.cell(3, 4, 5)] = 1;
    s.rt.Luv[s.rt.cell(3, 4, 5)] = 1;
    moment_prep(s);
    CHECK(!M.ndir.empty());
    for (int it = 0; it < 3; ++it) moment_step_1(s);
    CHECK(realizable(M));
    std::vector<float> all = M.n;
    all.insert(all.end(), M.fx.begin(), M.fx.end());
    all.insert(all.end(), M.e.begin(), M.e.end());
    if (ref.empty())
      ref = all;
    else
      CHECK(all == ref);
  }
  par::set_threads(1);
}

// otvet_background = ga01 (docs/otvet_background.md) --------------------

bool realizable_bg(const MomentState& M) {
  for (std::size_t i = 0; i < M.bn.size(); ++i) {
    if (!(M.bn[i] >= 0) || !(M.be[i] >= 0)) return false;
    const double f = std::sqrt(double(M.bfx[i]) * M.bfx[i] + double(M.bfy[i]) * M.bfy[i] +
                               double(M.bfz[i]) * M.bfz[i]);
    if (f > 1.000001 * M.bn[i]) return false;
  }
  return true;
}

// random photons and three sources; Lambda fixed (fix >= 0) or the box's
std::unique_ptr<Simulation> make_ga01(int N, double fix) {
  auto sp = make_sim(N, RTMethod::OTVET);
  Simulation& s = *sp;
  s.cfg.otvet_background = 1;
  s.cfg.otvet_background_fix = fix;
  MomentState& M = *s.moments;
  std::mt19937 rng(11);
  std::uniform_real_distribution<float> U(0, 1);
  for (std::size_t i = 0; i < M.n.size(); ++i) {
    M.n[i] = U(rng) < 0.05f ? U(rng) : 0.0f;
    M.fx[i] = 0.5f * M.n[i] * (U(rng) - 0.5f);
    M.e[i] = 20 * M.n[i];
  }
  for (int q : {3, 7, 11}) {
    const std::int64_t c = s.rt.cell(q, q + 1, q + 2);
    s.rt.sfr[c] = 1;
    s.rt.Luv[c] = 1e30f;
  }
  return sp;
}

// Lambda = 0: bitwise the thin OTVET solution, the background empty
void test_ga01_lambda0() {
  auto a = make_ga01(16, 0.0);
  auto b = make_ga01(16, 0.0);
  b->cfg.otvet_background = 0;
  for (auto* s : {a.get(), b.get()}) {
    moment_prep(*s);
    for (int it = 0; it < 4; ++it) moment_step_1(*s);
  }
  const MomentState &A = *a->moments, &B = *b->moments;
  CHECK(A.n == B.n && A.fx == B.fx && A.fy == B.fy && A.fz == B.fz && A.e == B.e);
  CHECK(a->rt.ngam == b->rt.ngam && a->rt.nu == b->rt.nu && a->rt.dx == b->rt.dx);
  CHECK(total(A.bn) == 0 && A.bg_moved == 0);
  CHECK(B.bn.empty());
}

// Lambda > 0: both fields realizable; the photons of both conserved (the
// transfer is internal); the deposit is their sum
void test_ga01_conservation() {
  for (double fix : {0.3, 1.0}) {
    auto sp = make_ga01(16, fix);
    Simulation& s = *sp;
    MomentState& M = *s.moments;
    moment_prep(s);
    const double n0 = moment_photons_total(s);
    for (int it = 0; it < 5; ++it) moment_step_1(s);
    CHECK(realizable(M));
    CHECK(realizable_bg(M));
    const double n1 = moment_photons_total(s);
    CHECK_CLOSE(n1, n0 + M.injected * s.cfg.nrtcr, 1e-5);
    CHECK(M.bg_moved > 0);
    CHECK_CLOSE(total(M.bn), M.bg_moved * s.cfg.nrtcr, 1e-5);
    const std::int64_t c = s.rt.cell(3, 4, 5);
    CHECK(s.rt.ngam[c * kNfreq] == M.n[c] + M.bn[c]);
    std::printf("  ga01 Lambda %.1f: background %.3g of %.3g photons\n", fix, total(M.bn), n1);
  }
}

// A uniform emissivity in a uniform box at Lambda = 1: all of it goes to
// the background, which stays uniform and isotropic; the local field stays
// empty
void test_ga01_uniform() {
  const int N = 8;
  auto sp = make_sim(N, RTMethod::OTVET);
  Simulation& s = *sp;
  s.cfg.otvet_background = 1;
  s.cfg.otvet_background_fix = 1;
  for (std::int64_t c = 0; c < s.rt.ncell; ++c) {
    s.rt.sfr[c] = 1;
    s.rt.Luv[c] = 1e30f;
  }
  MomentState& M = *s.moments;
  moment_prep(s);
  for (int it = 0; it < 4; ++it) moment_step_1(s);
  const double tb = total(M.bn), tl = total(M.n);
  CHECK(tb > 0);
  CHECK(tl <= 1e-6 * tb);
  bool uniform = true, iso = true;
  for (int g = 0; g < kNfreq; ++g) {
    const float v = M.bn[g * M.ncell];
    for (std::int64_t c = 0; c < M.ncell; ++c) {
      const std::int64_t i = g * M.ncell + c;
      uniform = uniform && std::fabs(M.bn[i] - v) <= 1e-6f * v;
      iso = iso && std::fabs(M.bfx[i]) <= 1e-6f * v && std::fabs(M.bfy[i]) <= 1e-6f * v &&
            std::fabs(M.bfz[i]) <= 1e-6f * v;
    }
  }
  CHECK(uniform);
  CHECK(iso);
}

// Lambda from the box: exp(-0.611 N <tau_cell>) per group; 1 in an ionised
// box, ~0 in a neutral one
void test_ga01_box_lambda() {
  auto sp = make_sim(8, RTMethod::OTVET);
  Simulation& s = *sp;
  s.cfg.otvet_background = 1;
  RTGrid& G = s.rt;
  for (std::int64_t c = 0; c < G.ncell; ++c) {
    G.rhog[c] = 1;
    G.fHI[c] = G.fHeI[c] = G.fHeII[c] = 0;
  }
  moment_prep(s);
  for (int g = 0; g < kNfreq; ++g) CHECK(s.moments->bg_lambda[g] == 1.0);
  // one partly neutral cell: Lambda_g = exp(-0.611 N tau_c/N^3)
  G.fHI[G.cell(2, 2, 2)] = 1e-3f;
  moment_prep(s);
  {
    const SigmaTable sig = photoion_sigma(cp::freq_init);
    const double nH = s.units.rhob_avg * cp::XHy / pc::mH_cgs;
    for (int g = 0; g < kNfreq; ++g) {
      const double tau = static_cast<float>(nH * 1e-3f * sig[0][g] * s.units.len_rt);
      CHECK_CLOSE(s.moments->bg_lambda[g], std::exp(-kGa01Path * 8 * tau / 512), 1e-6);
    }
    std::printf("  ga01 box Lambda, one cell x_HI = 1e-3: group 1 %.4f\n", s.moments->bg_lambda[0]);
  }
  for (std::int64_t c = 0; c < G.ncell; ++c) G.fHI[c] = 1;
  moment_prep(s);
  CHECK(s.moments->bg_lambda[0] < 1e-30);
}

// thread independence with the background
void test_ga01_threads() {
  std::vector<float> ref;
  for (int nt : {1, 3}) {
    par::set_threads(nt);
    auto sp = make_ga01(32, 0.5);
    Simulation& s = *sp;
    MomentState& M = *s.moments;
    moment_prep(s);
    for (int it = 0; it < 3; ++it) moment_step_1(s);
    std::vector<float> all = M.n;
    for (const auto* v : {&M.fx, &M.e, &M.bn, &M.bfx, &M.bfz, &M.be, &s.rt.ngam})
      all.insert(all.end(), v->begin(), v->end());
    if (ref.empty())
      ref = all;
    else
      CHECK(all == ref);
  }
  par::set_threads(1);
}

}  // namespace

// moment_order = 2 (docs/rt_moments.md section 9)
//
// The point pulse of test_vacuum: N and E conserved, realizable, and the
// shell sharper than the first-order one
void test_order2_vacuum(RTMethod m) {
  double r2[3] = {0, 0, 0};
  for (int order : {1, 2}) {
    const int N = 16;
    auto sp = make_sim(N, m);
    Simulation& s = *sp;
    s.cfg.moment_order = order;
    s.cfg.moment_nsub = 6;
    MomentState& M = *s.moments;
    const std::int64_t c0 = s.rt.cell(8, 8, 8);
    for (int g = 0; g < kNfreq; ++g) {
      M.n[g * M.ncell + c0] = 1.0f;
      M.e[g * M.ncell + c0] = static_cast<float>(cp::freq_init[g]);
    }
    moment_prep(s);
    const double n0 = total(M.n), e0 = total(M.e);
    for (int it = 0; it < 5; ++it) {
      moment_step_1(s);
      CHECK_CLOSE(total(M.n), n0, 2e-6);
      CHECK_CLOSE(total(M.e), e0, 2e-6);
      CHECK(realizable(M));
    }
    // rms width of the shell about its mean radius
    double w = 0, r1 = 0, rr = 0;
    for (int k = 1; k <= N; ++k)
      for (int j = 1; j <= N; ++j)
        for (int i = 1; i <= N; ++i) {
          const double r = std::sqrt(double((i - 8) * (i - 8) + (j - 8) * (j - 8) + (k - 8) * (k - 8)));
          const double v = M.n[s.rt.cell(i, j, k)];
          w += v;
          r1 += r * v;
          rr += r * r * v;
        }
    r1 /= w;
    r2[order] = std::sqrt(rr / w - r1 * r1);
    std::printf("  %s point pulse, moment_order = %d: mean radius %.3f, rms width %.3f cells\n", rt_method_name(m),
                order, r1, r2[order]);
  }
  CHECK(r2[2] < r2[1]);
}

// A free-streaming M1 beam with a smooth profile is advected at c_hat: the
// L1 error after a quarter of the box falls by more than 3 per doubling of N
// (second order; the limiter clips the extrema), and the beam stays flat
// across
void test_order2_advect() {
  double err[3] = {0, 0, 0};
  int ie = 0;
  for (int N : {16, 32, 64}) {
    const std::int64_t nc = static_cast<std::int64_t>(N) * N * N;
    std::vector<float> n(nc), fx(nc), fy(nc, 0.0f), fz(nc, 0.0f), e(nc), work;
    auto prof = [&](double x) { return 1.0 + 0.5 * std::sin(2 * M_PI * x / N); };
    for (std::int64_t c = 0; c < nc; ++c) {
      n[c] = fx[c] = e[c] = static_cast<float>(prof(double(c % N)));
    }
    float* U[5] = {n.data(), fx.data(), fy.data(), fz.data(), e.data()};
    const int nsub = 6, cells = N / 4;
    for (int it = 0; it < cells * nsub; ++it) moment_transport2(N, U, 0 /* M1 */, nullptr, nullptr, 0.0, 1.0 / nsub, work);
    double e1 = 0;
    bool flat = true;
    for (std::int64_t c = 0; c < nc; ++c) {
      e1 += std::fabs(n[c] - prof(double(c % N) - cells));
      flat = flat && n[c] == n[c % N] && fy[c] == 0 && fz[c] == 0;
    }
    err[ie++] = e1 / nc;
    CHECK(flat);
  }
  std::printf("  moment_order = 2 advection: L1 error %.3e, %.3e, %.3e at N = 16, 32, 64 (ratios %.2f, %.2f)\n", err[0],
              err[1], err[2], err[0] / err[1], err[1] / err[2]);
  CHECK(err[1] / err[2] > 3.0);
  CHECK(err[2] < 2e-3);
}

// thread independence of the second-order transport
// moment_order = 2 with moment_inject = 2: two adjacent sources into an
// empty grid; nothing absorbs in moment_step_1, so the photons in the grid
// are the injected ones; thread-count independent
void test_order2_first_cell(RTMethod m) {
  std::vector<float> ref;
  for (int nt : {1, 3}) {
    par::set_threads(nt);
    auto sp = make_sim(16, m);
    Simulation& s = *sp;
    s.cfg.moment_order = 2;
    s.cfg.moment_nsub = 6;
    s.cfg.moment_inject = 2;
    MomentState& M = *s.moments;
    for (int i : {7, 8}) {
      s.rt.sfr[s.rt.cell(i, 8, 8)] = 1;
      s.rt.Luv[s.rt.cell(i, 8, 8)] = 1;
    }
    moment_prep(s);
    for (int it = 0; it < 3; ++it) moment_step_1(s);
    // (cells at the float denormals excepted: the mean of the two stages is
    // rounded there, e.g. n = 8 denormal steps with |F| 6 % above it)
    for (std::size_t i = 0; i < M.n.size(); ++i) {
      const double f = std::sqrt(double(M.fx[i]) * M.fx[i] + double(M.fy[i]) * M.fy[i] + double(M.fz[i]) * M.fz[i]);
      CHECK(M.n[i] >= 0 && M.e[i] >= 0);
      CHECK(M.n[i] < 1e-30f || f <= 1.000001 * M.n[i]);
    }
    const double tot = total(M.n);
    CHECK(tot > 0);
    CHECK_CLOSE(tot, M.injected * s.cfg.nrtcr, 2e-6);
    // the photons have left the two source cells and their neighbours
    CHECK(M.n[s.rt.cell(11, 8, 8)] > 0 && M.n[s.rt.cell(4, 8, 8)] > 0);
    std::vector<float> all = M.n;
    all.insert(all.end(), M.fx.begin(), M.fx.end());
    all.insert(all.end(), M.fy.begin(), M.fy.end());
    all.insert(all.end(), M.fz.begin(), M.fz.end());
    all.insert(all.end(), M.e.begin(), M.e.end());
    if (ref.empty())
      ref = all;
    else
      CHECK(all == ref);
  }
  par::set_threads(1);
}

void test_order2_threads(RTMethod m) {
  std::vector<float> ref;
  for (int nt : {1, 3}) {
    par::set_threads(nt);
    auto sp = make_sim(32, m);
    Simulation& s = *sp;
    s.cfg.moment_order = 2;
    s.cfg.moment_nsub = 6;
    MomentState& M = *s.moments;
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> U(0, 1);
    for (std::size_t i = 0; i < M.n.size(); ++i) {
      M.n[i] = U(rng) < 0.05f ? U(rng) : 0.0f;
      M.fx[i] = 0.5f * M.n[i] * (U(rng) - 0.5f);
      M.e[i] = 20 * M.n[i];
    }
    s.rt.sfr[s.rt.cell(3, 4, 5)] = 1;
    s.rt.Luv[s.rt.cell(3, 4, 5)] = 1;
    moment_prep(s);
    for (int it = 0; it < 3; ++it) moment_step_1(s);
    CHECK(realizable(M));
    std::vector<float> all = M.n;
    all.insert(all.end(), M.fx.begin(), M.fx.end());
    all.insert(all.end(), M.fz.begin(), M.fz.end());
    all.insert(all.end(), M.e.begin(), M.e.end());
    if (ref.empty())
      ref = all;
    else
      CHECK(all == ref);
  }
  par::set_threads(1);
}

// moment_inject = 2 (docs/rt_moments.md section 10): the weights of a
// source's first cell of travel
void test_first_cell_weights() {
  const radray::mk::FirstCell W = radray::mk::first_cell_weights();
  double sw = 0, cls[4] = {0, 0, 0, 0}, sm[3] = {0, 0, 0};
  for (int o = 0; o < 27; ++o) {
    const int d[3] = {o % 3 - 1, (o / 3) % 3 - 1, o / 9 - 1};
    const int c = (d[0] != 0) + (d[1] != 0) + (d[2] != 0);
    sw += W.w[o];
    cls[c] += W.w[o];
    for (int q = 0; q < 3; ++q) sm[q] += W.m[o][q];
    CHECK(W.w[o] > 0);
    // the cells of a class are equivalent; the flux is outward, along the
    // offset's axes only, and no larger than the share
    const double ref = W.w[c == 0 ? 13 : c == 1 ? 14 : c == 2 ? 17 : 26];
    CHECK(std::fabs(W.w[o] / ref - 1) < 1e-10);
    double m2 = 0;
    for (int q = 0; q < 3; ++q) {
      m2 += W.m[o][q] * W.m[o][q];
      if (d[q] == 0)
        CHECK(std::fabs(W.m[o][q]) < 1e-12);
      else
        CHECK(W.m[o][q] * d[q] > 0);
    }
    CHECK(std::sqrt(m2) <= W.w[o]);
  }
  CHECK(std::fabs(sw - 1) < 1e-12);
  for (int q = 0; q < 3; ++q) CHECK(std::fabs(sm[q]) < 1e-12);
  // the source cell's share is the mean distance from the centre of a unit
  // cube to its faces, the integral of d^3r / (4 pi r^2) over the cube
  CHECK(std::fabs(cls[0] - 0.610687) < 2e-6);
  CHECK(std::fabs(cls[1] - 0.319646) < 2e-6);
  CHECK(std::fabs(cls[2] - 0.068367) < 2e-6);
  CHECK(std::fabs(cls[3] - 0.001300) < 2e-6);
  // converged in the quadrature
  const radray::mk::FirstCell W2 = radray::mk::first_cell_weights(256);
  for (int o = 0; o < 27; ++o) CHECK(std::fabs(W2.w[o] - W.w[o]) < 1e-5);
  // the kernel's per-plane sums (the budget of moment_step_1 and of the
  // AMReX level) add up to its return value; first_cell_keep adds the
  // photons of first_cell_add, without a flux
  {
    std::vector<float> a(5 * 27, 0.0f);
    std::vector<double> plane(3, 0.0);
    const double t = radray::mk::inject_first_cell(W, 3, 1, 1, 1, 2.5, 1.5, &a[0], &a[27], &a[54], &a[81], &a[108],
                                                   plane.data());
    CHECK_CLOSE(plane[0] + plane[1] + plane[2], t, 1e-12);
    CHECK(plane[0] == plane[2] && plane[1] > plane[0]);
    float n1 = 0, f1 = 0, f2 = 0, f3 = 0, e1 = 0, n2 = 0, e2 = 0;
    const double d1 = radray::mk::first_cell_add(W, 14, 2.5, 1.5, n1, f1, f2, f3, e1);
    const double d2 = radray::mk::first_cell_keep(W, 14, 2.5, 1.5, n2, e2);
    CHECK(d1 == d2 && n1 == n2 && e1 == e2 && f1 > 0 && std::fabs(f2) < 1e-12 && std::fabs(f3) < 1e-12);
  }
}

// moment_inject = 2 in the solver: one source, one substep. The photons
// injected are those of moment_inject = 1, 0.6107 of them in the source cell
// and the rest in its neighbours with an outward flux; realizable; the same
// for any thread count
void test_first_cell_inject(RTMethod m) {
  const int N = 12;
  std::vector<float> ref;
  double inj1 = 0;
  for (int mode : {1, 2, 2}) {
    const bool threaded = mode == 2 && !ref.empty();
    par::set_threads(threaded ? 3 : 1);
    auto sp = make_sim(N, m);
    Simulation& s = *sp;
    MomentState& M = *s.moments;
    s.cfg.moment_inject = mode;
    const std::int64_t c0 = s.rt.cell(6, 6, 6);
    s.rt.sfr[c0] = 1;
    s.rt.Luv[c0] = 1;
    moment_prep(s);
    moment_step_1(s);
    CHECK(realizable(M));
    const double tot = total(M.n);
    CHECK(tot > 0);
    CHECK_CLOSE(tot, M.injected * s.cfg.nrtcr, 2e-6);
    if (mode == 1) {
      inj1 = tot;
      CHECK(M.n[c0] > 0 && M.n[s.rt.cell(7, 6, 6)] == 0);
      continue;
    }
    CHECK_CLOSE(tot, inj1, 2e-6);
    const std::int64_t nc = M.ncell;
    for (int g = 0; g < kNfreq; ++g) {
      double tg = 0;
      for (std::int64_t c = 0; c < nc; ++c) tg += M.n[g * nc + c];
      CHECK_CLOSE(M.n[g * nc + c0], 0.610687 * tg, 1e-5);
      CHECK(M.fx[g * nc + c0] == 0 && M.fy[g * nc + c0] == 0 && M.fz[g * nc + c0] == 0);
      // a face neighbour: outward flux along its axis only; nothing beyond the neighbours
      const std::int64_t cf = s.rt.cell(7, 6, 6), cb = s.rt.cell(5, 6, 6);
      CHECK(M.fx[g * nc + cf] > 0 && M.fx[g * nc + cb] < 0 && M.fy[g * nc + cf] == 0);
      CHECK(M.n[g * nc + cf] == M.n[g * nc + cb]);
      CHECK(M.n[g * nc + s.rt.cell(8, 6, 6)] == 0);
      CHECK_CLOSE(M.e[g * nc + cf], M.n[g * nc + cf] * cp::freq_init[g], 1e-5);
    }
    std::vector<float> all = M.n;
    all.insert(all.end(), M.fx.begin(), M.fx.end());
    all.insert(all.end(), M.fy.begin(), M.fy.end());
    all.insert(all.end(), M.fz.begin(), M.fz.end());
    all.insert(all.end(), M.e.begin(), M.e.end());
    if (ref.empty())
      ref = all;
    else
      CHECK(all == ref);
  }
  par::set_threads(1);
}

int main() {
  test_vacuum(RTMethod::M1);
  test_vacuum(RTMethod::OTVET);
  test_m1_beam();
  test_otvet_tensor();
  test_threads(RTMethod::M1);
  test_threads(RTMethod::OTVET);
  test_redshift();
  test_otvet_closures();
  test_split_threads();
  test_ga01_lambda0();
  test_ga01_conservation();
  test_ga01_uniform();
  test_ga01_box_lambda();
  test_ga01_threads();
  test_order2_vacuum(RTMethod::M1);
  test_order2_vacuum(RTMethod::OTVET);
  test_order2_advect();
  test_order2_threads(RTMethod::M1);
  test_order2_threads(RTMethod::OTVET);
  test_order2_first_cell(RTMethod::M1);
  test_order2_first_cell(RTMethod::OTVET);
  test_first_cell_weights();
  test_first_cell_inject(RTMethod::M1);
  test_first_cell_inject(RTMethod::OTVET);
  TEST_MAIN_END();
}
