// Correction rays for the reduced speed of light: see rsla_correction.hpp
// for the method and the order of a substep, docs/rsla_correction.md for
// the derivation, the differences from the paper and the tests.
#include "radray/rsla_correction.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>

#include "radray/fortran.hpp"
#include "radray/kernels/healpix_hd.hpp"
#include "radray/kernels/ray_kernels.hpp"
#include "radray/parallel.hpp"
#include "radray/rt_backend.hpp"
#include "radray/rt_moments.hpp"
#include "radray/simulation.hpp"

namespace radray {

namespace {

constexpr int NF = kNfreq;
constexpr int NW = kRslaNw;
constexpr int kNdir = 12;       // directions of one cast (HEALPix nside = 1)
constexpr int kMaxBins = 48;    // merge bins: 12 nside^2, nside <= 2
// Photon counts below this (per <nH> per RT cell volume) are not cast or
// carried: 1e-6 of the rays' own minimum ngam_min
constexpr double kTiny = 1e-12;
// Fixed-point scales of the deposit: photons (resolution 6e-14, range 5e5
// per cell) and photons * eV
constexpr double kFxA = 0x1p44, kFxE = 0x1p36;
constexpr double kFxSum = 0x1p40;  // box sums (128 bit)

inline __int128 fx128(double v) { return static_cast<__int128>(std::llround(v * kFxSum)); }
inline double from128(__int128 v) { return static_cast<double>(v) / kFxSum; }

// The 12 directions of HEALPix nside = 1 and the inverse of M = sum n n^T
struct Sphere {
  double v[kNdir][3];
  double Minv[3][3];
};
Sphere make_sphere() {
  Sphere S;
  double M[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
  for (int k = 0; k < kNdir; ++k) {
    rrhp::pix2vec_nest(1, k, S.v[k]);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) M[a][b] += S.v[k][a] * S.v[k][b];
  }
  const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
                     M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
                     M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      const int a1 = (a + 1) % 3, a2 = (a + 2) % 3, b1 = (b + 1) % 3, b2 = (b + 2) % 3;
      // cofactor of (b,a): the inverse is the transposed cofactor matrix / det
      S.Minv[a][b] = (M[b1][a1] * M[b2][a2] - M[b1][a2] * M[b2][a1]) / det;
    }
  return S;
}

// A uniform random rotation (Shoemake 1992) from a 64-bit key
void rotation(std::uint64_t h, double rot[3][3]) {
  const double u1 = rrk::unit_double(h = rrk::splitmix64(h));
  const double u2 = rrk::unit_double(h = rrk::splitmix64(h));
  const double u3 = rrk::unit_double(rrk::splitmix64(h));
  const double twopi = 6.283185307179586;
  const double a = std::sqrt(1 - u1), b = std::sqrt(u1);
  const double qx = a * std::sin(twopi * u2), qy = a * std::cos(twopi * u2);
  const double qz = b * std::sin(twopi * u3), qw = b * std::cos(twopi * u3);
  rot[0][0] = 1 - 2 * (qy * qy + qz * qz);
  rot[0][1] = 2 * (qx * qy - qz * qw);
  rot[0][2] = 2 * (qx * qz + qy * qw);
  rot[1][0] = 2 * (qx * qy + qz * qw);
  rot[1][1] = 1 - 2 * (qx * qx + qz * qz);
  rot[1][2] = 2 * (qy * qz - qx * qw);
  rot[2][0] = 2 * (qx * qz - qy * qw);
  rot[2][1] = 2 * (qy * qz + qx * qw);
  rot[2][2] = 1 - 2 * (qx * qx + qy * qy);
}

// The photons a ray leaves in a cell it crosses, as fractions of the
// photons A that reach the cell: fabs = what the cell's lagged optical
// depth absorbs (the ray passes A (1 - fabs) on), frac = the deposit handed
// to the physics. tau = the cell's optical depth per cell length.
//
// law 0: frac = max(dl/kB, fabs), the exposure deposit of the reduced-c
// rays (rrk::cast_1): dl/kB is the time the photons spend in the cell at
// the crossing speed of the rate. The decomposition needs both populations
// to be attenuated by the same discrete law, so this is the default. The
// physics absorbs min(tau kB, 1) of a deposit while the cell stays as it
// was; a correction ray can cross more than one cell length of a cell
// (dl/kB > 1, which a reduced-c ray with kB = 1 cannot), so frac is capped
// where that would take more photons than the ray has.
// law 1: frac = fabs / min(tau kB, 1), the photons present averaged along
// the path through the cell: exact absorption for a frozen cell, but not
// the reduced-c rays' law (their thin-cell absorption is tau dl, not
// 1 - exp(-tau dl)).
inline void deposit_fractions(double tau, double dl, int kB, int law, double& fabs_, double& frac) {
  fabs_ = -std::expm1(-tau * dl);
  const double tk = tau * kB;
  if (law == 1) {
    frac = (tk > 1e-12) ? std::max(fabs_ / tk, fabs_) : dl / kB;
  } else {
    frac = std::max(dl / kB, fabs_);
    if (tk > 0) frac = std::min(frac, std::max(1 / tk, 1.0));
  }
}

inline std::int64_t cell_of_pos(const float x[3], int N, double corner[3]) {
  std::int64_t idx[3];
  for (int d = 0; d < 3; ++d) {
    const double fl = std::floor(static_cast<double>(x[d]));
    corner[d] = fl;
    std::int64_t i = static_cast<std::int64_t>(fl) % N;
    if (i < 0) i += N;
    idx[d] = i;
  }
  return idx[0] + N * (idx[1] + N * idx[2]);
}

inline double sum_abs(const float* a) {
  double t = 0;
  for (int q = 0; q < NF; ++q) t += std::fabs(static_cast<double>(a[q]));
  return t;
}

// One merge bin of a cell: sums weighted by |photons|
struct Bin {
  double w = 0, x[3] = {0, 0, 0}, dx[3] = {0, 0, 0};
  double a[NF] = {0, 0, 0, 0, 0}, e[NF] = {0, 0, 0, 0, 0}, n0 = 0;
  bool used = false;
};

struct MergeStat {
  double cast = 0, cast_abs = 0, removed = 0;
  std::int64_t ncast = 0;
};

}  // namespace

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------

bool set_rsla_param(Config& c, const std::string& key, const std::string& val) {
  if (key == "rsla_correction") {
    c.rsla_correction = std::stoi(val) != 0;
    return true;
  }
  if (key == "rsla_nsample") {
    c.rsla_nsample = std::stoi(val);
    if (c.rsla_nsample < 1) throw std::runtime_error("rsla_nsample must be >= 1");
    return true;
  }
  if (key == "rsla_extrap") {
    c.rsla_extrap = std::stod(val);
    if (!(c.rsla_extrap >= 0)) throw std::runtime_error("rsla_extrap must be >= 0");
    return true;
  }
  if (key == "rsla_limiter") {
    c.rsla_limiter = std::stoi(val) != 0;
    return true;
  }
  if (key == "rsla_deposit") {
    c.rsla_deposit = std::stoi(val);
    if (c.rsla_deposit != 0 && c.rsla_deposit != 1) throw std::runtime_error("rsla_deposit must be 0 or 1");
    return true;
  }
  if (key == "rsla_debt") {
    c.rsla_debt = std::stoi(val) != 0;
    return true;
  }
  if (key == "rsla_rotate") {
    c.rsla_rotate = std::stoi(val);
    if (c.rsla_rotate < 0 || c.rsla_rotate > 2) throw std::runtime_error("rsla_rotate must be 0, 1 or 2");
    return true;
  }
  if (key == "rsla_nside_merge") {
    c.rsla_nside_merge = std::stoi(val);
    if (c.rsla_nside_merge != 1 && c.rsla_nside_merge != 2)
      throw std::runtime_error("rsla_nside_merge must be 1 or 2");
    return true;
  }
  if (key == "rsla_fmin") {
    c.rsla_fmin = std::stod(val);
    if (!(c.rsla_fmin >= 0 && c.rsla_fmin < 1)) throw std::runtime_error("rsla_fmin must be in [0, 1)");
    return true;
  }
  return false;
}

void check_rsla_param(const Config& c) {
  if (!c.rsla_correction) return;
  if (c.legacy_rt) throw std::runtime_error("rsla_correction requires legacy_rt = 0");
  if (use_moments(c)) throw std::runtime_error("rsla_correction requires rt_method = rays");
  if (use_amrex(c)) throw std::runtime_error("rsla_correction is not implemented for rt_backend = amrex");
  if (c.plane_parallel) throw std::runtime_error("rsla_correction is not implemented for plane_parallel = 1");
}

// ---------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------

void rsla_init(Simulation& s) {
  check_rsla_param(s.cfg);
  auto R = std::make_shared<RslaState>();
  const std::int64_t nc = s.rt.ncell;
  R->wacc.assign(nc * NW, 0.0f);
  R->wprev.assign(nc * NW, 0.0f);
  R->pend.assign(nc * NW, 0.0f);
  if (s.cfg.rsla_extrap != 0) R->dwprev.assign(nc * NW, 0.0f);
  R->dfx.assign(nc * 2 * NF, 0);
  R->flag.assign(nc, 0);
  if (s.cfg.rsla_debt) R->debt.assign(nc * 2 * NF, 0.0f);
  R->slab.resize(s.cfg.Nrt);
  // A run that starts without radiation has the baseline u_B = 0. Otherwise
  // (a restart from a checkpoint without the correction's state, i.e. the
  // correction switched on at the restart) the first interval only sets the
  // baseline. read_checkpoint replaces these with the stored state.
  R->have_prev = (s.rays.Nray == 0);
  R->have_dprev = R->have_prev;  // and its previous change is zero
  s.rsla = R;
}

namespace {

// ---------------------------------------------------------------------------
// Sampling: (1 - c_hat/c) times the photons of the reduced-c rays in each
// cell, from their deposit of this substep
// ---------------------------------------------------------------------------
void sample(Simulation& s, RslaState& R) {
  const RTGrid& G = s.rt;
  const Config& cfg = s.cfg;
  const std::int64_t nc = G.ncell;
  const int kB = cfg.rt_cells_per_substep;
  const double fac = 1 - R.chat_frac;
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) {
    float* w = &R.wacc[c * NW];
    const float* ng = &G.ngam[c * NF];
    const float* nu = &G.nu[c * NF];
    const float* tau = &G.tau[c * NF];
    double dep = 0, pop = 0;
    for (int q = 0; q < NF; ++q) {
      // deposit -> photons present: 1 in a thin cell, 1/(tau kB) in a thick
      // one (deposit_fractions)
      const double tk = static_cast<double>(tau[q]) * kB;
      const double g = tk > 1 ? 1 / tk : 1.0;
      const double u = static_cast<double>(ng[q]) * g;
      dep += static_cast<double>(ng[q]);
      pop += u;
      w[q] = static_cast<float>(static_cast<double>(w[q]) + fac * u);
      w[NF + q] = static_cast<float>(static_cast<double>(w[NF + q]) + fac * g * static_cast<double>(nu[q]));
    }
    const double gf = dep > 0 ? pop / dep : 0.0;
    for (int d = 0; d < 3; ++d)
      w[2 * NF + d] = static_cast<float>(static_cast<double>(w[2 * NF + d]) +
                                         fac * gf * static_cast<double>(G.dx[c * 3 + d]));
  }
  R.nacc += 1;
  if (R.nacc < cfg.rsla_nsample) return;

  // The interval is complete: the change of the interval mean, extrapolated
  // by rsla_extrap intervals, is emitted evenly over the next interval
  const double ns = cfg.rsla_nsample;
  const double p = cfg.rsla_extrap;
  const bool have_prev = R.have_prev, have_dprev = R.have_dprev && !R.dwprev.empty();
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t i = 0; i < nc * NW; ++i) {
    const double w = static_cast<double>(R.wacc[i]) / ns;
    double pend = 0;
    if (have_prev) {
      const double dw = w - static_cast<double>(R.wprev[i]);
      double S = dw;
      if (!R.dwprev.empty()) {
        if (have_dprev) S = dw + p * (dw - static_cast<double>(R.dwprev[i]));
        R.dwprev[i] = static_cast<float>(dw);
      }
      pend = S / ns;
    }
    R.pend[i] = static_cast<float>(pend);
    R.wprev[i] = static_cast<float>(w);
    R.wacc[i] = 0;
  }
  // budget: the sampled photons and their last change, summed over the box
  {
    __int128 wsum = 0, dsum = 0;
#pragma omp parallel if (par::worth(nc))
    {
      __int128 w_t = 0, d_t = 0;
#pragma omp for schedule(static) nowait
      for (std::int64_t c = 0; c < nc; ++c)
        for (int q = 0; q < NF; ++q) {
          w_t += fx128(static_cast<double>(R.wprev[c * NW + q]));
          if (!R.dwprev.empty()) d_t += fx128(static_cast<double>(R.dwprev[c * NW + q]));
        }
#pragma omp critical(radray_rsla)
      {
        wsum += w_t;
        dsum += d_t;
      }
    }
    R.bud.wsum = from128(wsum);
    R.bud.dwsum = from128(dsum);
  }
  R.pending = have_prev;
  R.have_dprev = have_prev;
  R.have_prev = true;
  R.nacc = 0;
  R.nwindow += 1;
  // the rotation of this interval's casts (rsla_rotate = 2)
  std::uint64_t abits;
  std::memcpy(&abits, &s.clk.scalefactor, sizeof(abits));
  std::uint64_t h = rrk::splitmix64(cfg.ray_rotate_seed ^ 0x6c1b3a59d2e47f05ULL);
  if (cfg.rsla_rotate == 2) {
    h = rrk::splitmix64(h ^ abits);
    h = rrk::splitmix64(h ^ static_cast<std::uint64_t>(s.clk.istep_rt));
  }
  R.rot_key = h;
}

// ---------------------------------------------------------------------------
// Casting and merging. Every cell gathers its correction rays (those that
// arrived, in their order in R.rays, and the 12 it casts this substep) in
// direction bins and keeps one ray per bin. The output is ordered by cell
// and bin.
// ---------------------------------------------------------------------------
inline void bin_add(Bin* bins, int nside, const double corner[3], const float x[3],
                    const float dx[3], const double a[NF], const double e[NF], double n0) {
  const double v[3] = {dx[0], dx[1], dx[2]};
  Bin& b = bins[rrhp::vec2pix_nest(nside, v)];
  double w = 0;
  for (int q = 0; q < NF; ++q) w += std::fabs(a[q]);
  if (!(w > 0)) w = 1e-30;
  b.used = true;
  b.w += w;
  for (int d = 0; d < 3; ++d) {
    b.x[d] += w * (static_cast<double>(x[d]) - corner[d]);
    b.dx[d] += w * v[d];
  }
  for (int q = 0; q < NF; ++q) {
    b.a[q] += a[q];
    b.e[q] += e[q];
  }
  b.n0 += n0;
}

// The 12 rays cell c casts this substep from the emission pend (NW values)
void cast_cell(const RslaState& R, const Config& cfg, const Sphere& SP, std::int64_t c,
               const double corner[3], const float* pend, Bin* bins, MergeStat& st) {
  double S[NF], SE[NF], sabs = 0, seabs = 0;
  for (int q = 0; q < NF; ++q) {
    S[q] = pend[q];
    SE[q] = pend[NF + q];
    sabs += std::fabs(S[q]);
    seabs += std::fabs(SE[q]);
  }
  if (sabs < kTiny && seabs < kTiny) return;
  double rot[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  if (cfg.rsla_rotate > 0)
    rotation(rrk::splitmix64(R.rot_key ^ (static_cast<std::uint64_t>(c) * 0x9e3779b97f4a7c15ULL)), rot);
  // g_k = v_k . Minv . (R^T dF): the dipole weights in the unrotated frame
  double Fr[3], MF[3], g[kNdir], gmin = 0, gmax = 0;
  for (int a = 0; a < 3; ++a)
    Fr[a] = rot[0][a] * pend[2 * NF] + rot[1][a] * pend[2 * NF + 1] + rot[2][a] * pend[2 * NF + 2];
  for (int a = 0; a < 3; ++a) MF[a] = SP.Minv[a][0] * Fr[0] + SP.Minv[a][1] * Fr[1] + SP.Minv[a][2] * Fr[2];
  for (int k = 0; k < kNdir; ++k) {
    g[k] = SP.v[k][0] * MF[0] + SP.v[k][1] * MF[1] + SP.v[k][2] * MF[2];
    gmin = std::min(gmin, g[k]);
    gmax = std::max(gmax, g[k]);
  }
  // Flux limiter: the dipole of a group is scaled down until no ray of the
  // cast has the opposite sign to the group's total. The direction sum is
  // shared among the groups in proportion to |S_q| (it is sampled summed
  // over the groups), so the scale depends only on the sign of S_q.
  double tpos = 1, tneg = 1;
  if (cfg.rsla_limiter) {
    if (gmin < 0) tpos = std::min(1.0, sabs / (kNdir * -gmin));
    if (gmax > 0) tneg = std::min(1.0, sabs / (kNdir * gmax));
  }
  const float xc[3] = {static_cast<float>(corner[0] + 0.5), static_cast<float>(corner[1] + 0.5),
                       static_cast<float>(corner[2] + 0.5)};
  for (int k = 0; k < kNdir; ++k) {
    double a[NF], e[NF], n0 = 0, e0 = 0;
    for (int q = 0; q < NF; ++q) {
      const double wq = sabs > 0 ? std::fabs(S[q]) / sabs : 0.0;
      a[q] = S[q] / kNdir + (S[q] >= 0 ? tpos : tneg) * wq * g[k];
      e[q] = S[q] != 0 ? a[q] * (SE[q] / S[q]) : SE[q] / kNdir;
      n0 += std::fabs(a[q]);
      e0 += std::fabs(e[q]);
      st.cast += a[q];
      st.cast_abs += std::fabs(a[q]);
    }
    if (!(n0 > 0) && !(e0 > 0)) continue;
    float dxk[3];
    for (int d = 0; d < 3; ++d)
      dxk[d] = static_cast<float>(rot[d][0] * SP.v[k][0] + rot[d][1] * SP.v[k][1] + rot[d][2] * SP.v[k][2]);
    bin_add(bins, cfg.rsla_nside_merge, corner, xc, dxk, a, e, n0);
    st.ncast += 1;
  }
}

void merge_cast(Simulation& s, RslaState& R) {
  const Config& cfg = s.cfg;
  const int N = cfg.Nrt;
  const std::int64_t nc = s.rt.ncell;
  const std::int64_t n = static_cast<std::int64_t>(R.rays.size());
  const Sphere SP = make_sphere();
  const int nside = cfg.rsla_nside_merge;
  const int nbins = 12 * nside * nside;

  // Counting sort of the live rays by cell. The slots within a cell are
  // taken in thread order, so each cell's list is sorted afterwards: the
  // rays are then merged in their order in R.rays, whatever the threads.
  R.start.assign(nc, 0);
  R.rcell.resize(n);
#pragma omp parallel for schedule(static) if (par::worth(n))
  for (std::int64_t i = 0; i < n; ++i) {
    const DRay& r = R.rays[i];
    if (r.n0 < 0) {
      R.rcell[i] = -1;
      continue;
    }
    double corner[3];
    const std::int64_t c = cell_of_pos(r.x, N, corner);
    R.rcell[i] = c;
#pragma omp atomic
    R.start[c] += 1;
  }
  std::int64_t tot = 0;
  for (std::int64_t c = 0; c < nc; ++c) {
    const std::int64_t m = R.start[c];
    R.start[c] = tot;
    tot += m;
  }
  R.perm.resize(tot);
#pragma omp parallel for schedule(static) if (par::worth(n))
  for (std::int64_t i = 0; i < n; ++i) {
    const std::int64_t c = R.rcell[i];
    if (c < 0) continue;
    std::int64_t p;
#pragma omp atomic capture
    {
      p = R.start[c];
      R.start[c] += 1;
    }
    R.perm[p] = i;
  }
  // now R.start[c] = the end of cell c's list; it begins at R.start[c-1]

  std::vector<MergeStat> stat(N);
#pragma omp parallel for schedule(dynamic, 1) if (par::worth(nc))
  for (int kz = 0; kz < N; ++kz) {
    std::vector<DRay>& out = R.slab[kz];
    out.clear();
    MergeStat& st = stat[kz];
    Bin bins[kMaxBins];
    for (int jy = 0; jy < N; ++jy)
      for (int ix = 0; ix < N; ++ix) {
        const std::int64_t c = ix + static_cast<std::int64_t>(N) * (jy + static_cast<std::int64_t>(N) * kz);
        const std::int64_t p0 = c > 0 ? R.start[c - 1] : 0, p1 = R.start[c];
        const float* pend = &R.pend[c * NW];
        bool emit = false;
        if (R.pending)
          for (int m = 0; m < 2 * NF; ++m) emit = emit || pend[m] != 0;
        if (p1 == p0 && !emit) continue;
        for (int b = 0; b < nbins; ++b) bins[b] = Bin();
        const double corner[3] = {static_cast<double>(ix), static_cast<double>(jy), static_cast<double>(kz)};
        if (emit) cast_cell(R, cfg, SP, c, corner, pend, bins, st);
        std::sort(R.perm.begin() + p0, R.perm.begin() + p1);
        for (std::int64_t p = p0; p < p1; ++p) {
          const DRay& r = R.rays[R.perm[p]];
          double cr[3], a[NF], e[NF];
          cell_of_pos(r.x, N, cr);
          for (int q = 0; q < NF; ++q) {
            a[q] = r.a[q];
            e[q] = r.e[q];
          }
          bin_add(bins, nside, cr, r.x, r.dx, a, e, r.n0);
        }
        for (int b = 0; b < nbins; ++b) {
          const Bin& B = bins[b];
          if (!B.used) continue;
          DRay r;
          double na = 0, asum = 0;
          for (int q = 0; q < NF; ++q) {
            r.a[q] = static_cast<float>(B.a[q]);
            r.e[q] = static_cast<float>(B.e[q]);
            na += std::fabs(static_cast<double>(r.a[q]));
            asum += static_cast<double>(r.a[q]);
          }
          // merged away (opposite signs), or below the minimum
          if (na < cfg.rsla_fmin * B.n0 || na < kTiny) {
            st.removed += asum;
            continue;
          }
          double dn = std::sqrt(B.dx[0] * B.dx[0] + B.dx[1] * B.dx[1] + B.dx[2] * B.dx[2]);
          double dir[3] = {B.dx[0], B.dx[1], B.dx[2]};
          if (dn < 1e-6 * B.w) {
            rrhp::pix2vec_nest(nside, b, dir);
            dn = 1;
          }
          for (int d = 0; d < 3; ++d) {
            // the mean position stays inside the cell
            const double xr = std::min(std::max(B.x[d] / B.w, 0.0), 0.999999);
            r.x[d] = static_cast<float>(corner[d] + xr);
            r.dx[d] = static_cast<float>(dir[d] / dn);
          }
          r.n0 = static_cast<float>(B.n0);
          out.push_back(r);
        }
      }
  }

  // Concatenate the k-planes
  std::vector<std::int64_t> off(N + 1, 0);
  for (int kz = 0; kz < N; ++kz) off[kz + 1] = off[kz] + static_cast<std::int64_t>(R.slab[kz].size());
  R.rays.resize(off[N]);
#pragma omp parallel for schedule(dynamic, 1) if (par::worth(nc))
  for (int kz = 0; kz < N; ++kz)
    if (!R.slab[kz].empty())
      std::memcpy(R.rays.data() + off[kz], R.slab[kz].data(), R.slab[kz].size() * sizeof(DRay));
  for (int kz = 0; kz < N; ++kz) {
    R.bud.cast += stat[kz].cast;
    R.bud.cast_abs += stat[kz].cast_abs;
    R.bud.removed += stat[kz].removed;
    R.bud.ncast += stat[kz].ncast;
  }
  R.bud.nray = off[N];
  R.bud.nray_max = std::max(R.bud.nray_max, R.bud.nray);
}

// ---------------------------------------------------------------------------
// The correction rays' deposit, and its sum with the reduced-c rays' deposit
// ---------------------------------------------------------------------------
void deposit(Simulation& s, RslaState& R) {
  const RTGrid& G = s.rt;
  const int N = s.cfg.Nrt;
  const std::int64_t nc = G.ncell;
  const int kB = s.cfg.rt_cells_per_substep;
  const int law = s.cfg.rsla_deposit;
  const double K = R.K, seg_min = s.units.seg_min;
  const std::int64_t n = static_cast<std::int64_t>(R.rays.size());
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t i = 0; i < nc * 2 * NF; ++i) R.dfx[i] = 0;
#pragma omp parallel for schedule(dynamic, 256) if (par::worth(n))
  for (std::int64_t i = 0; i < n; ++i) {
    const DRay& r = R.rays[i];
    const double x0[3] = {r.x[0], r.x[1], r.x[2]}, dx[3] = {r.dx[0], r.dx[1], r.dx[2]};
    double A[NF], E[NF];
    for (int q = 0; q < NF; ++q) {
      A[q] = r.a[q];
      E[q] = r.e[q];
    }
    rsla_walk(x0, dx, K, N, seg_min, [&](std::int64_t c, double dl) {
      const float* tau = &G.tau[c * NF];
      std::int64_t* d = &R.dfx[c * 2 * NF];
      double left = 0;
      for (int q = 0; q < NF; ++q) {
        double fabs_, frac;
        deposit_fractions(static_cast<double>(tau[q]), dl, kB, law, fabs_, frac);
        const std::int64_t da = std::llround(A[q] * frac * kFxA);
        const std::int64_t de = std::llround(E[q] * frac * kFxE);
        if (da != 0) {
#pragma omp atomic
          d[q] += da;
        }
        if (de != 0) {
#pragma omp atomic
          d[NF + q] += de;
        }
        A[q] -= A[q] * fabs_;
        E[q] -= E[q] * fabs_;
        left += std::fabs(A[q]);
      }
      return left >= kTiny;
    });
  }
}

void combine(Simulation& s, RslaState& R) {
  RTGrid& G = s.rt;
  const std::int64_t nc = G.ncell;
  const double ngam_min = s.units.ngam_min;
  const rrk::RedshiftTable T = rrk::build_redshift_table();  // the group edges
  const bool debt = !R.debt.empty();
  __int128 clip = 0, debt_sum = 0;
#pragma omp parallel if (par::worth(nc))
  {
    __int128 clip_t = 0, debt_t = 0;
#pragma omp for schedule(static) nowait
    for (std::int64_t c = 0; c < nc; ++c) {
      const std::int64_t* d = &R.dfx[c * 2 * NF];
      float* ng = &G.ngam[c * NF];
      float* nu = &G.nu[c * NF];
      std::uint8_t flag = 0;
      for (int q = 0; q < NF; ++q) {
        float* db = debt ? &R.debt[c * 2 * NF] : nullptr;
        if (d[q] == 0 && d[NF + q] == 0 && !(db && (db[q] != 0 || db[NF + q] != 0))) continue;
        double tot = static_cast<double>(ng[q]) + static_cast<double>(d[q]) / kFxA;
        double totE = static_cast<double>(nu[q]) + static_cast<double>(d[NF + q]) / kFxE;
        if (db) {
          tot += static_cast<double>(db[q]);
          totE += static_cast<double>(db[NF + q]);
          db[q] = db[NF + q] = 0;
        }
        if (tot < ngam_min) {
          // no photons for the physics in this group; rsla_step_2 sets the
          // transmitted fraction of both populations. rsla_debt = 1: the
          // sum (negative, or below the minimum) is carried to the cell's
          // next substep, so the exposure the physics sees is the sum of
          // the signed deposits over time; 0: it is dropped.
          flag |= static_cast<std::uint8_t>(1u << q);
          if (db) {
            db[q] = static_cast<float>(tot);
            db[NF + q] = static_cast<float>(totE);
            if (tot < 0) debt_t += fx128(static_cast<double>(db[q]));
          } else if (tot < 0) {
            clip_t += fx128(tot);
          }
          ng[q] = 0;
          nu[q] = 0;
        } else {
          const double f = std::min(std::max(totE / tot, T.freq[q]), T.freq[q + 1]);
          ng[q] = static_cast<float>(tot);
          nu[q] = static_cast<float>(f * static_cast<double>(ng[q]));
        }
      }
      R.flag[c] = flag;
    }
#pragma omp critical(radray_rsla)
    {
      clip += clip_t;
      debt_sum += debt_t;
    }
  }
  R.bud.clipped += from128(clip);
  R.bud.debt = from128(debt_sum);
}

}  // namespace

// ---------------------------------------------------------------------------
// The hooks of a substep
// ---------------------------------------------------------------------------

void rsla_step_1(Simulation& s) {
  if (!s.rsla) rsla_init(s);
  RslaState& R = *s.rsla;
  // c_hat is the speed of the photo-ionisation rate (photo_gas_cell):
  // kB RT cells per substep; light moves K cells
  R.K = pc::c_cgs * s.clk.dtsec_rt / s.units.len_rt;
  R.chat_frac = s.cfg.rt_cells_per_substep / R.K;
  double t0 = wall_seconds();
  auto lap = [&](double& t) {
    const double now = wall_seconds();
    t += now - t0;
    t0 = now;
  };
  sample(s, R);
  lap(R.t_sample);
  merge_cast(s, R);
  lap(R.t_merge);
  deposit(s, R);
  combine(s, R);
  lap(R.t_deposit);
}

void rsla_step_2(Simulation& s) {
  RslaState& R = *s.rsla;
  RTGrid& G = s.rt;
  const std::int64_t nc = G.ncell;
  const int kB = s.cfg.rt_cells_per_substep;
  std::int64_t nflag = 0;
#pragma omp parallel for schedule(static) reduction(+ : nflag) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) {
    const std::uint8_t flag = R.flag[c];
    if (!flag) continue;
    nflag += 1;
    for (int q = 0; q < NF; ++q)
      if (flag & (1u << q)) {
        // what the cell's (lagged) optical depth absorbs of a deposit
        // (deposit_fractions): both populations lose it; no ionisations
        const double tk = static_cast<double>(G.tau[c * NF + q]) * kB;
        G.fgam[c * NF + q] = static_cast<float>(std::max(1 - tk, 0.0));
      }
  }
  R.bud.nflag += nflag;
}

void rsla_step_3(Simulation& s) {
  RslaState& R = *s.rsla;
  const RTGrid& G = s.rt;
  const int N = s.cfg.Nrt;
  const int kB = s.cfg.rt_cells_per_substep;
  const double K = R.K, seg_min = s.units.seg_min, fmin = s.cfg.rsla_fmin;
  const int law = s.cfg.rsla_deposit;
  const std::int64_t n = static_cast<std::int64_t>(R.rays.size());
  const double t0 = wall_seconds();
  __int128 absd = 0, rem = 0, fly = 0;
#pragma omp parallel if (par::worth(n))
  {
    __int128 abs_t = 0, rem_t = 0, fly_t = 0;
#pragma omp for schedule(dynamic, 256) nowait
    for (std::int64_t i = 0; i < n; ++i) {
      DRay& r = R.rays[i];
      const double x0[3] = {r.x[0], r.x[1], r.x[2]}, dx[3] = {r.dx[0], r.dx[1], r.dx[2]};
      // A1/E1: the photons reaching each cell as the deposit estimated
      // them; A2/E2: those that do, after what the cells absorbed
      double A1[NF], E1[NF], A2[NF], E2[NF];
      for (int q = 0; q < NF; ++q) {
        A1[q] = A2[q] = r.a[q];
        E1[q] = E2[q] = r.e[q];
      }
      const double n0 = r.n0;
      rsla_walk(x0, dx, K, N, seg_min, [&](std::int64_t c, double dl) {
        const float* tau = &G.tau[c * NF];
        const float* fg = &G.fgam[c * NF];
        double left = 0;
        for (int q = 0; q < NF; ++q) {
          double fabs_, frac;
          deposit_fractions(static_cast<double>(tau[q]), dl, kB, law, fabs_, frac);
          const double used = 1 - static_cast<double>(fg[q]);
          double a2 = A2[q] - A1[q] * frac * used;
          double e2 = E2[q] - E1[q] * frac * used;
          // absorption never changes the sign
          if (a2 * A2[q] <= 0) a2 = 0;
          if (e2 * E2[q] <= 0 || a2 == 0) e2 = 0;
          abs_t += fx128(A2[q] - a2);
          A2[q] = a2;
          E2[q] = e2;
          A1[q] -= A1[q] * fabs_;
          E1[q] -= E1[q] * fabs_;
          left += std::fabs(a2);
        }
        return left >= kTiny && left >= fmin * n0;
      });
      double na = 0, asum = 0;
      for (int q = 0; q < NF; ++q) {
        r.a[q] = static_cast<float>(A2[q]);
        r.e[q] = static_cast<float>(E2[q]);
        na += std::fabs(static_cast<double>(r.a[q]));
        asum += static_cast<double>(r.a[q]);
      }
      if (na < kTiny || na < fmin * n0) {
        rem_t += fx128(asum);
        r.n0 = -1;  // removed
        continue;
      }
      fly_t += fx128(asum);
      for (int d = 0; d < 3; ++d) {
        double x = std::fmod(x0[d] + K * dx[d], static_cast<double>(N));
        if (x < 0) x += N;
        float xf = static_cast<float>(x);
        if (!(xf < static_cast<float>(N))) xf = 0;
        r.x[d] = xf;
      }
    }
#pragma omp critical(radray_rsla)
    {
      absd += abs_t;
      rem += rem_t;
      fly += fly_t;
    }
  }
  R.bud.absorbed += from128(absd);
  R.bud.removed += from128(rem);
  R.bud.inflight = from128(fly);
  R.t_trace += wall_seconds() - t0;
  if (s.raylog && (s.clk.istep_rt == s.clk.nstep_rt)) *s.raylog << rsla_summary(s) << "\n";
}

// post_rt: the correction rays move at c, so they are redshifted by the
// full factor of the hydro step. The redshift of a spectrum is not linear
// in the photon counts (the slope within a group comes from its neighbour),
// so the positive and the negative part of a ray are redshifted separately.
void rsla_post(Simulation& s) {
  RslaState& R = *s.rsla;
  const std::int64_t n = static_cast<std::int64_t>(R.rays.size());
  const double fscale = (s.clk.scalefactor - s.clk.da_sim) / s.clk.scalefactor;
  const rrk::RedshiftTable T = rrk::build_redshift_table();
  __int128 lost = 0;
#pragma omp parallel if (par::worth(n))
  {
    __int128 lost_t = 0;
#pragma omp for schedule(static) nowait
    for (std::int64_t i = 0; i < n; ++i) {
      DRay& r = R.rays[i];
      if (r.n0 < 0) continue;
      double a[NF] = {0, 0, 0, 0, 0}, e[NF] = {0, 0, 0, 0, 0}, before = 0, after = 0;
      for (int sgn = -1; sgn <= 1; sgn += 2) {
        double ng[NF], nu[NF];
        bool any = false;
        for (int q = 0; q < NF; ++q) {
          const double aq = sgn * static_cast<double>(r.a[q]);
          ng[q] = aq > 0 ? aq : 0.0;
          nu[q] = aq > 0 ? static_cast<double>(r.e[q]) / static_cast<double>(r.a[q]) : rrk::freq_init(q);
          nu[q] = std::min(std::max(nu[q], T.freq[q]), T.freq[q + 1]);
          any = any || ng[q] > 0;
        }
        if (!any) continue;
        rrk::redshift_spectrum(T, fscale, 1e-30, nu, ng);
        for (int q = 0; q < NF; ++q) {
          a[q] += sgn * ng[q];
          e[q] += sgn * ng[q] * nu[q];
        }
      }
      for (int q = 0; q < NF; ++q) {
        before += static_cast<double>(r.a[q]);
        r.a[q] = static_cast<float>(a[q]);
        r.e[q] = static_cast<float>(e[q]);
        after += static_cast<double>(r.a[q]);
      }
      lost_t += fx128(before - after);
    }
#pragma omp critical(radray_rsla)
    lost += lost_t;
  }
  R.bud.redshifted += from128(lost);
  R.bud.inflight -= from128(lost);
}

std::string rsla_summary(const Simulation& s) {
  if (!s.rsla) return " RSLA       : off";
  const RslaState& R = *s.rsla;
  const auto& b = R.bud;
  char buf[640];
  // residual: cast - absorbed - removed - redshifted - in flight
  std::snprintf(buf, sizeof buf,
                " RSLA       : rays %lld (max %lld) K %.4g chat/c %.4g cast %.6e |cast| %.6e "
                "absorbed %.6e removed %.6e redshifted %.6e inflight %.6e clipped %.6e "
                "debt %.6e residual %.3e flagged %lld W %.6e dW %.6e "
                "seconds: sample %.2f merge %.2f deposit %.2f trace %.2f",
                static_cast<long long>(b.nray), static_cast<long long>(b.nray_max), R.K,
                R.chat_frac, b.cast, b.cast_abs, b.absorbed, b.removed, b.redshifted, b.inflight,
                b.clipped, b.debt, b.cast - b.absorbed - b.removed - b.redshifted - b.inflight,
                static_cast<long long>(b.nflag), b.wsum, b.dwsum, R.t_sample, R.t_merge,
                R.t_deposit, R.t_trace);
  return buf;
}

}  // namespace radray
