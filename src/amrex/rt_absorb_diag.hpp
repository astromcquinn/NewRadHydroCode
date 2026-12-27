// rt_absorb_diag = 1 (docs/absorbers_closures.md section 8): where the
// photons are absorbed, for the rays' and the moments' levels on
// rt_backend = amrex. A diagnostic: it reads the physics' per-cell results
// and the rays' deposits, and changes nothing in the run. Per hydro step the
// I/O rank writes "rt_absorb" lines to stderr (tools/analysis/
// escape_fraction.py reads them from run.log), all in photons (or atoms)
// per hydrogen atom of the box:
//
//   H  step z nlev nsrc emit absorbed inflight injected lost clamp
//      emit: the source cells' emission as the physics counts it; absorbed:
//      the sum of the C lines; inflight: the photons in flight at the end
//      of the step; the moments only: injected (what the injection added),
//      lost (redshifted below 13.6 eV), clamp (photons the realizability
//      clamp of the reflux created at coarse-fine faces)
//   C  lev nsub emit | per distance class, per density class:
//        ionHI absorbed recHI volume
//      the leaf cells of the level by the distance of the cell centre from
//      the nearest source (catalogue position, or the centre of a source
//      cell), in base cells: 0 the source cells themselves (sfr > sfr_min),
//      then d <= 1, 2, 4, 8 and beyond; and by overdensity: < 10, 10-50,
//      50-100, 100-1000, > 1000. absorbed = deposited - transmitted photons
//      of all species and groups; ionHI, recHI the HI photoionisations and
//      recombinations; volume the class's share of the box (the mean over
//      the level's physics calls of the step).
//   S  lev | per bin of log10(overdensity), 0.25 dex from -1:
//        volume, volume with x_HI > 0.5, volume x_HI, volume Gamma_HI of the
//        cells with x_HI <= 0.5 (for Delta_ss, the density above which the
//        gas is neutral, against Gamma)
//   R  (rays) per density class, source cell or not: what the rays lost in
//      cast_3 by the travelled distance r of the ray in base cells, bins
//      < 1, 2, 4, 8, 16, 32, 64 and beyond. A level-l ray counts r in its
//      own cells: r / 2^l here. A merged ray carries the photon-weighted
//      rms r of its parents (ray_kernels.hpp merge_add), a split's children
//      the parent's r (clamped to the children's shell). The class is the
//      cell's as the ray's level sees it: a leaf cell, except a parent's
//      ray inside a covered cell in the substep of its arrival (the
//      composite density) and a ray in a ghost cell outside its level (the
//      parent's cell, a leaf).
//   F  (moments) per distance class, per density class, weighted by the
//      absorbed photons w: sum w, w f, w cos, w (cos known), w (cos < 0),
//      w (f > 0.5); f = |F| / N of the group sums before the absorption
//      (|F| / (c-hat E) in the paper's notation), cos between F and the
//      direction from the nearest source to the cell. The nearest source of
//      a cell beyond 8 base cells is searched only for overdensity > 100
//      (brute force over the catalogue).
#pragma once

#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "radray/simulation.hpp"

namespace radray::absdiag {

constexpr int kLev = 4, kDist = 6, kDen = 5, kRbin = 8, kSS = 28, kCand = 4;
constexpr double kReach = 8.0;  // base cells: the largest distance class edge

inline int den_class(double delta) {
  return delta < 10 ? 0 : delta < 50 ? 1 : delta < 100 ? 2 : delta < 1000 ? 3 : 4;
}
inline int dist_class(bool src, double d) { return src ? 0 : d <= 1 ? 1 : d <= 2 ? 2 : d <= 4 ? 3 : d <= kReach ? 4 : 5; }
inline int r_bin(double r) { return r < 1 ? 0 : r < 2 ? 1 : r < 4 ? 2 : r < 8 ? 3 : r < 16 ? 4 : r < 32 ? 5 : r < 64 ? 6 : 7; }
inline int ss_bin(double delta) {
  if (!(delta > 0)) return 0;
  const int b = static_cast<int>(std::floor((std::log10(delta) + 1.0) * 4.0));
  return std::min(std::max(b, 0), kSS - 1);
}
inline int lev_slot(int lev) { return lev < kLev ? lev : kLev - 1; }
// the class code the rays read in cast_3 (a float component beside TF)
inline float ray_code(double delta, bool src) { return static_cast<float>(den_class(delta) + (src ? kDen : 0)); }

// One thread's sums since the last report (doubles only: reduced as one array)
struct Slab {
  double cell[kLev][kDist][kDen][4];
  double ss[kLev][kSS][4];
  double ray[kDen][2][kRbin];
  double flux[kDist][kDen][6];
  double emit[kLev];
};
constexpr int kSlabN = static_cast<int>(sizeof(Slab) / sizeof(double));

// The sources' positions (base cells) and, per base cell, the up to kCand
// sources nearest to its centre within kReach + 1 cells
struct SrcMap {
  int N = 0;
  std::vector<double> x;           // 3 per source
  std::vector<std::int32_t> cand;  // kCand per base cell, -1 = none
  std::size_t nsrc() const { return x.size() / 3; }
  double wrap(double d) const {
    const double h = 0.5 * N;
    return d > h ? d - N : d < -h ? d + N : d;
  }
  void build(const Simulation& s) {
    N = static_cast<int>(s.cfg.Nrt);
    x.clear();
    if (!s.rt_sources.empty()) {
      for (const auto& q : s.rt_sources)
        if (q.L > 0)
          for (int d = 0; d < 3; ++d) x.push_back(q.x[d]);
    } else {  // no catalogue (test problems): the centres of the source cells
      for (const std::int64_t gc : s.rt.src_cell) {
        x.push_back(static_cast<double>(gc % N) + 0.5);
        x.push_back(static_cast<double>((gc / N) % N) + 0.5);
        x.push_back(static_cast<double>(gc / (static_cast<std::int64_t>(N) * N)) + 0.5);
      }
    }
    const std::size_t nc = static_cast<std::size_t>(N) * N * N;
    cand.assign(nc * kCand, -1);
    std::vector<float> cd(nc * kCand, 1e30f);
    const int R = std::min(static_cast<int>(kReach) + 2, N / 2);
    const double rmax = kReach + 1.0;
    for (std::size_t is = 0; is < nsrc(); ++is) {
      const double* p = &x[3 * is];
      const int c0[3] = {static_cast<int>(std::floor(p[0])), static_cast<int>(std::floor(p[1])),
                         static_cast<int>(std::floor(p[2]))};
      for (int dk = -R; dk <= R; ++dk)
        for (int dj = -R; dj <= R; ++dj)
          for (int di = -R; di <= R; ++di) {
            const int i = ((c0[0] + di) % N + N) % N, j = ((c0[1] + dj) % N + N) % N, k = ((c0[2] + dk) % N + N) % N;
            const double ex = wrap(i + 0.5 - p[0]), ey = wrap(j + 0.5 - p[1]), ez = wrap(k + 0.5 - p[2]);
            const float d = static_cast<float>(std::sqrt(ex * ex + ey * ey + ez * ez));
            if (d > rmax) continue;
            const std::size_t o = (static_cast<std::size_t>(k) * N + j) * N + i;
            float* dd = &cd[o * kCand];
            std::int32_t* cc = &cand[o * kCand];
            if (!(d < dd[kCand - 1])) continue;
            int q = kCand - 1;
            for (; q > 0 && dd[q - 1] > d; --q) {
              dd[q] = dd[q - 1];
              cc[q] = cc[q - 1];
            }
            dd[q] = d;
            cc[q] = static_cast<std::int32_t>(is);
          }
    }
  }
  // the vector from source is to the point p (base cells), its length
  double to(std::size_t is, const double p[3], double e[3]) const {
    double d2 = 0;
    for (int d = 0; d < 3; ++d) {
      e[d] = wrap(p[d] - x[3 * is + d]);
      d2 += e[d] * e[d];
    }
    return std::sqrt(d2);
  }
  // the nearest of the base cell's candidates: false if it has none
  bool near(const double p[3], double& dist, double e[3]) const {
    if (N == 0) return false;
    const int i = std::min(std::max(static_cast<int>(p[0]), 0), N - 1), j = std::min(std::max(static_cast<int>(p[1]), 0), N - 1),
              k = std::min(std::max(static_cast<int>(p[2]), 0), N - 1);
    const std::int32_t* cc = &cand[((static_cast<std::size_t>(k) * N + j) * N + i) * kCand];
    bool found = false;
    dist = 1e30;
    for (int q = 0; q < kCand && cc[q] >= 0; ++q) {
      double t[3];
      const double d = to(static_cast<std::size_t>(cc[q]), p, t);
      if (d < dist) {
        dist = d;
        for (int a = 0; a < 3; ++a) e[a] = t[a];
        found = true;
      }
    }
    return found;
  }
  // every source (the dense cells far from any source)
  bool brute(const double p[3], double& dist, double e[3]) const {
    bool found = false;
    dist = 1e30;
    for (std::size_t is = 0; is < nsrc(); ++is) {
      double t[3];
      const double d = to(is, p, t);
      if (d < dist) {
        dist = d;
        for (int a = 0; a < 3; ++a) e[a] = t[a];
        found = true;
      }
    }
    return found;
  }
};

struct State {
  std::vector<Slab> th;  // per thread
  long long nsub[kLev] = {};
  double emit_cum = 0, abs_cum = 0;
  // the moments' own counters since the last report (globally reduced
  // values, the same on every rank): the photons injected, those lost to
  // the redshift, those the realizability clamp of the reflux created
  double injected = 0, lost = 0, clamp = 0;
  SrcMap map;
  int map_step = -1;
};
inline State& st() {
  static State s;
  return s;
}
inline Slab& slab() {
  State& S = st();
  if (S.th.empty()) {
#ifdef _OPENMP
    S.th.resize(static_cast<std::size_t>(omp_get_max_threads()));
#else
    S.th.resize(1);
#endif
    for (auto& t : S.th) std::memset(static_cast<void*>(&t), 0, sizeof(Slab));
  }
#ifdef _OPENMP
  const std::size_t it = static_cast<std::size_t>(omp_get_thread_num());
  return S.th[it < S.th.size() ? it : 0];
#else
  return S.th[0];
#endif
}
// call outside parallel regions before the threads use slab()
inline void ensure() { (void)slab(); }

// the sources' map of this hydro step (every rank; once per step)
inline void prep(const Simulation& s) {
  ensure();
  State& S = st();
  if (S.map_step == s.clk.istep && S.map.N > 0) return;
  S.map.build(s);
  S.map_step = s.clk.istep;
}

// One leaf cell after its physics. p: the cell centre in base cells; w: the
// cell's share of the box; ion, absorbed, rec per H atom of the box.
// Returns the distance class.
inline int add_cell(int lev, const double p[3], double delta, bool src, double xHI, double gammaHI, double ion,
                    double absorbed, double rec, double w, double* dist_out = nullptr, double* dir_out = nullptr,
                    bool* have_dir = nullptr) {
  Slab& b = slab();
  const SrcMap& M = st().map;
  const int L = lev_slot(lev), kd = den_class(delta);
  double dist = 1e30, e[3] = {0, 0, 0};
  bool found = M.near(p, dist, e);
  // a dense cell far from every source: the search over the catalogue (only
  // when the direction is asked for)
  if (!found && have_dir && delta >= 100 && absorbed > 0) found = M.brute(p, dist, e);
  const int dc = dist_class(src, found ? dist : 1e30);
  double* c = b.cell[L][dc][kd];
  c[0] += ion;
  c[1] += absorbed;
  c[2] += rec;
  c[3] += w;
  double* q = b.ss[L][ss_bin(delta)];
  q[0] += w;
  if (xHI > 0.5) q[1] += w;
  q[2] += w * xHI;
  if (!(xHI > 0.5)) q[3] += w * gammaHI;
  if (dist_out) *dist_out = dist;
  if (have_dir) {
    *have_dir = found && dist > 0;
    if (*have_dir && dir_out)
      for (int a = 0; a < 3; ++a) dir_out[a] = e[a] / dist;
  }
  return dc;
}

// the moments: the flux of a cell that absorbed w photons
inline void add_flux(int dc, double delta, double w, double f, bool have_cos, double cosv) {
  if (!(w > 0)) return;
  double* q = slab().flux[dc][den_class(delta)];
  q[0] += w;
  q[1] += w * f;
  if (have_cos) {
    q[2] += w * cosv;
    q[3] += w;
    if (cosv < 0) q[4] += w;
  }
  if (f > 0.5) q[5] += w;
}

// the rays: a ray of travelled distance r (base cells) lost a photons in a
// cell of class code (ray_code)
inline void add_ray(float code, double r, double a) {
  const int c = static_cast<int>(code);
  if (c < 0 || c >= 2 * kDen) return;
  slab().ray[c % kDen][c / kDen][r_bin(r)] += a;
}

inline void add_emit(int lev, double e) { slab().emit[lev_slot(lev)] += e; }
inline void add_nsub(int lev) { st().nsub[lev_slot(lev)] += 1; }

// Sum over the threads and the ranks, print on the I/O rank, reset.
// Collective. inflight: the photons in flight per H (global), < 0 if unknown.
inline void report(const char* tag, const Simulation& s, int nlev, double inflight) {
  ensure();
  State& S = st();
  Slab tot;
  std::memset(static_cast<void*>(&tot), 0, sizeof tot);
  double* t = reinterpret_cast<double*>(&tot);
  for (auto& th : S.th) {
    const double* a = reinterpret_cast<const double*>(&th);
    for (int i = 0; i < kSlabN; ++i) t[i] += a[i];
    std::memset(static_cast<void*>(&th), 0, sizeof(Slab));
  }
  amrex::ParallelDescriptor::ReduceRealSum(t, kSlabN);
  if (amrex::ParallelDescriptor::IOProcessor()) {
    nlev = std::min(nlev, kLev);
    double E = 0, A = 0;
    for (int l = 0; l < nlev; ++l) {
      E += tot.emit[l];
      for (int d = 0; d < kDist; ++d)
        for (int k = 0; k < kDen; ++k) A += tot.cell[l][d][k][1];
    }
    S.emit_cum += E;
    S.abs_cum += A;
    std::fprintf(stderr, "rt_absorb %s H %d %.5f %d %zu %.8e %.8e %.8e %.8e %.8e %.8e\n", tag, s.clk.istep,
                 s.clk.redshift, nlev, S.map.nsrc(), E, A, inflight, S.injected, S.lost, S.clamp);
    for (int l = 0; l < nlev; ++l) {
      const double ns = S.nsub[l] > 0 ? static_cast<double>(S.nsub[l]) : 1.0;
      std::fprintf(stderr, "rt_absorb %s C %d %d %lld %.8e", tag, s.clk.istep, l, S.nsub[l], tot.emit[l]);
      for (int d = 0; d < kDist; ++d)
        for (int k = 0; k < kDen; ++k) {
          const double* c = tot.cell[l][d][k];
          std::fprintf(stderr, " %.6e %.6e %.6e %.6e", c[0], c[1], c[2], c[3] / ns);
        }
      std::fprintf(stderr, "\nrt_absorb %s S %d %d", tag, s.clk.istep, l);
      for (int b = 0; b < kSS; ++b) {
        const double* q = tot.ss[l][b];
        std::fprintf(stderr, " %.5e %.5e %.5e %.5e", q[0] / ns, q[1] / ns, q[2] / ns, q[3] / ns);
      }
      std::fprintf(stderr, "\n");
    }
    const bool rays = std::strcmp(tag, "rays") == 0;
    if (rays) {
      std::fprintf(stderr, "rt_absorb %s R %d", tag, s.clk.istep);
      for (int k = 0; k < kDen; ++k)
        for (int sc = 0; sc < 2; ++sc)
          for (int r = 0; r < kRbin; ++r) std::fprintf(stderr, " %.6e", tot.ray[k][sc][r]);
      std::fprintf(stderr, "\n");
    } else {
      std::fprintf(stderr, "rt_absorb %s F %d", tag, s.clk.istep);
      for (int d = 0; d < kDist; ++d)
        for (int k = 0; k < kDen; ++k)
          for (int q = 0; q < 6; ++q) std::fprintf(stderr, " %.6e", tot.flux[d][k][q]);
      std::fprintf(stderr, "\n");
    }
    std::fflush(stderr);
  }
  for (int l = 0; l < kLev; ++l) S.nsub[l] = 0;
  S.injected = S.lost = S.clamp = 0;
}

}  // namespace radray::absdiag
