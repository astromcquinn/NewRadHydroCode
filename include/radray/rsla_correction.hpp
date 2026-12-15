// Correction rays for the reduced speed of light (docs/rsla_correction.md).
// New, not in the original; off by default (rsla_correction = 0), and then
// nothing here runs.
//
// The method is that of C. Cain, "An exact correction for the reduced speed
// of light approximation in ray-tracing simulations of reionization"
// (preprint, 2026; supplied by the user). With u the radiation field at the
// true speed of light c and u_B the field the code transports at
// c_hat = c_reduced * c (whose absorption rate is c_hat kappa u_B),
//
//   u = (c_hat/c) u_B + D,
//   dD/dt + c n.grad D = -c kappa D + d/dt[(1 - c_hat/c) u_B],
//
// without approximation, and the true absorption rate is
// c_hat kappa u_B + c kappa D. D is carried by a second population of rays,
// the correction rays, which move at c (K = c dt / dx RT cells per substep),
// carry signed photon counts, are never split, and are merged by direction
// in every cell on every substep.
//
// One substep with rsla_correction = 1 (rt_tools.cpp calls the hooks):
//   rt_step_1 (unchanged): the reduced-c rays deposit in rt_grid.
//   rsla_step_1: sample (1 - c_hat/c) times that deposit (photons per
//     group, photons * frequency per group, photon-weighted direction);
//     at the end of each interval of rsla_nsample substeps turn the change
//     of the interval means into the emission of the next interval; cast it
//     on 12 rotated HEALPix directions with monopole + dipole weights;
//     merge the correction rays of each cell by direction; deposit them
//     along their K-cell paths and add the (signed) deposit to rt_grid.
//   rt_step_2 (unchanged): the physics sees the sum of both populations.
//   rsla_step_2: cell groups whose sum was below the photon minimum (or
//     negative) did no physics; there both populations are attenuated by
//     the lagged optical depth instead of being deleted.
//   rt_step_3 (unchanged): the reduced-c rays are attenuated and moved.
//   rsla_step_3: the same for the correction rays, K cells.
//   post_rt -> rsla_post: the correction rays are redshifted (per time: they
//     move at c).
//
// Determinism: every pass is either per cell / per ray (independent
// iterations), an integer (fixed-point) sum, or a sum in a fixed order, so
// the results do not depend on the thread count.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "radray/config.hpp"
#include "radray/constants.hpp"

namespace radray {

struct Simulation;

// Parses rsla_correction, rsla_nsample, rsla_extrap, rsla_limiter,
// rsla_rotate, rsla_debt, rsla_deposit, rsla_nside_merge, rsla_fmin; false
// for any other key.
bool set_rsla_param(Config& c, const std::string& key, const std::string& val);
// Throws for a combination the correction does not support.
void check_rsla_param(const Config& c);

// One correction ray: 17 floats. a = signed photons per group (units of
// rt_grid%ngam), e = signed photons * frequency [eV] per group, n0 = the
// sum of |a| when it was cast (summed over merged rays); n0 < 0 marks a
// ray that has been removed.
struct DRay {
  float x[3], dx[3];
  float a[kNfreq], e[kNfreq];
  float n0;
};

// The moments sampled per cell: photons (5), photons * frequency (5),
// photon-weighted direction summed over the groups (3)
constexpr int kRslaNw = 2 * kNfreq + 3;

struct RslaState {
  std::vector<DRay> rays;             // sorted by cell after the merge
  std::vector<std::vector<DRay>> slab;  // merge output per k-plane
  // Sampling (kRslaNw floats per RT cell): the sum of the current interval,
  // the mean of the previous one, the previous change (for rsla_extrap) and
  // the emission per substep of the current interval
  std::vector<float> wacc, wprev, dwprev, pend;
  bool have_prev = false, have_dprev = false, pending = false;
  int nacc = 0;                // substeps in wacc
  std::uint64_t rot_key = 0;   // keys the rotation of this interval's casts
  std::int64_t nwindow = 0;    // closed intervals
  // The correction rays' deposit of the current substep, fixed point: a (5)
  // and e (5) per cell
  std::vector<std::int64_t> dfx;
  // Bit q: group q of the cell did no physics although correction rays
  // deposited there (the sum was below ngam_min)
  std::vector<std::uint8_t> flag;
  // rsla_debt = 1: the sum of the deposits of a group that was below the
  // photon minimum (usually negative), carried to the cell's next substep:
  // a (5) and e (5) per cell
  std::vector<float> debt;
  // merge scratch
  std::vector<std::int64_t> start, perm;
  std::vector<std::int64_t> rcell;

  // This substep
  double chat_frac = 1;  // c_hat / c
  double K = 1;          // RT cells a correction ray moves per substep
  // Budget since the start, in photons per <nH> per RT cell volume summed
  // over the box (signed unless noted). cast - absorbed - removed -
  // redshifted = in flight up to rounding.
  struct Budget {
    double cast = 0, cast_abs = 0;  // emitted (signed, and sum of |.|)
    double absorbed = 0;            // taken from the rays by the cells
    double removed = 0;             // what removed rays still carried
    double redshifted = 0;          // lost below the HI edge
    double clipped = 0;             // negative cell sums dropped (rsla_debt = 0)
    double debt = 0;                // negative cell sums carried (now, rsla_debt = 1)
    // the sampled (1 - c_hat/c) u_B of the last complete interval and its
    // last change: cast = wsum + rsla_extrap * dwsum when every interval's
    // emission has been cast (the telescoping sum)
    double wsum = 0, dwsum = 0;
    double inflight = 0;            // carried by the live rays (last substep)
    std::int64_t nray = 0, nray_max = 0, ncast = 0, nflag = 0;
  } bud;
  double t_sample = 0, t_merge = 0, t_deposit = 0, t_trace = 0;
};

void rsla_init(Simulation& s);
void rsla_step_1(Simulation& s);  // after rt_step_1
void rsla_step_2(Simulation& s);  // after rt_step_2
void rsla_step_3(Simulation& s);  // after rt_step_3
void rsla_post(Simulation& s);    // in post_rt
// One line for ray.log / stdout
std::string rsla_summary(const Simulation& s);

// The path of a ray through the RT grid: calls f(cell, dl) for every cell
// crossing of the path of length len (in RT cells, any real value) from x0
// along the unit vector dx, in order; cell is the 0-based linear index
// (i fastest) and dl the crossing length. Crossings shorter than seg_min
// are skipped, as in rrk::ray_segment. f returns false to stop.
template <class F>
inline void rsla_walk(const double x0[3], const double dx[3], double len, int N, double seg_min,
                      F&& f);

}  // namespace radray

#include <cmath>

namespace radray {

template <class F>
inline void rsla_walk(const double x0[3], const double dx[3], double len, int N, double seg_min,
                      F&& f) {
  const double eps = 1e-6;
  double l = 0;
  // at most 3 faces per cell of path, plus the ends
  const int nmax = 3 * static_cast<int>(std::ceil(len)) + 8;
  for (int n = 0; n < nmax && len - l > seg_min; ++n) {
    double x[3];
    for (int d = 0; d < 3; ++d) x[d] = x0[d] + l * dx[d];
    double dl = len - l;
    for (int d = 0; d < 3; ++d) {
      if (std::fabs(dx[d]) > eps) {
        double ds;
        if (dx[d] < 0) {
          ds = std::floor(x[d]) - x[d];
          if (ds > -eps) ds = -1;
        } else {
          ds = std::ceil(x[d]) - x[d];
          if (ds < +eps) ds = +1;
        }
        dl = std::min(dl, ds / dx[d]);
      }
    }
    if (dl >= seg_min) {
      std::int64_t idx[3];
      for (int d = 0; d < 3; ++d) {
        const double xm = x[d] + 0.5 * dl * dx[d];
        std::int64_t i = static_cast<std::int64_t>(std::floor(xm)) % N;
        if (i < 0) i += N;
        idx[d] = i;
      }
      if (!f(idx[0] + N * (idx[1] + N * idx[2]), dl)) return;
    }
    l += dl;
  }
}

}  // namespace radray
