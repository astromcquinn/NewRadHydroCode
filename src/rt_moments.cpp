// Moment-based radiative transfer (rt_moments.hpp, docs/rt_moments.md).
//
// Reading guide (the equations and the scheme are in rt_moments.hpp):
//   set_rt_method_param ...   the params.txt keys of the moment RT and its closures
//   otvet_kernel, compute_otvet_tensor
//                             the thin OTVET tensor h = P / tr P from the sources
//                             (direct sum, or the FFT of src/rt_moments_fft.cpp)
//   moment_init, moment_prep  the state; once per hydro step the tensor (thin, or
//                             the screen / cone / split of otvet_closure.hpp)
//   transport_group           one GLF subcycle of one group (mk::flux_cell and
//                             mk::glf_cell, kernels/moment_cell.hpp)
//   moment_step_1             the rt_step_1 of the moments: calc_rt_1, the source
//                             injection (moment_inject: before or after the
//                             transport), moment_nsub subcycles per group, then the
//                             deposit for radiative_physics (ngam = N, nu*ngam = E,
//                             dx = the sum over groups of F)
//   moment_step_3             the rt_step_3: N, F, E scaled by photo_cell's fgam
//   moment_redshift           post_rt: the group spectra redshifted cell by cell
// The photon budget (injected, absorbed, lost) is kept in photons per H atom of
// the box, like rt_stat%ngam, and written to ray.log after each hydro step.
#include "radray/rt_moments.hpp"
#include "radray/otvet_closure.hpp"
#include "radray/recomb_rad.hpp"
#include "radray/rsla_correction.hpp"
#include "radray/rt_tensor_diag.hpp"
#include "radray/kernels/moment_cell.hpp"
#include "radray/kernels/rt_cell.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "radray/constants.hpp"
#include "radray/fortran.hpp"
#include "radray/parallel.hpp"
#include "radray/ray_tracing.hpp"
#include "radray/rt_rates.hpp"

namespace radray {

using namespace pc;
using namespace cp;

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------

bool set_rt_method_param(Config& c, const std::string& key, const std::string& val) {
  if (set_recomb_param(c, key, val)) return true;         // recomb_rad.hpp
  if (set_rsla_param(c, key, val)) return true;           // rsla_correction.hpp
  if (set_otvet_closure_param(c, key, val)) return true;  // otvet_closure.hpp
  if (key == "rt_method") {
    if (val == "rays")
      c.rt_method = RTMethod::Rays;
    else if (val == "m1" || val == "M1")
      c.rt_method = RTMethod::M1;
    else if (val == "otvet" || val == "OTVET")
      c.rt_method = RTMethod::OTVET;
    else
      throw std::runtime_error("rt_method must be rays, m1 or otvet");
    return true;
  }
  if (key == "moment_nsub") {
    c.moment_nsub = std::stoi(val);
    if (c.moment_nsub < 3) throw std::runtime_error("moment_nsub must be >= 3 (3-D Courant limit)");
    return true;
  }
  if (key == "moment_order") {
    c.moment_order = std::stoi(val);
    if (c.moment_order != 1 && c.moment_order != 2) throw std::runtime_error("moment_order must be 1 or 2");
    return true;
  }
  if (key == "moment_inject") {
    c.moment_inject = std::stoi(val);
    if (c.moment_inject < 0 || c.moment_inject > 2) throw std::runtime_error("moment_inject must be 0, 1 or 2");
    return true;
  }
  if (key == "otvet_tensor") {
    if (val == "auto" || val == "0")
      c.otvet_tensor = 0;
    else if (val == "direct" || val == "1")
      c.otvet_tensor = 1;
    else if (val == "fft" || val == "2")
      c.otvet_tensor = 2;
    else
      throw std::runtime_error("otvet_tensor must be auto, direct or fft");
    return true;
  }
  return false;
}

void copy_rt_method(const Config& from, Config& to) {
  to.rt_method = from.rt_method;
  to.moment_nsub = from.moment_nsub;
  to.otvet_tensor = from.otvet_tensor;
  to.moment_inject = from.moment_inject;
  to.moment_order = from.moment_order;
  to.otvet_closure = from.otvet_closure;
  to.otvet_split = from.otvet_split;
  to.otvet_screen_lambda = from.otvet_screen_lambda;
  to.otvet_cone_nside = from.otvet_cone_nside;
  to.otvet_cone_coarse = from.otvet_cone_coarse;
  to.otvet_cone_rc = from.otvet_cone_rc;
  to.otvet_cone_taucap = from.otvet_cone_taucap;
  to.otvet_cone_smax = from.otvet_cone_smax;
  to.otvet_cone_budget = from.otvet_cone_budget;
  to.otvet_cone_blend = from.otvet_cone_blend;
  to.otvet_background = from.otvet_background;
  to.otvet_background_fix = from.otvet_background_fix;
  copy_recomb_param(from, to);
  // rsla_correction.hpp
  to.rsla_correction = from.rsla_correction;
  to.rsla_nsample = from.rsla_nsample;
  to.rsla_extrap = from.rsla_extrap;
  to.rsla_limiter = from.rsla_limiter;
  to.rsla_rotate = from.rsla_rotate;
  to.rsla_debt = from.rsla_debt;
  to.rsla_deposit = from.rsla_deposit;
  to.rsla_nside_merge = from.rsla_nside_merge;
  to.rsla_fmin = from.rsla_fmin;
  check_otvet_closure_param(to);
}

const char* rt_method_name(RTMethod m) {
  switch (m) {
    case RTMethod::Rays: return "rays";
    case RTMethod::M1: return "m1";
    case RTMethod::OTVET: return "otvet";
  }
  return "?";
}

std::string rt_method_summary(const Config& c) {
  std::string s = std::string("rt_method = ") + rt_method_name(c.rt_method);
  if (use_moments(c)) {
    s += " (moment_nsub = " + std::to_string(c.moment_nsub);
    if (c.rt_method == RTMethod::OTVET)
      s += std::string(", otvet_tensor = ") +
           (c.otvet_tensor == 0 ? "auto" : c.otvet_tensor == 1 ? "direct" : "fft");
    if (c.moment_inject != 1) s += ", moment_inject = " + std::to_string(c.moment_inject);
    if (c.moment_order != 1) s += ", moment_order = " + std::to_string(c.moment_order);
    const std::string cl = otvet_closure_summary(c);  // otvet_closure.hpp
    if (!cl.empty()) s += ", " + cl;
    s += ")";
  }
  // recomb_rad.hpp; printed only when not the original's case B
  if (c.recomb_case_A) s += ", recomb_case = A";
  if (c.recomb_rad_lines) s += ", recomb_rad_lines = 1";
  if (c.recomb_rad && use_moments(c))
    s += ", recomb_rad = 1 (every cell emits into the moments)";
  else if (c.recomb_rad)
    s += ", recomb_rad = 1 (nside " + std::to_string(c.recomb_rad_nside) + ", block " +
         std::to_string(c.recomb_rad_block) + ", pool " + std::to_string(c.recomb_rad_pool).substr(0, 4) + ")";
  return s;
}

// ---------------------------------------------------------------------------
// OTVET tensor
// ---------------------------------------------------------------------------

namespace {
// 1/r0^2 of the source cell itself (r0 = half a cell): an isotropic tensor
// that dominates the neighbours (weight 1 at one cell).
constexpr double kSelfWeight = 4.0;

inline int min_image(int d, int N) {
  d %= N;
  if (d < 0) d += N;
  if (2 * d > N) d -= N;
  return d;  // (-N/2, N/2]
}

struct SrcCell {
  int i, j, k;  // 0-based
  double L;
};

std::vector<SrcCell> source_cells(const RTGrid& G, const Units& u) {
  std::vector<SrcCell> v;
  for (int k = 0; k < G.N; ++k)
    for (int j = 0; j < G.N; ++j)
      for (int i = 0; i < G.N; ++i) {
        const std::int64_t c = G.cell(i + 1, j + 1, k + 1);
        if (static_cast<double>(G.sfr[c]) > u.sfr_min && G.Luv[c] > 0)
          v.push_back({i, j, k, static_cast<double>(G.Luv[c])});
      }
  return v;
}
}  // namespace

void otvet_kernel(int N, int dx, int dy, int dz, double K[6]) {
  if (dx == 0 && dy == 0 && dz == 0) {
    K[0] = K[1] = K[2] = kSelfWeight / 3;
    K[3] = K[4] = K[5] = 0;
    return;
  }
  const double x = dx, y = dy, z = dz;
  const double r2 = (x * x + y * y) + z * z;
  const double w = 1 / (r2 * r2);
  const bool tx = 2 * std::abs(dx) == N, ty = 2 * std::abs(dy) == N, tz = 2 * std::abs(dz) == N;
  K[0] = w * x * x;
  K[1] = w * y * y;
  K[2] = w * z * z;
  K[3] = (tx || ty) ? 0.0 : w * x * y;
  K[4] = (tx || tz) ? 0.0 : w * x * z;
  K[5] = (ty || tz) ? 0.0 : w * y * z;
}

int compute_otvet_tensor(const RTGrid& G, const Units& u, int method, std::vector<float>& h,
                         std::int64_t* nsrc_out) {
  const int N = G.N;
  const std::int64_t nc = G.ncell;
  h.assign(6 * nc, 0.0f);
  const std::vector<SrcCell> src = source_cells(G, u);
  if (nsrc_out) *nsrc_out = static_cast<std::int64_t>(src.size());
  if (method == 0)
    method = (!otvet_fft_available() ||
              static_cast<double>(src.size()) * static_cast<double>(nc) <= 2.7e8)
                 ? 1
                 : 2;
  if (method == 2 && !otvet_fft_available())
    throw std::runtime_error("otvet_tensor = fft: built without FFTW3f");

  auto store = [&](std::int64_t c, const double P[6]) {
    const double tr = (P[0] + P[1]) + P[2];
    float* hc = &h[6 * c];
    if (!(tr > 0)) {
      hc[0] = hc[1] = hc[2] = static_cast<float>(1.0 / 3);
      hc[3] = hc[4] = hc[5] = 0;
      return;
    }
    for (int m = 0; m < 6; ++m) hc[m] = static_cast<float>(P[m] / tr);
  };

  if (src.empty()) {
    for (std::int64_t c = 0; c < nc; ++c) {
      const double P[6] = {0, 0, 0, 0, 0, 0};
      store(c, P);
    }
    return method;
  }

  if (method == 1) {
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (int k = 0; k < N; ++k)
      for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
          double P[6] = {0, 0, 0, 0, 0, 0}, K[6];
          for (const SrcCell& s : src) {
            otvet_kernel(N, min_image(i - s.i, N), min_image(j - s.j, N), min_image(k - s.k, N),
                         K);
            for (int m = 0; m < 6; ++m) P[m] += s.L * K[m];
          }
          store(G.cell(i + 1, j + 1, k + 1), P);
        }
    return 1;
  }

  // FFT: normalise the luminosities (the ratio P/trP does not depend on it)
  double Lmax = 0;
  for (const SrcCell& s : src) Lmax = std::max(Lmax, s.L);
  std::vector<double> rho(nc, 0.0);
  for (const SrcCell& s : src) rho[G.cell(s.i + 1, s.j + 1, s.k + 1)] += s.L / Lmax;
  std::array<std::vector<double>, 6> P;
  otvet_fft_convolve(N, rho, P);
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) {
    const double Pc[6] = {P[0][c], P[1][c], P[2][c], P[3][c], P[4][c], P[5][c]};
    store(c, Pc);
  }
  return 2;
}

// ---------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------

void moment_init(Simulation& s) {
  if (s.moments && s.moments->N == s.cfg.Nrt) return;
  auto m = std::make_shared<MomentState>();
  m->N = s.cfg.Nrt;
  m->ncell = s.cfg.Nrtc;
  const std::int64_t n = kNfreq * m->ncell;
  for (auto* v : {&m->n, &m->fx, &m->fy, &m->fz, &m->e}) v->assign(n, 0.0f);
  s.moments = m;
}

namespace {
// The rt_grid fields of cell c as the kernels' pointer view
rrk::CellRef grid_ref(RTGrid& G, std::int64_t c) {
  rrk::CellRef r;
  r.rhog = &G.rhog[c];
  r.fHI = &G.fHI[c];
  r.fHeI = &G.fHeI[c];
  r.fHeII = &G.fHeII[c];
  r.temp = &G.temp[c];
  r.Luv = &G.Luv[c];
  r.sfr = &G.sfr[c];
  r.dx = G.dx_p(c);
  r.gamma = G.gamma_p(c);
  r.lambda = G.lambda_p(c);
  r.nu = G.nu_p(c);
  r.ngam = G.ngam_p(c);
  r.fgam = G.fgam_p(c);
  r.tau = G.tau_p(c);
  return r;
}

// Photons injected into group g per unit Luv per substep, in the units of N
// (the injection of moment_step_1)
inline double inject_per_L(const Simulation& s, int g) {
  return fResc * pop2_init[g] * s.clk.dtsec_rt / s.units.vol_rt / s.units.nH_avg;
}

// The OTVET tensor of the hydro step: the original thin tensor, or an
// alternative closure (otvet_closure.hpp)
void otvet_update_tensor(Simulation& s) {
  MomentState& M = *s.moments;
  const OtvetClosureParams p = otvet_closure_params(s.cfg);
  if (!p.active()) {
    M.tensor_method = compute_otvet_tensor(s.rt, s.units, s.cfg.otvet_tensor, M.h, &M.nsrc);
    M.ndir.clear();
    return;
  }
  const RTGrid& G = s.rt;
  const Units& u = s.units;
  const std::int64_t nc = G.ncell;
  OtvetClosureIn in;
  in.N = G.N;
  for (int k = 0; k < G.N; ++k)
    for (int j = 0; j < G.N; ++j)
      for (int i = 0; i < G.N; ++i) {
        const std::int64_t c = G.cell(i + 1, j + 1, k + 1);
        if (static_cast<double>(G.sfr[c]) > u.sfr_min && G.Luv[c] > 0)
          in.src.push_back({i, j, k, static_cast<double>(G.Luv[c])});
      }
  M.nsrc = static_cast<std::int64_t>(in.src.size());
  const SigmaTable sig = photoion_sigma(freq_init);
  for (int g = 0; g < kNfreq; ++g) {
    in.q[g] = inject_per_L(s, g);
    in.sigma18[g] = sig[0][g] * 1e18;
  }
  // the solution's Gamma-weighted photons per cell
  std::vector<double> nw(nc, 0.0);
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) {
    double t = 0;
    for (int g = 0; g < kNfreq; ++g) t += in.sigma18[g] * static_cast<double>(M.n[g * nc + c]);
    nw[c] = t;
  }
  in.nw = nw.data();
  // HI column per cell (1e-18 cm^-2), as calc_rt_1's tau
  std::vector<float> col;
  if (p.closure == 2) {
    col.assign(nc, 0.0f);
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (std::int64_t c = 0; c < nc; ++c) {
      const double nH = static_cast<double>(G.rhog[c]) * u.rhob_avg * XHy / mH_cgs;
      col[c] = static_cast<float>(nH * static_cast<double>(G.fHI[c]) * u.len_rt * 1e-18);
    }
    in.col = col.data();
  }
  std::vector<float> xion;
  if (p.closure == 2) {
    xion.assign(nc, 0.0f);
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (std::int64_t c = 0; c < nc; ++c) xion[c] = 1.0f - G.fHI[c];
    in.xion = xion.data();
  }
  OtvetClosureOut out;
  otvet_closure_tensor(p, s.cfg.otvet_tensor, in, out);
  M.h = std::move(out.h);
  M.ndir = std::move(out.ndir);
  M.tensor_method = p.closure == 0 ? 0 : 2;
  M.closure_lambda = out.lambda;
  M.closure_lam_x = out.lam_x;
  M.closure_ratio = out.ratio;
  M.closure_seconds = out.seconds;
  if (s.raylog)
    *s.raylog << " OTVET      : " << otvet_closure_summary(s.cfg) << "; lambda "
              << static_cast<float>(out.lambda) << " lambda_x " << static_cast<float>(out.lam_x)
              << " N_dir/N " << static_cast<float>(out.ratio) << " sources " << M.nsrc << " "
              << static_cast<float>(out.seconds) << " s\n";
}
}  // namespace

namespace {
// otvet_background = ga01: the background field, allocated on first use
void bg_alloc(MomentState& M) {
  if (!M.bn.empty()) return;
  const std::int64_t n = kNfreq * M.ncell;
  for (auto* v : {&M.bn, &M.bfx, &M.bfy, &M.bfz, &M.be}) v->assign(n, 0.0f);
}

// otvet_background = ga01: Lambda_g = exp(-kGa01Path N_rt <tau_cell,g>)
// (Gnedin & Abel 2001 eq. 17, Lambda_nu = exp(-<kappa_nu> L) with the
// volume mean of the opacity), tau_cell,g as calc_rt_1 computes it, the
// mean in plane order; or otvet_background_fix
void ga01_lambda(Simulation& s) {
  MomentState& M = *s.moments;
  const RTGrid& G = s.rt;
  const Units& u = s.units;
  const int N = M.N;
  const std::int64_t nc = M.ncell;
  const SigmaTable sig = photoion_sigma(freq_init);
  std::vector<double> part(static_cast<std::size_t>(N) * kNfreq, 0.0);
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (int k = 0; k < N; ++k) {
    double t[kNfreq] = {};
    const std::int64_t c0 = static_cast<std::int64_t>(k) * N * N;
    for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(N) * N; ++c) {
      const double rhog = static_cast<double>(G.rhog[c]) * u.rhob_avg;
      const double nH = rhog * XHy / mH_cgs;
      const double nHe = rhog * YHe / mHe_cgs;
      const double nHI = nH * static_cast<double>(G.fHI[c]);
      const double nHeI = nHe * static_cast<double>(G.fHeI[c]);
      const double nHeII = nHe * static_cast<double>(G.fHeII[c]);
      for (int g = 0; g < kNfreq; ++g) {
        const double sm = ((0.0 + nHI * sig[0][g]) + nHeI * sig[1][g]) + nHeII * sig[2][g];
        t[g] += static_cast<double>(static_cast<float>(sm * u.len_rt));
      }
    }
    for (int g = 0; g < kNfreq; ++g) part[static_cast<std::size_t>(k) * kNfreq + g] = t[g];
  }
  for (int g = 0; g < kNfreq; ++g) {
    double t = 0;
    for (int k = 0; k < N; ++k) t = t + part[static_cast<std::size_t>(k) * kNfreq + g];
    M.bg_tau[g] = t / static_cast<double>(nc);
    M.bg_lambda[g] = s.cfg.otvet_background_fix >= 0 ? s.cfg.otvet_background_fix
                                                     : std::exp(-kGa01Path * N * M.bg_tau[g]);
  }
  M.bg_ready = true;
  if (s.raylog) {
    *s.raylog << " Background : ga01 Lambda";
    for (int g = 0; g < kNfreq; ++g) *s.raylog << " " << static_cast<float>(M.bg_lambda[g]);
    *s.raylog << " <tau_cell>";
    for (int g = 0; g < kNfreq; ++g) *s.raylog << " " << static_cast<float>(M.bg_tau[g]);
    *s.raylog << "\n";
  }
}
}  // namespace

void moment_prep(Simulation& s) {
  moment_init(s);
  MomentState& M = *s.moments;
  if (s.cfg.rt_method == RTMethod::OTVET) {
    otvet_update_tensor(s);
  } else {
    M.h.clear();
  }
  if (s.cfg.otvet_background) {
    bg_alloc(M);
    ga01_lambda(s);
  }
}

double moment_photons_total(const Simulation& s) {
  if (!s.moments) return 0;
  const MomentState& M = *s.moments;
  double t = 0;
  for (std::int64_t c = 0; c < M.ncell; ++c) t = t + mk::photons_cell(&M.n[c], M.ncell);
  if (!M.bn.empty())
    for (std::int64_t c = 0; c < M.ncell; ++c) t = t + mk::photons_cell(&M.bn[c], M.ncell);
  return t;
}

// ---------------------------------------------------------------------------
// Transport
// ---------------------------------------------------------------------------

namespace {

// The arrays of group g of one field: the local field (M.n..M.e) or, with
// otvet_background = ga01, the background (M.bn..M.be)
struct GroupField {
  float *n, *fx, *fy, *fz, *e;
};
GroupField group_field(MomentState& M, int g, bool bg) {
  const std::int64_t o = g * M.ncell;
  if (bg) return {&M.bn[o], &M.bfx[o], &M.bfy[o], &M.bfz[o], &M.be[o]};
  return {&M.n[o], &M.fx[o], &M.fy[o], &M.fz[o], &M.e[o]};
}

// One GLF subcycle of one group with Courant number C (periodic box; the
// per-cell arithmetic is mk::flux_cell and mk::glf_cell, moment_cell.hpp)
void transport_group(MomentState& M, const GroupField& f, mk::Closure cl, double C, const float* ndir,
                     double qg) {
  const int N = M.N;
  const std::int64_t nc = M.ncell;
  float* n = f.n;
  float* fx = f.fx;
  float* fy = f.fy;
  float* fz = f.fz;
  float* e = f.e;
  // Per cell: P (xx, yy, zz, xy, xz, yz) and the E fluxes nu F (x, y, z)
  float* P = M.P.data();
  const bool tensor = cl == mk::Closure::Otvet || cl == mk::Closure::Split;

#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) {
    const double nd = cl == mk::Closure::Split ? qg * static_cast<double>(ndir[c]) : 0.0;
    mk::flux_cell(cl, n[c], fx[c], fy[c], fz[c], e[c], tensor ? &M.h[6 * c] : nullptr, nd, &P[9 * c]);
  }

  float* nn = M.nn.data();
  float* nfx = M.nfx.data();
  float* nfy = M.nfy.data();
  float* nfz = M.nfz.data();
  float* ne = M.ne.data();
  const std::int64_t sj = N, sk = static_cast<std::int64_t>(N) * N;

#pragma omp parallel for schedule(static) if (par::worth(nc))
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
        const float* v[5] = {n, fx, fy, fz, e};
        float out[5];
        mk::glf_cell([&](int q, int p) { return v[q][st[p]]; }, [&](int p, int m) { return P[9 * st[p] + m]; }, C, out);
        nn[c] = out[0];
        nfx[c] = out[1];
        nfy[c] = out[2];
        nfz[c] = out[3];
        ne[c] = out[4];
      }
    }
  }
  // copy back in parallel (5 arrays of N^3: serial, this dominated at 256^3)
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (int k = 0; k < N; ++k) {
    const std::int64_t a = k * sk, b = a + sk;
    std::copy(nn + a, nn + b, n + a);
    std::copy(nfx + a, nfx + b, fx + a);
    std::copy(nfy + a, nfy + b, fy + a);
    std::copy(nfz + a, nfz + b, fz + a);
    std::copy(ne + a, ne + b, e + a);
  }
}

}  // namespace

// moment_order = 2 (rt_moments.hpp)
void moment_transport2(int N, float* U[5], int closure, const float* h, const float* ndir, double qg, double C,
                       std::vector<float>& work) {
  const mk::Closure cl = static_cast<mk::Closure>(closure);
  const std::int64_t sj = N, sk = static_cast<std::int64_t>(N) * N, nc = sk * N;
  if (work.size() != static_cast<std::size_t>(15 * nc)) work.assign(15 * nc, 0.0f);
  float* A[5];
  float* B[5];
  float* G[5];
  for (int q = 0; q < 5; ++q) {
    A[q] = &work[q * nc];
    B[q] = &work[(5 + q) * nc];
    G[q] = &work[(10 + q) * nc];
  }
  const bool tensor = cl == mk::Closure::Otvet || cl == mk::Closure::Split;
  const bool split = cl == mk::Closure::Split;
  // the stage: out = in - C sum_d (Phi_d(i+1/2) - Phi_d(i-1/2)), realizable
  auto stage = [&](float* const in[5], float* const out[5]) {
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (int k = 0; k < N; ++k) {
      const std::int64_t a = k * sk, b = a + sk;
      for (int q = 0; q < 5; ++q) std::copy(in[q] + a, in[q] + b, out[q] + a);
    }
    const std::int64_t strd[3] = {1, sj, sk};
    for (int d = 0; d < 3; ++d) {
      const std::int64_t sd = strd[d];
      // G = Phi_d at the face i+1/2 of every cell
#pragma omp parallel for schedule(static) if (par::worth(nc))
      for (int k = 0; k < N; ++k)
        for (int j = 0; j < N; ++j)
          for (int i = 0; i < N; ++i) {
            const std::int64_t c = i + j * sj + k * sk;
            const int x = d == 0 ? i : d == 1 ? j : k;
            // the cells i-1, i, i+1, i+2 along d (periodic)
            const std::int64_t p[4] = {c + (x == 0 ? N - 1 : -1) * sd, c, c + (x == N - 1 ? 1 - N : 1) * sd,
                                       c + (x >= N - 2 ? 2 - N : 2) * sd};
            float V[5][4];
            for (int q = 0; q < 5; ++q)
              for (int m = 0; m < 4; ++m) V[q][m] = in[q][p[m]];
            float o[5];
            mk::muscl_flux(cl, d, V, tensor ? &h[6 * p[1]] : nullptr, tensor ? &h[6 * p[2]] : nullptr,
                           split ? qg * static_cast<double>(ndir[p[1]]) : 0.0,
                           split ? qg * static_cast<double>(ndir[p[2]]) : 0.0, o);
            for (int q = 0; q < 5; ++q) G[q][c] = o[q];
          }
#pragma omp parallel for schedule(static) if (par::worth(nc))
      for (int k = 0; k < N; ++k)
        for (int j = 0; j < N; ++j)
          for (int i = 0; i < N; ++i) {
            const std::int64_t c = i + j * sj + k * sk;
            const int x = d == 0 ? i : d == 1 ? j : k;
            const std::int64_t l = c + (x == 0 ? N - 1 : -1) * sd;
            for (int q = 0; q < 5; ++q)
              out[q][c] = static_cast<float>(static_cast<double>(out[q][c]) -
                                             C * (static_cast<double>(G[q][c]) - static_cast<double>(G[q][l])));
          }
    }
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (std::int64_t c = 0; c < nc; ++c) mk::realizable_cell(out[0][c], out[1][c], out[2][c], out[3][c], out[4][c]);
  };
  stage(U, A);
  stage(A, B);
  // the average of two realizable states is realizable (a convex set)
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c)
    for (int q = 0; q < 5; ++q)
      U[q][c] = static_cast<float>(0.5 * (static_cast<double>(U[q][c]) + static_cast<double>(B[q][c])));
}

namespace {

// rt_tensor_diag.hpp: the Gamma_HI-weighted moments N, F and D N of the
// state after the transport, D = the closure used (OTVET h or M1)
void moment_tensor_diag(const MomentState& M, TensorDiag& T, bool otvet, const float* ndir,
                        const double* qg) {
  const std::int64_t nc = M.ncell;
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) {
    double nu[kNfreq], sig[3][kNfreq];
    bool any = false;
    for (int g = 0; g < kNfreq; ++g) {
      const std::int64_t i = g * nc + c;
      nu[g] = M.n[i] > 0 ? static_cast<double>(M.e[i]) / M.n[i] : 0.0;
      any = any || M.n[i] > 0;
    }
    double* S = &T.acc[10 * c];
    if (any) rrk::photoion_sigma(nu, sig);
    for (int g = 0; g < kNfreq && any; ++g) {
      const std::int64_t i = g * nc + c;
      const double Ng = M.n[i];
      if (!(Ng > 0)) continue;
      const double w = sig[0][g] * 1e18;
      double Q[6];
      if (otvet && ndir) {
        mk::otvet_split_pressure(Ng, qg[g] * static_cast<double>(ndir[c]), &M.h[6 * c], Q);
      } else if (otvet) {
        for (int m = 0; m < 6; ++m) Q[m] = Ng * static_cast<double>(M.h[6 * c + m]);
      } else {
        mk::m1_pressure(Ng, M.fx[i], M.fy[i], M.fz[i], Q);
      }
      S[0] += w * Ng;
      S[1] += w * M.fx[i];
      S[2] += w * M.fy[i];
      S[3] += w * M.fz[i];
      for (int m = 0; m < 6; ++m) S[4 + m] += w * Q[m];
    }
    // otvet_background = ga01: the background field, D = I/3, weighted at
    // its own mean frequency
    if (M.bn.empty()) continue;
    bool anyb = false;
    for (int g = 0; g < kNfreq; ++g) {
      const std::int64_t i = g * nc + c;
      nu[g] = M.bn[i] > 0 ? static_cast<double>(M.be[i]) / M.bn[i] : 0.0;
      anyb = anyb || M.bn[i] > 0;
    }
    if (!anyb) continue;
    rrk::photoion_sigma(nu, sig);
    for (int g = 0; g < kNfreq; ++g) {
      const std::int64_t i = g * nc + c;
      const double Ng = M.bn[i];
      if (!(Ng > 0)) continue;
      const double w = sig[0][g] * 1e18;
      S[0] += w * Ng;
      S[1] += w * M.bfx[i];
      S[2] += w * M.bfy[i];
      S[3] += w * M.bfz[i];
      for (int m = 0; m < 3; ++m) S[4 + m] += w * Ng / 3;
    }
  }
}

// Sum of per-plane partial sums in plane order (thread-count independent)
template <class F>
double plane_sum(int N, F&& plane) {
  std::vector<double> part(N, 0.0);
#pragma omp parallel for schedule(static) if (par::worth(static_cast<long long>(N) * N * N))
  for (int k = 0; k < N; ++k) part[k] = plane(k);
  double t = 0;
  for (int k = 0; k < N; ++k) t = t + part[k];
  return t;
}

}  // namespace

// ---------------------------------------------------------------------------
// Substep
// ---------------------------------------------------------------------------

void moment_step_1(Simulation& s) {
  double tw = wall_seconds();
  auto lap = [&](double& t) {
    const double now = wall_seconds();
    t += now - tw;
    tw = now;
  };
  s.timers.substeps += 1;
  moment_init(s);
  MomentState& M = *s.moments;
  RTGrid& G = s.rt;
  const Units& u = s.units;
  const int Nrt = s.cfg.Nrt;
  const std::int64_t nc = G.ncell;

  // Initialize RT and ray variables (rt_stat(1), ray_stat(1)) as rt_step_1
  {
    RTStat& t = s.rt_stat;
    t.dtau = 0;
    t.ngam = {};
    t.nion = {};
    t.ncol = {};
    t.nrec = {};
    t.nrab = {};
    t.gamma = {};
    t.lambda = {};
    t.nsfill = 0;
    t.ngfill = 0;
    RayStat& r = s.rays.stat;
    r.ncst1 = r.ncst2 = r.nmrg1 = r.nmrg2 = r.nspl1 = r.nspl2 = r.ndel1 = 0;
  }

  // calc_rt_1 (with the B3/B4 fixes: dx reset and tau in every cell; tau is
  // a diagnostic here, the moment solver does not read it)
  const SigmaTable sig = photoion_sigma(freq_init);
  double sigd[3][kNfreq];
  for (int sp = 0; sp < 3; ++sp)
    for (int q = 0; q < kNfreq; ++q) sigd[sp][q] = sig[sp][q];
#pragma omp parallel for schedule(static) if (par::worth(nc))
  for (std::int64_t c = 0; c < nc; ++c) mk::calc_rt_1_cell(grid_ref(G, c), u, sigd);
  lap(s.timers.calc_rt1);

  // Sources and recombination photons (moment_inject = 0: before the
  // transport, the original order; 1: after it, so that photo_cell absorbs
  // them in the cell that emitted them before they move on; 2: after it,
  // the sources' photons spread over their first cell of travel, the source
  // cell and its neighbours, with the outward flux: mk::inject_first_cell)
  // otvet_background = ga01: the photons injected per group this substep
  // (sources and recombination photons, summed over cells), for the box
  // mean s_g of the transfer to the background
  const bool ga01 = s.cfg.otvet_background != 0;
  if (ga01) {
    bg_alloc(M);
    if (!M.bg_ready) ga01_lambda(s);
  }
  std::array<double, kNfreq> sg{};
  auto inject = [&]() {
    // Sources: the photons ray_source emits, into the source cell, isotropic
    double inj = 0;
    // The source cells of each z plane, in cell order (the scan is threaded;
    // going through the planes in order gives the cells in ascending index)
    const std::int64_t np2 = static_cast<std::int64_t>(Nrt) * Nrt;
    std::vector<std::vector<std::int64_t>> src(static_cast<std::size_t>(Nrt));
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (int k = 0; k < Nrt; ++k) {
      auto& v = src[static_cast<std::size_t>(k)];
      for (std::int64_t c = k * np2; c < (k + 1) * np2; ++c)
        if (static_cast<double>(G.sfr[c]) > u.sfr_min) v.push_back(c);
    }
    // moment_inject = 2: the photons added by z plane, summed in plane order
    // (the AMReX level has the same sum on any number of ranks)
    std::vector<double> part(s.cfg.moment_inject == 2 ? static_cast<std::size_t>(Nrt) : 0, 0.0);
    if (s.cfg.moment_inject == 2) {
      // Neighbouring sources share cells, and a cell's result depends on the
      // order of its shares (float sums, each followed by the realizability
      // clamp). The reference order is the sources in ascending cell index,
      // each one's groups, each group's 27 offsets. A thread takes one
      // receiving z plane and adds only the shares that land in it, from the
      // sources of the planes below, of and above it in that order, so every
      // cell and every plane sum sees the reference order: the result is the
      // same for any thread count, and that of a serial loop over the sources.
      static const mk::FirstCell W = mk::first_cell_weights();
      // otvet_background = ga01 needs each source's photons per group, summed
      // over its offsets in order: the shares are kept until the planes are done
      std::vector<std::size_t> first(static_cast<std::size_t>(Nrt) + 1, 0);
      for (int k = 0; k < Nrt; ++k)
        first[static_cast<std::size_t>(k) + 1] = first[static_cast<std::size_t>(k)] + src[static_cast<std::size_t>(k)].size();
      std::vector<double> share(ga01 ? first[static_cast<std::size_t>(Nrt)] * kNfreq * 27 : 0);
#pragma omp parallel for schedule(dynamic) if (par::worth(nc))
      for (int kk = 0; kk < Nrt; ++kk) {
        int sp[3] = {(kk - 1 + Nrt) % Nrt, kk, (kk + 1) % Nrt};
        std::sort(sp, sp + 3);
        const int nsp = static_cast<int>(std::unique(sp, sp + 3) - sp);
        double pk = 0;
        for (int a = 0; a < nsp; ++a) {
          const auto& v = src[static_cast<std::size_t>(sp[a])];
          for (std::size_t is = 0; is < v.size(); ++is) {
            const std::int64_t c = v[is];
            const int ci = static_cast<int>(c % Nrt), cj = static_cast<int>((c / Nrt) % Nrt);
            for (int g = 0; g < kNfreq; ++g) {
              const double q = mk::source_photons_group(static_cast<double>(G.Luv[c]), s.clk.dtsec_rt, u, g);
              const std::int64_t og = g * nc;
              for (int o = 0; o < 27; ++o) {
                if ((sp[a] + (o / 9 - 1) + Nrt) % Nrt != kk) continue;
                const int ii = (ci + (o % 3 - 1) + Nrt) % Nrt, jj = (cj + ((o / 3) % 3 - 1) + Nrt) % Nrt;
                const std::int64_t t = og + ii + static_cast<std::int64_t>(Nrt) * (jj + static_cast<std::int64_t>(Nrt) * kk);
                const double d = mk::first_cell_add(W, o, q, freq_init[g], M.n[t], M.fx[t], M.fy[t], M.fz[t], M.e[t]);
                pk += d;
                if (ga01) share[((first[static_cast<std::size_t>(sp[a])] + is) * kNfreq + g) * 27 + o] = d;
              }
            }
          }
        }
        part[static_cast<std::size_t>(kk)] = pk;
      }
      if (ga01)
        for (std::size_t is = 0; is < first[static_cast<std::size_t>(Nrt)]; ++is)
          for (int g = 0; g < kNfreq; ++g) {
            double t = 0;
            for (int o = 0; o < 27; ++o) t += share[(is * kNfreq + g) * 27 + o];
            sg[g] += t;
          }
    } else {
      for (int k = 0; k < Nrt; ++k)
        for (const std::int64_t c : src[static_cast<std::size_t>(k)]) {
          double add[kNfreq];
          mk::inject_cell(static_cast<double>(G.Luv[c]), s.clk.dtsec_rt, u, &M.n[c], &M.e[c], nc, inj,
                          ga01 ? add : nullptr);
          if (ga01)
            for (int g = 0; g < kNfreq; ++g) sg[g] += add[g];
        }
    }
    for (double p : part) inj = inj + p;
    M.injected += inj / s.cfg.nrtcr;

    // recomb_rad = 1 (recomb_rad.hpp): the ground-state recombination photons
    // photo_cell counted in the last substep, emitted isotropically where they
    // were made (every cell is in launch mode, i.e. case A; no blocks, no pool)
    if (s.recomb && s.recomb->active()) {
      RecombState& Rc = *s.recomb;
      if (ga01)
        for (int g = 0; g < kNfreq; ++g)
          sg[g] += plane_sum(Nrt, [&](int k) {
            double t = 0;
            const std::int64_t c0 = static_cast<std::int64_t>(k) * Nrt * Nrt;
            for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(Nrt) * Nrt; ++c) {
              const std::size_t kb = static_cast<std::size_t>(c) * kNfreq + g;
              if (Rc.ngam[kb] > 0) t += static_cast<double>(Rc.ngam[kb]);
            }
            return t;
          });
      const double rec = plane_sum(Nrt, [&](int k) {
        double t = 0;
        const std::int64_t c0 = static_cast<std::int64_t>(k) * Nrt * Nrt;
        for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(Nrt) * Nrt; ++c)
          for (int g = 0; g < kNfreq; ++g) {
            const std::size_t kb = static_cast<std::size_t>(c) * kNfreq + g;
            if (!(Rc.ngam[kb] > 0)) continue;
            const std::int64_t i = g * nc + c;
            const float n0 = M.n[i];
            M.n[i] = static_cast<float>(static_cast<double>(n0) + static_cast<double>(Rc.ngam[kb]));
            M.e[i] = static_cast<float>(static_cast<double>(M.e[i]) + static_cast<double>(Rc.egam[kb]));
            t += static_cast<double>(M.n[i]) - static_cast<double>(n0);
            Rc.ngam[kb] = 0;
            Rc.egam[kb] = 0;
          }
        return t;
      });
      M.injected += rec / s.cfg.nrtcr;
      Rc.launched += rec / s.cfg.nrtcr;
    }

    // otvet_background = ga01 (docs/otvet_background.md section 4a): every
    // cell moves T_g = min(N_L,g, Lambda_g s_g) photons to the background,
    // s_g the box mean of this substep's injection: G&A eq. 17's uniform
    // source Lambda S of the background in absolute variables, clipped
    // where their local field would go negative
    if (ga01) {
      for (int g = 0; g < kNfreq; ++g) {
        const double T = M.bg_lambda[g] * (sg[g] / static_cast<double>(nc));
        if (!(T > 0)) continue;
        const std::int64_t o = g * nc;
        const double moved = plane_sum(Nrt, [&](int k) {
          double t = 0;
          const std::int64_t c0 = o + static_cast<std::int64_t>(k) * Nrt * Nrt;
          for (std::int64_t i = c0; i < c0 + static_cast<std::int64_t>(Nrt) * Nrt; ++i)
            t += mk::ga01_transfer(M.n[i], M.fx[i], M.fy[i], M.fz[i], M.e[i], M.bn[i], M.be[i], T);
          return t;
        });
        M.bg_moved += moved / s.cfg.nrtcr;
      }
    }
  };
  if (s.cfg.moment_inject == 0) inject();

  // Transport: moment_nsub GLF subcycles of Courant number 1/moment_nsub
  // (one cell of light travel per RT substep)
  if (M.P.size() != static_cast<std::size_t>(9 * nc)) {
    M.P.assign(9 * nc, 0.0f);
    for (auto* v : {&M.nn, &M.nfx, &M.nfy, &M.nfz, &M.ne}) v->assign(nc, 0.0f);
  }
  const bool otvet = s.cfg.rt_method == RTMethod::OTVET;
  if (otvet && M.h.size() != static_cast<std::size_t>(6 * nc)) otvet_update_tensor(s);
  // otvet_split = 1: N_dir,g = q_g ndir (otvet_closure.hpp)
  const float* ndir = (otvet && !M.ndir.empty()) ? M.ndir.data() : nullptr;
  std::array<double, kNfreq> qg{};
  for (int g = 0; g < kNfreq; ++g) qg[g] = ndir ? inject_per_L(s, g) : 0.0;
  const int nsub = s.cfg.moment_nsub;
  const double C = 1.0 / nsub;
  const mk::Closure cl = !otvet ? mk::Closure::M1 : ndir ? mk::Closure::Split : mk::Closure::Otvet;
  // moment_order = 2: positivity needs half the first-order Courant number
  const bool order2 = s.cfg.moment_order == 2;
  if (order2 && nsub < 6) throw std::runtime_error("moment_order = 2 needs moment_nsub >= 6");
  auto transport = [&](const GroupField& f, mk::Closure c, const float* nd, double q) {
    if (order2) {
      float* U[5] = {f.n, f.fx, f.fy, f.fz, f.e};
      moment_transport2(M.N, U, static_cast<int>(c), M.h.empty() ? nullptr : M.h.data(), nd, q, C, M.w2);
    } else {
      transport_group(M, f, c, C, nd, q);
    }
  };
  for (int g = 0; g < kNfreq; ++g) {
    const float* ng = &M.n[g * nc];
    bool any = false;
    for (std::int64_t c = 0; c < nc && !any; ++c) any = ng[c] > 0;
    if (!any) continue;
    const GroupField f = group_field(M, g, false);
    for (int it = 0; it < nsub; ++it) transport(f, cl, ndir, qg[g]);
  }
  // otvet_background = ga01: the background field, isotropic tensor
  if (ga01)
    for (int g = 0; g < kNfreq; ++g) {
      const float* bg = &M.bn[g * nc];
      bool any = false;
      for (std::int64_t c = 0; c < nc && !any; ++c) any = bg[c] > 0;
      if (!any) continue;
      const GroupField f = group_field(M, g, true);
      for (int it = 0; it < nsub; ++it) transport(f, mk::Closure::Iso, nullptr, 0.0);
    }
  if (s.cfg.moment_inject >= 1) inject();
  lap(s.timers.trace1);
  if (s.tdiag && s.tdiag->acc) moment_tensor_diag(M, *s.tdiag, otvet, ndir, qg.data());  // diagnostic

  // Deposit for radiative_physics: ngam = N, nu = E (= nu*ngam, divided by
  // ngam in radiative_physics), dx = sum over groups of F
  // (otvet_background = ga01: of both fields)
  if (ga01) {
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (std::int64_t c = 0; c < nc; ++c)
      mk::deposit_cell2(&M.n[c], &M.e[c], &M.fx[c], &M.fy[c], &M.fz[c], &M.bn[c], &M.be[c], &M.bfx[c],
                        &M.bfy[c], &M.bfz[c], nc, grid_ref(G, c));
  } else {
#pragma omp parallel for schedule(static) if (par::worth(nc))
    for (std::int64_t c = 0; c < nc; ++c)
      mk::deposit_cell(&M.n[c], &M.e[c], &M.fx[c], &M.fy[c], &M.fz[c], nc, grid_ref(G, c));
  }
  (void)Nrt;
  lap(s.timers.sync);
}

void moment_step_3(Simulation& s) {
  const double tw0 = wall_seconds();
  MomentState& M = *s.moments;
  const RTGrid& G = s.rt;
  const int N = M.N;
  const std::int64_t nc = M.ncell;
  const bool bg = !M.bn.empty();
  const double absorbed = plane_sum(N, [&](int k) {
    double t = 0;
    const std::int64_t c0 = static_cast<std::int64_t>(k) * N * N;
    for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(N) * N; ++c)
      for (int g = 0; g < kNfreq; ++g) {
        const std::int64_t i = g * nc + c;
        if (M.n[i] == 0) continue;
        t += mk::absorb_group(M.n[i], M.e[i], M.fx[i], M.fy[i], M.fz[i], G.fgam[c * kNfreq + g]);
      }
    // otvet_background = ga01: the background shares the cell's fgam
    if (bg)
      for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(N) * N; ++c)
        for (int g = 0; g < kNfreq; ++g) {
          const std::int64_t i = g * nc + c;
          if (M.bn[i] == 0) continue;
          t += mk::absorb_group(M.bn[i], M.be[i], M.bfx[i], M.bfy[i], M.bfz[i], G.fgam[c * kNfreq + g]);
        }
    return t;
  });
  M.absorbed += absorbed / s.cfg.nrtcr;
  s.timers.trace3 += wall_seconds() - tw0;
}

void moment_redshift(Simulation& s) {
  if (!s.moments) return;
  MomentState& M = *s.moments;
  const int N = M.N;
  const std::int64_t nc = M.ncell;
  // (a - da)/a, or per distance with redshift_per_distance (cosmology.hpp)
  const double fscale = redshift_fscale(s.cfg, s.clk);
  const RedshiftTable T = make_redshift_table();
  const double ngam_min = s.units.ngam_min;
  const double lost = plane_sum(N, [&](int k) {
    double t = 0;
    const std::int64_t c0 = static_cast<std::int64_t>(k) * N * N;
    for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(N) * N; ++c) {
      double l = 0;
      if (mk::redshift_cell(T, fscale, ngam_min, &M.n[c], &M.e[c], &M.fx[c], &M.fy[c], &M.fz[c], nc, l)) t += l;
    }
    // otvet_background = ga01: the background, separately
    if (!M.bn.empty())
      for (std::int64_t c = c0; c < c0 + static_cast<std::int64_t>(N) * N; ++c) {
        double l = 0;
        if (mk::redshift_cell(T, fscale, ngam_min, &M.bn[c], &M.be[c], &M.bfx[c], &M.bfy[c], &M.bfz[c], nc, l))
          t += l;
      }
    return t;
  });
  M.lost += lost / s.cfg.nrtcr;
  if (s.raylog)
    *s.raylog << " Moments    : in flight " << static_cast<float>(moment_photons_total(s) / s.cfg.nrtcr)
              << " injected " << static_cast<float>(M.injected) << " absorbed "
              << static_cast<float>(M.absorbed) << " lost " << static_cast<float>(M.lost)
              << "\n";
  if (s.raylog && !M.bn.empty()) {
    double b = 0;
    for (std::int64_t c = 0; c < nc; ++c) b = b + mk::photons_cell(&M.bn[c], nc);
    *s.raylog << " Background : in flight " << static_cast<float>(b / s.cfg.nrtcr) << " moved "
              << static_cast<float>(M.bg_moved) << " (both included above)\n";
  }
  if (s.raylog && s.recomb && s.recomb->active())
    *s.raylog << " Recomb     : emitted " << static_cast<float>(s.recomb->launched)
              << " (included in injected)\n";
}

}  // namespace radray
