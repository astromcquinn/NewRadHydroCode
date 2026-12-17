// The AMReX backend of the PM gravity (pm_backend = amrex; docs/stage_e_pm.md):
// one PM step (link, density, Poisson solve, kick) on one uniform AMReX
// level of the PM mesh, MPI + OpenMP, with the particle and cell arithmetic
// of the serial port (include/radray/kernels/pm_kernels.hpp). Stage E2 of
// docs/framework_decision.md section 6.
//
//   * particles  ParticleContainerPureSoA<9, 0>: AMReX position = the centre
//                of the particle's home mesh cell (link_dm's cell), id = the
//                host index ip, SoA reals = the position in DM-grid units
//                and the velocity (the original's float xv_dm);
//   * cells      FabArray<BaseFab<float>> pot (density, then the potential;
//                3 ghost layers for the 4-point gradient), frc (the mesh
//                force, 3 components, 1 ghost layer: the CIC reach), gas
//                (u(5) + v(3) or e on the gas grid, the mesh BoxArray
//                coarsened by pm_refine, no ghosts);
//   * deposits   FabArray<BaseFab<Long>> acc: the CIC mass in int64 fixed
//                point (2^-kDensBits), per-thread buffers of the grown box,
//                then SumBoundary (exact, associative);
//   * sums       the kick statistics arms and vrms in 128-bit fixed point,
//                amax and vmax as maxima; all reductions are integers or
//                maxima, so the result is bitwise identical for any rank
//                count, box size and thread count;
//   * Poisson    amrex_pm_fft = pencil (default): 1-D FFTW transforms per
//                pencil on z- and y-slab layouts moved with ParallelCopy
//                (every line gets the same plan whatever the layout: rank-
//                and thread-independent); amrex: amrex::FFT::R2C.
//
// Stage E2's MPI model: the hydro and the RT hold the full state on every
// rank, so the level copies the host state in at the start of the step
// (every rank creates the particles of its own boxes from s.xv and fills
// its gas boxes from u_gas/v_gas) and gathers the results back onto every
// rank at the end (the kicked velocities into s.xv, the kicked gas into
// u_gas/v_gas: each rank writes its own cells into a zeroed array, then an
// MPI bitwise-OR all-reduce; exact). The level holds no state between
// steps, so checkpoints and restarts are the host's.
//
// Stage G (pm_level_solve = 1, docs/stage_g.md): with a refined gas
// hierarchy the particles live on the finest level covering them (one
// ParticleContainer with the hierarchy's levels, Redistribute by level),
// every level deposits its own particles and gas on its own mesh (the
// level's gas boxes refined by pm_refine, dx = 2^-l level-0 mesh cells),
// the deposits are restricted onto the parents (so level 0 sees all the
// mass), level 0 keeps the FFT and each refined level solves
// lap phi = (2a/3)(rho - mean) with AMReX's MLMG (MLPoisson, Dirichlet
// values from the parent's potential, a fixed number of V-cycles, the
// smoother as the bottom solver: every operation is per cell, so the solve
// is bitwise rank-independent), then the 4-point gradient and the kicks on
// each level. See FineMesh below.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <AMReX.H>
#include <AMReX_FFT.H>
#include <AMReX_FabArray.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuComplex.H>
#include <AMReX_MLMG.H>
#include <AMReX_MLPoisson.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParticleLocator.H>
#include <AMReX_Particles.H>
#include <AMReX_iMultiFab.H>
#include <fftw3.h>
#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

#include "exact_sum.hpp"
#include "gas_state.hpp"
#include "box_components.hpp"
#include "pm_subcycle.hpp"
#include "radray/constants.hpp"
#include "radray/fortran.hpp"
#include "radray/kernels/hydro_mh.hpp"
#include "radray/kernels/pm_kernels.hpp"
#include "radray/pm.hpp"
#include "radray/pm_backend.hpp"
#include "radray/rt_backend.hpp"

namespace radray {

namespace {

namespace ax = amrex;
using ax::Long;
using FFab = ax::FabArray<ax::BaseFab<float>>;
using LFab = ax::FabArray<ax::BaseFab<Long>>;
using CFab = ax::FabArray<ax::BaseFab<ax::GpuComplex<float>>>;
// 3 positions (the home cell) + x(3) + v(3) + the star's mass and formation
// scale factor (0 for dark matter; with zoom_levels = 1 the mass component
// of a dark-matter particle is its class weight, dm_mass_of); one int: the
// type (0 dark matter, 1 a star of the sink, docs/stage_f.md section 2)
using PC = ax::ParticleContainerPureSoA<11, 1>;
using PTD = PC::ParticleTileType::ParticleTileDataType;
constexpr int kX = 3, kV = 6, kM = 9, kA = 10;  // SoA real components
constexpr int kNR = 11;                        // (their number)
constexpr int kType = 0;                       // SoA int component

static_assert(std::is_same_v<ax::ParticleReal, float>, "build AMReX with AMReX_PARTICLES_PRECISION=SINGLE");
static_assert(sizeof(Long) == 8, "int64 accumulators");
static_assert(sizeof(ax::GpuComplex<float>) == sizeof(fftwf_complex), "complex layout");

// The CIC mass in int64 fixed point: resolution 2^-38 = 3.6e-12 (below the
// float resolution of any density above 2^-14), range 2^25 = 3.4e7 per
// cell (the densest cell of a 1024^3 run holds ~1e5 particles of mass
// ~0.8 in mesh units).
constexpr int kDensBits = 38;
// The kick statistics (diagnostics: arms = sum |f|^2 over the particles,
// vrms = sum |v|^2) in 128-bit fixed point: resolution 2^-56 = 1.4e-17,
// range 2^71.
constexpr int kStatBits = 56;
// (exact_sum.hpp)
using xs::allreduce_i128;
using xs::from_fx128;
using xs::i128;
using xs::to_fx128;

inline Long to_fx(double x, int bits) { return static_cast<Long>(std::floor(std::ldexp(x, bits) + 0.5)); }

// The mass of a dark-matter particle: the run's particle mass, times the
// particle's class weight when it carries one (zoom_levels = 1: the mass
// component kM holds the class mass relative to the base particle's, 8^-l;
// 0, the single-mass run, leaves the mass untouched)
AMREX_FORCE_INLINE double dm_mass_of(double mass, float mk) { return mk == 0.0f ? mass : mass * static_cast<double>(mk); }

// In-place bitwise OR of an array over all ranks (exact gather of disjoint
// pieces: every rank holds its own values and zeros elsewhere).
void allreduce_bor(float* data, std::size_t n) {
  if (ax::ParallelDescriptor::NProcs() == 1) return;
  auto* u = reinterpret_cast<std::uint32_t*>(data);
  const std::size_t chunk = std::size_t(1) << 28;
  for (std::size_t off = 0; off < n; off += chunk) {
    const int cnt = static_cast<int>(std::min(chunk, n - off));
    MPI_Allreduce(MPI_IN_PLACE, u + off, cnt, MPI_UINT32_T, MPI_BOR, ax::ParallelDescriptor::Communicator());
  }
}

// Wrapped global 0-based index g -> its periodic image nearest to the home
// index h
inline int near_image(int g, int h, int N) {
  int d = g - h;
  if (2 * d > N) d -= N;
  else if (2 * d < -N) d += N;
  return h + d;
}

double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

#ifdef AMREX_USE_OMP
inline int nthreads_max() { return omp_get_max_threads(); }
inline int thread_id() { return omp_get_thread_num(); }
#else
inline int nthreads_max() { return 1; }
inline int thread_id() { return 0; }
#endif

struct Timers {
  double prep = 0, drift = 0, deposit = 0, sumbnd = 0, fft = 0, force = 0, kick_dm = 0, kick_gas = 0, gather = 0;
  double d_fine = 0, k_fine = 0;  // pm_gas_levels: the refined levels' deposit and kick (+ average-down)
  double sync = 0, d_lev = 0, solve = 0, f_lev = 0, k_lev = 0;  // pm_level_solve: the refined levels
  double pk = 0;  // amrex_pk = level
  double g_vwrite = 0, g_vred = 0, g_vcopy = 0, g_gas = 0, g_pot = 0, p_locate = 0, p_fill = 0;
  // pm_level_subcycle: the openings, the deposits, level 0's FFTs and the
  // refined levels' solves inside the hydro calls, the kicks, drifts and
  // reassignments; the solves, the particles moved to level 0 by a
  // reassignment, the virtual drifts dropped (beyond the deposit's ghosts)
  double s_open = 0, s_dep = 0, s_dep0 = 0, s_fft = 0, s_solve = 0, s_kick = 0, s_drift = 0, s_regroup = 0;
  Long s_solves = 0, s_fft_n = 0, s_to0 = 0, s_unpred = 0;
  Long steps = 0;
};

// ---------------------------------------------------------------------------
// The pencil FFT: real (N^3) <-> half-complex ((N/2+1) x N x N) with 1-D
// FFTW transforms, one plan per direction, executed line by line
// (FFTW_ESTIMATE | FFTW_UNALIGNED, howmany = 1, single-threaded plans), so
// every line gets exactly the same arithmetic whatever the rank and thread
// layout. The x and y transforms run on z-slabs (full x and y per box), the
// z transform on y-slabs; the two layouts are connected by ParallelCopy.
// ---------------------------------------------------------------------------
struct PencilFFT {
  int N = 0, H = 0;
  ax::BoxArray baz_r, baz_c, bay_c;  // z-slabs (real, complex), y-slabs (complex)
  ax::DistributionMapping dmz, dmy;
  FFab rz;
  CFab cz, cy;
  fftwf_plan p_r2c = nullptr, p_c2r = nullptr, p_fwd = nullptr, p_bwd = nullptr;

  explicit PencilFFT(int n) : N(n), H(n / 2) {
    const int nranks = ax::ParallelDescriptor::NProcs();
    const ax::Box rdom(ax::IntVect(0), ax::IntVect(N - 1));
    const ax::Box cdom(ax::IntVect(0), ax::IntVect(H, N - 1, N - 1));
    const int slab = std::max(1, (N + nranks - 1) / nranks);
    baz_r = ax::BoxArray(rdom);
    baz_r.maxSize(ax::IntVect(N, N, slab));
    baz_c = ax::BoxArray(cdom);
    baz_c.maxSize(ax::IntVect(H + 1, N, slab));
    bay_c = ax::BoxArray(cdom);
    bay_c.maxSize(ax::IntVect(H + 1, slab, N));
    dmz = ax::DistributionMapping(baz_r);
    dmy = ax::DistributionMapping(bay_c);
    rz.define(baz_r, dmz, 1, 0);
    cz.define(baz_c, dmz, 1, 0);
    cy.define(bay_c, dmy, 1, 0);
    // the plans (the planner is not thread-safe: made once, here)
    std::vector<float> rb(static_cast<std::size_t>(N) + 2);
    std::vector<fftwf_complex> cb(static_cast<std::size_t>(N));
    const unsigned flags = FFTW_ESTIMATE | FFTW_UNALIGNED;
    p_r2c = fftwf_plan_dft_r2c_1d(N, rb.data(), cb.data(), flags);
    p_c2r = fftwf_plan_dft_c2r_1d(N, cb.data(), rb.data(), flags);
    p_fwd = fftwf_plan_dft_1d(N, cb.data(), cb.data(), FFTW_FORWARD, flags);
    p_bwd = fftwf_plan_dft_1d(N, cb.data(), cb.data(), FFTW_BACKWARD, flags);
    if (!p_r2c || !p_c2r || !p_fwd || !p_bwd) throw std::runtime_error("pm_backend = amrex: FFTW planning failed");
  }
  ~PencilFFT() {
    fftwf_destroy_plan(p_r2c);
    fftwf_destroy_plan(p_c2r);
    fftwf_destroy_plan(p_fwd);
    fftwf_destroy_plan(p_bwd);
  }

  // c2c along y (dir = 1) or z (dir = 2) of every line of a FabArray whose
  // boxes span the full extent in that direction
  void c2c_lines(CFab& c, int dir, fftwf_plan plan) {
    for (ax::MFIter mfi(c); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      auto a = c.array(mfi);
      const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
      // the lines: (i, k) for y, (i, j) for z
      const int n1 = hi.x - lo.x + 1;
      const int n2 = dir == 1 ? hi.z - lo.z + 1 : hi.y - lo.y + 1;
      const Long nl = static_cast<Long>(n1) * n2;
#pragma omp parallel
      {
        std::vector<ax::GpuComplex<float>> buf(static_cast<std::size_t>(N));
        auto* fb = reinterpret_cast<fftwf_complex*>(buf.data());
#pragma omp for schedule(static)
        for (Long l = 0; l < nl; ++l) {
          const int i = lo.x + static_cast<int>(l % n1);
          const int o = static_cast<int>(l / n1);
          if (dir == 1) {
            const int k = lo.z + o;
            for (int j = 0; j < N; ++j) buf[j] = a(i, lo.y + j, k);
            fftwf_execute_dft(plan, fb, fb);
            for (int j = 0; j < N; ++j) a(i, lo.y + j, k) = buf[j];
          } else {
            const int j = lo.y + o;
            for (int k = 0; k < N; ++k) buf[k] = a(i, j, lo.z + k);
            fftwf_execute_dft(plan, fb, fb);
            for (int k = 0; k < N; ++k) a(i, j, lo.z + k) = buf[k];
          }
        }
      }
    }
  }

  // The forward transform of in only: visit(i, j, k, c) on every spectral
  // coefficient (global indices; c unnormalised, as MKL/FFTW), e.g. for a
  // power spectrum (amrex_pk = level)
  template <class F>
  void forward_visit(const FFab& in, F&& visit) {
    rz.ParallelCopy(in, 0, 0, 1);
    for (ax::MFIter mfi(rz); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      auto r = rz.array(mfi);
      auto c = cz.array(mfi);
      const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
      const int ny = hi.y - lo.y + 1, nz = hi.z - lo.z + 1;
      const Long nl = static_cast<Long>(ny) * nz;
#pragma omp parallel
      {
        std::vector<float> rb(static_cast<std::size_t>(N));
        std::vector<ax::GpuComplex<float>> cb(static_cast<std::size_t>(H) + 1);
#pragma omp for schedule(static)
        for (Long l = 0; l < nl; ++l) {
          const int j = lo.y + static_cast<int>(l % ny), k = lo.z + static_cast<int>(l / ny);
          for (int i = 0; i < N; ++i) rb[i] = r(i, j, k);
          fftwf_execute_dft_r2c(p_r2c, rb.data(), reinterpret_cast<fftwf_complex*>(cb.data()));
          for (int i = 0; i <= H; ++i) c(i, j, k) = cb[i];
        }
      }
    }
    c2c_lines(cz, 1, p_fwd);  // y
    cy.ParallelCopy(cz, 0, 0, 1);
    c2c_lines(cy, 2, p_fwd);  // z
    for (ax::MFIter mfi(cy); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      auto a = cy.const_array(mfi);
      ax::ParallelForOMP(bx, [=](int i, int j, int k) { visit(i, j, k, a(i, j, k)); });
    }
  }

  // in: the valid region of a real FabArray on any layout; post(i, j, k,
  // c) on every spectral coefficient (global indices); the backward
  // transform (unnormalised, as MKL/FFTW) into out's valid region
  template <class F>
  void forward_then_backward(const FFab& in, FFab& out, F&& post) {
    rz.ParallelCopy(in, 0, 0, 1);
    // x: r2c line by line (contiguous in i), into cz
    for (ax::MFIter mfi(rz); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      auto r = rz.array(mfi);
      auto c = cz.array(mfi);
      const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
      const int ny = hi.y - lo.y + 1, nz = hi.z - lo.z + 1;
      const Long nl = static_cast<Long>(ny) * nz;
#pragma omp parallel
      {
        std::vector<float> rb(static_cast<std::size_t>(N));
        std::vector<ax::GpuComplex<float>> cb(static_cast<std::size_t>(H) + 1);
#pragma omp for schedule(static)
        for (Long l = 0; l < nl; ++l) {
          const int j = lo.y + static_cast<int>(l % ny), k = lo.z + static_cast<int>(l / ny);
          for (int i = 0; i < N; ++i) rb[i] = r(i, j, k);
          fftwf_execute_dft_r2c(p_r2c, rb.data(), reinterpret_cast<fftwf_complex*>(cb.data()));
          for (int i = 0; i <= H; ++i) c(i, j, k) = cb[i];
        }
      }
    }
    c2c_lines(cz, 1, p_fwd);     // y
    cy.ParallelCopy(cz, 0, 0, 1);
    c2c_lines(cy, 2, p_fwd);     // z
    for (ax::MFIter mfi(cy); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      auto a = cy.array(mfi);
      ax::ParallelForOMP(bx, [=](int i, int j, int k) { post(i, j, k, a(i, j, k)); });
    }
    c2c_lines(cy, 2, p_bwd);
    cz.ParallelCopy(cy, 0, 0, 1);
    c2c_lines(cz, 1, p_bwd);
    for (ax::MFIter mfi(rz); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      auto r = rz.array(mfi);
      auto c = cz.array(mfi);
      const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
      const int ny = hi.y - lo.y + 1, nz = hi.z - lo.z + 1;
      const Long nl = static_cast<Long>(ny) * nz;
#pragma omp parallel
      {
        std::vector<float> rb(static_cast<std::size_t>(N));
        std::vector<ax::GpuComplex<float>> cb(static_cast<std::size_t>(H) + 1);
#pragma omp for schedule(static)
        for (Long l = 0; l < nl; ++l) {
          const int j = lo.y + static_cast<int>(l % ny), k = lo.z + static_cast<int>(l / ny);
          for (int i = 0; i <= H; ++i) cb[i] = c(i, j, k);
          fftwf_execute_dft_c2r(p_c2r, reinterpret_cast<fftwf_complex*>(cb.data()), rb.data());
          for (int i = 0; i < N; ++i) r(i, j, k) = rb[i];
        }
      }
    }
    out.ParallelCopy(rz, 0, 0, 1);
  }
};

// ---------------------------------------------------------------------------
// pm_level_solve (Stage G): a refined level's mesh
// ---------------------------------------------------------------------------
//
// Level l (1..max_level) of the gas hierarchy (gs::GasState::fine[l - 1])
// gets a PM mesh of its gas boxes refined by pm_refine: Nm 2^l cells per
// dimension in the periodic domain, dx = 2^-l level-0 mesh cells. Its
// particles are those of the hierarchy's ParticleContainer at level l (the
// finest level whose boxes hold the particle's home cell). Deposits are in
// int64 fixed point as on level 0, in density units (mass per level-0
// mesh-cell volume: a particle of mass m in a level-l cell is a density
// m 8^l), with `bits` fractional bits: 38 to level 2 and 3 fewer per level
// below (26 at most), so that the range (2^(63-bits) per cell) holds the
// deep levels' densities; the parent's value is the sum of the 8 children
// (exact when the bits differ by 3). own = the CIC deposit of the level's
// own particles (after SumBoundary), tot = own + the restricted deposits of
// the finer levels + the finer levels' ghost deposits that fell outside
// them (their mass lumped into the adjacent parent cell). The density the
// level solves is gas + tot + own(parent) prolonged (the parent-level
// particles whose CIC cloud reaches into the level).
struct FineMesh {
  int lev = 0;
  int bits = kDensBits;
  ax::Box domain;
  ax::Geometry geom;
  ax::Periodicity period;
  ax::BoxArray ba, bag;  // the mesh (the level's gas boxes refined by pm_refine), the gas boxes
  ax::DistributionMapping dm;
  FFab pot, frc, gas;
  LFab acc, own, tot;
  ax::iMultiFab cov;  // 1 where a mesh cell (valid or one of the 3 ghost layers) lies in the level
  ax::ParticleLocator<ax::DenseBins<ax::Box>> locator;
  bool aggable = false;  // the boxes fill their bounding box (MLMG may agglomerate: deeper multigrid)
  int mg_depth = 0;      // the multigrid coarsenings (layout-independent)
  int bottom = 0;        // the coarsest multigrid grid's widest side (aggable levels; 0 = not known)
  int sweeps = 0;        // the bottom solve's red-black sweeps (solve_level)
  int iters = 0;         // the last solve: V-cycles, final / initial residual
  double resid = 0;
  Long capped = 0;       // solves that ended at the V-cycle cap above kCapResid
  // pm_level_regions (several zoom regions, docs/zoom_turbulence.md 4.2):
  // the level's connected components, each solved on its own (empty: one
  // solve over the level); built for the flag value comps_mode (-1: not yet)
  struct Comp {
    ax::BoxArray ba;
    ax::DistributionMapping dm;
    bool aggable = false;
    int depth = 0, bottom = 0;
  };
  std::vector<Comp> comps;
  int comps_mode = -1;
};

// A level solve that ends at pm_mlmg_iters with a relative residual above
// this is reported (the float potential's rounding is ~1e-7)
constexpr double kCapResid = 1e-6;

// The fractional bits of level l's fixed-point deposits (density units)
inline int bits_of(int l) { return std::max(26, kDensBits - 3 * std::max(0, l - 2)); }

// Interpolation of a parent-level array at the centre of fine cell (i, j,
// k), which sits at (i + 1/2)/2 - 1/2 in parent index space: 1/4 past the
// parent cell's centre for an odd i, 1/4 before it for an even i.
// Trilinear (the initial guess of the level solve; 2 parent ghosts):
// ---------------------------------------------------------------------------
// amrex_pk = level: calc_pk_3d (src/pm.cpp) on the spectrum of a pencil FFT.
// The same per-mode values (k from the global indices, the CIC
// deconvolution, p = (Re/n^3)^2 + (Im/n^3)^2), binned at 1 + nint(|k|/k_f);
// the bin sums are exact: 128-bit fixed point with a scale per bin and
// column set by a first pass (the bin's mode count and largest value), so
// they are independent of the rank and thread layout. Two forward
// transforms (the spectrum is not stored). Returns Dk(5, nc) as calc_pk_3d.
// ---------------------------------------------------------------------------
std::vector<double> pk_bins_level(PencilFFT& fft, const FFab& field, int nc, bool deconvolve, double box) {
  const int hc = nc / 2;
  const double ncr = nc;
  const double ncube = static_cast<double>(nc) * nc * nc;
  const int nt = nthreads_max();
  const std::size_t nb = static_cast<std::size_t>(nc) + 1;  // bins 1..nc (index kk), 0 unused
  // the mode's bin and its two values, as calc_pk_3d
  auto mode = [=](int i, int j, int k, const ax::GpuComplex<float>& c, int& kk, double& p, double& pcor) {
    const double kz = (k <= hc) ? 2 * pc::pi / ncr * k : 2 * pc::pi / ncr * (k - nc);
    const double ky = (j <= hc) ? 2 * pc::pi / ncr * j : 2 * pc::pi / ncr * (j - nc);
    const double kx = 2 * pc::pi / ncr * i;
    double kr = std::sqrt(f::pow2(kx) + f::pow2(ky) + f::pow2(kz));
    if (!(kr > 0)) return false;
    double wcic = 1;
    if (deconvolve) wcic = f::pow2(pm::pk_sinc(kx / 2) * pm::pk_sinc(ky / 2) * pm::pk_sinc(kz / 2));
    const double a0 = static_cast<double>(c.m_real) / ncube;
    const double a1 = static_cast<double>(c.m_imag) / ncube;
    p = (0.0 + a0 * a0) + a1 * a1;
    pcor = p / f::pow2(wcic);
    kr = kr / (2 * pc::pi / ncr);
    kk = 1 + f::nint(kr);
    return true;
  };
  // pass 1: counts and maxima per bin (thread-private, then reduced)
  std::vector<Long> cnt(static_cast<std::size_t>(nt) * nb, 0);
  std::vector<double> mx(static_cast<std::size_t>(nt) * nb * 4, 0.0);  // max of p, p^2, pcor, pcor^2
  fft.forward_visit(field, [&](int i, int j, int k, const ax::GpuComplex<float>& c) {
    int kk;
    double p, pc_;
    if (!mode(i, j, k, c, kk, p, pc_)) return;
    if (kk < 1 || kk > nc) return;
    const std::size_t t = static_cast<std::size_t>(thread_id());
    cnt[t * nb + kk] += 1;
    double* m = &mx[(t * nb + kk) * 4];
    m[0] = std::max(m[0], p);
    m[1] = std::max(m[1], p * p);
    m[2] = std::max(m[2], pc_);
    m[3] = std::max(m[3], pc_ * pc_);
  });
  std::vector<Long> n(nb, 0);
  std::vector<double> big(nb * 4, 0.0);
  for (int t = 0; t < nt; ++t)
    for (std::size_t b = 0; b < nb; ++b) {
      n[b] += cnt[static_cast<std::size_t>(t) * nb + b];
      for (int q = 0; q < 4; ++q) big[b * 4 + q] = std::max(big[b * 4 + q], mx[(static_cast<std::size_t>(t) * nb + b) * 4 + q]);
    }
  ax::ParallelDescriptor::ReduceLongSum(n.data(), static_cast<int>(nb));
  ax::ParallelDescriptor::ReduceRealMax(big.data(), static_cast<int>(big.size()));
  // the scales: a bin's sum stays below 2^125 (|i128| < 2^127)
  std::vector<int> bits(nb * 4, 0);
  for (std::size_t b = 0; b < nb; ++b)
    for (int q = 0; q < 4; ++q) {
      const double bound = big[b * 4 + q] * static_cast<double>(std::max<Long>(n[b], 1));
      bits[b * 4 + q] = bound > 0 ? 124 - std::ilogb(bound) : 0;
    }
  // pass 2: the sums
  std::vector<i128> S(static_cast<std::size_t>(nt) * nb * 4, 0);
  fft.forward_visit(field, [&](int i, int j, int k, const ax::GpuComplex<float>& c) {
    int kk;
    double p, pc_;
    if (!mode(i, j, k, c, kk, p, pc_)) return;
    if (kk < 1 || kk > nc) return;
    i128* s = &S[(static_cast<std::size_t>(thread_id()) * nb + kk) * 4];
    const int* bb = &bits[static_cast<std::size_t>(kk) * 4];
    s[0] += to_fx128(p, bb[0]);
    s[1] += to_fx128(p * p, bb[1]);
    s[2] += to_fx128(pc_, bb[2]);
    s[3] += to_fx128(pc_ * pc_, bb[3]);
  });
  std::vector<i128> tot(nb * 4, 0);
  for (int t = 0; t < nt; ++t)
    for (std::size_t q = 0; q < nb * 4; ++q) tot[q] += S[static_cast<std::size_t>(t) * nb * 4 + q];
  allreduce_i128(tot.data(), static_cast<int>(tot.size()));
  // calc_pk_3d's normalisation of the sums
  std::vector<double> pk(5 * static_cast<std::size_t>(nc), 0.0);
  auto P = [&](int c, int k) -> double& { return pk[(k - 1) * 5 + (c - 1)]; };
  for (int k = 1; k <= nc; ++k) {
    const std::size_t b = static_cast<std::size_t>(k);
    P(1, k) = static_cast<double>(n[b]);
    for (int q = 0; q < 4; ++q) P(2 + q, k) = from_fx128(tot[b * 4 + q], bits[b * 4 + q]);
  }
  std::vector<double> Dk;
  pm::calc_pk_finish(nc, pk, Dk, box);
  return Dk;
}

AMREX_FORCE_INLINE double interp_parent(const ax::Array4<const float>& q, int i, int j, int k) {
  const int i0 = (i >> 1) - (1 - (i & 1)), j0 = (j >> 1) - (1 - (j & 1)), k0 = (k >> 1) - (1 - (k & 1));
  const double wx = (i & 1) ? 0.25 : 0.75, wy = (j & 1) ? 0.25 : 0.75, wz = (k & 1) ? 0.25 : 0.75;
  double v = 0;
  for (int dk = 0; dk < 2; ++dk)
    for (int dj = 0; dj < 2; ++dj)
      for (int di = 0; di < 2; ++di) {
        const double w = (di ? wx : 1 - wx) * (dj ? wy : 1 - wy) * (dk ? wz : 1 - wz);
        v += w * static_cast<double>(q(i0 + di, j0 + dj, k0 + dk));
      }
  return v;
}
// Tri-quadratic (the potential's ghost cells outside a level, which the
// 4-point gradient of the boundary cells and the force of the ghost layer
// read: the trilinear error, h^2 phi''/8, is a few per cent of the force
// 8 cells from a mass; the quadratic one is O(h^3 phi''')); the 3 parent
// cells nearest in each direction: 3 parent ghosts around the coarsened box
AMREX_FORCE_INLINE double interp_parent_quad(const ax::Array4<const float>& q, int i, int j, int k) {
  const int c[3] = {i >> 1, j >> 1, k >> 1};  // the parent cell holding the fine cell
  double w[3][3];
  const int idx[3] = {i, j, k};
  for (int d = 0; d < 3; ++d) {
    const double t = (idx[d] & 1) ? 0.25 : -0.25;  // the fine centre relative to the parent centre
    w[d][0] = t * (t - 1) / 2;
    w[d][1] = 1 - t * t;
    w[d][2] = t * (t + 1) / 2;
  }
  double v = 0;
  for (int dk = 0; dk < 3; ++dk)
    for (int dj = 0; dj < 3; ++dj)
      for (int di = 0; di < 3; ++di)
        v += w[0][di] * w[1][dj] * w[2][dk] * static_cast<double>(q(c[0] + di - 1, c[1] + dj - 1, c[2] + dk - 1));
  return v;
}

// ---------------------------------------------------------------------------
// The level
// ---------------------------------------------------------------------------
struct PMLevel {
  int Nm = 0, Ng = 0, r = 1, mgs = 16;
  std::int64_t Npart = 0;
  bool mf = true;
  int fft_kind = 0;
  rpk::MeshGeom mg;
  double x_dm_m = 1;
  double x_dm_gas = 1;  // Ngas/Ndm (DM to gas grid velocity units)
  ax::Box domain;
  ax::Geometry geom;
  ax::Periodicity period;
  ax::BoxArray ba, bag;
  ax::DistributionMapping dm;
  FFab pot, frc, gas;
  LFab acc;
  std::unique_ptr<PC> pc;
  ax::ParticleLocator<ax::DenseBins<ax::Box>> locator;
  std::unique_ptr<PencilFFT> pfft;
  std::unique_ptr<ax::FFT::R2C<float>> afft;
  gs::GasState* state = nullptr;  // amrex_state = 1: the gas on the level (gas_state.hpp)
  bool loaded = false;            // amrex_state = 1: the particles live on the level
  bool gas_levels = false;        // pm_gas_levels: the state's refined levels enter the PM
  int lr = 0;                     // log2(pm_refine) (a power of 2 with gas_levels)
  // pm_level_solve (Stage G): the hierarchy's depth (the particle container
  // has max_level + 1 levels), the refined meshes in use (fm[l - 1] = level
  // l), level 0's own and total deposits, the mean density (the k = 0 mode
  // the FFT drops; subtracted on the refined levels), the solver settings
  bool level_solve = false;
  int max_level = 0;
  int bf = 8;  // the hierarchy's blocking factor (the multigrid depth)
  int mlmg_iters = 20, mlmg_bottom_sweeps = 8, mlmg_verbose = 0;
  double mlmg_tol = 1e-10, mlmg_bottom_scale = 1.0;
  // pm_level_regions: one level solve per connected component of a level
  // (set by level_of from the flag and the mass classes' patch table)
  bool regions_solve = false;
  std::vector<FineMesh> fm;
  LFab own0, tot0;
  double rho_mean = 0;
  Timers T;
  // pm_level_subcycle (docs/stage_g.md section 6): the refined levels'
  // gravity inside their hydro substeps (pmsub, called by the hydro). A
  // particle may sit up to kOrphan cells outside its level's boxes (it left
  // the level during the parent's substep; moved at the parent's substep
  // end) and one more cell after its drift, so the forces of every level
  // carry ngp ghost layers (the CIC's cell on top) and the potentials
  // ngp + 2 (the 4-point gradient); a deposit moves a particle virtually by
  // up to kPredict more cells (deposit_level), so the deposits carry
  // ngacc = ngp + kPredict; without sub-cycling 1, 3 and 1.
  static constexpr int kOrphan = 2, kPredict = 2;
  bool subcycle = false;
  int ngp = 1, ngpot = 3, ngacc = 1;
  double ndmr = 0;              // the DM grid's size (the periodic wrap of the drifts)
  bool armed = false;           // a hydro call is in progress (amrex_pm_subcycle_call .. pmsub::done)
  int call_half = 0;            // 0: the base step's first hydro call, 1: the second
  double dt_call = 0;           // its length (dt_sim / 2)
  double a_call0 = 0, a_call1 = 0;  // the scale factor at its start and end (linear in between)
  std::vector<double> t_part;   // level l's particles' time in the call (level 0: 0, its DKD positions)
  std::vector<FFab> pot_old;    // level l's potential at its previous solve (valid cells)
  std::vector<double> t_old, t_new;  // the times of pot_old and of the current potential
  bool drift_pending = false;   // level 0's second drift, deferred to the end of the base step
  // the kick statistics of the step: level 0's kick and every level's last
  // kick (the last of a call is at its end), reduced at the end of the step
  struct KStat {
    i128 a = 0, v = 0;
    double ma = 0, mv = 0;
  };
  std::vector<KStat> kstat;
  // RADRAY_PM_MOMENTUM_CHECK with sub-cycling: the momentum the kicks add
  // (the particles and the gas cells not covered by a finer level) and the
  // summed |dp| of those gas cells, over the base step
  bool pcheck_sub = false;
  double pk_sum[3] = {0, 0, 0}, pk_abs = 0;

  explicit PMLevel(const pm::PMConfig& pc_) {
    Nm = pc_.Nm;
    Ng = pc_.Ngas;
    r = pc_.refine;
    mgs = pc_.amrex_max_grid_size;
    Npart = pc_.Npart;
    mf = pc_.mf;
    fft_kind = pc_.amrex_fft;
    mg = rpk::MeshGeom{pc_.Nm, pc_.nmr, pc_.x_dm_m};
    x_dm_m = pc_.x_dm_m;
    x_dm_gas = pc_.x_dm_gas;
    if (mgs < 4 || mgs % r != 0 || Nm % mgs != 0)
      throw std::runtime_error("pm_backend = amrex: the box size must be a multiple of pm_refine and divide the mesh");
    domain = ax::Box(ax::IntVect(0), ax::IntVect(Nm - 1));
    const ax::RealBox rb({0., 0., 0.}, {double(Nm), double(Nm), double(Nm)});  // dx = 1
    const ax::Array<int, 3> per{1, 1, 1};
    geom = ax::Geometry(domain, rb, ax::CoordSys::cartesian, per);
    period = geom.periodicity();
    ba = ax::BoxArray(domain);
    ba.maxSize(mgs);
    dm = ax::DistributionMapping(ba);
    bag = ba;
    bag.coarsen(r);  // the gas grid: each gas cell's r^3 mesh cells lie in its box
    if (pc_.amrex_state) {
      // the gas state's decomposition, refined by pm_refine for the mesh
      // (gas_state.hpp): the gas is read and written locally
      state = gs::active();
      if (!state) throw std::runtime_error("amrex_state = 1: amrex_state_init was not called");
      if (state->N != Ng) throw std::runtime_error("pm_backend = amrex: the gas state has another N");
      bag = state->ba;
      ba = state->ba;
      ba.refine(r);
      dm = state->dm;
      gas_levels = pc_.gas_levels;
      if (gas_levels && (r & (r - 1)) != 0)
        throw std::runtime_error("pm_gas_levels = 1 needs pm_refine a power of 2");
      while ((1 << lr) < r) ++lr;
      level_solve = pc_.level_solve;
      max_level = level_solve ? pc_.max_level : 0;
      bf = pc_.blocking_factor;
      mlmg_iters = pc_.mlmg_iters;
      mlmg_tol = pc_.mlmg_tol;
      mlmg_bottom_sweeps = pc_.mlmg_bottom_sweeps;
      mlmg_bottom_scale = pc_.mlmg_bottom_scale;
      mlmg_verbose = pc_.mlmg_verbose;
      if (level_solve && static_cast<std::int64_t>(Nm) * (std::int64_t(1) << max_level) > (std::int64_t(1) << 23))
        throw std::runtime_error("pm_level_solve = 1: the finest mesh exceeds 2^23 cells per dimension (the "
                                 "particle positions are floats)");
    }
    subcycle = level_solve && pc_.subcycle;
    pcheck_sub = subcycle && std::getenv("RADRAY_PM_MOMENTUM_CHECK") != nullptr;
    if (subcycle) {
      ngp = kOrphan + 2;
      ngpot = ngp + 2;
      ngacc = ngp + kPredict;
      if (r != 1) throw std::runtime_error("pm_level_subcycle = 1 needs pm_refine = 1");
    }
    ndmr = pc_.ndmr;
    pot.define(ba, dm, 1, 3);
    frc.define(ba, dm, 3, 1);
    acc.define(ba, dm, 1, ngacc);  // sub-cycling: level 0's particles moved virtually to the refined levels' times
    gas.define(bag, dm, 8, 0);
    if (level_solve) {
      // the hierarchy's levels in one container: level l's domain is the
      // mesh refined 2^l times in the same box; the refined levels get their
      // boxes from the gas state at every step (sync_levels)
      own0.define(ba, dm, 1, 0);
      tot0.define(ba, dm, 1, 0);
      ax::Vector<ax::Geometry> geoms(static_cast<std::size_t>(max_level) + 1);
      ax::Vector<ax::DistributionMapping> dms(static_cast<std::size_t>(max_level) + 1);
      ax::Vector<ax::BoxArray> bas(static_cast<std::size_t>(max_level) + 1);
      ax::Vector<int> rr(static_cast<std::size_t>(max_level), 2);
      for (int l = 0; l <= max_level; ++l)
        geoms[static_cast<std::size_t>(l)] =
            ax::Geometry(ax::Box(ax::IntVect(0), ax::IntVect((Nm << l) - 1)), rb, ax::CoordSys::cartesian, per);
      bas[0] = ba;
      dms[0] = dm;
      pc = std::make_unique<PC>(geoms, dms, bas, rr);
    } else {
      pc = std::make_unique<PC>(geom, dm, ba);
    }
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi)
      pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
    locator.build(ba, geom);
  }

  // ---- pm_level_solve: the levels ---------------------------------------------

  int finest() const { return static_cast<int>(fm.size()); }  // the refined levels in use (0 without level_solve)
  // The parent cells around a level that its potential's ghost layers read
  // (the tri-quadratic interpolation's 3 parent cells): 3, or 4 with ngpot = 6
  int npar() const { return (ngpot + 1) / 2 + 1; }
  FFab& POT(int l) { return l == 0 ? pot : fm[static_cast<std::size_t>(l) - 1].pot; }
  FFab& FRC(int l) { return l == 0 ? frc : fm[static_cast<std::size_t>(l) - 1].frc; }
  FFab& GAS(int l) { return l == 0 ? gas : fm[static_cast<std::size_t>(l) - 1].gas; }
  LFab& ACC(int l) { return l == 0 ? acc : fm[static_cast<std::size_t>(l) - 1].acc; }
  LFab& OWN(int l) { return l == 0 ? own0 : fm[static_cast<std::size_t>(l) - 1].own; }
  LFab& TOT(int l) { return l == 0 ? tot0 : fm[static_cast<std::size_t>(l) - 1].tot; }
  const ax::Periodicity& PER(int l) const { return l == 0 ? period : fm[static_cast<std::size_t>(l) - 1].period; }
  const ax::BoxArray& BA(int l) const { return l == 0 ? ba : fm[static_cast<std::size_t>(l) - 1].ba; }
  const ax::DistributionMapping& DM(int l) const { return l == 0 ? dm : fm[static_cast<std::size_t>(l) - 1].dm; }
  int BITS(int l) const { return l == 0 ? kDensBits : fm[static_cast<std::size_t>(l) - 1].bits; }
  const ax::ParticleLocator<ax::DenseBins<ax::Box>>& LOC(int l) const {
    return l == 0 ? locator : fm[static_cast<std::size_t>(l) - 1].locator;
  }
  // The CIC geometry of level l's mesh (Nm 2^l cells, x_dm_m 2^l mesh cells
  // per DM-grid cell: exact scalings of level 0's)
  rpk::MeshGeom mesh_geom(int l) const {
    return rpk::MeshGeom{Nm << l, static_cast<double>(Nm << l), x_dm_m * static_cast<double>(1 << l)};
  }
  // The AMReX position of a particle at x (DM-grid units): the centre of
  // its home cell at the finest level's resolution (max_level = 0: level
  // 0's, as before), so that floor(pos 2^l) is the home cell at every
  // level l; exact in float while Nm 2^max_level <= 2^23
  AMREX_FORCE_INLINE float fpos(float x) const {
    if (max_level == 0) return static_cast<float>(home(x)) + 0.5f;
    const int L = max_level;
    const int c = f::mod(f::int4(static_cast<double>(x) * x_dm_m * static_cast<double>(1 << L)), Nm << L);
    return (static_cast<float>(c) + 0.5f) / static_cast<float>(1 << L);
  }
  // The home cell at level l of an AMReX position
  static AMREX_FORCE_INLINE int home_l(float pos, int l) {
    return static_cast<int>(std::floor(pos * static_cast<float>(1 << l)));
  }
  // Every particle tile of every level: f(lev, mfi) with mfi over the
  // level's mesh FabArray
  template <class F>
  void for_tiles(F&& f) {
    for (int l = 0; l <= finest(); ++l)
      for (ax::MFIter mfi(POT(l)); mfi.isValid(); ++mfi) f(l, mfi);
  }
  PC::ParticleTileType& tile(int l, const ax::MFIter& mfi) {
    return pc->DefineAndReturnParticleTile(l, mfi.index(), mfi.LocalTileIndex());
  }

  // The refined meshes from the gas state's levels (after the hydro's
  // regrid): redefined when a level's boxes or mapping changed, and the
  // particle container's levels set accordingly (the caller's Redistribute
  // then moves the particles onto them). Collective.
  bool sync_levels() {
    if (!level_solve) return false;
    const double t0 = now();
    const int nf = state->finest;
    if (nf > max_level) throw std::runtime_error("pm_level_solve: the gas state has more levels than amrex_max_level");
    bool changed = finest() != nf;
    for (int l = 1; l <= nf && !changed; ++l) {
      const gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      const FineMesh& M = fm[static_cast<std::size_t>(l) - 1];
      if (M.lev != l || !(M.bag == F.ba) || !(M.dm == F.dm)) changed = true;
    }
    if (!changed) {
      T.sync += now() - t0;
      return false;
    }
    const ax::RealBox rb({0., 0., 0.}, {double(Nm), double(Nm), double(Nm)});
    const ax::Array<int, 3> per{1, 1, 1};
    fm.resize(static_cast<std::size_t>(nf));
    for (int l = 1; l <= nf; ++l) {
      FineMesh& M = fm[static_cast<std::size_t>(l) - 1];
      const gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      if (M.lev == l && M.bag == F.ba && M.dm == F.dm) continue;
      M.lev = l;
      M.bits = bits_of(l);
      M.domain = ax::Box(ax::IntVect(0), ax::IntVect((Nm << l) - 1));
      M.geom = ax::Geometry(M.domain, rb, ax::CoordSys::cartesian, per);
      M.period = M.geom.periodicity();
      M.bag = F.ba;
      M.ba = F.ba;
      M.ba.refine(r);
      M.dm = F.dm;
      M.pot.define(M.ba, M.dm, 1, ngpot);
      M.frc.define(M.ba, M.dm, 3, ngp);
      M.gas.define(M.bag, M.dm, 8, 0);
      M.acc.define(M.ba, M.dm, 1, ngacc);
      M.own.define(M.ba, M.dm, 1, 0);
      M.tot.define(M.ba, M.dm, 1, 0);
      M.cov.define(M.ba, M.dm, 1, std::max(ngpot, ngacc));
      M.cov.setVal(0);
      M.cov.setVal(1, 0, 1, 0);
      M.cov.FillBoundary(M.period);
      M.locator.build(M.ba, M.geom);
      M.aggable = M.ba.minimalBox().numPts() == M.ba.numPts();
      M.comps.clear();
      M.comps_mode = -1;
      // the boxes are multiples of the blocking factor (bf gas cells = bf r
      // mesh cells) however the rank count chops them, so log2(bf r) - 1
      // coarsenings (to a width of 2) are possible on any layout; a level
      // whose boxes fill their bounding box can be agglomerated and coarsened
      // further by MLMG, again independently of the layout
      int depth = -1;
      for (int w = bf * r; w > 1; w >>= 1) ++depth;
      M.mg_depth = M.aggable ? 30 : std::max(0, depth);
      // An aggable level's multigrid halves its bounding box while every side
      // stays even (MLLinOp's agglomeration: down to a width of 2), so the
      // bottom grid's side is the odd part of each width: 9 for 144 = 16 x 9,
      // 65 for a padded 1040. The smoother bottom solve needs of order
      // width^2 sweeps there (solve_level). Layout-independent.
      M.bottom = 0;
      if (M.aggable) {
        const ax::Box mb = M.ba.minimalBox();
        for (int d = 0; d < 3; ++d) {
          int w = mb.length(d);
          while (w % 2 == 0 && w / 2 >= 2) w /= 2;
          M.bottom = std::max(M.bottom, w);
        }
      }
      // proper nesting: the parent's cells must cover 3 parent cells around
      // the level (the Dirichlet data and the ghost potential come from them;
      // AmrMesh nests by blocking_factor / 2 = 4 cells; 4 with sub-cycling,
      // whose potentials carry 6 ghost layers)
      {
        const int npg = npar();
        ax::iMultiFab m2(ax::coarsen(M.ba, 2), M.dm, 1, npg), ones(BA(l - 1), DM(l - 1), 1, 0);
        m2.setVal(0);
        ones.setVal(1);
        m2.ParallelCopy(ones, 0, 0, 1, 0, npg, PER(l - 1));
        if (m2.min(0, npg) < 1)
          throw std::runtime_error("pm_level_solve: level " + std::to_string(l) + " is not nested " +
                                   std::to_string(npg) + " parent cells inside level " + std::to_string(l - 1));
      }
      pc->SetParticleBoxArray(l, M.ba);
      pc->SetParticleDistributionMap(l, M.dm);
    }
    for (int l = nf + 1; l <= max_level; ++l) {
      pc->SetParticleBoxArray(l, ax::BoxArray());
      pc->SetParticleDistributionMap(l, ax::DistributionMapping());
    }
    T.sync += now() - t0;
    return true;
  }

  // ---- host state -> level ------------------------------------------------

  // The particles of s.xv whose home cell (link_dm's cell) lies in a local
  // box, and the gas of the local gas boxes (e_gas: the dual-energy field in
  // place of v_gas when the kick is the unsplit one)
  // ---- amrex_balance = 1: the particles onto a new mapping ------------------

  // The persistent particles move by a Redistribute under the new mapping;
  // the mesh and gas FabArrays are work arrays, rebuilt
  void remap(const ax::DistributionMapping& dm2) {
    const double t0 = now();
    dm = dm2;
    pot.define(ba, dm, 1, 3);
    frc.define(ba, dm, 3, 1);
    acc.define(ba, dm, 1, ngacc);
    gas.define(bag, dm, 8, 0);
    if (level_solve) {
      own0.define(ba, dm, 1, 0);
      tot0.define(ba, dm, 1, 0);
    }
    pc->SetParticleDistributionMap(0, dm);
    pc->Redistribute();
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi)
      pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
    pfft.reset();
    afft.reset();
    T.prep += now() - t0;
  }

  // ---- amrex_state = 1: the particles on the level between steps -----------

  // link_dm's home cell of a position (mesh units): int(x * x_dm_m) mod Nm
  AMREX_FORCE_INLINE int home(float x) const { return f::mod(f::int4(static_cast<double>(x) * x_dm_m), Nm); }

  // Rank 0's xv onto the level: broadcast in chunks, every rank keeps the
  // particles of its own boxes (id = the host index ip). Collective.
  void load_particles(const pm::PMState& s) {
    const double t0 = now();
    const int myproc = ax::ParallelDescriptor::MyProc();
    const int root = ax::ParallelDescriptor::IOProcessorNumber();
    const bool io = ax::ParallelDescriptor::IOProcessor();
    if (io && static_cast<std::int64_t>(s.xv.size()) != 6 * Npart)
      throw std::runtime_error("amrex_state = 1: rank 0's xv is not allocated");
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi)
      pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).resize(0);
    const auto assign = locator.getGridAssignor();
    // zoom_levels = 1: the class weight of every particle by its index
    const ParticleClasses& pcl = s.classes;
    const bool classes = !pcl.weight.empty();
    if (classes && pcl.npart() != Npart) throw std::runtime_error("zoom_levels: the classes do not hold Npart particles");
    constexpr std::int64_t kChunk = std::int64_t(1) << 22;  // 4 M particles, 100 MB
    std::vector<float> buf;
    Long nmine = 0;
    for (std::int64_t ip0 = 1; ip0 <= Npart; ip0 += kChunk) {
      const std::int64_t n = std::min(kChunk, Npart - ip0 + 1);
      buf.resize(static_cast<std::size_t>(6 * n));
      if (io) std::memcpy(buf.data(), s.xv_p(ip0), static_cast<std::size_t>(6 * n) * sizeof(float));
      if (ax::ParallelDescriptor::NProcs() > 1) ax::ParallelDescriptor::Bcast(buf.data(), 6 * n, root);
      // the local ones, per box, in index order (deterministic tiles)
      const int nlocal = pot.local_size();
      std::vector<std::vector<std::int64_t>> lists(nlocal);
      for (std::int64_t q = 0; q < n; ++q) {
        const float* p = &buf[static_cast<std::size_t>(6 * q)];
        const auto gt = assign(ax::IntVect(home(p[0]), home(p[1]), home(p[2])), ax::IntVect(0));
        if (gt.first < 0) throw std::runtime_error("pm_backend = amrex: a particle has no home box");
        if (dm[gt.first] == myproc) lists[pot.localindex(gt.first)].push_back(q);
      }
      for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
        const auto& L = lists[mfi.LocalIndex()];
        if (L.empty()) continue;
        auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
        const std::size_t n0 = pt.numParticles();
        pt.resize(n0 + L.size());
        const PTD pd = pt.getParticleTileData();
        for (std::size_t q = 0; q < L.size(); ++q) {
          const float* p = &buf[static_cast<std::size_t>(6 * L[q])];
          const int n_ = static_cast<int>(n0 + q);
          for (int c = 0; c < 3; ++c) {
            pd.m_rdata[c][n_] = fpos(p[c]);
            pd.m_rdata[kX + c][n_] = p[c];
            pd.m_rdata[kV + c][n_] = p[3 + c];
          }
          pd.m_rdata[kM][n_] = classes ? static_cast<float>(pcl.weight_of(ip0 + L[q] - 1)) : 0.0f;
          pd.m_rdata[kA][n_] = 0.0f;
          pd.m_idata[kType][n_] = 0;
          pd.m_idcpu[n_] = ax::SetParticleIDandCPU(ip0 + L[q], myproc);
        }
        nmine += static_cast<Long>(L.size());
      }
    }
    ax::ParallelDescriptor::ReduceLongSum(nmine);
    if (nmine != Npart) throw std::runtime_error("pm_backend = amrex: the particle count does not add up");
    loaded = true;
    T.prep += now() - t0;
  }

  // calc_drift on the level: x = mod(x + v dt/2 + ndmr, ndmr) per particle
  // (the host arithmetic), then the home cells and a Redistribute
  void drift(double dt_sim, double ndmr) {
    if (subcycle) {  // the PM step's first drift: level 0's only (docs/stage_g.md section 6)
      drift0(dt_sim);
      pc->Redistribute(0, 0);
      return;
    }
    sync_levels();  // the hydro may have regridded: the Redistribute below moves the particles onto the levels
    const double t0 = now();
    for_tiles([&](int l, const ax::MFIter& mfi) {
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
#pragma omp parallel for schedule(static)
      for (int n = 0; n < np; ++n) {
        for (int c = 0; c < 3; ++c) {
          const double t = static_cast<double>(pd.m_rdata[kX + c][n]) +
                           static_cast<double>(pd.m_rdata[kV + c][n]) * dt_sim / 2 + ndmr;
          const float x = static_cast<float>(f::mod(t, ndmr));
          pd.m_rdata[kX + c][n] = x;
          pd.m_rdata[c][n] = fpos(x);
        }
      }
    });
    pc->Redistribute();
    T.drift += now() - t0;
  }

  // The level's particles into rank 0's xv by id (the mirror): every rank
  // sends (id, x, v) records to rank 0 in chunks. Collective.
  void gather_particles(pm::PMState& s) {
    const double t0 = now();
    struct Rec {
      Long id;
      float xv[6];
    };
    std::vector<Rec> mine;
    for_tiles([&](int l, const ax::MFIter& mfi) {
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      const std::size_t n0 = mine.size();
      mine.resize(n0 + np);
      std::size_t nn = n0;
      for (int n = 0; n < np; ++n) {
        if (pd.m_idata[kType][n] != 0) continue;  // the stars have no host mirror
        Rec& r = mine[nn++];
        r.id = static_cast<Long>(ax::ParticleIDWrapper(pd.m_idcpu[n]));
        for (int c = 0; c < 3; ++c) {
          r.xv[c] = pd.m_rdata[kX + c][n];
          r.xv[3 + c] = pd.m_rdata[kV + c][n];
        }
      }
      mine.resize(nn);
    });
    const bool io = ax::ParallelDescriptor::IOProcessor();
    if (io && static_cast<std::int64_t>(s.xv.size()) != 6 * Npart)
      throw std::runtime_error("amrex_state = 1: rank 0's xv is not allocated");
    auto unpack = [&](const Rec* r, std::size_t n) {
      for (std::size_t q = 0; q < n; ++q) {
        if (r[q].id < 1 || r[q].id > Npart) throw std::runtime_error("pm_backend = amrex: a particle id out of range");
        std::memcpy(s.xv_p(r[q].id), r[q].xv, sizeof r[q].xv);
      }
    };
    const int nranks = ax::ParallelDescriptor::NProcs();
    const int myproc = ax::ParallelDescriptor::MyProc();
    const int root = ax::ParallelDescriptor::IOProcessorNumber();
    if (nranks == 1) {
      unpack(mine.data(), mine.size());
    } else {
#ifdef AMREX_USE_MPI
      const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
      constexpr std::size_t kChunk = std::size_t(1) << 24;  // records per message (512 MB)
      Long count = static_cast<Long>(mine.size());
      std::vector<Long> counts(nranks);
      MPI_Gather(&count, 1, MPI_LONG_LONG, counts.data(), 1, MPI_LONG_LONG, root, comm);
      if (io) unpack(mine.data(), mine.size());
      std::vector<Rec> rbuf;
      for (int r = 0; r < nranks; ++r) {
        if (r == root) continue;
        if (myproc == r) {
          for (std::size_t off = 0; off < mine.size(); off += kChunk) {
            const int n = static_cast<int>(std::min(kChunk, mine.size() - off));
            MPI_Send(mine.data() + off, n * static_cast<int>(sizeof(Rec)), MPI_BYTE, root, 7, comm);
          }
        } else if (io) {
          const std::size_t total = static_cast<std::size_t>(counts[r]);
          for (std::size_t off = 0; off < total; off += kChunk) {
            const int n = static_cast<int>(std::min(kChunk, total - off));
            rbuf.resize(static_cast<std::size_t>(n));
            MPI_Recv(rbuf.data(), n * static_cast<int>(sizeof(Rec)), MPI_BYTE, r, 7, comm, MPI_STATUS_IGNORE);
            unpack(rbuf.data(), static_cast<std::size_t>(n));
          }
        }
      }
#endif
    }
    T.gather += now() - t0;
  }

  // ---- zoom_levels = 1 (docs/zoom_turbulence.md section 4.2) -----------------

  // The level-l mesh cell of a position (DM-grid units): link_dm's home cell
  // at level l's resolution (home() for l = 0)
  AMREX_FORCE_INLINE int cell_l(float x, int l) const {
    return f::mod(f::int4(static_cast<double>(x) * x_dm_m * static_cast<double>(1 << l)), Nm << l);
  }

  // Tagging by particle mass class: for each level l = 0 .. nlev - 1 the
  // bounding box, in level-l cells, of the cells holding a dark-matter
  // particle of class > l: boxes[6 l .. 6 l + 5] = the first cell and the
  // cell count per axis (count 0: none). Per axis the box is the shortest
  // arc of the periodic box that holds every such cell (the complement of the
  // longest empty run), so a region across the periodic boundary is one arc
  // with first + count > the level's width. Exact and independent of the
  // rank count: per level and axis an occupancy line, combined over the
  // ranks by a maximum. Collective.
  // trim > 0 (zoom_tag_trim): the arc then gives up cells from each end
  // while the particles left out at that end stay within trim/2 of the
  // level's tagging particles (integer counts per level and axis, summed
  // over the ranks: exact and rank-independent), so that a few strays do not
  // stretch the level. The trimmed boxes are then nested: level l's box is
  // cut to level l - 1's (the classes above l are among those above l - 1,
  // but their trimmed ends need not be inside).
  void zoom_boxes(const pm::PMState& s, int nlev, std::vector<std::int64_t>& boxes, double trim = 0.0) {
    boxes.assign(static_cast<std::size_t>(6 * std::max(nlev, 0)), 0);
    const ParticleClasses& pcl = s.classes;
    if (nlev <= 0 || !pcl.multi()) return;
    if (!loaded) throw std::runtime_error("zoom_levels: the particles are not on the level");
    const double t0 = now();
    std::vector<std::vector<Long>> occ(static_cast<std::size_t>(3 * nlev));
    for (int l = 0; l < nlev; ++l)
      for (int c = 0; c < 3; ++c) occ[static_cast<std::size_t>(3 * l + c)].assign(static_cast<std::size_t>(Nm) << l, 0);
    for_tiles([&](int lev, const ax::MFIter& mfi) {
      auto& pt = tile(lev, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) {
        if (pd.m_idata[kType][n] != 0) continue;
        const int cls = pcl.class_of(static_cast<Long>(ax::ParticleIDWrapper(pd.m_idcpu[n])) - 1);
        for (int l = 0; l < cls && l < nlev; ++l)
          for (int c = 0; c < 3; ++c)
            occ[static_cast<std::size_t>(3 * l + c)][static_cast<std::size_t>(cell_l(pd.m_rdata[kX + c][n], l))] += 1;
      }
    });
    for (auto& o : occ) ax::ParallelDescriptor::ReduceLongSum(o.data(), static_cast<int>(o.size()));
    for (int l = 0; l < nlev; ++l) {
      std::int64_t lo[3] = {0, 0, 0}, cnt[3] = {0, 0, 0};
      bool any = true;
      for (int c = 0; c < 3; ++c) {
        const std::vector<Long>& o = occ[static_cast<std::size_t>(3 * l + c)];
        const std::int64_t NL = static_cast<std::int64_t>(o.size());
        std::int64_t ones = 0;
        for (Long v : o) ones += v;  // the level's tagging particles
        if (ones == 0) {
          any = false;
          break;
        }
        // the longest run of empty cells on the circle (the first of equals)
        std::int64_t best = 0, best_start = 0, run = 0;
        for (std::int64_t q = 0; q < 2 * NL; ++q) {
          if (o[static_cast<std::size_t>(q % NL)]) {
            run = 0;
            continue;
          }
          ++run;
          if (run > best && run <= NL) {
            best = run;
            best_start = q - run + 1;
          }
        }
        lo[c] = (best_start + best) % NL;
        cnt[c] = NL - best;
        if (trim > 0) {
          // at most kmax particles left out at each end of the arc
          const std::int64_t kmax = static_cast<std::int64_t>(std::floor(0.5 * trim * static_cast<double>(ones)));
          std::int64_t drop = 0;
          while (cnt[c] > 1 && drop + o[static_cast<std::size_t>(lo[c])] <= kmax) {
            drop += o[static_cast<std::size_t>(lo[c])];
            lo[c] = (lo[c] + 1) % NL;
            --cnt[c];
          }
          drop = 0;
          while (cnt[c] > 1 && drop + o[static_cast<std::size_t>((lo[c] + cnt[c] - 1) % NL)] <= kmax) {
            drop += o[static_cast<std::size_t>((lo[c] + cnt[c] - 1) % NL)];
            --cnt[c];
          }
        }
      }
      if (!any) continue;
      // nesting of the trimmed boxes: cut to the parent's box (neither wraps)
      if (trim > 0 && l > 0 && boxes[static_cast<std::size_t>(6 * (l - 1) + 3)] > 0) {
        for (int c = 0; c < 3; ++c) {
          const std::int64_t NL = static_cast<std::int64_t>(Nm) << l;
          const std::int64_t plo = 2 * boxes[static_cast<std::size_t>(6 * (l - 1) + c)];
          const std::int64_t pcn = 2 * boxes[static_cast<std::size_t>(6 * (l - 1) + 3 + c)];
          if (plo + pcn > NL || lo[c] + cnt[c] > NL) continue;
          const std::int64_t a = std::max(lo[c], plo), b = std::min(lo[c] + cnt[c], plo + pcn);
          if (b > a) {
            lo[c] = a;
            cnt[c] = b - a;
          }
        }
      }
      for (int c = 0; c < 3; ++c) {
        boxes[static_cast<std::size_t>(6 * l + c)] = lo[c];
        boxes[static_cast<std::size_t>(6 * l + 3 + c)] = cnt[c];
      }
    }
    T.prep += now() - t0;
  }

  // The contamination diagnostic: per class the particles whose cell lies in
  // the gas hierarchy's level zc.level = min(the finest class, the finest
  // level in use), and all of them. Collective.
  void zoom_contamination(const pm::PMState& s, const std::vector<std::int64_t>& boxes, ZoomContamination& zc) {
    const ParticleClasses& pcl = s.classes;
    const int nc = pcl.nclass();
    zc.level = std::min(nc - 1, state ? state->finest : 0);
    zc.inside.assign(static_cast<std::size_t>(std::max(nc, 0)), 0);
    zc.total.assign(static_cast<std::size_t>(std::max(nc, 0)), 0);
    zc.in_box.assign(static_cast<std::size_t>(std::max(nc, 0)), 0);
    zc.cells = zc.level > 0 ? static_cast<std::int64_t>(state->fine[static_cast<std::size_t>(zc.level) - 1].ba.numPts())
                            : static_cast<std::int64_t>(Nm) * Nm * Nm;
    if (nc < 1) return;
    if (!loaded) throw std::runtime_error("zoom_levels: the particles are not on the level");
    const double t0 = now();
    const int L = zc.level;
    const ax::BoxArray* lba = L > 0 ? &state->fine[static_cast<std::size_t>(L) - 1].ba : nullptr;
    // the tag box of the finest class (zoom_boxes: level nc - 2's cells)
    const int lb = nc - 2;
    std::int64_t tb[6] = {0, 0, 0, 0, 0, 0};
    if (lb >= 0 && boxes.size() >= static_cast<std::size_t>(6 * lb + 6))
      for (int m = 0; m < 6; ++m) tb[m] = boxes[static_cast<std::size_t>(6 * lb + m)];
    const bool have_tb = tb[3] > 0 && tb[4] > 0 && tb[5] > 0;
    const int NLb = lb >= 0 ? Nm << lb : Nm;
    for_tiles([&](int lev, const ax::MFIter& mfi) {
      auto& pt = tile(lev, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) {
        if (pd.m_idata[kType][n] != 0) continue;
        const int cls = pcl.class_of(static_cast<Long>(ax::ParticleIDWrapper(pd.m_idcpu[n])) - 1);
        zc.total[static_cast<std::size_t>(cls)] += 1;
        if (!lba || lba->contains(ax::IntVect(cell_l(pd.m_rdata[kX][n], L), cell_l(pd.m_rdata[kX + 1][n], L),
                                              cell_l(pd.m_rdata[kX + 2][n], L))))
          zc.inside[static_cast<std::size_t>(cls)] += 1;
        if (have_tb) {
          bool in = true;
          for (int c = 0; c < 3 && in; ++c)
            in = f::mod(cell_l(pd.m_rdata[kX + c][n], lb) - static_cast<int>(tb[c]) + NLb, NLb) < tb[3 + c];
          if (in) zc.in_box[static_cast<std::size_t>(cls)] += 1;
        }
      }
    });
    std::vector<Long> cnt(static_cast<std::size_t>(3 * nc));
    for (int c = 0; c < nc; ++c) {
      cnt[static_cast<std::size_t>(c)] = zc.inside[static_cast<std::size_t>(c)];
      cnt[static_cast<std::size_t>(nc + c)] = zc.total[static_cast<std::size_t>(c)];
      cnt[static_cast<std::size_t>(2 * nc + c)] = zc.in_box[static_cast<std::size_t>(c)];
    }
    ax::ParallelDescriptor::ReduceLongSum(cnt.data(), 3 * nc);
    for (int c = 0; c < nc; ++c) {
      zc.inside[static_cast<std::size_t>(c)] = cnt[static_cast<std::size_t>(c)];
      zc.total[static_cast<std::size_t>(c)] = cnt[static_cast<std::size_t>(nc + c)];
      zc.in_box[static_cast<std::size_t>(c)] = cnt[static_cast<std::size_t>(2 * nc + c)];
    }
    T.prep += now() - t0;
  }

  // ---- several zoom regions (docs/zoom_turbulence.md 4.2, "Several disjoint
  // regions per level"; the mass classes' patch table) ------------------------

  // The tag boxes per region (amrex_pm_zoom_regions): per patch q of level
  // >= 1 the occupancy lines, on level plevel[q] - 1, of its particles and
  // its descendants' (each particle walks up its patch's ancestors), summed
  // over the ranks (exact integers: rank-independent), then
  // zoom::region_tag_boxes. Collective.
  void zoom_regions(const pm::PMState& s, int nlev, double trim, int grow, int bfac, double eff,
                    std::vector<zoom::RegionBox>& boxes, std::vector<zoom::RegionBox>* pb) {
    boxes.clear();
    if (pb) pb->clear();
    const ParticleClasses& pcl = s.classes;
    if (nlev <= 0 || !pcl.regions()) return;
    if (!loaded) throw std::runtime_error("zoom_levels: the particles are not on the level");
    const double t0 = now();
    const int np = pcl.npatch();
    std::vector<std::size_t> off(static_cast<std::size_t>(np) + 1, 0);
    for (int q = 0; q < np; ++q) {
      const int l = pcl.plevel[static_cast<std::size_t>(q)] - 1;
      off[static_cast<std::size_t>(q) + 1] =
          off[static_cast<std::size_t>(q)] + (l >= 0 && l < nlev ? 3 * (static_cast<std::size_t>(Nm) << l) : 0);
    }
    std::vector<Long> flat(off.back(), 0);
    for_tiles([&](int lev, const ax::MFIter& mfi) {
      auto& pt = tile(lev, mfi);
      const int n_ = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < n_; ++n) {
        if (pd.m_idata[kType][n] != 0) continue;
        int q = pcl.patch_of(static_cast<Long>(ax::ParticleIDWrapper(pd.m_idcpu[n])) - 1);
        while (q > 0) {
          const int l = pcl.plevel[static_cast<std::size_t>(q)] - 1;
          if (l < nlev) {
            const std::size_t NL = static_cast<std::size_t>(Nm) << l;
            for (int c = 0; c < 3; ++c)
              flat[off[static_cast<std::size_t>(q)] + c * NL + static_cast<std::size_t>(cell_l(pd.m_rdata[kX + c][n], l))] += 1;
          }
          q = pcl.pparent[static_cast<std::size_t>(q)];
        }
      }
    });
    // (in chunks: ReduceLongSum takes an int count)
    for (std::size_t a = 0; a < flat.size(); a += (std::size_t(1) << 30))
      ax::ParallelDescriptor::ReduceLongSum(flat.data() + a, static_cast<int>(std::min(flat.size() - a, std::size_t(1) << 30)));
    std::vector<std::vector<std::int64_t>> occ(static_cast<std::size_t>(np));
    for (int q = 0; q < np; ++q)
      occ[static_cast<std::size_t>(q)].assign(flat.begin() + static_cast<std::ptrdiff_t>(off[static_cast<std::size_t>(q)]),
                                              flat.begin() + static_cast<std::ptrdiff_t>(off[static_cast<std::size_t>(q) + 1]));
    boxes = zoom::region_tag_boxes(pcl, nlev, Nm, occ, trim, grow, bfac, eff, pb);
    T.prep += now() - t0;
  }

  // The contamination per finest region (amrex_pm_zoom_region_contamination):
  // per leaf patch, the particles of each class inside its own tag box and
  // inside the connected region (box_components.hpp) of the hydro level
  // min(its level, finest) that holds the box's centre. Collective.
  void zoom_region_contamination(const pm::PMState& s, const std::vector<zoom::RegionBox>& pb,
                                 std::vector<ZoomRegionContamination>& out) {
    out.clear();
    const ParticleClasses& pcl = s.classes;
    if (!pcl.regions()) return;
    if (!loaded) throw std::runtime_error("zoom_levels: the particles are not on the level");
    const double t0 = now();
    const int nc = pcl.nclass(), np = pcl.npatch();
    std::vector<char> parent_of_some(static_cast<std::size_t>(np), 0);
    for (int q = 1; q < np; ++q) parent_of_some[static_cast<std::size_t>(pcl.pparent[static_cast<std::size_t>(q)])] = 1;
    const int fin = state ? state->finest : 0;
    std::vector<ax::BoxArray> rba;  // per region: its connected region of the level examined (empty: none)
    std::vector<zoom::RegionBox> rbox;
    for (int q = 1; q < np; ++q) {
      if (parent_of_some[static_cast<std::size_t>(q)]) continue;
      ZoomRegionContamination z;
      z.patch = q;
      z.level = std::min(static_cast<int>(pcl.plevel[static_cast<std::size_t>(q)]), fin);
      z.inside.assign(static_cast<std::size_t>(nc), 0);
      z.in_box.assign(static_cast<std::size_t>(nc), 0);
      zoom::RegionBox b;
      b.level = -1;
      if (static_cast<int>(pb.size()) > q) b = pb[static_cast<std::size_t>(q)];
      ax::BoxArray ba;
      if (z.level == 0) {
        z.cells = static_cast<std::int64_t>(Nm) * Nm * Nm;
        for (int c = 0; c < 3; ++c) z.hi[c] = Nm - 1;
      } else if (b.level >= 0) {
        const ax::BoxArray& lba = state->fine[static_cast<std::size_t>(z.level) - 1].ba;
        const int NLb = Nm << b.level;
        int cc[3];
        for (int c = 0; c < 3; ++c) {
          const std::int64_t m = (b.lo[c] + b.cnt[c] / 2) % NLb;
          cc[c] = static_cast<int>(z.level >= b.level ? m << (z.level - b.level) : m >> (b.level - z.level));
        }
        const ax::Periodicity per(ax::IntVect(Nm << z.level));
        for (const std::vector<int>& idx : boxcomp::component_boxes(lba, per)) {
          bool has = false;
          for (int i : idx) has = has || lba[i].contains(ax::IntVect(cc[0], cc[1], cc[2]));
          if (!has) continue;
          ba = boxcomp::subset(lba, idx);
          z.cells = static_cast<std::int64_t>(ba.numPts());
          const ax::Box mb = ba.minimalBox();
          for (int c = 0; c < 3; ++c) {
            z.lo[c] = mb.smallEnd(c);
            z.hi[c] = mb.bigEnd(c);
          }
        }
      }
      out.push_back(z);
      rba.push_back(ba);
      rbox.push_back(b);
    }
    const std::size_t nr = out.size();
    if (nr == 0) return;
    std::vector<Long> cnt(2 * nr * static_cast<std::size_t>(nc), 0);
    for_tiles([&](int lev, const ax::MFIter& mfi) {
      auto& pt = tile(lev, mfi);
      const int n_ = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < n_; ++n) {
        if (pd.m_idata[kType][n] != 0) continue;
        const int cls = pcl.class_of(static_cast<Long>(ax::ParticleIDWrapper(pd.m_idcpu[n])) - 1);
        for (std::size_t r = 0; r < nr; ++r) {
          const ZoomRegionContamination& z = out[r];
          const zoom::RegionBox& b = rbox[r];
          if (z.level == 0 ? true
                           : !rba[r].empty() && rba[r].contains(ax::IntVect(cell_l(pd.m_rdata[kX][n], z.level),
                                                                            cell_l(pd.m_rdata[kX + 1][n], z.level),
                                                                            cell_l(pd.m_rdata[kX + 2][n], z.level))))
            cnt[(2 * r) * static_cast<std::size_t>(nc) + static_cast<std::size_t>(cls)] += 1;
          if (b.level >= 0) {
            const int NLb = Nm << b.level;
            bool in = true;
            for (int c = 0; c < 3 && in; ++c)
              in = f::mod(cell_l(pd.m_rdata[kX + c][n], b.level) - static_cast<int>(b.lo[c]) + NLb, NLb) < b.cnt[c];
            if (in) cnt[(2 * r + 1) * static_cast<std::size_t>(nc) + static_cast<std::size_t>(cls)] += 1;
          }
        }
      }
    });
    ax::ParallelDescriptor::ReduceLongSum(cnt.data(), static_cast<int>(cnt.size()));
    for (std::size_t r = 0; r < nr; ++r)
      for (int c = 0; c < nc; ++c) {
        out[r].inside[static_cast<std::size_t>(c)] = cnt[(2 * r) * static_cast<std::size_t>(nc) + static_cast<std::size_t>(c)];
        out[r].in_box[static_cast<std::size_t>(c)] = cnt[(2 * r + 1) * static_cast<std::size_t>(nc) + static_cast<std::size_t>(c)];
      }
    T.prep += now() - t0;
  }

  // ---- the star-formation sink's particles (docs/stage_f.md section 2) ------

  // One star per sink event: x and v from level-0 gas-cell units to the
  // particle's (DM grid) units (x ndmr/ngasr), the mass as given, the home
  // cell, an id Npart + 1 + (its rank among this call's events by position)
  // and a type 1; placed on this rank's first tile (or, from a rank without
  // a PM box, on the lowest rank's with one) and moved by a Redistribute.
  // Collective. Returns the global number added.
  Long add_stars(pm::PMState& s, const std::vector<SinkEvent>& ev, double a_form) {
    if (!state) throw std::runtime_error("the star-formation sink needs amrex_state = 1");
    const double t0 = now();
    const Long nmine = static_cast<Long>(ev.size());
    // the ids are independent of the rank count: every rank gathers this
    // call's events (one event per cell, so the positions are distinct),
    // sorts them by position, and numbers each by its rank in that order.
    // The events are found on the hydro's (refined) grids, whose mapping is
    // not the PM's: a rank with events but no PM box (possible under
    // amrex_balance = 1) hands them to the lowest rank that has a box. The
    // other ranks add their own, as before.
    constexpr int kRec = 7;  // x[3], v[3], mass
    std::vector<float> mine(static_cast<std::size_t>(kRec * nmine));
    for (Long q = 0; q < nmine; ++q) {
      const SinkEvent& e = ev[static_cast<std::size_t>(q)];
      float* o = &mine[static_cast<std::size_t>(kRec * q)];
      for (int c = 0; c < 3; ++c) o[c] = e.x[c], o[3 + c] = e.v[c];
      o[6] = e.mass;
    }
    const int nranks = ax::ParallelDescriptor::NProcs();
    const int myproc = ax::ParallelDescriptor::MyProc();
    const int has_box = ax::MFIter(pot).isValid() ? 1 : 0;
    std::vector<int> counts(static_cast<std::size_t>(nranks), static_cast<int>(kRec * nmine)),
        displs(static_cast<std::size_t>(nranks), 0), has(static_cast<std::size_t>(nranks), has_box);
    std::vector<float> all = mine;
#ifdef AMREX_USE_MPI
    if (nranks > 1) {
      const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
      const int cnt = static_cast<int>(kRec * nmine);
      MPI_Allgather(&cnt, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
      MPI_Allgather(&has_box, 1, MPI_INT, has.data(), 1, MPI_INT, comm);
      int off = 0;
      for (int r = 0; r < nranks; ++r) {
        displs[static_cast<std::size_t>(r)] = off;
        off += counts[static_cast<std::size_t>(r)];
      }
      all.resize(static_cast<std::size_t>(off));
      MPI_Allgatherv(mine.data(), cnt, MPI_FLOAT, all.data(), counts.data(), displs.data(), MPI_FLOAT, comm);
    }
#endif
    const Long total = static_cast<Long>(all.size() / kRec);
    if (total == 0) return 0;
    std::vector<Long> order(static_cast<std::size_t>(total));
    for (Long q = 0; q < total; ++q) order[static_cast<std::size_t>(q)] = q;
    auto less = [&](Long a, Long b) {
      for (int c = 0; c < 3; ++c) {
        const float xa = all[static_cast<std::size_t>(kRec * a + c)], xb = all[static_cast<std::size_t>(kRec * b + c)];
        if (xa != xb) return xa < xb;
      }
      return false;
    };
    std::sort(order.begin(), order.end(), less);
    std::vector<Long> rank_of(static_cast<std::size_t>(total));  // position in the sorted order
    for (Long q = 0; q < total; ++q) rank_of[static_cast<std::size_t>(order[static_cast<std::size_t>(q)])] = q;
    int receiver = -1;  // the lowest rank with a PM box
    for (int r = 0; r < nranks && receiver < 0; ++r)
      if (has[static_cast<std::size_t>(r)]) receiver = r;
    if (receiver < 0) throw std::runtime_error("add_stars: no rank has a PM box");
    // the global indices (into `all`) of the events this rank adds
    std::vector<Long> add;
    for (int r = 0; r < nranks; ++r) {
      const bool adds = (r == myproc && has_box) || (myproc == receiver && !has[static_cast<std::size_t>(r)]);
      if (!adds) continue;
      const Long q0 = displs[static_cast<std::size_t>(r)] / kRec, nq = counts[static_cast<std::size_t>(r)] / kRec;
      for (Long q = 0; q < nq; ++q) add.push_back(q0 + q);
    }
    const double scale = s.pc.ndmr / s.pc.ngasr;
    if (!add.empty()) {
      ax::MFIter mfi(pot);
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const std::size_t n0 = pt.numParticles();
      pt.resize(n0 + add.size());
      const PTD pd = pt.getParticleTileData();
      for (std::size_t a = 0; a < add.size(); ++a) {
        const Long g = add[a];
        const float* e = &all[static_cast<std::size_t>(kRec * g)];
        const int n_ = static_cast<int>(n0 + a);
        for (int c = 0; c < 3; ++c) {
          const float x = static_cast<float>(f::mod(static_cast<double>(e[c]) * scale, s.pc.ndmr));
          pd.m_rdata[kX + c][n_] = x;
          pd.m_rdata[kV + c][n_] = static_cast<float>(static_cast<double>(e[3 + c]) * scale);
          pd.m_rdata[c][n_] = fpos(x);
        }
        pd.m_rdata[kM][n_] = e[6];
        pd.m_rdata[kA][n_] = static_cast<float>(a_form);
        pd.m_idata[kType][n_] = 1;
        pd.m_idcpu[n_] = ax::SetParticleIDandCPU(Npart + 1 + s.nstar + rank_of[static_cast<std::size_t>(g)], myproc);
      }
    }
    s.nstar += total;
    if (subcycle)
      pc->Redistribute(0, 0);  // level-0 particles until the next hydro call's start (docs/stage_g.md section 6)
    else
      pc->Redistribute();
    T.prep += now() - t0;
    return total;
  }

  // Every star into rank 0's s.stars (sorted by id). Collective.
  Long gather_stars(pm::PMState& s) {
    std::vector<pm::Star> mine;
    for_tiles([&](int l, const ax::MFIter& mfi) {
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) {
        if (pd.m_idata[kType][n] == 0) continue;
        pm::Star st;
        st.id = static_cast<Long>(ax::ParticleIDWrapper(pd.m_idcpu[n]));
        for (int c = 0; c < 3; ++c) {
          st.x[c] = pd.m_rdata[kX + c][n];
          st.v[c] = pd.m_rdata[kV + c][n];
        }
        st.mass = pd.m_rdata[kM][n];
        st.a_form = pd.m_rdata[kA][n];
        mine.push_back(st);
      }
    });
    const bool io = ax::ParallelDescriptor::IOProcessor();
    const int nranks = ax::ParallelDescriptor::NProcs();
    Long total = static_cast<Long>(mine.size());
    if (nranks == 1) {
      s.stars = std::move(mine);
    } else {
#ifdef AMREX_USE_MPI
      const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
      const int root = ax::ParallelDescriptor::IOProcessorNumber();
      const int cnt = static_cast<int>(mine.size() * sizeof(pm::Star));
      std::vector<int> counts(nranks), displs(nranks);
      MPI_Gather(&cnt, 1, MPI_INT, counts.data(), 1, MPI_INT, root, comm);
      std::vector<pm::Star> all;
      if (io) {
        int off = 0;
        for (int r = 0; r < nranks; ++r) {
          displs[r] = off;
          off += counts[r];
        }
        all.resize(static_cast<std::size_t>(off) / sizeof(pm::Star));
      }
      MPI_Gatherv(mine.data(), cnt, MPI_BYTE, all.data(), counts.data(), displs.data(), MPI_BYTE, root, comm);
      if (io) s.stars = std::move(all);
      MPI_Allreduce(MPI_IN_PLACE, &total, 1, MPI_LONG_LONG, MPI_SUM, comm);
#endif
    }
    if (io) std::sort(s.stars.begin(), s.stars.end(), [](const pm::Star& a, const pm::Star& b) { return a.id < b.id; });
    return total;
  }

  // s.stars (the same list on every rank) onto the level: each rank keeps
  // the stars whose home cell lies in its boxes
  void load_stars(const pm::PMState& s) {
    const int myproc = ax::ParallelDescriptor::MyProc();
    const auto assign = locator.getGridAssignor();
    const double xdg = x_dm_m;
    const int NN = Nm;
    for (const pm::Star& st : s.stars) {
      const int h[3] = {f::mod(f::int4(static_cast<double>(st.x[0]) * xdg), NN),
                        f::mod(f::int4(static_cast<double>(st.x[1]) * xdg), NN),
                        f::mod(f::int4(static_cast<double>(st.x[2]) * xdg), NN)};
      const auto gt = assign(ax::IntVect(h[0], h[1], h[2]), ax::IntVect(0));
      if (gt.first < 0) throw std::runtime_error("pm_backend = amrex: a star has no home box");
      if (dm[gt.first] != myproc) continue;
      auto& pt = pc->DefineAndReturnParticleTile(0, gt.first, 0);
      const std::size_t n0 = pt.numParticles();
      pt.resize(n0 + 1);
      const PTD pd = pt.getParticleTileData();
      const int n_ = static_cast<int>(n0);
      for (int c = 0; c < 3; ++c) {
        pd.m_rdata[c][n_] = fpos(st.x[c]);
        pd.m_rdata[kX + c][n_] = st.x[c];
        pd.m_rdata[kV + c][n_] = st.v[c];
      }
      pd.m_rdata[kM][n_] = st.mass;
      pd.m_rdata[kA][n_] = st.a_form;
      pd.m_idata[kType][n_] = 1;
      pd.m_idcpu[n_] = ax::SetParticleIDandCPU(st.id, myproc);
    }
  }

  void prep(const pm::PMState& s, const float* u_gas, const float* v_gas, const float* e_gas, int kind) {
    const double t0 = now();
    const int myproc = ax::ParallelDescriptor::MyProc();
    const int nlocal = pot.local_size();
    if (state) {
      // amrex_state = 1: the particles are on the level already (load_particles,
      // drift); only the gas below
      if (!loaded) throw std::runtime_error("amrex_state = 1: amrex_pm_load_particles was not called");
      if (kind != 2) throw std::runtime_error("amrex_state = 1 needs hydro_scheme = unsplit");
      for (int l = 0; l <= finest(); ++l) {
        FFab& G = GAS(l);
        const FFab& S = l == 0 ? state->G : state->fine[static_cast<std::size_t>(l) - 1].G;
        for (ax::MFIter mfi(G); mfi.isValid(); ++mfi) {
          auto g = G.array(mfi);
          auto ga = S.const_array(mfi);
          ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
            for (int m = 0; m < 5; ++m) g(i, j, k, m) = ga(i, j, k, gs::kU + m);
            g(i, j, k, 5) = ga(i, j, k, gs::kE);
            g(i, j, k, 6) = g(i, j, k, 7) = 0.0f;
          });
        }
      }
      T.prep += now() - t0;
      return;
    }
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi)
      pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).resize(0);
    const auto assign = locator.getGridAssignor();
    const int nt = nthreads_max();
    std::vector<std::vector<std::vector<std::int64_t>>> lists(nt, std::vector<std::vector<std::int64_t>>(nlocal));
    const double xdg = x_dm_m;
    const int NN = Nm;
    Long bad = 0;
#pragma omp parallel reduction(+ : bad)
    {
      auto& mine = lists[thread_id()];
#pragma omp for schedule(static)
      for (std::int64_t ip = 1; ip <= Npart; ++ip) {
        const float* p = s.xv_p(ip);
        const int i = f::mod(f::int4(static_cast<double>(p[0]) * xdg), NN);
        const int j = f::mod(f::int4(static_cast<double>(p[1]) * xdg), NN);
        const int k = f::mod(f::int4(static_cast<double>(p[2]) * xdg), NN);
        const auto gt = assign(ax::IntVect(i, j, k), ax::IntVect(0));
        if (gt.first < 0) {
          bad += 1;
          continue;
        }
        if (dm[gt.first] == myproc) mine[pot.localindex(gt.first)].push_back(ip);
      }
    }
    if (bad) throw std::runtime_error("pm_backend = amrex: a particle has no home box");
    const double t1 = now();
    T.p_locate += t1 - t0;
    Long nmine = 0;
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
      const int b = mfi.LocalIndex();
      std::size_t n = 0;
      for (int t = 0; t < nt; ++t) n += lists[t][b].size();
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      pt.resize(n);
      const PTD pd = pt.getParticleTileData();
      std::size_t n0 = 0;
      for (int t = 0; t < nt; ++t) {
        const auto& L = lists[t][b];
#pragma omp parallel for schedule(static)
        for (std::size_t q = 0; q < L.size(); ++q) {
          const std::int64_t ip = L[q];
          const float* p = s.xv_p(ip);
          const int n_ = static_cast<int>(n0 + q);
          const int i = f::mod(f::int4(static_cast<double>(p[0]) * xdg), NN);
          const int j = f::mod(f::int4(static_cast<double>(p[1]) * xdg), NN);
          const int k = f::mod(f::int4(static_cast<double>(p[2]) * xdg), NN);
          pd.m_rdata[0][n_] = static_cast<float>(i) + 0.5f;
          pd.m_rdata[1][n_] = static_cast<float>(j) + 0.5f;
          pd.m_rdata[2][n_] = static_cast<float>(k) + 0.5f;
          for (int c = 0; c < 3; ++c) {
            pd.m_rdata[kX + c][n_] = p[c];
            pd.m_rdata[kV + c][n_] = p[3 + c];
          }
          pd.m_rdata[kM][n_] = 0.0f;
          pd.m_rdata[kA][n_] = 0.0f;
          pd.m_idata[kType][n_] = 0;
          pd.m_idcpu[n_] = ax::SetParticleIDandCPU(ip, myproc);
        }
        n0 += L.size();
      }
      nmine += static_cast<Long>(n);
    }
    ax::ParallelDescriptor::ReduceLongSum(nmine);
    if (nmine != Npart) throw std::runtime_error("pm_backend = amrex: the particle count does not add up");
    T.p_fill += now() - t1;
    // the gas (every rank holds the full host grid)
    const int NG = Ng;
    const bool mf_ = mf;
    for (ax::MFIter mfi(gas); mfi.isValid(); ++mfi) {
      auto g = gas.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        const std::int64_t gc = i + static_cast<std::int64_t>(NG) * (j + static_cast<std::int64_t>(NG) * k);
        for (int m = 0; m < 5; ++m) g(i, j, k, m) = u_gas[gc * 5 + m];
        if (kind == 2) {
          g(i, j, k, 5) = e_gas ? e_gas[gc] : 0.0f;
          g(i, j, k, 6) = g(i, j, k, 7) = 0.0f;
        } else if (mf_ && v_gas) {
          for (int m = 0; m < 3; ++m) g(i, j, k, 5 + m) = v_gas[gc * 3 + m];
        } else {
          g(i, j, k, 5) = g(i, j, k, 6) = g(i, j, k, 7) = 0.0f;
        }
      });
    }
    T.prep += now() - t0;
  }

  // ---- calc_density_field: CIC in int64 fixed point + the gas -------------

  // The home cell at level l of a particle in the tile of box bx, as the
  // periodic image nearest to the box (sub-cycling: a particle may sit a
  // few cells outside its box, also across the periodic boundary; inside
  // its box this is the home cell itself)
  static AMREX_FORCE_INLINE void home_near(const float pos[3], int l, const ax::Box& bx, int NN, int h[3]) {
    for (int c = 0; c < 3; ++c)
      h[c] = near_image(home_l(pos[c], l), (bx.smallEnd(c) + bx.bigEnd(c)) / 2, NN);
  }

  // The CIC deposit of level l's particles into ACC(l) (its own mesh, in
  // density units: mass 8^l, with the level's fixed point), then
  // SumBoundary. bad counts the corners outside the ghost layer.
  // offset != 0 (pm_level_subcycle): every particle deposited where its
  // drift by offset would put it (the drift's arithmetic, nothing stored),
  // unless that moves it more than kPredict of the level's cells in a
  // direction (then where it is; counted): a rule of the particle alone, not
  // of the box it sits in, whose size depends on the rank count.
  // only (pm_level_subcycle): deposit only the tiles whose boxes, grown by
  // the deposit's ghost layers, meet these boxes (the cells a caller reads;
  // the other tiles cannot reach them)
  void deposit_level(int l, double mass, Long& bad, double offset = 0, const ax::BoxArray* only = nullptr) {
    LFab& A = ACC(l);
    A.setVal(0);
    const int NN = Nm << l;
    const int bits = BITS(l);
    const double scale = std::ldexp(1.0, 3 * l);  // mass per level-l cell -> density per level-0 mesh cell
    const double r3 = static_cast<double>(r) * r * r;
    const rpk::MeshGeom g = l == 0 ? mg : mesh_geom(l);
    const int ng = A.nGrow();
    const double nd = ndmr;
    const double cells_per_dm = x_dm_m * static_cast<double>(1 << l);  // the level's cells per DM-grid cell
    Long unpred = 0, bad_seen = bad;
    for (ax::MFIter mfi(A); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      const ax::Box gbx = ax::grow(bx, ng);
      if (only && !only->intersects(gbx)) continue;
      const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx), glen = ax::length(gbx);
      const Long ngc = gbx.numPts();
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      const int nt = nthreads_max();
      std::vector<Long> buf(static_cast<std::size_t>(nt) * ngc, 0);
      auto a = A.array(mfi);
#pragma omp parallel reduction(+ : bad, unpred)
      {
        Long* mine = buf.data() + static_cast<std::size_t>(thread_id()) * ngc;
#pragma omp for schedule(static)
        for (int n = 0; n < np; ++n) {
          float x[3] = {pd.m_rdata[kX][n], pd.m_rdata[kX + 1][n], pd.m_rdata[kX + 2][n]};
          int h[3] = {home_l(pd.m_rdata[0][n], l), home_l(pd.m_rdata[1][n], l), home_l(pd.m_rdata[2][n], l)};
          if (ng > 1) {
            const float pos[3] = {pd.m_rdata[0][n], pd.m_rdata[1][n], pd.m_rdata[2][n]};
            home_near(pos, l, bx, NN, h);
            if (offset != 0) {
              bool near = true;
              for (int c = 0; c < 3; ++c)
                if (std::fabs(static_cast<double>(pd.m_rdata[kV + c][n]) * offset) * cells_per_dm > kPredict) near = false;
              if (near) {
                float pv[3];
                for (int c = 0; c < 3; ++c) {
                  const double t = static_cast<double>(x[c]) + static_cast<double>(pd.m_rdata[kV + c][n]) * offset + nd;
                  x[c] = static_cast<float>(f::mod(t, nd));
                  pv[c] = fpos(x[c]);
                }
                home_near(pv, l, bx, NN, h);
              } else {
                unpred += 1;
              }
            }
          }
          // dark matter: the particle mass; a star: its gas mass (mean-matter
          // x level-0 gas-cell volumes) spread over the r^3 mesh cells of a
          // gas cell, i.e. mass_gas r^3 per mesh cell of full weight
          const double m = (pd.m_idata[kType][n] == 0 ? dm_mass_of(mass, pd.m_rdata[kM][n])
                                                       : static_cast<double>(pd.m_rdata[kM][n]) * r3) * scale;
          const rpk::Cic c = rpk::cic_weights(g, x);
          rpk::cic_corners(c, [&](int i, int j, int k, double w) {
            const int ii = near_image(i - 1, h[0], NN), jj = near_image(j - 1, h[1], NN),
                      kk = near_image(k - 1, h[2], NN);
            if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) {
              bad += 1;
              return;
            }
            mine[(ii - glo.x) + glen.x * ((jj - glo.y) + static_cast<Long>(glen.y) * (kk - glo.z))] +=
                to_fx(w * m, bits);
          });
        }
      }
      ax::ParallelForOMP(gbx, [=, &buf](int i, int j, int k) {
        const Long idx = (i - glo.x) + glen.x * ((j - glo.y) + static_cast<Long>(glen.y) * (k - glo.z));
        Long sum = 0;
        for (int t = 0; t < nt; ++t) sum += buf[static_cast<std::size_t>(t) * ngc + idx];
        a(i, j, k) += sum;
      });
      if (bad > bad_seen) {  // the failure path only: name the tile's first offending particles
        const int lo3[3] = {glo.x, glo.y, glo.z}, hi3[3] = {ghi.x, ghi.y, ghi.z};
        int shown = 0;
        for (int n = 0; n < np && shown < 4; ++n) {
          const float x[3] = {pd.m_rdata[kX][n], pd.m_rdata[kX + 1][n], pd.m_rdata[kX + 2][n]};
          const int h[3] = {home_l(pd.m_rdata[0][n], l), home_l(pd.m_rdata[1][n], l), home_l(pd.m_rdata[2][n], l)};
          const rpk::Cic c = rpk::cic_weights(g, x);
          const int ci[3] = {near_image(c.i1 - 1, h[0], NN), near_image(c.j1 - 1, h[1], NN),
                             near_image(c.k1 - 1, h[2], NN)};
          bool out = false;
          for (int d = 0; d < 3; ++d)
            if (ci[d] < lo3[d] || ci[d] + 1 > hi3[d] || h[d] < lo3[d] + ng || h[d] > hi3[d] - ng) out = true;
          if (!out) continue;
          ++shown;
          std::fprintf(stderr,
                       "deposit_level %d rank %d box [%d %d %d]-[%d %d %d] ng %d particle %d/%d id %lld type %d "
                       "x %.9g %.9g %.9g v %.9g %.9g %.9g pos %.9g %.9g %.9g home %d %d %d cic %d %d %d m %.6g a %.6g\n",
                       l, ax::ParallelDescriptor::MyProc(), bx.smallEnd(0), bx.smallEnd(1), bx.smallEnd(2),
                       bx.bigEnd(0), bx.bigEnd(1), bx.bigEnd(2), ng, n, np,
                       static_cast<long long>(ax::ParticleIDWrapper(pd.m_idcpu[n])), pd.m_idata[kType][n],
                       x[0], x[1], x[2], pd.m_rdata[kV][n], pd.m_rdata[kV + 1][n], pd.m_rdata[kV + 2][n],
                       pd.m_rdata[0][n], pd.m_rdata[1][n], pd.m_rdata[2][n], h[0], h[1], h[2], ci[0], ci[1],
                       ci[2], pd.m_rdata[kM][n], pd.m_rdata[kA][n]);
        }
        std::fprintf(stderr, "deposit_level %d rank %d: %lld bad corners in this tile, %d particles shown\n", l,
                     ax::ParallelDescriptor::MyProc(), static_cast<long long>(bad - bad_seen), shown);
        bad_seen = bad;
      }
    }
    const double t1 = now();
    A.SumBoundary(PER(l));  // fold the ghost deposits into their owners (int64: exact)
    T.sumbnd += now() - t1;
    T.s_unpred += unpred;
  }

  // pm_level_solve: level l's deposits restricted onto its parent and added
  // into TOT(l - 1): the total of its valid cells and, in its uncovered
  // ghost cells, the CIC mass of its own particles that fell outside the
  // level. The restriction is the [1, 3, 3, 1]/8 stencil per dimension
  // (the parent cell's two children and their outer neighbours), not the
  // plain mean of the 8 children: a fine CIC cloud restricted by the mean
  // is a sharper source than the parent's own CIC (NGP-like at the parent's
  // resolution), whose 7-point Laplacian then gives 5-8 % force errors 8
  // parent cells away (the lattice anisotropy that the CIC smoothing
  // cancels); the parent CIC's spectrum is the fine one's times
  // cos^2(k h_f / 2), i.e. the fine field filtered with [1, 2, 1]/4, and
  // sampling that at the parent centres (half a fine cell off the fine
  // centres) with the two-point mean gives [1, 3, 3, 1]/8: the parent sees
  // every fine level's mass as its own CIC would, times one more
  // half-fine-cell top-hat. Mass is conserved (each fine cell's weights
  // sum to 1/8 in 3-D: the mean density). Integer arithmetic: exact and
  // layout-independent. Collective.
  void restrict_and_spill(int l) {
    FineMesh& M = fm[static_cast<std::size_t>(l) - 1];
    const int db = BITS(l - 1) - BITS(l);  // 0 or 3
    const Long mul = Long(1) << db;
    // the spill reaches ng fine cells beyond the boxes (the deposits' ghost
    // layers), i.e. the parent cells within (ng + 2) / 2 of the coarsened box
    const int ng = M.acc.nGrow(), ngc = (ng + 2) / 2;
    // A parent cell whose stencil spans several of the level's boxes gets
    // one partial sum from each; truncating each partial by the division
    // would make the total depend on how the boxes are cut (by the rank
    // count: AmrMesh chops the refined grids by it). The partials carry
    // their floor quotient and remainder and are divided once after the
    // sum: exact, layout-independent (docs/stage_g.md section 1 item 3).
    LFab cr(ax::coarsen(M.ba, 2), M.dm, 2, ngc);
    cr.setVal(0);
    for (ax::MFIter mfi(cr); mfi.isValid(); ++mfi) {
      const ax::Box cbx = mfi.validbox();
      const ax::Box fbx = M.ba[mfi.index()];
      const ax::Box fgb = ax::grow(fbx, ng);
      auto c = cr.array(mfi);
      auto t = M.tot.const_array(mfi);
      auto a = M.acc.const_array(mfi);
      auto cv = M.cov.const_array(mfi);
      ax::ParallelForOMP(ax::grow(cbx, ngc), [=](int i, int j, int k) {
        static constexpr int kw[4] = {1, 3, 3, 1};
        i128 sum = 0;
        for (int dk = -1; dk <= 2; ++dk)
          for (int dj = -1; dj <= 2; ++dj)
            for (int di = -1; di <= 2; ++di) {
              const ax::IntVect f(2 * i + di, 2 * j + dj, 2 * k + dk);
              Long v;
              if (fbx.contains(f))
                v = t(f);  // this box's own cells: the level's total there
              else if (fgb.contains(f) && cv(f) == 0)
                v = a(f);  // outside the level: this box's particles' spill
              else
                continue;  // another box's cell (it adds it) or beyond the reach of any CIC cloud
              sum += static_cast<i128>(v) * (kw[di + 1] * kw[dj + 1] * kw[dk + 1]);
            }
        const i128 S = sum * mul;
        i128 q = S / 512, rem = S % 512;
        if (rem < 0) {
          rem += 512;
          q -= 1;
        }
        c(i, j, k, 0) = static_cast<Long>(q);
        c(i, j, k, 1) = static_cast<Long>(rem);
      });
    }
    LFab R(BA(l - 1), DM(l - 1), 2, 0);
    R.setVal(0);
    R.ParallelAdd(cr, 0, 0, 2, ngc, 0, PER(l - 1));
    LFab& Tp = TOT(l - 1);
    for (ax::MFIter mfi(Tp); mfi.isValid(); ++mfi) {
      auto t = Tp.array(mfi);
      auto r = R.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { t(i, j, k) += r(i, j, k, 0) + r(i, j, k, 1) / 512; });
    }
  }

  // pm_level_solve: the density of level l into POT(l): the level's gas,
  // its total deposit and, below level 0, the parent level's own deposit
  // prolonged (piecewise constant), rounded to float once
  void rho_level(int l) {
    FFab& P = POT(l);
    const LFab& Tt = TOT(l);
    const FFab& G = GAS(l);
    const int rr = r;
    const int bits = BITS(l);
    if (l == 0) {
      for (ax::MFIter mfi(P); mfi.isValid(); ++mfi) {
        auto p = P.array(mfi);
        auto t = Tt.const_array(mfi);
        auto gsa = G.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          const double rho = gsa(i / rr, j / rr, k / rr, 0);
          p(i, j, k) = static_cast<float>(rho + std::ldexp(static_cast<double>(t(i, j, k)), -bits));
        });
      }
      return;
    }
    FineMesh& M = fm[static_cast<std::size_t>(l) - 1];
    LFab po(ax::coarsen(M.ba, 2), M.dm, 1, 0);
    po.setVal(0);
    po.ParallelCopy(OWN(l - 1), 0, 0, 1, 0, 0, PER(l - 1));
    const int bp = BITS(l - 1);
    for (ax::MFIter mfi(P); mfi.isValid(); ++mfi) {
      auto p = P.array(mfi);
      auto t = Tt.const_array(mfi);
      auto o = po.const_array(mfi);
      auto gsa = G.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        const double rho = gsa(i / rr, j / rr, k / rr, 0);
        p(i, j, k) = static_cast<float>(rho + std::ldexp(static_cast<double>(t(i, j, k)), -bits) +
                                        std::ldexp(static_cast<double>(o(i >> 1, j >> 1, k >> 1)), -bp));
      });
    }
  }

  // The mean of level 0's density (in pot): an exact fixed-point sum
  void level0_mean() {
    i128 S = 0;
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
      auto p = pot.const_array(mfi);
      const ax::Box bx = mfi.validbox();
      const int nt = nthreads_max();
      std::vector<i128> part(static_cast<std::size_t>(nt), 0);
#pragma omp parallel
      {
        i128 mine = 0;
        const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
#pragma omp for schedule(static) collapse(2)
        for (int k = lo.z; k <= hi.z; ++k)
          for (int j = lo.y; j <= hi.y; ++j)
            for (int i = lo.x; i <= hi.x; ++i) mine += to_fx128(static_cast<double>(p(i, j, k)), kDensBits);
        part[static_cast<std::size_t>(thread_id())] = mine;
      }
      for (int t = 0; t < nt; ++t) S += part[static_cast<std::size_t>(t)];
    }
    allreduce_i128(&S, 1);
    rho_mean = from_fx128(S, kDensBits) / (static_cast<double>(Nm) * Nm * Nm);
  }

  // levels: also the refined levels' densities (the sub-cycled step's level-0
  // kick needs level 0's only)
  void density(double mass, bool levels = true) {
    const double t0 = now();
    Long bad = 0;
    const int nf = finest();
    for (int l = 0; l <= nf; ++l) {
      if (l == 1) T.deposit += now() - t0;
      // the fixed point's range: a particle of full weight must fit the level
      if (l > 0 && mass * std::ldexp(1.0, 3 * l) > std::ldexp(1.0, 62 - BITS(l)))
        throw std::runtime_error("pm_level_solve: the particle mass overflows level " + std::to_string(l) +
                                 "'s fixed point (lighter particles or fewer levels)");
      deposit_level(l, mass, bad);
    }
    if (bad) throw std::runtime_error("pm_backend = amrex: a CIC corner fell outside the ghost layer");
    if (level_solve) {
      // own and total deposits per level, the finer levels restricted onto
      // their parents, the densities, the mean of level 0's (fixed point:
      // exact and layout-independent)
      const double t2 = now();
      for (int l = 0; l <= nf; ++l) {
        ax::Copy(OWN(l), ACC(l), 0, 0, 1, 0);
        ax::Copy(TOT(l), ACC(l), 0, 0, 1, 0);
      }
      for (int l = nf; l >= 1; --l) restrict_and_spill(l);
      for (int l = 0; l <= (levels ? nf : 0); ++l) rho_level(l);
      level0_mean();
      if (std::getenv("RADRAY_PM_LEVEL_DEBUG")) {
        // the mass of every level's deposits (density x cell volume): the
        // total on level 0 must be the particles' (DM + stars)
        for (int l = 0; l <= nf; ++l) {
          i128 so = 0, st = 0;
          for (ax::MFIter mfi(TOT(l)); mfi.isValid(); ++mfi) {
            auto t = TOT(l).const_array(mfi);
            auto o = OWN(l).const_array(mfi);
            ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
              st += t(i, j, k);
              so += o(i, j, k);
            });
          }
          i128 v[2] = {so, st};
          allreduce_i128(v, 2);
          if (ax::ParallelDescriptor::IOProcessor())
            std::fprintf(stderr, "PM level debug: level %d: own mass %.9e, total mass %.9e (mesh cells %lld, mean density %.9e)\n",
                         l, from_fx128(v[0], BITS(l)) / std::ldexp(1.0, 3 * l),
                         from_fx128(v[1], BITS(l)) / std::ldexp(1.0, 3 * l), static_cast<long long>(BA(l).numPts()),
                         rho_mean);
        }
      }
      T.d_lev += now() - t2;
      if (nf == 0) T.deposit += now() - t0;
      return;
    }
    // density = the gas density of the gas cell the mesh cell lies in + the
    // DM mass (the original: float, added particle by particle; here one
    // rounding of the exact sum)
    const int rr = r;
    if (fine_levels() > 0) {
      // pm_gas_levels: the gas cell is the finest level's cell holding the
      // mesh cell (composite_density), the same rounding of the sum
      FFab gm(ba, dm, 1, 0);
      composite_density(gm);
      for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
        auto p = pot.array(mfi);
        auto a = acc.const_array(mfi);
        auto gc = gm.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          const double rho = gc(i, j, k);
          p(i, j, k) = static_cast<float>(rho + std::ldexp(static_cast<double>(a(i, j, k)), -kDensBits));
        });
      }
      T.deposit += now() - t0;
      return;
    }
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
      auto p = pot.array(mfi);
      auto a = acc.const_array(mfi);
      auto gs = gas.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        const double rho = gs(i / rr, j / rr, k / rr, 0);
        p(i, j, k) = static_cast<float>(rho + std::ldexp(static_cast<double>(a(i, j, k)), -kDensBits));
      });
    }
    T.deposit += now() - t0;
  }

  // ---- pm_gas_levels: the refined levels of the gas state -------------------
  //
  // A level-l cell spans q = r / 2^l mesh cells per dimension when l <= lr
  // (log2 r), or lies inside one mesh cell (2^(l - lr) level cells per mesh
  // cell) when l > lr. The deposit gives every mesh cell the density of
  // the finest level with l <= lr covering it: a level finer than the mesh
  // is already in its average-down onto level lr (the hydro and the sink
  // average every step down, and the RT and the PM do the same after
  // changing the fine cells). The force on a level-l cell is the mean mesh
  // force over its q^3 mesh cells, or the force of the mesh cell holding
  // it, divided by r (mesh to level-0 cell units, the units of every
  // level's velocities). Spread and average are again transposes of each
  // other, so the gas-DM forces stay pairwise antisymmetric (total momentum
  // conserved to round-off, docs/pm_refine.md section 1). Afterwards the
  // kicked levels are averaged down onto their parents (momenta and E),
  // so level 0 is the composite and the hydro's push-down sees no change.

  // The refined levels in use (0 without pm_gas_levels)
  int fine_levels() const { return gas_levels && state ? state->finest : 0; }

  // gm (mesh layout, 1 component): the gas density of the finest level
  // (<= lr) covering each mesh cell
  void composite_density(FFab& gm) {
    const double t0 = now();
    const int rr = r;
    for (ax::MFIter mfi(gm); mfi.isValid(); ++mfi) {
      auto o = gm.array(mfi);
      auto gs = gas.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { o(i, j, k) = gs(i / rr, j / rr, k / rr, 0); });
    }
    const int nl = std::min(fine_levels(), lr);
    for (int l = 1; l <= nl; ++l) {
      const gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      const int q = r >> l;
      ax::BoxArray bq = F.ba;
      bq.refine(q);
      FFab t(bq, F.dm, 1, 0);
      for (ax::MFIter mfi(t); mfi.isValid(); ++mfi) {
        auto o = t.array(mfi);
        auto g = F.G.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { o(i, j, k) = g(i / q, j / q, k / q, gs::kU); });
      }
      gm.ParallelCopy(t, 0, 0, 1);  // the finer level last: it overwrites its parent
    }
    T.d_fine += now() - t0;
  }

  // The unsplit kick of the refined levels by the mesh force over their own
  // cells (kind 2 of kick_gas), then the average-down of u(2:5) onto the
  // parents, finest first. After gather (level 0's own kick is in the
  // state). Collective.
  void kick_fine(double dt_sim, const Units& u, double eta1) {
    const double t0 = now();
    const int nf = fine_levels();
    const double Dmin = u.Dgas_min;
    for (int l = 1; l <= nf; ++l) {
      gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      const bool spans = l <= lr;
      const int q = spans ? r >> l : 1;           // mesh cells per level cell (l <= lr)
      const int sh = spans ? 0 : l - lr;          // level cells per mesh cell 2^sh (l > lr)
      ax::BoxArray bq = F.ba;
      if (spans)
        bq.refine(q);
      else
        bq.coarsen(1 << sh);
      FFab ft(bq, F.dm, 3, 0);
      ft.ParallelCopy(frc, 0, 0, 3);
      const double norm = static_cast<double>(q) * q * q * r;
      for (ax::MFIter mfi(F.G); mfi.isValid(); ++mfi) {
        auto g = F.G.array(mfi);
        auto fa = ft.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          double Fc[3] = {0, 0, 0};
          if (spans) {
            for (int kk = k * q; kk < (k + 1) * q; ++kk)
              for (int jj = j * q; jj < (j + 1) * q; ++jj)
                for (int ii = i * q; ii < (i + 1) * q; ++ii)
                  for (int m = 0; m < 3; ++m) Fc[m] += static_cast<double>(fa(ii, jj, kk, m));
          } else {
            for (int m = 0; m < 3; ++m) Fc[m] = fa(i >> sh, j >> sh, k >> sh, m);
          }
          for (int m = 0; m < 3; ++m) Fc[m] /= norm;
          double U[5];
          for (int m = 0; m < 5; ++m) U[m] = g(i, j, k, gs::kU + m);
          const double eD = g(i, j, k, gs::kE);
          const double eth = rrh::thermal_energy(U, eD, eta1);
          const double rho = f::max(U[0], Dmin);
          for (int m = 0; m < 3; ++m) U[1 + m] = U[1 + m] + rho * Fc[m] * dt_sim;
          U[4] = rrh::kinetic_energy(U) + eth;
          for (int m = 1; m < 5; ++m) g(i, j, k, gs::kU + m) = static_cast<float>(U[m]);
        });
      }
    }
    average_down_momenta();
    T.k_fine += now() - t0;
  }

  // pm_level_solve: the unsplit kick of every refined level's gas by its
  // own mesh force (gas_force over its r^3 mesh cells), then the
  // average-down onto the parents. After gather (level 0's kick is in the
  // state). Collective.
  void kick_levels(double dt_sim, const Units& u, double eta1) {
    const double t0 = now();
    const double Dmin = u.Dgas_min;
    for (int l = 1; l <= finest(); ++l) {
      gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      const FFab& Fr = FRC(l);
      for (ax::MFIter mfi(F.G); mfi.isValid(); ++mfi) {
        auto g = F.G.array(mfi);
        auto fa = Fr.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=, this](int i, int j, int k) {
          double Fc[3];
          gas_force(fa, i, j, k, Fc);
          double U[5];
          for (int m = 0; m < 5; ++m) U[m] = g(i, j, k, gs::kU + m);
          const double eD = g(i, j, k, gs::kE);
          const double eth = rrh::thermal_energy(U, eD, eta1);
          const double rho = f::max(U[0], Dmin);
          for (int m = 0; m < 3; ++m) U[1 + m] = U[1 + m] + rho * Fc[m] * dt_sim;
          U[4] = rrh::kinetic_energy(U) + eth;
          for (int m = 1; m < 5; ++m) g(i, j, k, gs::kU + m) = static_cast<float>(U[m]);
        });
      }
    }
    average_down_momenta();
    T.k_lev += now() - t0;
  }

  // u(2:5) of every refined level averaged onto its parent's covered cells
  // (the plain mean of the 8 children in double, rounded once, as the RT
  // hierarchy's average_down), finest first, so level 0 is the composite;
  // then the hydro is told not to push the level-0 kick down again
  void average_down_momenta() {
    const int nf = state->finest;
    constexpr int nc = 4;  // u(2:5)
    for (int l = nf; l >= 1; --l) {
      const gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      FFab& PG = l == 1 ? state->G : state->fine[static_cast<std::size_t>(l) - 2].G;
      const ax::BoxArray& pba = l == 1 ? state->ba : state->fine[static_cast<std::size_t>(l) - 2].ba;
      const ax::DistributionMapping& pdm = l == 1 ? state->dm : state->fine[static_cast<std::size_t>(l) - 2].dm;
      FFab Fc(ax::coarsen(F.ba, 2), F.dm, nc + 1, 0);  // the averages and a "covered" flag
      for (ax::MFIter mfi(Fc); mfi.isValid(); ++mfi) {
        auto a = Fc.array(mfi);
        auto g = F.G.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          for (int m = 0; m < nc; ++m) {
            double sum = 0;
            for (int kk = 0; kk < 2; ++kk)
              for (int jj = 0; jj < 2; ++jj)
                for (int ii = 0; ii < 2; ++ii) sum += g(2 * i + ii, 2 * j + jj, 2 * k + kk, gs::kU + 1 + m);
            a(i, j, k, m) = static_cast<float>(sum / 8);
          }
          a(i, j, k, nc) = 1.0f;
        });
      }
      FFab Pc(pba, pdm, nc + 1, 0);
      Pc.setVal(0.0f);
      Pc.ParallelCopy(Fc, 0, 0, nc + 1);
      for (ax::MFIter mfi(PG); mfi.isValid(); ++mfi) {
        auto g = PG.array(mfi);
        auto a = Pc.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          if (a(i, j, k, nc) == 0.0f) return;
          for (int m = 0; m < nc; ++m) g(i, j, k, gs::kU + 1 + m) = a(i, j, k, m);
        });
      }
    }
    amrex_hydro_level0_is_current();  // the hydro must not push the level-0 kick down again
  }

  // RADRAY_PM_MOMENTUM_CHECK=1 (amrex_state = 1; a diagnostic for the tests):
  // the total momentum of the particles and of the gas before and after the
  // kicks, in mesh-cell masses x gas-grid velocities. The gas total is level
  // 0's, the composite (every refined level is averaged down onto it before
  // and after the PM). The DM-gas and self forces are pairwise
  // antisymmetric, so the change must vanish to the float round-off of the
  // stored velocities; a deposit and a kick that do not use the same cells
  // break it. Printed by the I/O rank: the change relative to the summed
  // |change| of the gas cells. Order-dependent sums: not bitwise.
  void momentum(double out[6], double mass) {
    for (int m = 0; m < 6; ++m) out[m] = 0;
    const double xg = x_dm_gas, r3 = static_cast<double>(r) * r * r;
    for_tiles([&](int l, const ax::MFIter& mfi) {
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) {
        const double mp = pd.m_idata[kType][n] == 0 ? dm_mass_of(mass, pd.m_rdata[kM][n])
                                                     : static_cast<double>(pd.m_rdata[kM][n]) * r3;
        for (int m = 0; m < 3; ++m) out[m] += mp * xg * pd.m_rdata[kV + m][n];
      }
    });
    for (ax::MFIter mfi(state->G); mfi.isValid(); ++mfi) {
      auto g = state->G.const_array(mfi);
      const ax::Box bx = mfi.validbox();
      ax::LoopOnCpu(bx, [&](int i, int j, int k) {
        for (int m = 0; m < 3; ++m) out[3 + m] += r3 * g(i, j, k, gs::kU + 1 + m);
      });
    }
    ax::ParallelDescriptor::ReduceRealSum(out, 6);
  }
  double gas_change_abs(const FFab& before) const {
    double s = 0;
    const double r3 = static_cast<double>(r) * r * r;
    for (ax::MFIter mfi(state->G); mfi.isValid(); ++mfi) {
      auto g = state->G.const_array(mfi);
      auto b = before.const_array(mfi);
      ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
        for (int m = 0; m < 3; ++m) s += r3 * std::fabs(static_cast<double>(g(i, j, k, gs::kU + 1 + m)) - b(i, j, k, m));
      });
    }
    ax::ParallelDescriptor::ReduceRealSum(s);
    return s;
  }

  // ---- calc_gravity_field: the Poisson solve --------------------------------

  // levels: also the refined levels' solves (the sub-cycled step's level-0
  // kick and its boundary-value solves do without them)
  void gravity(double scalefactor, bool levels = true) {
    const double t0 = now();
    const int NN = Nm;
    const double Ak = 2 * pc::pi / static_cast<double>(Nm);
    // Aphi = -4*pi*scalefactor/(6*pi)  (unary minus applies to the quotient)
    const double Aphi = -(4 * pc::pi * scalefactor / (6 * pc::pi));
    auto post = [=](int i, int j, int k, ax::GpuComplex<float>& c) {
      const double wphi = rpk::green_wphi(NN, i, j, k, Ak, Aphi);
      c.m_real = static_cast<float>(static_cast<double>(c.m_real) * wphi);
      c.m_imag = static_cast<float>(static_cast<double>(c.m_imag) * wphi);
    };
    if (fft_kind == 1) {
      if (!afft) afft = std::make_unique<ax::FFT::R2C<float>>(domain);
      afft->forwardThenBackward(pot, pot, post);
      // amrex::FFT sets FFTW's planner to its thread count when AMReX uses
      // the threaded FFTW: restore the serial plans of the host code (hydro,
      // the serial PM). Only then: AMReX built with AMReX_FFTW_IGNORE_OMP
      // (klone) never initialises FFTW's threads, and plan_with_nthreads
      // before init_threads runs fftwf_cleanup, which leaves the solver's
      // plans undefined (their destruction crashed at 1024^3)
      if (fftwf_planner_nthreads() > 1) fftwf_plan_with_nthreads(1);
    } else {
      if (!pfft) pfft = std::make_unique<PencilFFT>(Nm);
      pfft->forward_then_backward(pot, pot, post);
    }
    // bscale = 1E0/(int(n1,8)*int(n2,8)*int(n3,8)) on the real outputs
    const float bscale = 1.0f / static_cast<float>(static_cast<std::int64_t>(Nm) * Nm * Nm);
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
      auto p = pot.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { p(i, j, k) = p(i, j, k) * bscale; });
    }
    pot.FillBoundary(period);
    T.fft += now() - t0;
    if (levels)
      for (int l = 1; l <= finest(); ++l) solve_level(l, scalefactor);
  }

  // ---- pm_level_solve: the Poisson solve of a refined level ------------------
  //
  // lap phi = (2a/3)(rho - mean) on the level's mesh (dx = 2^-l), the
  // 7-point Laplacian that the FFT's Green's function inverts on level 0,
  // with MLMG: Dirichlet values on the level's boundary from the parent's
  // potential (setCoarseFineBC), periodic domain, the parent's potential
  // interpolated as the initial guess, mlmg_iters V-cycles (or until the
  // residual is below mlmg_tol of the initial one), red-black Gauss-Seidel
  // and the smoother as the bottom solver: every operation is per cell and
  // the norms are maxima, so the result is bitwise rank-, thread- and
  // layout-independent (the multigrid depth is fixed by sync_levels). The
  // potential's ghost cells outside the level take the parent's potential
  // interpolated (the 4-point gradient of the boundary cells and the force
  // of the ghost layer the kicks read).
  // parent (pm_level_subcycle): the parent's potential to use (its valid
  // cells; the parent's own by default)
  void solve_level(int l, double scalefactor, const FFab* parent = nullptr) {
    const double t0 = now();
    FineMesh& M = fm[static_cast<std::size_t>(l) - 1];
    const int lp = l - 1;
    const FFab& PP = parent ? *parent : POT(lp);
    const int npg = npar();
    FFab pc2(ax::coarsen(M.ba, 2), M.dm, 1, npg);
    pc2.setVal(0.0f);
    pc2.ParallelCopy(PP, 0, 0, 1, 0, npg, PER(lp));
    ax::MultiFab sol(M.ba, M.dm, 1, 1), rhs(M.ba, M.dm, 1, 0);
    sol.setVal(0.0);
    const double c = 2 * scalefactor / 3;  // -Aphi
    const double mean = rho_mean;
    for (ax::MFIter mfi(rhs); mfi.isValid(); ++mfi) {
      auto b = rhs.array(mfi);
      auto sa = sol.array(mfi);
      auto p = M.pot.const_array(mfi);
      auto q = pc2.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        b(i, j, k) = c * (static_cast<double>(p(i, j, k)) - mean);
        sa(i, j, k) = interp_parent(q, i, j, k);
      });
    }
    ax::MultiFab phic(BA(lp), DM(lp), 1, 0);
    {
      for (ax::MFIter mfi(phic); mfi.isValid(); ++mfi) {
        auto d = phic.array(mfi);
        auto p = PP.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { d(i, j, k) = p(i, j, k); });
      }
    }
    if (M.comps_mode != static_cast<int>(regions_solve)) build_comps(M);
    if (M.comps.size() <= 1) {
      mlmg_solve(l, M, M.ba, M.dm, M.mg_depth, M.bottom, sol, rhs, phic, M.sweeps, M.iters, M.resid);
    } else {
      // several connected regions (pm_level_regions): each has Dirichlet
      // data from the parent on its whole boundary, so they are independent
      // problems, each solved on its own boxes (a component that fills its
      // bounding box agglomerates and coarsens to a width of 2); the level's
      // numbers are the maxima over them
      int sw = 0, it = 0;
      double rs = 0;
      for (const FineMesh::Comp& C : M.comps) {
        ax::MultiFab solc(C.ba, C.dm, 1, 1), rhsc(C.ba, C.dm, 1, 0);
        solc.setVal(0.0);
        solc.ParallelCopy(sol, 0, 0, 1);
        rhsc.ParallelCopy(rhs, 0, 0, 1);
        int s1 = 0, i1 = 0;
        double r1 = 0;
        mlmg_solve(l, M, C.ba, C.dm, C.depth, C.bottom, solc, rhsc, phic, s1, i1, r1);
        sol.ParallelCopy(solc, 0, 0, 1);
        sw = std::max(sw, s1);
        it = std::max(it, i1);
        rs = std::max(rs, r1);
      }
      M.sweeps = sw;
      M.iters = it;
      M.resid = rs;
    }
    for (ax::MFIter mfi(M.pot); mfi.isValid(); ++mfi) {
      auto p = M.pot.array(mfi);
      auto sa = sol.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { p(i, j, k) = static_cast<float>(sa(i, j, k)); });
    }
    M.pot.FillBoundary(M.period);
    for (ax::MFIter mfi(M.pot); mfi.isValid(); ++mfi) {
      auto p = M.pot.array(mfi);
      auto q = pc2.const_array(mfi);
      auto cv = M.cov.const_array(mfi);
      ax::ParallelForOMP(ax::grow(mfi.validbox(), M.pot.nGrow()), [=](int i, int j, int k) {
        if (cv(i, j, k) == 0) p(i, j, k) = static_cast<float>(interp_parent_quad(q, i, j, k));
      });
    }
    T.solve += now() - t0;
  }

  // One MLMG solve of level l on the boxes ba (the level's, or one of its
  // connected components): sol (the initial guess in, the solution out) and
  // rhs on ba, the parent's potential phic as the coarse-fine boundary
  // values, depth the multigrid coarsenings, bottom the bottom grid's width
  // (0 = unknown). Reports a solve that ran out of V-cycles.
  void mlmg_solve(int l, FineMesh& M, const ax::BoxArray& ba, const ax::DistributionMapping& dm, int depth, int bottom,
                  ax::MultiFab& sol, ax::MultiFab& rhs, ax::MultiFab& phic, int& sweeps, int& iters, double& resid) {
    ax::LPInfo info;
    info.setMaxCoarseningLevel(depth);
    ax::MLPoisson mlp({M.geom}, {ba}, {dm}, info);
    const auto P = ax::LinOpBCType::Periodic;
    mlp.setDomainBC({P, P, P}, {P, P, P});
    mlp.setCoarseFineBC(&phic, 2);
    mlp.setLevelBC(0, nullptr);
    mlp.setEnforceSingularSolvable(false);
    ax::MLMG mlmg(mlp);
    mlmg.setVerbose(mlmg_verbose);
    mlmg.setBottomVerbose(0);
    mlmg.setFixedIter(mlmg_iters);
    mlmg.setBottomSolver(ax::BottomSolver::smoother);
    // the smoother bottom solve: this many red-black sweeps on the coarsest
    // grid, at least the square of its width (a 9^3 bottom grid stalled the
    // V-cycles at a factor 0.7 each with AMReX's 8 sweeps; 64 gave 20x per
    // cycle; the sweeps one cycle needs grow as width^2), and otherwise
    // pm_mlmg_bottom_sweeps (8, AMReX's default: a bottom grid of width 2
    // needs no more, and every extra sweep is a boundary exchange; the 64 of
    // before cost more than it saved on 24 ranks), docs/stage_g.md 5.1
    sweeps = std::max(mlmg_bottom_sweeps, static_cast<int>(std::ceil(mlmg_bottom_scale * bottom * bottom)));
    mlmg.setFinalSmooth(sweeps);
    mlmg.solve({&sol}, {&rhs}, mlmg_tol, 0.0);
    iters = mlmg.getNumIters();
    const double r0 = mlmg.getInitResidual();
    resid = r0 > 0 ? mlmg.getFinalResidual() / r0 : 0.0;
    // a level that ran out of V-cycles far from the target: say so (the
    // first time per level, then every 100th), the force is then only as
    // good as that residual
    if (iters >= mlmg_iters && resid > kCapResid) {
      M.capped += 1;
      if (ax::ParallelDescriptor::IOProcessor() && (M.capped == 1 || M.capped % 100 == 0))
        std::fprintf(stderr,
                     "pm_level_solve WARNING: level %d (%lld cells, multigrid bottom width %d) reached pm_mlmg_iters = %d "
                     "at relative residual %.2e > %.0e (%lld such solves); raise pm_mlmg_iters or "
                     "pm_mlmg_bottom_sweeps, or check the level's shape (docs/stage_g.md section 5.1)\n",
                     l, static_cast<long long>(ba.numPts()), bottom, mlmg_iters, resid, kCapResid,
                     static_cast<long long>(M.capped));
    }
  }

  // pm_level_regions: the level's connected components (box_components.hpp)
  // when the flag is on and there is more than one; each with the multigrid
  // depth and bottom width of sync_levels' rule applied to its own boxes
  void build_comps(FineMesh& M) {
    M.comps.clear();
    M.comps_mode = static_cast<int>(regions_solve);
    if (!regions_solve) return;
    const std::vector<std::vector<int>> cb = boxcomp::component_boxes(M.ba, M.period);
    if (cb.size() <= 1) return;
    int depth = -1;
    for (int w = bf * r; w > 1; w >>= 1) ++depth;
    for (const std::vector<int>& idx : cb) {
      FineMesh::Comp C;
      C.ba = boxcomp::subset(M.ba, idx);
      ax::Vector<int> pmap;
      for (int i : idx) pmap.push_back(M.dm[i]);
      C.dm = ax::DistributionMapping(std::move(pmap));
      C.aggable = C.ba.minimalBox().numPts() == C.ba.numPts();
      C.depth = C.aggable ? 30 : std::max(0, depth);
      C.bottom = 0;
      if (C.aggable) {
        const ax::Box mb = C.ba.minimalBox();
        for (int d = 0; d < 3; ++d) {
          int w = mb.length(d);
          while (w % 2 == 0 && w / 2 >= 2) w /= 2;
          C.bottom = std::max(C.bottom, w);
        }
      }
      M.comps.push_back(std::move(C));
    }
  }

  // ---- the mesh force on the box and its ghost layer ------------------------

  // Level l: the stencil's differences are per level-l cell; divided by
  // dx = 2^-l (an exact float scaling) the force is in level-0 mesh units
  // on every level
  void force_level(int l) {
    const int NN = Nm << l;
    FFab& Fr = FRC(l);
    const FFab& P = POT(l);
    const float scale = static_cast<float>(1 << l);
    const int ng = Fr.nGrow();  // (the potential carries ng + 2 ghost layers)
    for (ax::MFIter mfi(Fr); mfi.isValid(); ++mfi) {
      auto f = Fr.array(mfi);
      auto p = P.const_array(mfi);
      ax::ParallelForOMP(ax::grow(mfi.validbox(), ng), [=](int i, int j, int k) {
        double F[3];
        rpk::force_stencil(
            NN, i + 1, j + 1, k + 1,
            [&](int ii, int jj, int kk) -> float {
              return p(near_image(ii - 1, i, NN), near_image(jj - 1, j, NN), near_image(kk - 1, k, NN));
            },
            F);
        if (l == 0)
          for (int m = 0; m < 3; ++m) f(i, j, k, m) = static_cast<float>(F[m]);  // exact: F is a float
        else
          for (int m = 0; m < 3; ++m) f(i, j, k, m) = static_cast<float>(F[m]) * scale;
      });
    }
  }

  void force() {
    const double t0 = now();
    force_level(0);
    T.force += now() - t0;
    const double t1 = now();
    for (int l = 1; l <= finest(); ++l) force_level(l);
    T.f_lev += now() - t1;
  }

  // ---- calc_kick: accelerate_dm ---------------------------------------------

  // The particles of level l kicked by its mesh force (the CIC at the
  // level's resolution); the statistics accumulated into the sums and maxima
  // (pk: the momentum the kick adds, for the sub-cycled momentum check)
  void kick_dm_level(int l, double dt_sim, i128& s_a, i128& s_v, double& mx_a, double& mx_v, Long& bad,
                     double* pk = nullptr, double mass = 0) {
    const int NN = Nm << l;
    const double xdg = x_dm_m;
    const rpk::MeshGeom g = l == 0 ? mg : mesh_geom(l);
    const FFab& Fr = FRC(l);
    const int ng = Fr.nGrow();
    for (ax::MFIter mfi(Fr); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      const ax::Box gbx = ax::grow(bx, ng);
      const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
      auto fa = Fr.const_array(mfi);
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      const int nt = nthreads_max();
      std::vector<i128> ta(nt, 0), tv(nt, 0);
      std::vector<double> tma(nt, 0.0), tmv(nt, 0.0), tp(3 * static_cast<std::size_t>(nt), 0.0);
#pragma omp parallel reduction(+ : bad)
      {
        const int t = thread_id();
        i128 la = 0, lv = 0;
        double lma = 0, lmv = 0;
        double lp[3] = {0, 0, 0};
#pragma omp for schedule(static)
        for (int n = 0; n < np; ++n) {
          const float x[3] = {pd.m_rdata[kX][n], pd.m_rdata[kX + 1][n], pd.m_rdata[kX + 2][n]};
          int h[3] = {home_l(pd.m_rdata[0][n], l), home_l(pd.m_rdata[1][n], l), home_l(pd.m_rdata[2][n], l)};
          if (ng > 1) {
            const float pos[3] = {pd.m_rdata[0][n], pd.m_rdata[1][n], pd.m_rdata[2][n]};
            home_near(pos, l, bx, NN, h);
          }
          const rpk::Cic c = rpk::cic_weights(g, x);
          double fv[3];
          rpk::particle_force(
              c,
              [&](int ii, int jj, int kk, double F[3]) {
                const int i = near_image(ii - 1, h[0], NN), j = near_image(jj - 1, h[1], NN),
                          k = near_image(kk - 1, h[2], NN);
                if (i < glo.x || i > ghi.x || j < glo.y || j > ghi.y || k < glo.z || k > ghi.z) {
                  bad += 1;
                  F[0] = F[1] = F[2] = 0;
                  return;
                }
                for (int m = 0; m < 3; ++m) F[m] = fa(i, j, k, m);
              },
              fv);
          // xv_dm(4:6,ip) = xv_dm(4:6,ip) + (f/x_dm_gas)*dt_sim  (x_dm_m)
          float v[3];
          for (int m = 0; m < 3; ++m) {
            v[m] = static_cast<float>(static_cast<double>(pd.m_rdata[kV + m][n]) + (fv[m] / xdg) * dt_sim);
            if (pk) {
              const double mp = pd.m_idata[kType][n] == 0 ? dm_mass_of(mass, pd.m_rdata[kM][n])
                                                           : static_cast<double>(pd.m_rdata[kM][n]);
              lp[m] += mp * x_dm_gas * (static_cast<double>(v[m]) - pd.m_rdata[kV + m][n]);
            }
            pd.m_rdata[kV + m][n] = v[m];
          }
          if (pd.m_idata[kType][n] != 0) continue;  // the statistics are the dark matter's
          // arms = arms + sum(f**2); amax = max(amax,maxval(abs(f)))
          const double a2 = (0.0 + fv[0] * fv[0]) + fv[1] * fv[1] + fv[2] * fv[2];
          la += to_fx128(a2, kStatBits);
          lma = f::max(lma, f::max(f::max(std::fabs(fv[0]), std::fabs(fv[1])), std::fabs(fv[2])));
          // vrms = vrms + sum(xv_dm(4:6,ip)**2)   (real(4) sum)
          const float vs = ((0.0f + v[0] * v[0]) + v[1] * v[1]) + v[2] * v[2];
          lv += to_fx128(static_cast<double>(vs), kStatBits);
          const float va = f::max(f::max(std::fabs(v[0]), std::fabs(v[1])), std::fabs(v[2]));
          lmv = f::max(lmv, static_cast<double>(va));
        }
        ta[t] = la;
        tv[t] = lv;
        tma[t] = lma;
        tmv[t] = lmv;
        for (int m = 0; m < 3; ++m) tp[3 * static_cast<std::size_t>(t) + m] = lp[m];
      }
      for (int t = 0; t < nt; ++t) {
        s_a += ta[t];
        s_v += tv[t];
        mx_a = f::max(mx_a, tma[t]);
        mx_v = f::max(mx_v, tmv[t]);
        if (pk)
          for (int m = 0; m < 3; ++m) pk[m] += tp[3 * static_cast<std::size_t>(t) + m];
      }
    }
  }

  void kick_dm(double dt_sim, double& amax, double& arms, double& vmax, double& vrms) {
    const double t0 = now();
    i128 s_a = 0, s_v = 0;
    double mx_a = 0, mx_v = 0;
    Long bad = 0;
    for (int l = 0; l <= finest(); ++l) kick_dm_level(l, dt_sim, s_a, s_v, mx_a, mx_v, bad);
    if (bad) throw std::runtime_error("pm_backend = amrex: a CIC corner of the kick fell outside the ghost layer");
    i128 sums[2] = {s_a, s_v};
    allreduce_i128(sums, 2);
    ax::ParallelDescriptor::ReduceRealMax(mx_a);
    ax::ParallelDescriptor::ReduceRealMax(mx_v);
    amax = mx_a;
    arms = from_fx128(sums[0], kStatBits);
    vmax = mx_v;
    vrms = from_fx128(sums[1], kStatBits);
    T.kick_dm += now() - t0;
  }

  // ---- calc_kick: accelerate_gas (the three variants of src/pm.cpp) -------

  // The force on a gas cell in gas grid units: pm_refine = 1 the mesh
  // force; otherwise the average of the mesh forces over the r^3 mesh cells
  // (k, j, i order, double sums), divided by r (gas_force in src/pm.cpp)
  template <class FA>
  void gas_force(const FA& fa, int i, int j, int k, double F[3]) const {
    if (r == 1) {
      for (int m = 0; m < 3; ++m) F[m] = fa(i, j, k, m);
      return;
    }
    double sum[3] = {0, 0, 0};
    for (int kk = k * r; kk < (k + 1) * r; ++kk)
      for (int jj = j * r; jj < (j + 1) * r; ++jj)
        for (int ii = i * r; ii < (i + 1) * r; ++ii)
          for (int m = 0; m < 3; ++m) sum[m] += static_cast<double>(fa(ii, jj, kk, m));
    const double norm = static_cast<double>(r) * r * r * r;
    for (int m = 0; m < 3; ++m) F[m] = sum[m] / norm;
  }

  // kind: 0 MF (v_gas += F dt), 1 non-MF (u_gas(2:5)), 2 unsplit
  void kick_gas(int kind, double dt_sim, const Units& u, double eta1) {
    const double t0 = now();
    for (ax::MFIter mfi(gas); mfi.isValid(); ++mfi) {
      auto g = gas.array(mfi);
      auto fa = frc.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=, this](int i, int j, int k) {
        double F[3];
        gas_force(fa, i, j, k, F);
        if (kind == 0) {
          // v_gas(:,i,j,k) = v_gas(:,i,j,k) + force(i,j,k)*dt_sim
          for (int m = 0; m < 3; ++m)
            g(i, j, k, 5 + m) = static_cast<float>(static_cast<double>(g(i, j, k, 5 + m)) + F[m] * dt_sim);
        } else if (kind == 1) {
          float ug[5];
          for (int m = 0; m < 5; ++m) ug[m] = g(i, j, k, m);
          const double rho = f::max(static_cast<double>(ug[0]), u.Dgas_min);
          double dv[3];
          for (int m = 0; m < 3; ++m) dv[m] = static_cast<double>(ug[1 + m]) / rho;
          double eth = static_cast<double>(ug[4]) -
                       rho * ((0.0 + dv[0] * dv[0]) + dv[1] * dv[1] + dv[2] * dv[2]) / 2;
          eth = f::min(f::max(eth, rho * u.Tgas_min), rho * u.Tgas_max);
          ug[0] = static_cast<float>(rho);
          for (int m = 0; m < 3; ++m) ug[1 + m] = static_cast<float>(rho * (dv[m] + F[m] * dt_sim));
          const float s2 = ((0.0f + ug[1] * ug[1]) + ug[2] * ug[2]) + ug[3] * ug[3];
          ug[4] = static_cast<float>(eth + static_cast<double>(s2) / rho / 2);
          for (int m = 0; m < 5; ++m) g(i, j, k, m) = ug[m];
        } else {
          double U[5];
          for (int m = 0; m < 5; ++m) U[m] = g(i, j, k, m);
          const double eD = g(i, j, k, 5);
          const double eth = rrh::thermal_energy(U, eD, eta1);
          const double rho = f::max(U[0], u.Dgas_min);
          for (int m = 0; m < 3; ++m) U[1 + m] = U[1 + m] + rho * F[m] * dt_sim;
          U[4] = rrh::kinetic_energy(U) + eth;
          for (int m = 1; m < 5; ++m) g(i, j, k, m) = static_cast<float>(U[m]);
        }
      });
    }
    T.kick_gas += now() - t0;
  }

  // ---- level -> host state on every rank ------------------------------------

  // The kicked velocities into s.xv, the kicked gas components into
  // u_gas / v_gas, the potential into s.density when asked: each rank
  // writes its own values into zeroed arrays, then a bitwise OR all-reduce
  void gather(pm::PMState& s, float* u_gas, float* v_gas, int kind) {
    const double t0 = now();
    if (state) {
      // amrex_state = 1: the particles stay on the level (their velocities
      // are kicked in place); the kicked u(2:5) into the level's gas state
      for (ax::MFIter mfi(gas); mfi.isValid(); ++mfi) {
        auto g = gas.const_array(mfi);
        auto ga = state->G.array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          for (int m = 1; m < 5; ++m) ga(i, j, k, gs::kU + m) = g(i, j, k, m);
        });
      }
      T.g_gas += now() - t0;
      T.gather += now() - t0;
      return;
    }
    // DM velocities
    std::vector<float> vb(static_cast<std::size_t>(3) * Npart, 0.0f);
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
#pragma omp parallel for schedule(static)
      for (int n = 0; n < np; ++n) {
        const std::int64_t ip = static_cast<std::int64_t>(ax::ParticleIDWrapper(pd.m_idcpu[n]));
        float* v = &vb[static_cast<std::size_t>(ip - 1) * 3];
        for (int m = 0; m < 3; ++m) v[m] = pd.m_rdata[kV + m][n];
      }
    }
    const double t1 = now();
    T.g_vwrite += t1 - t0;
    allreduce_bor(vb.data(), vb.size());
    const double t2 = now();
    T.g_vred += t2 - t1;
#pragma omp parallel for schedule(static)
    for (std::int64_t ip = 1; ip <= Npart; ++ip) {
      float* p = s.xv_p(ip);
      const float* v = &vb[static_cast<std::size_t>(ip - 1) * 3];
      for (int m = 0; m < 3; ++m) p[3 + m] = v[m];
    }
    vb.clear();
    vb.shrink_to_fit();
    const double t3 = now();
    T.g_vcopy += t3 - t2;
    // the gas: the changed components (MF: v; non-MF: u; unsplit: u(2:5))
    const std::int64_t ncell = static_cast<std::int64_t>(Ng) * Ng * Ng;
    const int NG = Ng;
    float* arr = kind == 0 ? v_gas : u_gas;
    const int nc = kind == 0 ? 3 : 5;
    const int c0 = kind == 2 ? 1 : 0;
#pragma omp parallel for schedule(static)
    for (std::int64_t c = 0; c < ncell; ++c)
      for (int m = c0; m < nc; ++m) arr[c * nc + m] = 0.0f;
    for (ax::MFIter mfi(gas); mfi.isValid(); ++mfi) {
      auto g = gas.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        const std::int64_t gc = i + static_cast<std::int64_t>(NG) * (j + static_cast<std::int64_t>(NG) * k);
        for (int m = c0; m < nc; ++m) arr[gc * nc + m] = g(i, j, k, kind == 0 ? 5 + m : m);
      });
    }
    allreduce_bor(arr, static_cast<std::size_t>(ncell) * nc);
    const double t4 = now();
    T.g_gas += t4 - t3;
    // the potential (pm_driver's phi output; the host's density array keeps
    // the in-place FFT padding)
    if (s.gather_potential) {
      std::fill(s.density.begin(), s.density.end(), 0.0f);
      float* d = s.density.data();
      const int NM = Nm;
      for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
        auto p = pot.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          d[i + static_cast<std::int64_t>(NM + 2) * (j + static_cast<std::int64_t>(NM) * k)] = p(i, j, k);
        });
      }
      allreduce_bor(d, s.density.size());
    }
    T.g_pot += now() - t4;
    T.gather += now() - t0;
  }

  // ---- the fields for the tests: potential and mesh force onto the host -------

  // amrex_pk = level (amrex_pm_power_spectrum, docs/rank0_streaming.md step
  // 11): calc_power_spectrum on the levels. The dark matter's CIC density on
  // the mesh is level 0's deposit without the stars (exact, as density());
  // the gas density is the gas state's. Each goes through a pencil FFT of
  // its own size (made and freed here) and pk_bins_level. Collective.
  void power_spectrum(const pm::PMState& s, double box, std::vector<double>& pk_dm, std::vector<double>& pk_gas) {
    if (!state || !loaded) throw std::runtime_error("amrex_pk = level needs amrex_state = 1");
    if (finest() > 0) throw std::runtime_error("amrex_pk = level: not implemented with refined PM levels (pm_level_solve)");
    const double t0 = now();
    const double fb = s.pc.cosmo.omegab / s.pc.cosmo.omegam;
    const double fd = 1 - fb;
    const double mass = (1 - fb) * s.pc.dm_mass_ratio;  // dm_mass of src/pm.cpp, as step()
    LFab dacc(ba, dm, 1, 1);
    dacc.setVal(0);
    Long bad = 0;
    for (ax::MFIter mfi(dacc); mfi.isValid(); ++mfi) {
      const ax::Box gbx = ax::grow(mfi.validbox(), 1);
      const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx), glen = ax::length(gbx);
      const Long ngc = gbx.numPts();
      auto& pt = tile(0, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      const int nt = nthreads_max();
      std::vector<Long> buf(static_cast<std::size_t>(nt) * ngc, 0);
      auto a = dacc.array(mfi);
#pragma omp parallel reduction(+ : bad)
      {
        Long* mine = buf.data() + static_cast<std::size_t>(thread_id()) * ngc;
#pragma omp for schedule(static)
        for (int n = 0; n < np; ++n) {
          if (pd.m_idata[kType][n] != 0) continue;  // the stars: not in the DM spectrum
          const float x[3] = {pd.m_rdata[kX][n], pd.m_rdata[kX + 1][n], pd.m_rdata[kX + 2][n]};
          const int h[3] = {home_l(pd.m_rdata[0][n], 0), home_l(pd.m_rdata[1][n], 0), home_l(pd.m_rdata[2][n], 0)};
          const rpk::Cic c = rpk::cic_weights(mg, x);
          rpk::cic_corners(c, [&](int i, int j, int k, double w) {
            const int ii = near_image(i - 1, h[0], Nm), jj = near_image(j - 1, h[1], Nm),
                      kk = near_image(k - 1, h[2], Nm);
            if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) {
              bad += 1;
              return;
            }
            mine[(ii - glo.x) + glen.x * ((jj - glo.y) + static_cast<Long>(glen.y) * (kk - glo.z))] +=
                to_fx(w * dm_mass_of(mass, pd.m_rdata[kM][n]), kDensBits);
          });
        }
      }
      ax::ParallelForOMP(gbx, [=, &buf](int i, int j, int k) {
        const Long idx = (i - glo.x) + glen.x * ((j - glo.y) + static_cast<Long>(glen.y) * (k - glo.z));
        Long sum = 0;
        for (int t = 0; t < nt; ++t) sum += buf[static_cast<std::size_t>(t) * ngc + idx];
        a(i, j, k) += sum;
      });
    }
    ax::ParallelDescriptor::ReduceLongSum(bad);
    if (bad) throw std::runtime_error("amrex_pk = level: a CIC corner fell outside the ghost layer");
    dacc.SumBoundary(period);
    FFab d(ba, dm, 1, 0);
    for (ax::MFIter mfi(d); mfi.isValid(); ++mfi) {
      auto o = d.array(mfi);
      auto a = dacc.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        o(i, j, k) = static_cast<float>(std::ldexp(static_cast<double>(a(i, j, k)), -kDensBits) / fd - 1);
      });
    }
    {
      PencilFFT f(Nm);
      pk_dm = pk_bins_level(f, d, Nm, true, box);
    }
    FFab g(state->ba, state->dm, 1, 0);
    for (ax::MFIter mfi(g); mfi.isValid(); ++mfi) {
      auto o = g.array(mfi);
      auto ga = state->G.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        o(i, j, k) = static_cast<float>(static_cast<double>(ga(i, j, k, gs::kU)) / fb - 1);
      });
    }
    {
      PencilFFT f(Ng);
      pk_gas = pk_bins_level(f, g, Ng, false, box);
    }
    T.pk += now() - t0;
  }

  void fields(pm::PMState& s, const float* u_gas, double scalefactor) {
    const double mass = (1 - s.pc.cosmo.omegab / s.pc.cosmo.omegam) * s.pc.dm_mass_ratio;
    if (state) {
      sync_levels();
      pc->Redistribute();
    }
    prep(s, u_gas, nullptr, nullptr, state ? 2 : (mf ? 0 : 1));
    density(mass);
    gravity(scalefactor);
    force();
    const bool keep = s.gather_potential;
    s.gather_potential = true;
    // the potential (gather's last part) and the force mesh
    {
      std::fill(s.density.begin(), s.density.end(), 0.0f);
      float* d = s.density.data();
      const int NM = Nm;
      for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
        auto p = pot.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          d[i + static_cast<std::int64_t>(NM + 2) * (j + static_cast<std::int64_t>(NM) * k)] = p(i, j, k);
        });
      }
      allreduce_bor(d, s.density.size());
      s.fmesh.assign(3 * static_cast<std::size_t>(s.pc.Nmcell), 0.0f);
      float* fm = s.fmesh.data();
      for (ax::MFIter mfi(frc); mfi.isValid(); ++mfi) {
        auto f = frc.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
          float* o = fm + 3 * (i + static_cast<std::int64_t>(NM) * (j + static_cast<std::int64_t>(NM) * k));
          for (int m = 0; m < 3; ++m) o[m] = f(i, j, k, m);
        });
      }
      allreduce_bor(fm, s.fmesh.size());
      s.fmesh_valid = true;
    }
    s.gather_potential = keep;
  }

  // ---- the force at given positions (tests) -----------------------------------

  // The force a particle at each position of xs (DM-grid units) would get
  // from the finest level covering its home cell: the CIC interpolation of
  // that level's mesh force, in level-0 mesh units. Collective.
  void force_at(const std::vector<float>& xs, std::vector<double>& out, std::vector<int>* levels) {
    const int n = static_cast<int>(xs.size() / 3);
    out.assign(static_cast<std::size_t>(3) * n, 0.0);
    std::vector<int> lv(static_cast<std::size_t>(n), 0);
    const int myproc = ax::ParallelDescriptor::MyProc();
    for (int q = 0; q < n; ++q) {
      const float* x = &xs[static_cast<std::size_t>(3) * q];
      for (int l = finest(); l >= 0; --l) {
        const int NN = Nm << l;
        const double xdg = x_dm_m * static_cast<double>(1 << l);
        const int h[3] = {f::mod(f::int4(static_cast<double>(x[0]) * xdg), NN),
                          f::mod(f::int4(static_cast<double>(x[1]) * xdg), NN),
                          f::mod(f::int4(static_cast<double>(x[2]) * xdg), NN)};
        const auto gt = LOC(l).getGridAssignor()(ax::IntVect(h[0], h[1], h[2]), ax::IntVect(0));
        if (gt.first < 0) continue;
        if (DM(l)[gt.first] == myproc) {
          const FFab& Fr = FRC(l);
          const ax::Box gbx = ax::grow(BA(l)[gt.first], 1);
          const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
          auto fa = Fr.const_array(gt.first);
          const rpk::Cic c = rpk::cic_weights(l == 0 ? mg : mesh_geom(l), x);
          double fv[3];
          bool bad = false;
          rpk::particle_force(
              c,
              [&](int ii, int jj, int kk, double F[3]) {
                const int i = near_image(ii - 1, h[0], NN), j = near_image(jj - 1, h[1], NN),
                          k = near_image(kk - 1, h[2], NN);
                if (i < glo.x || i > ghi.x || j < glo.y || j > ghi.y || k < glo.z || k > ghi.z) {
                  bad = true;
                  F[0] = F[1] = F[2] = 0;
                  return;
                }
                for (int m = 0; m < 3; ++m) F[m] = fa(i, j, k, m);
              },
              fv);
          if (bad) throw std::runtime_error("amrex_pm_force_at: a CIC corner fell outside the ghost layer");
          for (int m = 0; m < 3; ++m) out[static_cast<std::size_t>(3) * q + m] = fv[m];
          lv[static_cast<std::size_t>(q)] = l;
        }
        break;
      }
    }
    ax::ParallelDescriptor::ReduceRealSum(out.data(), 3 * n);
    ax::ParallelDescriptor::ReduceIntMax(lv.data(), n);
    if (levels) *levels = lv;
  }

  // ---- pm_level_subcycle: the refined levels' gravity in their substeps -------
  //
  // docs/stage_g.md section 6. Within a hydro call (times from its start):
  // level l >= 1 kicks its gas and particles by g_l(t) h/2, the hydro
  // advances it by h, its particles drift by h, it is solved at t + h
  // (deposits at t + h, the parent's potential interpolated in time as the
  // boundary values) and kicked by g_l(t + h) h/2, then its children run;
  // level 0 is solved after each of its hydro substeps for level 1's
  // boundary values only (its gas and particles are kicked once per base
  // step, by step()). Particles reassigned at the end of the parent's
  // substep (regroup).

  double a_at(double t) const { return dt_call > 0 ? a_call0 + (a_call1 - a_call0) * (t / dt_call) : a_call0; }
  double dm_mass = 0;  // the dark-matter particle mass (step()'s mass), set per call

  // A particle record (every SoA component), to move particles between tiles
  struct PRec {
    float rd[kNR];
    int id[1];
    std::uint64_t idcpu;
  };
  static PRec take(const PTD& pd, int n) {
    PRec p;
    for (int c = 0; c < kNR; ++c) p.rd[c] = pd.m_rdata[c][n];
    p.id[0] = pd.m_idata[kType][n];
    p.idcpu = pd.m_idcpu[n];
    return p;
  }
  static void put(const PTD& pd, int n, const PRec& p) {
    for (int c = 0; c < kNR; ++c) pd.m_rdata[c][n] = p.rd[c];
    pd.m_idata[kType][n] = p.id[0];
    pd.m_idcpu[n] = p.idcpu;
  }
  // Remove the particles of a tile for which pick(n) is true (their
  // records into out; the tile's order changes); returns the count
  template <class F>
  static int remove_if(PC::ParticleTileType& pt, F&& pick, std::vector<PRec>& out) {
    int np = static_cast<int>(pt.numParticles());
    const PTD pd = pt.getParticleTileData();
    int removed = 0;
    for (int n = 0; n < np;) {
      if (!pick(pd, n)) {
        ++n;
        continue;
      }
      out.push_back(take(pd, n));
      if (n != np - 1) put(pd, n, take(pd, np - 1));
      --np;
      ++removed;
    }
    pt.resize(static_cast<std::size_t>(np));
    return removed;
  }
  static void append(PC::ParticleTileType& pt, const std::vector<PRec>& in) {
    if (in.empty()) return;
    const std::size_t n0 = pt.numParticles();
    pt.resize(n0 + in.size());
    const PTD pd = pt.getParticleTileData();
    for (std::size_t q = 0; q < in.size(); ++q) put(pd, static_cast<int>(n0 + q), in[q]);
  }

  // The mesh force of level l (CIC at its resolution) on particle n of the
  // tile of box bx, in level-0 mesh units (kick_dm_level's interpolation)
  void force_on(int l, const ax::Box& bx, ax::Array4<const float> const& fa, const PTD& pd, int n, double fv[3]) const {
    const int NN = Nm << l;
    const int ng = FRC_ng(l);
    const ax::Box gbx = ax::grow(bx, ng);
    const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
    const float x[3] = {pd.m_rdata[kX][n], pd.m_rdata[kX + 1][n], pd.m_rdata[kX + 2][n]};
    const float pos[3] = {pd.m_rdata[0][n], pd.m_rdata[1][n], pd.m_rdata[2][n]};
    int h[3];
    home_near(pos, l, bx, NN, h);
    const rpk::Cic c = rpk::cic_weights(l == 0 ? mg : mesh_geom(l), x);
    bool bad = false;
    rpk::particle_force(
        c,
        [&](int ii, int jj, int kk, double F[3]) {
          const int i = near_image(ii - 1, h[0], NN), j = near_image(jj - 1, h[1], NN), k = near_image(kk - 1, h[2], NN);
          if (i < glo.x || i > ghi.x || j < glo.y || j > ghi.y || k < glo.z || k > ghi.z) {
            bad = true;
            F[0] = F[1] = F[2] = 0;
            return;
          }
          for (int m = 0; m < 3; ++m) F[m] = fa(i, j, k, m);
        },
        fv);
    if (bad) throw std::runtime_error("pm_level_subcycle: a CIC corner of a level change fell outside the ghost layer");
  }
  int FRC_ng(int l) const { return l == 0 ? frc.nGrow() : fm[static_cast<std::size_t>(l) - 1].frc.nGrow(); }

  // The finest level of the gas state's boxes (after the hydro's regrid)
  // holding a particle's home cell
  int target_level(const float pos[3]) const {
    for (int l = state->finest; l >= 1; --l) {
      const ax::IntVect h(home_l(pos[0], l), home_l(pos[1], l), home_l(pos[2], l));
      if (state->fine[static_cast<std::size_t>(l) - 1].ba.contains(h)) return l;
    }
    return 0;
  }

  // A particle of level q (synchronous at call time tk, its level's force
  // g = f / x_dm_m) becomes a level-0 particle, which a call stores at the
  // call's start with the velocity of its drifts (level 0's drift-kick-
  // drift): in the first call (before level 0's kick g0 dt_sim, between its
  // two drifts) v' = v - g tk, x' = x - v tk + g tk dt_call, so that the kick
  // makes v + g0 dt_sim - g tk ~ v + g (dt_sim - tk) and the first drift
  // puts it at x + v (dt_call - tk) + O(g dt^2); in the second call (after
  // the kick, before the deferred drift by dt_call) v' = v + g (dt_call -
  // tk), x' = x - v' tk: it reaches x + v' (dt_call - tk) at the step's end
  void to_level0(PRec& p, const double fv[3], double tk) const {
    for (int c = 0; c < 3; ++c) {
      const double g = fv[c] / x_dm_m;
      const double v = p.rd[kV + c], x = p.rd[kX + c];
      double v2, x2;
      if (call_half == 0) {
        v2 = v - g * tk;
        x2 = x - v * tk + g * tk * dt_call;
      } else {
        v2 = v + g * (dt_call - tk);
        x2 = x - v2 * tk;
      }
      const float xf = static_cast<float>(f::mod(x2 + ndmr, ndmr));
      p.rd[kV + c] = static_cast<float>(v2);
      p.rd[kX + c] = xf;
      p.rd[c] = fpos(xf);
    }
  }

  // Level l's gas density from the hydro's state (rounded to float once)
  void gas_from(int l, const ax::MultiFab& U) {
    FFab& G = GAS(l);
    for (ax::MFIter mfi(G); mfi.isValid(); ++mfi) {
      auto g = G.array(mfi);
      auto u = U.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) { g(i, j, k, 0) = static_cast<float>(u(i, j, k, 0)); });
    }
  }

  // The parent level's potential at call time t on its valid cells: linear
  // between its last two solves (the parent is ahead: t lies in between)
  void parent_at(int lp, double t, FFab& out) {
    out.define(BA(lp), DM(lp), 1, 0);
    const double t0 = t_old[static_cast<std::size_t>(lp)], t1 = t_new[static_cast<std::size_t>(lp)];
    double w = t1 > t0 ? (t - t0) / (t1 - t0) : 1.0;
    w = std::min(1.0, std::max(0.0, w));
    const FFab& P1 = POT(lp);
    const FFab& P0 = pot_old[static_cast<std::size_t>(lp)];
    for (ax::MFIter mfi(out); mfi.isValid(); ++mfi) {
      auto o = out.array(mfi);
      auto p1 = P1.const_array(mfi);
      auto p0 = P0.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=](int i, int j, int k) {
        o(i, j, k) = w == 1.0   ? p1(i, j, k)
                     : w == 0.0 ? p0(i, j, k)
                                : static_cast<float>((1 - w) * static_cast<double>(p0(i, j, k)) +
                                                     w * static_cast<double>(p1(i, j, k)));
      });
    }
  }

  // The deposits of level l's solve at call time t: the particles of the
  // levels l - 1 (its own deposit, prolonged into level l) to the finest,
  // each where its level's drift would put it at t, the finer levels'
  // totals restricted onto level l. Collective.
  void sub_density(int l, double t) {
    const double t0 = now();
    const int nf = finest();
    Long bad = 0;
    for (int q = std::max(l - 1, 0); q <= nf; ++q) {
      if (q > 0 && dm_mass * std::ldexp(1.0, 3 * q) > std::ldexp(1.0, 62 - BITS(q)))
        throw std::runtime_error("pm_level_solve: the particle mass overflows level " + std::to_string(q) +
                                 "'s fixed point (lighter particles or fewer levels)");
      // the parent level's particles enter level l's density only through
      // their deposit on the parent cells under level l (rho_level)
      const ax::BoxArray under = q == l - 1 ? ax::coarsen(BA(l), 2) : ax::BoxArray();
      const double tq = now();
      deposit_level(q, dm_mass, bad, t - t_part[static_cast<std::size_t>(q)], q == l - 1 ? &under : nullptr);
      if (q == 0) T.s_dep0 += now() - tq;
    }
    if (bad) throw std::runtime_error("pm_level_subcycle: a CIC corner fell outside the ghost layer");
    if (l > 0) ax::Copy(OWN(l - 1), ACC(l - 1), 0, 0, 1, 0);
    for (int q = l; q <= nf; ++q) ax::Copy(TOT(q), ACC(q), 0, 0, 1, 0);
    if (sub_debug)
      for (int q = std::max(l - 1, 0); q <= nf; ++q) {
        Long cs[2] = {0, 0};
        for (ax::MFIter mfi(ACC(q)); mfi.isValid(); ++mfi) {
          auto a = ACC(q).const_array(mfi);
          ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) { cs[0] += a(i, j, k); });
          ax::LoopOnCpu(ax::grow(mfi.validbox(), ACC(q).nGrow()), [&](int i, int j, int k) { cs[1] += a(i, j, k); });
        }
        ax::ParallelDescriptor::ReduceLongSum(cs, 2);
        if (ax::ParallelDescriptor::IOProcessor())
          std::fprintf(stderr, "PMSUB dep for l%d t %.17g: q%d offset %.6g valid %lld grown %lld boxes %d\n", l, t, q,
                       t - t_part[static_cast<std::size_t>(q)], (long long)cs[0], (long long)cs[1],
                       static_cast<int>(BA(q).size()));
      }
    for (int q = nf; q > l; --q) restrict_and_spill(q);
    if (sub_debug) {
      Long c = 0;
      for (ax::MFIter mfi(TOT(l)); mfi.isValid(); ++mfi) {
        auto a = TOT(l).const_array(mfi);
        ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) { c += a(i, j, k); });
      }
      ax::ParallelDescriptor::ReduceLongSum(c);
      if (ax::ParallelDescriptor::IOProcessor()) std::fprintf(stderr, "PMSUB tot l%d t %.17g: %lld\n", l, t, (long long)c);
    }
    T.s_dep += now() - t0;
  }

  // RADRAY_PM_SUB_DEBUG=1: order-independent checksums (sums of the bit
  // patterns) of a level's potential, its particles and its gas, printed by
  // rank 0 (the first divergence between two runs)
  bool sub_debug = std::getenv("RADRAY_PM_SUB_DEBUG") != nullptr;
  void sub_check(const char* what, int l, double t, const ax::MultiFab* U = nullptr) {
    if (!sub_debug) return;
    unsigned long long cs[4] = {0, 0, 0, 0};
    auto bits = [](float x) { std::uint32_t b; std::memcpy(&b, &x, 4); return static_cast<unsigned long long>(b); };
    auto bitsd = [](double x) { unsigned long long b; std::memcpy(&b, &x, 8); return b; };
    for (ax::MFIter mfi(POT(l)); mfi.isValid(); ++mfi) {
      auto p = POT(l).const_array(mfi);
      ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) { cs[0] += bits(p(i, j, k)); });
      auto& pt = tile(l, mfi);
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < static_cast<int>(pt.numParticles()); ++n)
        for (int c = 0; c < 3; ++c) {
          cs[1] += bits(pd.m_rdata[kX + c][n]);
          cs[2] += bits(pd.m_rdata[kV + c][n]);
        }
    }
    if (U)
      for (ax::MFIter mfi(*U); mfi.isValid(); ++mfi) {
        auto u = U->const_array(mfi);
        ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
          for (int m = 0; m < 5; ++m) cs[3] += bitsd(u(i, j, k, m));
        });
      }
    ax::ParallelDescriptor::ReduceLongSum(reinterpret_cast<Long*>(cs), 4);
    if (ax::ParallelDescriptor::IOProcessor())
      std::fprintf(stderr, "PMSUB %d %s l%d t %.17g pot %llx x %llx v %llx gas %llx\n", call_half, what, l, t, cs[0], cs[1],
                   cs[2], cs[3]);
  }

  // Level l's potential at call time t (l >= 1: and its force)
  void sub_solve(int l, double t, const ax::MultiFab& U) {
    sub_density(l, t);
    gas_from(l, U);
    const double t0 = now();
    const std::size_t L = static_cast<std::size_t>(l);
    ax::Copy(pot_old[L], POT(l), 0, 0, 1, 0);  // the potential at the start of the substep ending at t
    t_old[L] = t_new[L];
    rho_level(l);
    if (l == 0) {
      level0_mean();
      gravity(a_at(t), false);
      T.s_fft += now() - t0;
      T.s_fft_n += 1;
    } else {
      FFab par;
      parent_at(l - 1, t, par);
      solve_level(l, a_at(t), &par);
      force_level(l);
      T.s_solve += now() - t0;
      T.s_solves += 1;
    }
    t_new[L] = t;
    sub_check("solve", l, t, &U);
  }

  // Level l's gas (valid cells and ng ghost layers of the hydro's U) and
  // particles kicked by its force over dt (kick_levels' arithmetic in
  // double; kick_dm_level)
  void sub_kick(int l, ax::MultiFab& U, int ng, double dt, double eta1, double Dmin) {
    const double t0 = now();
    const FFab& Fr = FRC(l);
    std::unique_ptr<ax::iMultiFab> mask;
    if (pcheck_sub && l < finest())
      mask = std::make_unique<ax::iMultiFab>(ax::makeFineMask(U.boxArray(), U.DistributionMap(), BA(l + 1),
                                                              ax::IntVect(2), 0, 1));
    const double vol = std::ldexp(1.0, -3 * l);
    for (ax::MFIter mfi(U); mfi.isValid(); ++mfi) {
      auto u = U.array(mfi);
      auto fa = Fr.const_array(mfi);
      if (pcheck_sub) {  // (the momentum diagnostic: the uncovered valid cells, before the kick)
        ax::Array4<int const> mk;
        if (mask) mk = mask->const_array(mfi);
        ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
          if (mask && mk(i, j, k)) return;
          const double rho = f::max(u(i, j, k, 0), Dmin);
          for (int m = 0; m < 3; ++m) {
            const double dp = rho * static_cast<double>(fa(i, j, k, m)) * dt * vol;
            pk_sum[m] += dp;
            pk_abs += std::fabs(dp);
          }
        });
      }
      ax::ParallelForOMP(ax::grow(mfi.validbox(), ng), [=](int i, int j, int k) {
        double Uc[5];
        for (int m = 0; m < 5; ++m) Uc[m] = u(i, j, k, m);
        const double eth = rrh::thermal_energy(Uc, u(i, j, k, 5), eta1);
        const double rho = f::max(Uc[0], Dmin);
        for (int m = 0; m < 3; ++m) Uc[1 + m] = Uc[1 + m] + rho * static_cast<double>(fa(i, j, k, m)) * dt;
        Uc[4] = rrh::kinetic_energy(Uc) + eth;
        for (int m = 1; m < 5; ++m) u(i, j, k, m) = Uc[m];
      });
    }
    KStat k;
    Long bad = 0;
    kick_dm_level(l, dt, k.a, k.v, k.ma, k.mv, bad, pcheck_sub ? pk_sum : nullptr, dm_mass);
    if (bad) throw std::runtime_error("pm_level_subcycle: a CIC corner of a kick fell outside the ghost layer");
    kstat[static_cast<std::size_t>(l)] = k;  // the level's last kick
    sub_check("kick", l, t_part[static_cast<std::size_t>(l)], &U);
    T.s_kick += now() - t0;
  }

  // Level l's particles drifted by h from call time t0 (x + v h, the drift's
  // arithmetic; reassigned at the parent's substep end)
  void sub_drift(int l, double t0, double h) {
    const double tt = now();
    const double nd = ndmr;
    for (ax::MFIter mfi(POT(l)); mfi.isValid(); ++mfi) {
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
#pragma omp parallel for schedule(static)
      for (int n = 0; n < np; ++n)
        for (int c = 0; c < 3; ++c) {
          const double t = static_cast<double>(pd.m_rdata[kX + c][n]) + static_cast<double>(pd.m_rdata[kV + c][n]) * h + nd;
          const float x = static_cast<float>(f::mod(t, nd));
          pd.m_rdata[kX + c][n] = x;
          pd.m_rdata[c][n] = fpos(x);
        }
    }
    t_part[static_cast<std::size_t>(l)] = t0 + h;
    T.s_drift += now() - tt;
  }

  // The end of a level-l substep (l >= 1): its particles that left its boxes
  // stay on it (orphans, at most kOrphan cells out: one more drift keeps
  // their CIC clouds in the ghost layers) until the parent's substep ends;
  // the rest of levels l..finest go to the finest of them holding their
  // home cell. l = 0 (the end of a level-0 substep): the particles of the
  // refined levels outside level 1 become level-0 particles (to_level0),
  // the rest are reassigned among the refined levels. Collective.
  void sub_regroup(int l) {
    const int nf = finest();
    if (nf == 0) return;
    const double t0 = now();
    if (l == 0) {
      const double tk = t_part[1];
      const ax::BoxArray& B1 = BA(1);
      std::vector<PRec> moved;
      for (int q = 1; q <= nf; ++q)
        for (ax::MFIter mfi(POT(q)); mfi.isValid(); ++mfi) {
          auto& pt = tile(q, mfi);
          const ax::Box bx = mfi.validbox();
          auto fa = FRC(q).const_array(mfi);
          const std::size_t n0 = moved.size();
          remove_if(pt, [&](const PTD& pd, int n) {
            const ax::IntVect h(home_l(pd.m_rdata[0][n], 1), home_l(pd.m_rdata[1][n], 1), home_l(pd.m_rdata[2][n], 1));
            if (B1.contains(h)) return false;
            double fv[3];
            force_on(q, bx, fa, pd, n, fv);
            PRec p = take(pd, n);
            to_level0(p, fv, tk);
            put(pd, n, p);  // (taken again by remove_if)
            return true;
          }, moved);
          (void)n0;
        }
      T.s_to0 += static_cast<Long>(moved.size());
      Long nmoved = static_cast<Long>(moved.size());
      ax::ParallelDescriptor::ReduceLongSum(nmoved);  // (an integer: the same on every layout)
      {
        ax::MFIter m0(pot);  // (closed before the Redistribute's own MFIters)
        if (m0.isValid()) {
          append(tile(0, m0), moved);
        } else if (!moved.empty()) {
          append(pc->DefineAndReturnParticleTile(0, 0, 0), moved);  // (a rank without level-0 boxes)
        }
      }
      if (nmoved > 0) pc->Redistribute(0, 0);
      pc->Redistribute(1, nf);
      T.s_regroup += now() - t0;
      return;
    }
    const ax::BoxArray& B = BA(l);
    const int NN = Nm << l;
    std::vector<std::vector<PRec>> orphans;
    std::vector<int> grid, tidx;
    for (int q = l; q <= nf; ++q)
      for (ax::MFIter mfi(POT(q)); mfi.isValid(); ++mfi) {
        auto& pt = tile(q, mfi);
        const ax::Box bx = mfi.validbox();
        std::vector<PRec> out;
        remove_if(pt, [&](const PTD& pd, int n) {
          const ax::IntVect h(home_l(pd.m_rdata[0][n], l), home_l(pd.m_rdata[1][n], l), home_l(pd.m_rdata[2][n], l));
          if (B.contains(h)) return false;
          if (q != l)
            throw std::runtime_error("pm_level_subcycle: a level-" + std::to_string(q) + " particle left level " +
                                     std::to_string(l) + " within one of its substeps (faster than a cell per substep)");
          const float pos[3] = {pd.m_rdata[0][n], pd.m_rdata[1][n], pd.m_rdata[2][n]};
          int hn[3];
          home_near(pos, l, bx, NN, hn);
          if (!ax::grow(bx, kOrphan).contains(ax::IntVect(hn[0], hn[1], hn[2])))
            throw std::runtime_error("pm_level_subcycle: a level-" + std::to_string(l) + " particle moved more than " +
                                     std::to_string(kOrphan) + " cells outside its level within its parent's substep "
                                     "(faster than a cell per substep)");
          return true;
        }, out);
        if (!out.empty()) {
          orphans.push_back(std::move(out));
          grid.push_back(mfi.index());
          tidx.push_back(mfi.LocalTileIndex());
        }
      }
    pc->Redistribute(l, nf);
    for (std::size_t g = 0; g < orphans.size(); ++g)
      append(pc->DefineAndReturnParticleTile(l, grid[g], tidx[g]), orphans[g]);
    T.s_regroup += now() - t0;
  }

  // The start of a hydro call (after its push-down and regrid): in the
  // second call the particles that change between level 0 and the refined
  // levels get the half of level 0's kick they must not (or must) have;
  // the PM levels from the gas state's, every particle onto the finest level
  // holding it, every level solved at t = 0 (U: the hydro's levels).
  // Collective.
  void sub_open(const ax::Vector<ax::MultiFab*>& U) {
    const double t0 = now();
    if (call_half == 1) {
      // (the old boxes' tiles and forces, the new boxes from the gas state)
      for_tiles([&](int q, const ax::MFIter& mfi) {
        auto& pt = tile(q, mfi);
        const int np = static_cast<int>(pt.numParticles());
        const PTD pd = pt.getParticleTileData();
        const ax::Box bx = mfi.validbox();
        auto fa = FRC(q).const_array(mfi);
        for (int n = 0; n < np; ++n) {
          const float pos[3] = {pd.m_rdata[0][n], pd.m_rdata[1][n], pd.m_rdata[2][n]};
          const int tl = target_level(pos);
          if ((q == 0) == (tl == 0)) continue;
          double fv[3];
          force_on(q, bx, fa, pd, n, fv);
          if (q == 0) {  // into the hierarchy: it got g0 dt_sim at the base step's middle, keep g0 dt_call
            for (int c = 0; c < 3; ++c)
              pd.m_rdata[kV + c][n] = static_cast<float>(static_cast<double>(pd.m_rdata[kV + c][n]) - fv[c] / x_dm_m * dt_call);
          } else {  // out of it, at tk = 0
            PRec p = take(pd, n);
            to_level0(p, fv, 0.0);
            put(pd, n, p);
            T.s_to0 += 1;
          }
        }
      });
    }
    sync_levels();
    pc->Redistribute();
    const int nf = finest();
    const std::size_t NL = static_cast<std::size_t>(nf) + 1;
    t_part.assign(NL, 0.0);
    t_old.assign(NL, 0.0);
    t_new.assign(NL, 0.0);
    kstat.resize(std::max(kstat.size(), NL));
    if (call_half == 0) kstat.assign(kstat.size(), KStat());
    if (call_half == 0 && pcheck_sub) {
      momentum(P0_sub, dm_mass);
      pk_sum[0] = pk_sum[1] = pk_sum[2] = pk_abs = 0;
    }
    pot_old.resize(NL);
    for (int l = 0; l <= nf; ++l) pot_old[static_cast<std::size_t>(l)].define(BA(l), DM(l), 1, 0);
    if (nf > 0)
      for (int l = 0; l <= nf; ++l) sub_solve(l, 0.0, *U[static_cast<std::size_t>(l)]);
    for (int l = 0; l <= nf; ++l) {
      ax::Copy(pot_old[static_cast<std::size_t>(l)], POT(l), 0, 0, 1, 0);
      t_old[static_cast<std::size_t>(l)] = t_new[static_cast<std::size_t>(l)] = 0.0;
    }
    T.s_open += now() - t0;
  }

  // ---- RADRAY_PM_CORRECTOR_CHECK: the closing solve's prediction ------------
  //
  // A level with children is solved at the end of its substep before they
  // run, with their particles moved there virtually and its own coarse gas
  // over them (sub_density); no corrector solve follows (user decision
  // 2026-11-02, docs/PLAN.md, docs/stage_g.md section 6.7). With
  // RADRAY_PM_CORRECTOR_CHECK=1 that corrector is computed after the
  // children (their particles where they are, the parent's gas averaged
  // down from them), compared with the predicted solution and discarded,
  // so the run's results are unchanged (every array and counter it touches
  // is restored). Reported per level, as maxima over the substeps:
  //   near  max |F_corr - F_pred| over the uncovered cells within kNear of
  //         the children (the force the parent's own particles and gas
  //         get next to the refined region), over max |F_pred| of the
  //         uncovered cells (levels >= 1; level 0 is never kicked by it);
  //   far   the same over the other uncovered cells;
  //   bnd   max |phi_corr - phi_pred| over the cells within kNear of the
  //         children's boundary on either side (the children's boundary
  //         values come from there), over the range of phi on the level.
  // Collective; costs one more solve per substep of every level with
  // children.
  static constexpr int kNear = 4;
  bool corr_check = std::getenv("RADRAY_PM_CORRECTOR_CHECK") != nullptr;
  struct CorrStat {
    double near = 0, far = 0, bnd = 0;
    Long n = 0;
  };
  std::vector<CorrStat> corr_step, corr_run;  // per level: this base step, the run
  double t_corr = 0;

  void sub_corrector_check(int p, double t, const ax::MultiFab& U) {
    if (!corr_check || p >= finest()) return;
    const double t0 = now();
    const std::size_t P = static_cast<std::size_t>(p);
    // what the solve overwrites and the run reads later
    FFab& Pp = POT(p);
    FFab& Fp = FRC(p);
    FFab pot_s(BA(p), DM(p), 1, Pp.nGrow()), frc_s(BA(p), DM(p), 3, Fp.nGrow()), old_s(BA(p), DM(p), 1, 0);
    ax::Copy(pot_s, Pp, 0, 0, 1, Pp.nGrow());
    ax::Copy(frc_s, Fp, 0, 0, 3, Fp.nGrow());
    ax::Copy(old_s, pot_old[P], 0, 0, 1, 0);
    const double to = t_old[P], tn = t_new[P], rm = rho_mean;
    const Timers Ts = T;
    int m_iters = 0, m_sweeps = 0;
    double m_resid = 0;
    Long m_capped = 0;
    if (p >= 1) {
      const FineMesh& M = fm[P - 1];
      m_iters = M.iters;
      m_sweeps = M.sweeps;
      m_resid = M.resid;
      m_capped = M.capped;
    }
    // the corrector: the same solve with the children done
    sub_solve(p, t, U);
    // the cells: 1 covered by the children, and their neighbourhoods
    ax::iMultiFab cv(BA(p), DM(p), 1, kNear);
    cv.setVal(0);
    {
      const ax::iMultiFab fmask = ax::makeFineMask(BA(p), DM(p), BA(p + 1), ax::IntVect(2), 0, 1);
      ax::iMultiFab::Copy(cv, fmask, 0, 0, 1, 0);
    }
    cv.FillBoundary(PER(p));
    double fmax = 0, dnear = 0, dfar = 0, dbnd = 0, pmin = 1e300, pmax = -1e300;
    for (ax::MFIter mfi(Pp); mfi.isValid(); ++mfi) {
      auto pc = Pp.const_array(mfi);
      auto ps = pot_s.const_array(mfi);
      auto fc = Fp.const_array(mfi);
      auto fs = frc_s.const_array(mfi);
      auto c = cv.const_array(mfi);
      ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
        bool any_cov = false, any_unc = false;
        for (int dk = -kNear; dk <= kNear; ++dk)
          for (int dj = -kNear; dj <= kNear; ++dj)
            for (int di = -kNear; di <= kNear; ++di) (c(i + di, j + dj, k + dk) ? any_cov : any_unc) = true;
        const double ph = ps(i, j, k);
        pmin = std::min(pmin, ph);
        pmax = std::max(pmax, ph);
        if (any_cov && any_unc) dbnd = std::max(dbnd, std::fabs(static_cast<double>(pc(i, j, k)) - ph));
        if (p == 0 || c(i, j, k)) return;
        double d2 = 0, f2 = 0;
        for (int m = 0; m < 3; ++m) {
          const double a = fs(i, j, k, m), b = fc(i, j, k, m);
          d2 += (b - a) * (b - a);
          f2 += a * a;
        }
        fmax = std::max(fmax, std::sqrt(f2));
        (any_cov ? dnear : dfar) = std::max(any_cov ? dnear : dfar, std::sqrt(d2));
      });
    }
    double mx[5] = {fmax, dnear, dfar, dbnd, pmax};
    ax::ParallelDescriptor::ReduceRealMax(mx, 5);
    ax::ParallelDescriptor::ReduceRealMin(pmin);
    // restore
    ax::Copy(Pp, pot_s, 0, 0, 1, Pp.nGrow());
    ax::Copy(Fp, frc_s, 0, 0, 3, Fp.nGrow());
    ax::Copy(pot_old[P], old_s, 0, 0, 1, 0);
    t_old[P] = to;
    t_new[P] = tn;
    rho_mean = rm;
    if (p >= 1) {
      FineMesh& M = fm[P - 1];
      M.iters = m_iters;
      M.sweeps = m_sweeps;
      M.resid = m_resid;
      M.capped = m_capped;
    }
    T = Ts;
    if (corr_step.size() <= P) corr_step.resize(P + 1);
    if (corr_run.size() <= P) corr_run.resize(P + 1);
    const double range = mx[4] - pmin;
    CorrStat cs;
    cs.near = mx[0] > 0 ? mx[1] / mx[0] : 0;
    cs.far = mx[0] > 0 ? mx[2] / mx[0] : 0;
    cs.bnd = range > 0 ? mx[3] / range : 0;
    for (std::vector<CorrStat>* v : {&corr_step, &corr_run}) {
      CorrStat& s = (*v)[P];
      s.near = std::max(s.near, cs.near);
      s.far = std::max(s.far, cs.far);
      s.bnd = std::max(s.bnd, cs.bnd);
      s.n += 1;
    }
    t_corr += now() - t0;
  }

  // The base step's maxima (rank 0, after sub_finish), then reset
  void corrector_report() {
    if (!corr_check) return;
    if (ax::ParallelDescriptor::IOProcessor())
      for (std::size_t p = 0; p < corr_step.size(); ++p) {
        const CorrStat& s = corr_step[p];
        if (s.n == 0) continue;
        if (p == 0)
          std::fprintf(stderr, "PM corrector check: level 0 (%lld solves): boundary potential %.3e of its range\n",
                       static_cast<long long>(s.n), s.bnd);
        else
          std::fprintf(stderr,
                       "PM corrector check: level %d (%lld solves): force near the children %.3e, far %.3e of "
                       "max |F|; boundary potential %.3e of its range\n",
                       static_cast<int>(p), static_cast<long long>(s.n), s.near, s.far, s.bnd);
      }
    corr_step.assign(corr_step.size(), CorrStat());
  }

  // Level 0's drifts of the sub-cycled step (the drift's arithmetic):
  // before its kick (then reassigned within level 0 only: the refined
  // levels are at the base step's middle already) and, deferred, after the
  // second hydro call
  void drift0(double dt_sim) {
    const double t0 = now();
    const double nd = ndmr;
    for (ax::MFIter mfi(pot); mfi.isValid(); ++mfi) {
      auto& pt = tile(0, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
#pragma omp parallel for schedule(static)
      for (int n = 0; n < np; ++n)
        for (int c = 0; c < 3; ++c) {
          const double t = static_cast<double>(pd.m_rdata[kX + c][n]) +
                           static_cast<double>(pd.m_rdata[kV + c][n]) * dt_sim / 2 + nd;
          const float x = static_cast<float>(f::mod(t, nd));
          pd.m_rdata[kX + c][n] = x;
          pd.m_rdata[c][n] = fpos(x);
        }
    }
    T.drift += now() - t0;
  }

  // The total momentum of the particles and of level 0's gas (the
  // composite) as momentum() and the step's kick sums (the momentum check)
  double P0_sub[6] = {0, 0, 0, 0, 0, 0};

  // The end of the base step (after the second hydro call): level 0's
  // deferred drift, every particle onto its level, the kick statistics into
  // clk (amax and arms over level 0's kick and every refined level's last
  // kick; vmax and vrms over every particle's velocity now). Collective.
  void sub_finish(pm::PMState& s, SimClock& clk) {
    if (!drift_pending) return;
    if (sub_debug) {  // the gas state of every level (floats)
      for (int l = 0; l <= state->finest; ++l) {
        const gs::FFab& G = l == 0 ? state->G : state->fine[static_cast<std::size_t>(l) - 1].G;
        Long cs = 0;
        for (ax::MFIter mfi(G); mfi.isValid(); ++mfi) {
          auto g = G.const_array(mfi);
          ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
            for (int m = 0; m < gs::kNC; ++m) {
              std::uint32_t b;
              const float x = g(i, j, k, m);
              std::memcpy(&b, &x, 4);
              cs += static_cast<Long>(b) * (m + 1);
            }
          });
        }
        ax::ParallelDescriptor::ReduceLongSum(cs);
        if (ax::ParallelDescriptor::IOProcessor()) std::fprintf(stderr, "PMSUB finish gas l%d %llx\n", l, (unsigned long long)cs);
      }
    }
    drift0(clk.dt_sim);
    drift_pending = false;
    sync_levels();
    pc->Redistribute();
    i128 sa = 0, sv = 0;
    double ma = 0, mv = 0;
    for (const KStat& k : kstat) {
      sa += k.a;
      ma = f::max(ma, k.ma);
    }
    for_tiles([&](int l, const ax::MFIter& mfi) {
      auto& pt = tile(l, mfi);
      const int np = static_cast<int>(pt.numParticles());
      const PTD pd = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) {
        if (pd.m_idata[kType][n] != 0) continue;
        const float v[3] = {pd.m_rdata[kV][n], pd.m_rdata[kV + 1][n], pd.m_rdata[kV + 2][n]};
        const float vs = ((0.0f + v[0] * v[0]) + v[1] * v[1]) + v[2] * v[2];
        sv += to_fx128(static_cast<double>(vs), kStatBits);
        const float va = f::max(f::max(std::fabs(v[0]), std::fabs(v[1])), std::fabs(v[2]));
        mv = f::max(mv, static_cast<double>(va));
      }
    });
    i128 sums[2] = {sa, sv};
    allreduce_i128(sums, 2);
    ax::ParallelDescriptor::ReduceRealMax(ma);
    ax::ParallelDescriptor::ReduceRealMax(mv);
    const double npart = static_cast<double>(s.pc.Npart);
    clk.amax_dm = ma;
    clk.arms_dm = std::sqrt(from_fx128(sums[0], kStatBits) / npart);
    clk.vmax_dm = mv;
    clk.vrms_dm = std::sqrt(from_fx128(sums[1], kStatBits) / npart);
    if (pcheck_sub) {
      double P1[6], loc[4] = {pk_sum[0], pk_sum[1], pk_sum[2], pk_abs};
      momentum(P1, dm_mass);
      ax::ParallelDescriptor::ReduceRealSum(loc, 4);
      double rel = 0, relt = 0;
      for (int m = 0; m < 3; ++m) {
        rel = std::max(rel, loc[3] > 0 ? std::fabs(loc[m]) / loc[3] : 0.0);
        const double d = (P1[m] - P0_sub[m]) + (P1[3 + m] - P0_sub[3 + m]);
        relt = std::max(relt, loc[3] > 0 ? std::fabs(d) / loc[3] : 0.0);
      }
      if (ax::ParallelDescriptor::IOProcessor())
        std::fprintf(stderr,
                     "PM momentum check (sub-cycled): levels %d, |sum dP of the kicks| / sum|dp_gas| = %.3e, "
                     "|dP_dm + dP_gas| over the step / sum|dp_gas| = %.3e (sum|dp_gas| %.6e)\n",
                     finest(), rel, relt, loc[3]);
    }
    corrector_report();
  }

  // The sub-cycled base step's PM step (docs/stage_g.md section 6): level
  // 0's density (every level's particles and gas at the base step's
  // middle), its FFT, force and kick of its particles and gas over dt_sim;
  // the refined levels' gas is not kicked (the average-down restores level
  // 0's covered cells), their particles are not touched (they are kicked
  // in their substeps), level 0's second drift is deferred to the end of
  // the step (sub_finish)
  void step_level0(pm::PMState& s, float* u_gas, float* v_gas, const float* e_gas, int kind, double eta1,
                   SimClock& clk, const Units& u, double mass) {
    prep(s, u_gas, v_gas, e_gas, kind);
    density(mass, false);
    gravity(clk.scalefactor, false);
    const double t0 = now();
    force_level(0);
    T.force += now() - t0;
    if (pcheck_sub) {  // (the momentum diagnostic: the level-0 cells not covered by level 1)
      std::unique_ptr<ax::iMultiFab> mask;
      if (finest() > 0) mask = std::make_unique<ax::iMultiFab>(ax::makeFineMask(bag, dm, BA(1), ax::IntVect(2), 0, 1));
      for (ax::MFIter mfi(gas); mfi.isValid(); ++mfi) {
        auto g = gas.const_array(mfi);
        auto fa = frc.const_array(mfi);
        ax::Array4<int const> mk;
        if (mask) mk = mask->const_array(mfi);
        ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
          if (mask && mk(i, j, k)) return;
          const double rho = f::max(static_cast<double>(g(i, j, k, 0)), u.Dgas_min);
          for (int m = 0; m < 3; ++m) {
            const double dp = rho * static_cast<double>(fa(i, j, k, m)) * clk.dt_sim;
            pk_sum[m] += dp;
            pk_abs += std::fabs(dp);
          }
        });
      }
    }
    const double t1 = now();
    KStat k;
    Long bad = 0;
    kick_dm_level(0, clk.dt_sim, k.a, k.v, k.ma, k.mv, bad, pcheck_sub ? pk_sum : nullptr, mass);
    if (bad) throw std::runtime_error("pm_backend = amrex: a CIC corner of the kick fell outside the ghost layer");
    if (kstat.empty()) kstat.resize(1);
    kstat[0] = k;
    T.kick_dm += now() - t1;
    kick_gas(kind, clk.dt_sim, u, eta1);
    gather(s, u_gas, v_gas, kind);
    average_down_momenta();  // the covered level-0 cells back to the refined levels' (and level 0 is current)
    // set_kick_globals with level 0's particles (sub_finish adds the rest)
    i128 sums[2] = {k.a, k.v};
    double ma = k.ma, mv = k.mv;
    allreduce_i128(sums, 2);
    ax::ParallelDescriptor::ReduceRealMax(ma);
    ax::ParallelDescriptor::ReduceRealMax(mv);
    const double npart = static_cast<double>(s.pc.Npart);
    clk.amax_dm = ma;
    clk.arms_dm = std::sqrt(from_fx128(sums[0], kStatBits) / npart);
    clk.vmax_dm = mv;
    clk.vrms_dm = std::sqrt(from_fx128(sums[1], kStatBits) / npart);
    drift_pending = true;
    T.steps += 1;
  }

  // ---- one PM step ------------------------------------------------------------

  // kind: 0 MF, 1 non-MF, 2 unsplit (e_gas may be null: dual_energy = 0)
  void step(pm::PMState& s, float* u_gas, float* v_gas, const float* e_gas, int kind, double eta1,
            SimClock& clk, const Units& u) {
    const double mass = (1 - s.pc.cosmo.omegab / s.pc.cosmo.omegam) * s.pc.dm_mass_ratio;  // dm_mass of src/pm.cpp
    const bool pcheck = state && std::getenv("RADRAY_PM_MOMENTUM_CHECK") != nullptr;
    if (sync_levels()) pc->Redistribute();  // (a no-op after the drift's; the tests call the step without a drift)
    double P0[6];
    FFab before;
    if (pcheck) {
      momentum(P0, mass);
      before.define(state->ba, state->dm, 3, 0);
      before.ParallelCopy(state->G, gs::kU + 1, 0, 3);
    }
    if (subcycle) {
      step_level0(s, u_gas, v_gas, e_gas, kind, eta1, clk, u, mass);
      return;
    }
    prep(s, u_gas, v_gas, e_gas, kind);
    density(mass);
    gravity(clk.scalefactor);
    force();
    double amax = 0, arms = 0, vmax = 0, vrms = 0;
    kick_dm(clk.dt_sim, amax, arms, vmax, vrms);
    kick_gas(kind, clk.dt_sim, u, eta1);
    gather(s, u_gas, v_gas, kind);
    if (fine_levels() > 0) kick_fine(clk.dt_sim, u, eta1);
    if (finest() > 0) kick_levels(clk.dt_sim, u, eta1);
    if (pcheck) {
      double P1[6];
      momentum(P1, mass);
      const double sabs = gas_change_abs(before);
      double rel = 0;
      for (int m = 0; m < 3; ++m) {
        const double d = (P1[m] - P0[m]) + (P1[3 + m] - P0[3 + m]);
        rel = std::max(rel, sabs > 0 ? std::fabs(d) / sabs : 0.0);
      }
      if (ax::ParallelDescriptor::IOProcessor())
        std::fprintf(stderr, "PM momentum check: levels %d, |dP_dm + dP_gas| / sum|dp_gas| = %.3e (sum|dp_gas| %.6e)\n",
                     std::max(fine_levels(), finest()), rel, sabs);
    }
    // set_kick_globals (PM grid units)
    const double npart = static_cast<double>(s.pc.Npart);
    clk.amax_dm = amax;
    clk.arms_dm = std::sqrt(arms / npart);
    clk.vmax_dm = vmax;
    clk.vrms_dm = std::sqrt(vrms / npart);
    T.steps += 1;
  }

  std::string timers() const {
    char buf[768];
    std::snprintf(buf, sizeof buf,
                  "AMReX PM timers [s]: prep %.3f (locate %.3f fill %.3f) drift %.3f deposit %.3f (SumBoundary %.3f) "
                  "fft %.3f force %.3f kick_dm %.3f kick_gas %.3f gather %.3f (v write %.3f reduce %.3f "
                  "copy %.3f, gas %.3f, potential %.3f); steps %lld",
                  T.prep, T.p_locate, T.p_fill, T.drift, T.deposit, T.sumbnd, T.fft, T.force, T.kick_dm, T.kick_gas,
                  T.gather, T.g_vwrite, T.g_vred, T.g_vcopy, T.g_gas, T.g_pot, static_cast<long long>(T.steps));
    if (gas_levels) {
      char b2[128];
      std::snprintf(b2, sizeof b2, "; gas levels: deposit %.3f kick %.3f", T.d_fine, T.k_fine);
      return std::string(buf) + b2;
    }
    if (level_solve) {
      char b2[256];
      std::snprintf(b2, sizeof b2, "; level solve: sync %.3f deposit %.3f solve %.3f force %.3f kick %.3f; levels %d",
                    T.sync, T.d_lev, T.solve, T.f_lev, T.k_lev, finest());
      std::string out = std::string(buf) + b2;
      if (subcycle) {
        char b4[320];
        std::snprintf(b4, sizeof b4,
                      "; sub-cycled: open %.3f deposit %.3f (level 0's particles %.3f) level-0 fft %.3f (%lld) solve %.3f (%lld) kick %.3f "
                      "drift %.3f regroup %.3f, to level 0 %lld, unpredicted %lld",
                      T.s_open, T.s_dep, T.s_dep0, T.s_fft, static_cast<long long>(T.s_fft_n), T.s_solve,
                      static_cast<long long>(T.s_solves), T.s_kick, T.s_drift, T.s_regroup,
                      static_cast<long long>(T.s_to0), static_cast<long long>(T.s_unpred));
        out += b4;
        if (corr_check) {
          out += "; corrector check (run maxima, " + std::to_string(t_corr).substr(0, 6) + " s):";
          for (std::size_t p = 0; p < corr_run.size(); ++p) {
            if (corr_run[p].n == 0) continue;
            char b5[160];
            std::snprintf(b5, sizeof b5, " [%d: near %.2e far %.2e bnd %.2e]", static_cast<int>(p), corr_run[p].near,
                          corr_run[p].far, corr_run[p].bnd);
            out += b5;
          }
        }
      }
      for (const FineMesh& M : fm) {
        char b3[128];
        std::snprintf(b3, sizeof b3,  " [%d: %lld cells, mg depth %d, bottom %d, sweeps %d, %d iters, resid %.2e%s]", M.lev,
                      static_cast<long long>(M.ba.numPts()), M.mg_depth, M.bottom, M.sweeps, M.iters, M.resid,
                      M.capped ? (", capped " + std::to_string(M.capped) + "x").c_str() : "");
        if (M.comps.size() > 1) {  // pm_level_regions: per region its depth and bottom; the numbers above are maxima
          std::string cs = " (" + std::to_string(M.comps.size()) + " regions:";
          for (const FineMesh::Comp& C : M.comps)
            cs += " " + std::to_string(C.ba.numPts()) + " cells depth " + std::to_string(C.depth) + " bottom " +
                  std::to_string(C.bottom);
          std::string b3s(b3);
          b3s.insert(b3s.size() - 1, cs + ")");
          out += b3s;
          continue;
        }
        out += b3;
      }
      return out;
    }
    return buf;
  }
};

}  // namespace

struct AmrexPM {
  std::unique_ptr<PMLevel> level;
};

namespace {
PMLevel& level_of(pm::PMState& s) {
  if (!s.amrex) {
    if (!amrex_available() || backend_nranks() < 1)
      throw std::runtime_error("pm_backend = amrex: backend_init was not called");
    s.amrex = std::make_shared<AmrexPM>();
    s.amrex->level = std::make_unique<PMLevel>(s.pc);
  }
  PMLevel& L = *s.amrex->level;
  // pm_level_regions: -1 (default) = on for a zoom with several regions
  L.regions_solve = s.pc.level_regions == 1 || (s.pc.level_regions < 0 && s.classes.regions());
  if (L.Nm != s.pc.Nm || L.Npart != s.pc.Npart)
    throw std::runtime_error("pm_backend = amrex: the PM configuration changed after the level was built");
  return L;
}
}  // namespace

void amrex_pm_step(pm::PMState& s, float* u_gas, float* v_gas, SimClock& clk, const Units& u) {
  level_of(s).step(s, u_gas, v_gas, nullptr, s.pc.mf ? 0 : 1, 0.0, clk, u);
}

void amrex_pm_step_unsplit(pm::PMState& s, float* u_gas, const float* e_gas, double eta1, SimClock& clk,
                           const Units& u) {
  // the dual-energy field may be absent (dual_energy = 0): the kernel then
  // takes E - KE
  level_of(s).step(s, u_gas, nullptr, e_gas, 2, eta1, clk, u);
}

void amrex_pm_fields(pm::PMState& s, const float* u_gas, double scalefactor) {
  level_of(s).fields(s, u_gas, scalefactor);
}
void amrex_pm_force_at(pm::PMState& s, const std::vector<float>& xs, std::vector<double>& F,
                       std::vector<int>* levels) {
  level_of(s).force_at(xs, F, levels);
}

void amrex_pm_load_particles(pm::PMState& s) { level_of(s).load_particles(s); }
void amrex_pm_zoom_boxes(pm::PMState& s, int nlev, std::vector<std::int64_t>& boxes, double trim) {
  level_of(s).zoom_boxes(s, nlev, boxes, trim);
}
void amrex_pm_zoom_contamination(pm::PMState& s, const std::vector<std::int64_t>& boxes, ZoomContamination& zc) {
  level_of(s).zoom_contamination(s, boxes, zc);
}
void amrex_pm_zoom_regions(pm::PMState& s, int nlev, double trim, int grow, int bf, double eff,
                           std::vector<zoom::RegionBox>& boxes, std::vector<zoom::RegionBox>* patch_boxes) {
  level_of(s).zoom_regions(s, nlev, trim, grow, bf, eff, boxes, patch_boxes);
}
void amrex_pm_zoom_region_contamination(pm::PMState& s, const std::vector<zoom::RegionBox>& patch_boxes,
                                        std::vector<ZoomRegionContamination>& out) {
  level_of(s).zoom_region_contamination(s, patch_boxes, out);
}
void amrex_pm_power_spectrum(pm::PMState& s, double box, std::vector<double>& pk_dm, std::vector<double>& pk_gas) {
  level_of(s).power_spectrum(s, box, pk_dm, pk_gas);
}
std::int64_t amrex_pm_add_stars(pm::PMState& s, const std::vector<SinkEvent>& ev, double a_form) {
  return level_of(s).add_stars(s, ev, a_form);
}
std::int64_t amrex_pm_gather_stars(pm::PMState& s) { return level_of(s).gather_stars(s); }
void amrex_pm_load_stars(pm::PMState& s) { level_of(s).load_stars(s); }
void pm_remap(pm::PMState& s, const amrex::DistributionMapping& dm) { level_of(s).remap(dm); }
void amrex_pm_gather_particles(pm::PMState& s) { level_of(s).gather_particles(s); }
void amrex_pm_drift(pm::PMState& s, double dt_sim) { level_of(s).drift(dt_sim, s.pc.ndmr); }

std::string amrex_pm_timers(const pm::PMState& s) { return s.amrex ? s.amrex->level->timers() : ""; }

// ---- pm_level_subcycle (docs/stage_g.md section 6) ----------------------------

namespace {
PMLevel* g_sub = nullptr;  // the level of the hydro call in progress (amrex_pm_subcycle_call)
}

bool amrex_pm_subcycled(const pm::PMState& s) { return s.pc.subcycle; }

void amrex_pm_subcycle_call(pm::PMState& s, const SimClock& clk) {
  if (!s.pc.subcycle) return;
  PMLevel& L = level_of(s);
  L.call_half = L.drift_pending ? 1 : 0;  // after the PM step: the second call
  L.dt_call = clk.dt_sim / 2;
  L.a_call0 = clk.scalefactor;
  L.a_call1 = clk.scalefactor + clk.da_sim / 2;
  L.dm_mass = (1 - s.pc.cosmo.omegab / s.pc.cosmo.omegam) * s.pc.dm_mass_ratio;
  L.armed = true;
  g_sub = &L;
}

void amrex_pm_subcycle_finish(pm::PMState& s, SimClock& clk) {
  if (!s.pc.subcycle) return;
  level_of(s).sub_finish(s, clk);
}

namespace pmsub {
bool active() { return g_sub && g_sub->armed; }
void open(const amrex::Vector<amrex::MultiFab*>& U, int) { g_sub->sub_open(U); }
void solve(int l, double t, const amrex::MultiFab& U) { g_sub->sub_solve(l, t, U); }
void kick(int l, amrex::MultiFab& U, int ng, double dt, double eta1, double rho_min) {
  g_sub->sub_kick(l, U, ng, dt, eta1, rho_min);
}
void drift(int l, double t0, double h) { g_sub->sub_drift(l, t0, h); }
void regroup(int l) { g_sub->sub_regroup(l); }
void check_corrector(int l, double t, const amrex::MultiFab& U) { g_sub->sub_corrector_check(l, t, U); }
void done() {
  if (g_sub) g_sub->armed = false;
}
}  // namespace pmsub

}  // namespace radray
