// The AMReX backend of the ray tracing (rt_backend = amrex; docs/stage_d.md):
// the sorted-ray-array RT substep (docs/design_parallel_and_encoding.md
// section 2) on one uniform AMReX level, MPI + OpenMP, built on the same
// kernels as the serial port (include/radray/kernels/). Provenance:
// spike/amrex/rt_amrex.cpp of the framework spike, turned into a library
// component with the full source model, the pool guard, the RT statistics,
// redshifting and post_rt inside the hydro loop, field synchronisation for
// movie frames, checkpoints and the R-struct ray encoding.
//
//   * cells     FabArray<BaseFab<rrk::CellData>> C (46 floats per cell:
//               rt_grid fields, u_gas, w_gas, e; no ghosts) and
//               FabArray<BaseFab<float>> TF (tau(5), fgam(5); amrex_ghosts
//               ghost layers, FillBoundary before cast_1 / cast_3);
//   * deposits  FabArray<BaseFab<Long>> A (13 int64 fixed-point
//               accumulators, the same ghosts): atomic adds into the box
//               including its ghosts, then SumBoundary (periodic);
//   * rays      ParticleContainerPureSoA (position = the centre of the home
//               cell; the payload in float components, or packed into int
//               components with ray_encoding = rstruct), gathered per box
//               into a cell-sorted rrk::RayP scratch array (DenseBins),
//               migrated by Redistribute() after cast_3;
//   * sums      integer histograms, counters and 128-bit fixed-point sums
//               of the double statistics (exact, associative), reduced
//               with ReduceLongSum (as 32-bit limbs for the 128-bit sums).
//
// Every cross-cell sum is an integer, every merge is in the canonical order
// (cone, payload hash, payload bytes), so the result is bitwise identical
// for any rank count, box size and thread count, and identical to
// spike/serial/rt_serial (the same arithmetic). Against the serial port
// (rt_driver --set legacy_rt=0) the differences are round-off from the
// summation order of deposits and merges (docs/framework_decision.md 2).
//
// Between hydro steps the host's Simulation (rt and gas grids, on every
// rank) holds the cells: amrex_rt_prep copies them in, amrex_rt_post gathers
// them on rank 0 and broadcasts them (the hydro and PM of Stage D run
// redundantly on every rank; Stage E distributes them). The rays live only
// on the level.
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include <AMReX.H>
#include <AMReX_DenseBins.H>
#include <AMReX_FabArray.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Particles.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>
#include <AMReX_Scan.H>

#include "rt_absorb_diag.hpp"
#ifdef AMREX_USE_OMP
#include <omp.h>

#include <csignal>
#include <execinfo.h>
#include <fcntl.h>
#include <unistd.h>
#endif

#include "exact_sum.hpp"
#include "gas_state.hpp"
#include "rt_level_base.hpp"
#include "radray/amrex_state.hpp"
#include "radray/hydro_backend.hpp"
#include "radray/kernels/ray_kernels.hpp"
#include "radray/kernels/rt_cell.hpp"
#include "radray/plane_parallel.hpp"
#include "radray/ray_tracing.hpp"
#include "radray/rt.hpp"
#include "radray/rt_backend.hpp"
#include "radray/rt_moments.hpp"
#include "radray/simulation.hpp"
#include "ray_encoding.hpp"

namespace radray {

namespace {

using namespace rtl;

// Wrapped global 0-based index g -> index of its periodic image nearest to
// the home index h (h is a valid cell of the box).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int near_image(int g, int h, int N) {
  int d = g - h;
  if (2 * d > N) d -= N;
  else if (2 * d < -N) d += N;
  return h + d;
}


// ---------------------------------------------------------------------------
// 128-bit fixed point: exact, associative sums of the double statistics
// ---------------------------------------------------------------------------
// (exact_sum.hpp)
using xs::allreduce_i128;
using xs::from_fx128;
using xs::i128;
using xs::to_fx128;



// Per-box scratch, kept across substeps
struct BoxScratch {
  ax::DenseBins<int> bins;
  ax::Gpu::DeviceVector<int> hcell;              // local home cell of each particle
  ax::Gpu::DeviceVector<RayP> rays, out;         // cell-sorted input / output rays
  ax::Gpu::DeviceVector<int> idx;                // step1_write scratch
  ax::Gpu::DeviceVector<rrk::MergeKey> key;      // step1_write scratch
  ax::Gpu::DeviceVector<Long> cnt, ostart;       // per-cell output counts / offsets
  ax::Gpu::DeviceVector<int> ocell;              // emitting (home) cell of each output ray
  ax::Gpu::DeviceVector<int> keep, wpos;         // cast_3 survivors / compaction offsets
  ax::Gpu::DeviceVector<Long> cmax;              // per-cell cast/split/merge counts (maxima)
  ax::Gpu::DeviceVector<CellPhys> phys;          // per-cell statistics
  ax::Gpu::DeviceVector<Long> depbuf;            // per-thread deposit buffers (CPU)
  Long nout = 0;
};

// A parallel loop over n items with dynamic scheduling on the CPU (the
// per-cell work of step 1 and of the physics is very uneven: source cells
// emit 192 rays, most cells hold none); ParallelFor on the GPU.
template <class F>
void par_for_dyn(int n, F&& f) {
#if defined(AMREX_USE_OMP) && !defined(AMREX_USE_GPU)
#pragma omp parallel for schedule(dynamic, 64)
  for (int i = 0; i < n; ++i) f(i);
#else
  ax::ParallelFor(n, std::forward<F>(f));
#endif
}
#if defined(AMREX_USE_OMP) && !defined(AMREX_USE_GPU)
constexpr bool kThreadBuffers = true;  // per-thread deposit buffers instead of atomics
inline int nthreads_max() { return omp_get_max_threads(); }
inline int thread_id() { return omp_get_thread_num(); }
#else
constexpr bool kThreadBuffers = false;
inline int nthreads_max() { return 1; }
inline int thread_id() { return 0; }
#endif

void zero(ax::Gpu::DeviceVector<Long>& v) {
  Long* p = v.data();
  ax::ParallelFor(static_cast<int>(v.size()), [=] AMREX_GPU_DEVICE(int n) { p[n] = 0; });
}


// One plane through the levels' RT cells at the finest resolution (the
// plane of amrex_rt_level_slice): each level's plane reduced onto rank 0
// (every cell of a level has one owner, so the sum is a copy), then
// composed coarse to fine, a coarse cell filling its fine pixels.
template <class L>
void slice_of_levels(const std::vector<const L*>& lv, int axis, int base_index, std::vector<float>& out, int& nf,
                     int& finest, int& plane) {
  constexpr int NCOMP = kLevelSliceComps;
  finest = static_cast<int>(lv.size()) - 1;
  const int N0 = lv[0]->N;
  if (axis < 0 || axis > 2 || base_index < 0 || base_index >= N0)
    throw std::runtime_error("fields_levels: the axis must be x, y or z and the index within 0..N-1");
  const int F = 1 << finest;
  nf = N0 * F;
  plane = base_index * F + F / 2;
  const int ia = axis == 0 ? 1 : 0, ib = axis == 2 ? 1 : 2;  // the in-plane axes, ia < ib
  const bool io = ax::ParallelDescriptor::IOProcessor();
  const int root = ax::ParallelDescriptor::IOProcessorNumber();
  const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
  if (io) out.assign(static_cast<std::size_t>(NCOMP) * nf * nf, 0.0f);
  for (int l = 0; l <= finest; ++l) {
    const L& V = *lv[static_cast<std::size_t>(l)];
    const int Nl = V.N, sh = finest - l, pl = plane >> sh;
    std::vector<float> buf(static_cast<std::size_t>(NCOMP) * Nl * Nl, 0.0f);  // 5 fields + coverage
    for (ax::MFIter mfi(V.C); mfi.isValid(); ++mfi) {
      const ax::Box bx = mfi.validbox();
      if (pl < bx.smallEnd(axis) || pl > bx.bigEnd(axis)) continue;
      ax::Box b2 = bx;
      b2.setSmall(axis, pl);
      b2.setBig(axis, pl);
      auto c = V.C.const_array(mfi);
      const auto lo = ax::lbound(b2), hi = ax::ubound(b2);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const int ijk[3] = {i, j, k};
            float* q = buf.data() + (static_cast<std::size_t>(ijk[ia]) + static_cast<std::size_t>(Nl) * ijk[ib]) * NCOMP;
            for (int m = 0; m < 5; ++m) q[m] = cf(c, i, j, k, m);
            q[5] = 1.0f;
          }
    }
    MPI_Reduce(io ? MPI_IN_PLACE : buf.data(), buf.data(), static_cast<int>(buf.size()), MPI_FLOAT, MPI_SUM, root,
               comm);
    if (!io) continue;
    for (int fb = 0; fb < nf; ++fb)
      for (int fa = 0; fa < nf; ++fa) {
        const float* q = buf.data() + (static_cast<std::size_t>(fa >> sh) + static_cast<std::size_t>(Nl) * (fb >> sh)) * NCOMP;
        if (!(q[5] > 0)) continue;
        float* o = out.data() + (static_cast<std::size_t>(fa) + static_cast<std::size_t>(nf) * fb) * NCOMP;
        for (int m = 0; m < 5; ++m) o[m] = q[m];
        o[5] = static_cast<float>(l);
      }
  }
}

template <class Enc>
struct Level : LevelBase {
  using RayPC = ax::ParticleContainerPureSoA<Enc::kNR, Enc::kNI>;
  using PTD = typename RayPC::ParticleTileType::ParticleTileDataType;

  int N = 0, ng = 2, redist_local = 3;
  // Stage F3b (docs/stage_f.md section 3): the refinement level of this
  // object (0 = the base grid), its cells per coarse substep (a level-l ray
  // crosses rt_cells_per_substep 2^l of its cells: one base cell of light
  // per substep) and its units (len_rt, vol_rt, len_gas, vol_gas scaled)
  int lev = 0, cells = 1;
  // rt_level_cells_max > 0: this level's substeps per coarse substep (1:
  // none of its own; its substep then lasts dtsec_rt / nsub)
  int nsub = 1;
  // RADRAY_RT_BUDGET (a diagnostic; no effect on the results): this level's
  // photon budget since the last post, base units, fixed point. 0 the rays
  // cast (cast_1 deposits them), 1 the rays' photons after cast_3 (the
  // survivors), 2 the deposits the physics of the leaf cells saw, 3 what it
  // absorbed (deposit - transmitted), 4 what the rays see absorbed there
  // (deposit (1 - fgam)), 5 the thick sources' direct deposits, 6 the rays
  // in flight at the post before the redshifting, 7 after it
  static constexpr int kNbud = 8;
  i128 bud[kNbud] = {};
  i128 bud_fx(double x) const { return to_fx128(x / std::ldexp(1.0, 3 * lev), kBitsNgam); }
  const bool budget_on = std::getenv("RADRAY_RT_BUDGET") != nullptr;
  Units ul;
  bool ul_set = false;
  // In a Hierarchy: the statistics are left to it (no reduce/publish per
  // level); covered marks the cells under the finer level (no emission, no
  // physics, no statistics: the finer level has them); in_patch is 1 on
  // this level's cells, ghosts included (0 outside the level's grids:
  // where a ray leaves the level); leaving collects the rays that left
  // the level's grids in the last substep, in the parent's units
  bool in_hierarchy = false;
  std::unique_ptr<ax::iMultiFab> covered, in_patch;
  std::vector<RayP> leaving;
  rrk::RTP last_P;  // the kernel parameters of the last substep (amrex_split_on_entry)
  bool have_last_P = false;
  // ray_lside_max > 13 (docs/zoom_turbulence.md section 4.4): the rays of
  // this level at its last post (every rank's), the deepest nside among
  // them and how many are beyond the original cap, nside > 8192; the sum
  // of the ray counts over the posts (the mean per cell of the report)
  Long census_rays = 0, census_deep = 0, census_nside = 0, census_sum = 0, census_posts = 0;
  Long census_covered = 0;  // this level's cells under the finer level (set_covered)
  mutable Long nsplit_entry = 0;  // splits of arriving rays on this rank (amrex_split_on_entry)
  Long nsplit_entry_total = 0;    // summed over the ranks at each post
  Long sv_loc[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  Long cmax_loc[3] = {0, 0, 0};
  i128 stats_loc[kSNstat] = {};
  bool has_e = false;
  gs::GasState* state = nullptr;  // amrex_state = 1 (gas_state.hpp)
  std::int64_t substep_count = 0;  // global RT substep counter (dithering keys)
  ax::Box domain;
  ax::Geometry geom;
  ax::Periodicity period;
  ax::BoxArray ba;
  ax::DistributionMapping dm;
  CFab C;
  FFab TF;
  LFab A;
  // rt_absorb_diag = 1 (rt_absorb_diag.hpp): the class code of every cell
  // (absdiag::ray_code: density class, source cell), with TF's ghosts, for
  // the rays' cast_3; rebuilt in every substep_phys
  FFab DG;
  bool dg_ready = false;  // DG holds this substep's codes (no FabArray::ok() inside an MFIter loop)
  // plane_transport = sweep (plane_parallel.hpp, src/plane_sweep.cpp): the
  // packets in flight per lit face (pfaces), kNfreq floats per cell with
  // `cells` ghost cells (the upstream packet of the advance), and the
  // next substep's packets; their sum after the advance (fixed point)
  bool plane_sweep = false;
  std::vector<int> pfaces;
  std::vector<FFab> PF, PFn;
  i128 plane_inflight_fx = 0;
  std::unique_ptr<RayPC> pc;
  std::vector<BoxScratch> scratch;
  ax::Gpu::DeviceVector<Long> hist;   // ngam_pdf[kNpdfMax] + spl_pdf[kNpdfMax] + npos
  ax::Gpu::DeviceVector<Long> cstat;  // ncst, nspl, nmrg, ndel
  ax::Gpu::DeviceVector<int> err;
  // the atomic-rate tables in device memory (host memory on CPU builds),
  // refreshed when the host tables change (legacy_physics)
  ax::Gpu::DeviceVector<double> d_cool, d_alpha, d_gcol;
  const double* rates_src = nullptr;
  double sig_init[3][5];
  Timers T;
  Long ray_substeps = 0;

  rrk::RatesView rates_view(const Simulation& s) {
    const AtomicRates& R = s.rates;
    if (rates_src != R.coef_cool_.data() || d_cool.size() != R.coef_cool_.size()) {
      d_cool.resize(R.coef_cool_.size());
      d_alpha.resize(R.alpha_rec_.size());
      d_gcol.resize(R.gamma_col_.size());
      ax::Gpu::copy(ax::Gpu::hostToDevice, R.coef_cool_.begin(), R.coef_cool_.end(), d_cool.begin());
      ax::Gpu::copy(ax::Gpu::hostToDevice, R.alpha_rec_.begin(), R.alpha_rec_.end(), d_alpha.begin());
      ax::Gpu::copy(ax::Gpu::hostToDevice, R.gamma_col_.begin(), R.gamma_col_.end(), d_gcol.begin());
      rates_src = R.coef_cool_.data();
    }
    rrk::RatesView v;
    v.cool = d_cool.data();
    v.alpha = d_alpha.data();
    v.gcol = d_gcol.data();
    v.legacy_physics = s.cfg.legacy_physics;
    return v;
  }

  // The base level (lev = 0): the decomposition of amrex_max_grid_size, or
  // the gas state's
  Level(const Config& cfg, bool with_e) { init(cfg, with_e, 0, nullptr, nullptr); }
  // A refined level on the gas state's BoxArray and mapping of that level
  Level(const Config& cfg, bool with_e, int lev_, const ax::BoxArray& ba_, const ax::DistributionMapping& dm_) {
    init(cfg, with_e, lev_, &ba_, &dm_);
  }
  void init(const Config& cfg, bool with_e, int lev_, const ax::BoxArray* ba_, const ax::DistributionMapping* dm_) {
    lev = lev_;
    N = cfg.Nrt << lev;
    cells = cfg.rt_cells_per_substep << lev;
    // rt_level_cells_max = K > 0 (docs/zoom_turbulence.md section 4.4): a
    // level whose rays would move more than K of its cells per coarse
    // substep moves K per substep of its own and takes cells / K of them
    // per coarse substep (the Hierarchy sub-cycles it)
    nsub = 1;
    if (cfg.rt_level_cells_max > 0) {
      const int K = std::max(cfg.rt_level_cells_max, cfg.rt_cells_per_substep);
      if (cells > K) {
        nsub = cells / K;
        cells = K;
      }
    }
    // the kernels' segment arrays hold a path of kMaxCellsPerSubstep cells
    if (cells > rrk::kMaxCellsPerSubstep)
      throw std::runtime_error("rt_backend = amrex: level " + std::to_string(lev) + " would move its rays " +
                               std::to_string(cells) + " cells per substep (rt_cells_per_substep 2^level); at most " +
                               std::to_string(rrk::kMaxCellsPerSubstep) +
                               " are implemented (rt_level_cells_max = 16 or less sub-cycles the deep levels)");
    // The reach of one substep is k+1 cells for k cells per substep (a
    // split moves a ray by up to one cell, then it is cast k cells; a ray
    // moves k cells, plus one at a cell face): the ghost layers and the
    // local Redistribute grow with k (docs/rt_multicell.md). k = 1: the
    // parameters as given.
    const int reach = cells + 1;
    ng = std::max(cfg.amrex_ghosts, reach);
    redist_local = cfg.amrex_redist_local > 0 ? std::max(cfg.amrex_redist_local, reach) : 0;
    has_e = with_e;
    domain = ax::Box(ax::IntVect(0), ax::IntVect(N - 1));
    const ax::RealBox rb({0., 0., 0.}, {double(N), double(N), double(N)});  // dx = 1
    const ax::Array<int, 3> per{1, 1, 1};
    geom = ax::Geometry(domain, rb, ax::CoordSys::cartesian, per);
    period = geom.periodicity();
    if (ba_) {
      ba = *ba_;
      dm = *dm_;
      state = gs::active();
      if (!state) throw std::runtime_error("rt_backend = amrex: a refined level needs amrex_state = 1");
    } else {
      gs::make_decomposition(cfg, N, ba, dm);  // boxes, or z-slabs (amrex_slab)
      if (cfg.amrex_state) {
        // the gas state's decomposition (gas_state.hpp): the gas is read and
        // written locally
        state = gs::active();
        if (!state) throw std::runtime_error("amrex_state = 1: amrex_state_init was not called");
        if (state->N != N) throw std::runtime_error("rt_backend = amrex: the gas state has another N");
        ba = state->ba;
        dm = state->dm;
      }
    }
    C.define(ba, dm, 1, 0);
    if (state) {
      // the cells persist between steps (the host arrays start from zero)
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        auto c = C.array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) { c(i, j, k) = RTCell{}; });
      }
    }
    // TF (tau, fgam per frequency group) is defined before its first use:
    // a substep's exchange_deposits reads the parent's fgam of the previous
    // substep, which a new level has not computed yet (it read undefined
    // memory there; 0 is the thick-gas weight, docs/stage_g.md section 3)
    TF.define(ba, dm, 10, ng);
    TF.setVal(0.0f);
    A.define(ba, dm, rrk::kNdep, ng);
    A.setVal(0);  // (each substep's cast zeroes it; defined for RADRAY_RT_LEVEL_DEBUG before the first)
    plane_sweep = cfg.plane_parallel && cfg.plane_transport == 1;
    if (plane_sweep) {
      pfaces = plane_face_list(cfg.plane_faces);
      PF.clear();
      PFn.clear();
      for (std::size_t fi = 0; fi < pfaces.size(); ++fi) {
        PF.emplace_back(ba, dm, 5, cells);
        PFn.emplace_back(ba, dm, 5, cells);
        PF.back().setVal(0.0f);
        PFn.back().setVal(0.0f);
      }
    }
    pc = std::make_unique<RayPC>(geom, dm, ba);
    scratch.resize(C.local_size());
    hist.resize(2 * rrk::kNpdfMax + 1);
    cstat.resize(4);
    err.resize(1, 0);
    // the optical depths' frequencies: freq_init, or the plane-parallel
    // mode's bins (plane_parallel.hpp)
    rrk::photoion_sigma(group_frequencies(cfg).data(), sig_init);
    if (rrk::pdf_nbins() + 2 > rrk::kNpdfMax) throw std::runtime_error("rrk::kNpdfMax too small");
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi)
      pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
    if (lev > 0) {
      in_patch = std::make_unique<ax::iMultiFab>(ba, dm, 1, ng);
      in_patch->setVal(0);
      in_patch->setVal(1, 0, 1, 0);  // the valid cells
      in_patch->FillBoundary(period);  // the ghosts covered by other boxes of the level
    }
  }

  // ---- the hierarchy (F3b): rays between levels ------------------------------

  // A ray in the units of another level: positions and the source distance
  // scale with the cell size, dr = rmax(nside) - r (ray_kernels.hpp)
  // follows, and the photons, which the kernels keep per <nH> and RT cell
  // volume (ray_source: ngam / vol_rt / nH_avg), scale with the cell volume
  // (f^3: 8 going down, 1/8 going up). keep_dr: dr as it is, for the
  // checkpoint's round trip of a refined level's rays (Hierarchy::
  // gather_rays_chunks, restore_levels): the kernel advances dr by the path
  // length, so it drifts from rmax - r by round-off, and recomputing it on
  // the way up and down changed the rays of a restart
  static RayP rescaled(RayP r, double f, bool keep_dr = false) {
    for (int d = 0; d < 3; ++d) r.x[d] = static_cast<float>(r.x[d] * f);
    r.r = static_cast<float>(r.r * f);
    if (!keep_dr) r.dr = static_cast<float>(rrk::rmax_from_nside(r.nside()) - static_cast<double>(r.r));
    const double f3 = f * f * f;
    for (int m = 0; m < rrk::NF; ++m) r.ngam[m] = static_cast<float>(r.ngam[m] * f3);
    return r;
  }
  // The cells of this level under the finer level's grids (fine_ba in the
  // finer level's index space), or none
  void set_covered(const ax::BoxArray* fine_ba) {
    census_covered = fine_ba ? fine_ba->numPts() / 8 : 0;
    if (!fine_ba) {
      covered.reset();
      return;
    }
    covered = std::make_unique<ax::iMultiFab>(ax::makeFineMask(ba, dm, *fine_ba, ax::IntVect(2), 0, 1));
  }
  // Rays whose home cell is covered by the finer level, taken out of the
  // tiles (invalidated; the next Redistribute drops them) and returned in
  // the finer level's units (keep_dr: see rescaled)
  void collect_down(std::vector<RayP>& out, bool keep_dr = false) {
    if (!covered) return;
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto cov = covered->const_array(mfi);
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const int np = static_cast<int>(pt.numParticles());
      const PTD p = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) {
        const int i = static_cast<int>(p.m_rdata[0][n]), j = static_cast<int>(p.m_rdata[1][n]),
                  k = static_cast<int>(p.m_rdata[2][n]);
        if (!cov(i, j, k)) continue;
        out.push_back(rescaled(Enc::load(p, n, ectx), 2.0, keep_dr));
        ax::ParticleIDWrapper(p.m_idcpu[n]).make_invalid();
      }
    }
  }
  // Rays (in this level's units) appended to this rank's first tile and
  // moved to their owners (global; also drops the invalidated rays). A rank
  // without a box of this level (a refined level with fewer boxes than
  // ranks: rays parked or leaving from a finer level) hands its rays to the
  // owner of box 0 first. Collective.
  void add_rays(const std::vector<RayP>& in_) {
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    const std::vector<RayP>* inp = &in_;
    std::vector<RayP> gathered;
    {
      const bool have_box = ax::MFIter(C).isValid();
      int need = (!in_.empty() && !have_box) ? 1 : 0;
      ax::ParallelDescriptor::ReduceIntMax(need);
      if (need) {
        const int nproc = ax::ParallelDescriptor::NProcs();
        const int owner = dm[0];
        const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
        const int nsend = have_box ? 0 : static_cast<int>(in_.size() * sizeof(RayP));
        std::vector<int> counts(static_cast<std::size_t>(nproc), 0), displ(static_cast<std::size_t>(nproc), 0);
        MPI_Gather(&nsend, 1, MPI_INT, counts.data(), 1, MPI_INT, owner, comm);
        std::size_t total = 0;
        if (ax::ParallelDescriptor::MyProc() == owner)
          for (int r = 0; r < nproc; ++r) {
            displ[static_cast<std::size_t>(r)] = static_cast<int>(total);
            total += static_cast<std::size_t>(counts[static_cast<std::size_t>(r)]);
          }
        if (total > static_cast<std::size_t>(INT32_MAX))
          throw std::runtime_error("rt_backend = amrex: add_rays: more than 2 GB of rays to hand over");
        if (ax::ParallelDescriptor::MyProc() == owner) {
          gathered = in_;
          gathered.resize(in_.size() + total / sizeof(RayP));
        }
        char* recv = ax::ParallelDescriptor::MyProc() == owner
                         ? reinterpret_cast<char*>(gathered.data() + in_.size())
                         : nullptr;
        MPI_Gatherv(have_box ? nullptr : in_.data(), nsend, MPI_BYTE, recv, counts.data(), displ.data(), MPI_BYTE,
                    owner, comm);
        static const std::vector<RayP> none;
        inp = ax::ParallelDescriptor::MyProc() == owner ? &gathered : (have_box ? &in_ : &none);
      }
    }
    const std::vector<RayP>& in = *inp;
    if (!in.empty()) {
      ax::MFIter mfi(C);
      if (!mfi.isValid()) throw std::runtime_error("rt_backend = amrex: a rank with rays to add but no box");
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const int old = pt.numParticles();
      pt.resize(old + in.size());
      const PTD p = pt.getParticleTileData();
      const int myproc = ax::ParallelDescriptor::MyProc();
      const int NN = N;
      for (std::size_t n = 0; n < in.size(); ++n) {
        const int h[3] = {rrk::cell_of(in[n].x[0], NN), rrk::cell_of(in[n].x[1], NN), rrk::cell_of(in[n].x[2], NN)};
        store_ray(p, old + static_cast<int>(n), in[n], NN, myproc, h, ectx);
      }
    }
    pc->Redistribute();
  }
  // Every ray of this level, in the parent's units (a level about to be
  // removed); the tiles are emptied
  void take_all(std::vector<RayP>& out) {
    std::vector<RayP> own;
    take_own(own);
    out.reserve(out.size() + own.size());
    for (const RayP& r : own) out.push_back(rescaled(r, 0.5));
  }
  // Every ray of this level as it is, in this level's units (a level about
  // to be rebuilt at a regrid); the tiles are emptied
  void take_own(std::vector<RayP>& out) {
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const int np = static_cast<int>(pt.numParticles());
      const PTD p = pt.getParticleTileData();
      for (int n = 0; n < np; ++n) out.push_back(Enc::load(p, n, ectx));
      pt.resize(0);
    }
  }
  // A rebuilt level (a regrid changed its grids or their mapping) takes over
  // from the old one what a level carries from one substep to the next: its
  // fgam (TF components 5-9, which the next substep's exchange_deposits
  // weighs the deposits beyond the finer level with) where the old grids
  // had cells (0 elsewhere, a newly refined cell, as before), the split
  // thresholds of its last substep (amrex_split_on_entry) and the counters.
  // The cells' radiation fields need nothing: calc_rt_1 resets them. So a
  // rebuild that only rechops the same region (AmrMesh chops the refined
  // grids by the rank count; a restart on another rank count) changes
  // nothing. Collective.
  void inherit(const Level& old) {
    TF.ParallelCopy(old.TF, 0, 0, TF.nComp(), 0, 0);  // the valid cells (TF was set to 0)
    TF.FillBoundary(5, 5, period);
    last_P = old.last_P;
    have_last_P = old.have_last_P;
    nsplit_entry = old.nsplit_entry;
    nsplit_entry_total = old.nsplit_entry_total;
    census_nside = old.census_nside;
    census_sum = old.census_sum;
    census_posts = old.census_posts;
    T = old.T;
    ray_substeps = old.ray_substeps;
  }

  // RADRAY_RT_DEBUG: the first cell of the level with a non-finite gas,
  // species, deposit or optical-depth value after a phase
  void check_cells(const char* where) {
    if (!std::getenv("RADRAY_RT_DEBUG")) return;
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto c = C.const_array(mfi);
      const Box_t bx = mfi.validbox();
      const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const RTCell& d = c(i, j, k);
            bool bad = false;
            for (int m = 0; m < 5; ++m) bad = bad || !std::isfinite(d.u[m]) || !std::isfinite(d.ngam[m]) || !std::isfinite(d.tau[m]);
            for (int m = 0; m < 4; ++m) bad = bad || !std::isfinite(d.w[m]);
            if (!bad) continue;
            std::fprintf(stderr,
                         "RT debug: level %d %s: cell (%d,%d,%d) rho %g u1 %g E %g e %g w (%g,%g,%g,%g) ngam (%g,%g,%g,%g,%g) "
                         "tau (%g,%g,%g,%g,%g) Luv %g sfr %g rhog %g fHI %g fHeI %g fHeII %g temp %g\n",
                         lev, where, i, j, k, d.u[0], d.u[1], d.u[4], d.e, d.w[0], d.w[1], d.w[2], d.w[3], d.ngam[0],
                         d.ngam[1], d.ngam[2], d.ngam[3], d.ngam[4], d.tau[0], d.tau[1], d.tau[2], d.tau[3], d.tau[4],
                         d.Luv, d.sfr, d.rhog, d.fHI, d.fHeI, d.fHeII, d.temp);
            return;
          }
    }
  }

  // The gas state's FabArray of this level (level 0: G; refined: fine[lev-1].G)
  gs::FFab& state_G() const {
    return lev == 0 ? state->G : state->fine[static_cast<std::size_t>(lev) - 1].G;
  }
  // The units of this level: the lengths and volumes of its cells (the
  // base units for level 0: bitwise the single-level code)
  const Units& units_of(const Simulation& s) {
    if (lev == 0) return s.units;
    if (!ul_set || ul.x_unit != s.units.x_unit || ul.sfr_min != s.units.sfr_min) {
      ul = s.units;
      const double f = std::ldexp(1.0, -lev);
      ul.len_gas = s.units.len_gas * f;
      ul.vol_gas = s.units.vol_gas * (f * f * f);
      ul.len_rt = s.units.len_rt * f;
      ul.vol_rt = s.units.vol_rt * (f * f * f);
      ul_set = true;
    }
    return ul;
  }
  // The RT parameters of this level: its grid, its cells per substep
  rrk::RTP params_of(const Simulation& s) {
    rrk::RTP P = rt_params(s);
    if (lev == 0) return P;
    P.N = N;
    P.nrtr = static_cast<double>(N);  // the kernels wrap positions with it
    P.hrtr = static_cast<double>(N) / 2;
    P.cells = cells;
    P.nseg = rrk::nseg_for(s.cfg.legacy_rt, cells);
    P.vol_rt = units_of(s).vol_rt;
    if (nsub > 1) P.dtsec_rt = P.dtsec_rt / nsub;  // a sub-cycled level's own substep (exact: a power of 2)
    return P;
  }

  void check_err(const char* where) {
    int e = 0;
    ax::Gpu::copy(ax::Gpu::deviceToHost, err.begin(), err.end(), &e);
    ax::ParallelDescriptor::ReduceIntMax(e);
    if (e)
      throw std::runtime_error(std::string("rt_backend = amrex: a ray reached outside the ghost region "
                                           "or a count mismatch in ") +
                               where + " on level " + std::to_string(lev) + " (raise amrex_ghosts?)");
  }

  // Full store of a ray: payload, valid id, and the AMReX position = centre
  // of the new home cell cell_of(x), taken as the periodic image nearest to
  // the emitting cell h (it may lie just outside the domain): Redistribute
  // applies the periodic shift itself; a pre-wrapped position would look
  // like a jump of ~N cells and break the local Redistribute.
  AMREX_GPU_HOST_DEVICE static void store_ray(PTD const& p, int n, const RayP& r, int N, int cpu,
                                              const int h[3], const typename Enc::Ctx& ctx) {
    Enc::store(p, n, r, ctx);
    for (int d = 0; d < 3; ++d)
      p.m_rdata[d][n] = static_cast<float>(near_image(rrk::cell_of(r.x[d], N), h[d], N)) + 0.5f;
    p.m_idcpu[n] = ax::SetParticleIDandCPU(1, cpu);
  }

  // ---- host state <-> level ------------------------------------------------

  using Box_t = ax::Box;

  void prep(Simulation& s) override {
    const double t0 = now();
    if (has_e != s.gas.has_e()) throw std::runtime_error("rt_backend = amrex: the dual-energy field appeared after the level was built");
    if (s.cfg.rt_absorb_diag && !in_hierarchy) absdiag::prep(s);  // (the hierarchy: after place_sources)
    const RTGrid& G = s.rt;
    const GasGrid& g = s.gas;
    const Units u = units_of(s);
    const bool he = has_e;
    const int NN = N;
    if (state) {
      // the gas from the level's state, the radiation fields of the
      // previous step from the cells themselves, the sources (base level;
      // the refined levels' come from the hierarchy) from calc_halo's sparse
      // list (G.src_*, on every rank; ascending cell index)
      const std::int64_t N2 = static_cast<std::int64_t>(NN) * NN;
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        auto c = C.array(mfi);
        auto ga = state_G().const_array(mfi);
        const Box_t bx = mfi.validbox();
        ax::ParallelForOMP(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          RTCell d = c(i, j, k);
          for (int m = 0; m < 5; ++m) d.u[m] = ga(i, j, k, gs::kU + m);
          for (int m = 0; m < 4; ++m) d.w[m] = ga(i, j, k, gs::kW + m);
          d.e = he ? ga(i, j, k, gs::kE) : 0.0f;
          d.Luv = 0.0f;
          d.sfr = 0.0f;
          rrk::prep_cell(d, u, he);
          c(i, j, k) = d;
        });
        if (lev != 0) continue;
        const auto b0 = std::lower_bound(G.src_cell.begin(), G.src_cell.end(), bx.smallEnd(2) * N2);
        const auto b1 = std::lower_bound(b0, G.src_cell.end(), (bx.bigEnd(2) + 1) * N2);
        for (auto it = b0; it != b1; ++it) {
          const std::int64_t gc = *it;
          const int i = static_cast<int>(gc % NN), j = static_cast<int>((gc / NN) % NN),
                    k = static_cast<int>(gc / N2);
          if (!bx.contains(ax::IntVect(i, j, k))) continue;
          const std::size_t n = static_cast<std::size_t>(it - G.src_cell.begin());
          c(i, j, k).Luv = G.src_Luv[n];
          c(i, j, k).sfr = G.src_sfr[n];
        }
      }
      if (covered) {  // the finer level has the sources of the cells it covers
        for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
          auto c = C.array(mfi);
          auto cov = covered->const_array(mfi);
          ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            if (cov(i, j, k)) c(i, j, k).Luv = c(i, j, k).sfr = 0.0f;
          });
        }
      }
      T.prep += now() - t0;
      s.timers.prep += now() - t0;
      return;
    }
    // (host pointers: the gas grid is a host array)
    const float *gu = g.u.data(), *gw = g.w.data(), *ge = he ? g.e.data() : nullptr;
    const float *gLuv = G.Luv.data(), *gsfr = G.sfr.data(), *gdx = G.dx.data(), *ggam = G.gamma.data(),
                *glam = G.lambda.data(), *gnu = G.nu.data(), *gng = G.ngam.data(), *gfg = G.fgam.data(),
                *gtau = G.tau.data();
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto c = C.array(mfi);
      const Box_t bx = mfi.validbox();
      ax::ParallelForOMP(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        const std::int64_t gc = i + static_cast<std::int64_t>(NN) * (j + static_cast<std::int64_t>(NN) * k);
        RTCell d{};
        for (int m = 0; m < 5; ++m) d.u[m] = gu[gc * 5 + m];
        for (int m = 0; m < 4; ++m) d.w[m] = gw[gc * 4 + m];
        d.e = he ? ge[gc] : 0.0f;
        d.Luv = gLuv[gc];
        d.sfr = gsfr[gc];
        // the radiation fields of the previous hydro step (calc_rt_1 resets
        // them; kept so sync_fields before the first substep is consistent)
        for (int m = 0; m < 3; ++m) {
          d.dx[m] = gdx[gc * 3 + m];
          d.gamma[m] = ggam[gc * 3 + m];
          d.lambda[m] = glam[gc * 3 + m];
        }
        for (int m = 0; m < 5; ++m) {
          d.nu[m] = gnu[gc * 5 + m];
          d.ngam[m] = gng[gc * 5 + m];
          d.fgam[m] = gfg[gc * 5 + m];
          d.tau[m] = gtau[gc * 5 + m];
        }
        rrk::prep_cell(d, u, he);
        c(i, j, k) = d;
      });
    }
    // the host's RT grid gas state of prep_rt (rt_driver's outputs and the
    // halo/source code read it between the substeps only through sync)
    T.prep += now() - t0;
    s.timers.prep += now() - t0;
  }

  // The level's cells into s.rt and s.gas on every rank: gathered on rank 0
  // and broadcast slab by slab (kSyncPlanes k-planes at a time: a one-box
  // FabArray of the slab on rank 0 by ParallelCopy, flattened, Bcast), so no
  // rank holds a second copy of the whole grid (46 x N^3 floats, 25 GB at
  // 512^3, which with the redundant serial state of every rank overflowed
  // a 1.5 TB node at 24 ranks).
  static constexpr int kSyncPlanes = 8;
  void sync_fields(Simulation& s) override {
    if (state) {  // amrex_state = 1: not used (no host copy; the outputs stream the level)
      gather_fields(s, false);
      return;
    }
    const double t0 = now();
    FFab Cf(ba, dm, NC, 0);
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto c = C.const_array(mfi);
      auto f = Cf.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), NC, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        f(i, j, k, m) = cf(c, i, j, k, m);
      });
    }
    RTGrid& G = s.rt;
    GasGrid& g = s.gas;
    const ax::DistributionMapping dm0(ax::Vector<int>{0});
    const std::size_t nplane = static_cast<std::size_t>(N) * N;
    std::vector<float> flat(nplane * kSyncPlanes * NC);
    for (int k0 = 0; k0 < N; k0 += kSyncPlanes) {
      const int nk = std::min(kSyncPlanes, N - k0);
      const ax::Box slab(ax::IntVect(0, 0, k0), ax::IntVect(N - 1, N - 1, k0 + nk - 1));
      FFab C0(ax::BoxArray(slab), dm0, NC, 0);
      C0.ParallelCopy(Cf, 0, 0, NC);
      if (ax::ParallelDescriptor::IOProcessor()) {
        const auto a = C0.const_array(0);
        for (int k = 0; k < nk; ++k)
          for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
              float* b = &flat[(i + static_cast<std::size_t>(N) * (j + static_cast<std::size_t>(N) * k)) * NC];
              for (int m = 0; m < NC; ++m) b[m] = a(i, j, k0 + k, m);
            }
      }
      if (ax::ParallelDescriptor::NProcs() > 1)
        ax::ParallelDescriptor::Bcast(flat.data(), nplane * nk * NC, ax::ParallelDescriptor::IOProcessorNumber());
      const std::int64_t c0 = static_cast<std::int64_t>(k0) * nplane;
      const std::int64_t c1 = c0 + static_cast<std::int64_t>(nk) * nplane;
#pragma omp parallel for schedule(static)
      for (std::int64_t c = c0; c < c1; ++c) {
        RTCell d;
        std::memcpy(&d, &flat[static_cast<std::size_t>(c - c0) * NC], sizeof d);
        G.rhog[c] = d.rhog;
        G.fHI[c] = d.fHI;
        G.fHeI[c] = d.fHeI;
        G.fHeII[c] = d.fHeII;
        G.temp[c] = d.temp;
        for (int m = 0; m < 3; ++m) {
          G.dx[c * 3 + m] = d.dx[m];
          G.gamma[c * 3 + m] = d.gamma[m];
          G.lambda[c * 3 + m] = d.lambda[m];
        }
        for (int m = 0; m < 5; ++m) {
          G.nu[c * 5 + m] = d.nu[m];
          G.ngam[c * 5 + m] = d.ngam[m];
          G.fgam[c * 5 + m] = d.fgam[m];
          G.tau[c * 5 + m] = d.tau[m];
        }
        for (int m = 0; m < 5; ++m) g.u[c * 5 + m] = d.u[m];
        for (int m = 0; m < 4; ++m) g.w[c * 4 + m] = d.w[m];
        if (has_e) g.e[c] = d.e;
      }
    }
    T.sync += now() - t0;
  }

  // ---- one RT substep: rt_step_1, rt_step_2, rt_step_3 ---------------------

  // One RT substep in four phases (the hierarchy interleaves the levels'
  // phases and exchanges the optical depths and deposits in between):
  //   tau      1a: calc_rt_1, tau -> TF ghosts
  //   cast     gather, histograms, emit/split/merge, cast_1 (deposits), SumBoundary
  //   phys     2: radiative_physics, statistics, fgam -> TF ghosts
  //   advance  3: cast_3, the write-back, the migration, the statistics
  void substep(Simulation& s) override {
    substep_tau(s);
    substep_cast(s);
    substep_phys(s);
    substep_advance(s);
  }
  double tp1 = 0, tp4 = 0, tp5 = 0;  // the phase boundaries' clock
  Long cmax_sub[3] = {0, 0, 0};
  i128 stats_sub[kSNstat] = {};
  Long nsfill_sub = 0, ngfill_sub = 0;

  void substep_tau(Simulation& s) {
    s.timers.substeps += 1;
    substep_count += 1;
    const int myproc = ax::ParallelDescriptor::MyProc();
    Long* const hist_p = hist.data();
    Long* const cstat_p = cstat.data();
    int* const err_p = err.data();
    const int NN = N;
    const int ngh = ng;
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);

    // rt_stat(1), ray_stat(1) of this substep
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
    const double sfr_min = units_of(s).sfr_min;

    double t0 = now();
    // ---- 1a. calc_rt_1: reset and tau (legacy_rt = 0: B3, B4); tau -> TF ghosts ----
    {
      const Units u = units_of(s);
      double sig[3][5];
      std::memcpy(sig, sig_init, sizeof sig);
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        auto c = C.array(mfi);
        auto tf = TF.array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          RTCell& d = c(i, j, k);
          rrk::calc_rt_1_cell(rrk::cell_ref(d), u, sig, false);
          for (int q = 0; q < 5; ++q) tf(i, j, k, q) = d.tau[q];
        });
      }
      const double tf0 = now();
      TF.FillBoundary(0, 5, period);
      T.fillbnd += now() - tf0;
    }
    double t1 = now();
    tp1 = t1;
    T.cell += t1 - t0;
    s.timers.calc_rt1 += t1 - t0;
  }

  void substep_cast(Simulation& s) {
    const int myproc = ax::ParallelDescriptor::MyProc();
    Long* const hist_p = hist.data();
    Long* const cstat_p = cstat.data();
    int* const err_p = err.data();
    const int NN = N;
    const int ngh = ng;
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    const double sfr_min = units_of(s).sfr_min;
    (void)myproc; (void)hist_p; (void)cstat_p; (void)err_p; (void)NN; (void)ngh; (void)sfr_min;
    // ---- gather rays per box into cell-sorted scratch (DenseBins): one
    // decode per ray per substep; the histograms below read the scratch ----
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const int np = static_cast<int>(pt.numParticles());
      const PTD p = pt.getParticleTileData();
      const Box_t bx = mfi.validbox();
      const auto lo = ax::lbound(bx), len = ax::length(bx);
      S.hcell.resize(np);
      int* hc = S.hcell.data();
      const double tg0 = now();
      ax::ParallelForOMP(np, [=] AMREX_GPU_DEVICE(int n) {
        const int i = static_cast<int>(p.m_rdata[0][n]) - lo.x;
        const int j = static_cast<int>(p.m_rdata[1][n]) - lo.y;
        const int k = static_cast<int>(p.m_rdata[2][n]) - lo.z;
        if (i < 0 || i >= len.x || j < 0 || j >= len.y || k < 0 || k >= len.z) {
          ax::HostDevice::Atomic::Add(err_p, 1);
          hc[n] = 0;
        } else {
          hc[n] = i + len.x * (j + len.y * k);
        }
      });
#if defined(AMREX_USE_GPU) || !defined(AMREX_USE_OMP)
      S.bins.build(np, S.hcell.data(), static_cast<int>(bx.numPts()), [=] AMREX_GPU_DEVICE(int h) { return h; });
#else
      S.bins.build(ax::BinPolicy::OpenMP, np, S.hcell.data(), static_cast<int>(bx.numPts()),
                   [=](int h) { return h; });
#endif
      const double tg1 = now();
      T.bins += tg1 - tg0;
      S.rays.resize(np);
      RayP* rays = S.rays.data();
      const int* perm = S.bins.permutationPtr();
      ax::ParallelForOMP(np, [=] AMREX_GPU_DEVICE(int n) { rays[n] = Enc::load(p, perm[n], ectx); });
      // the tile is rewritten from the survivors at the end of the substep:
      // release it, so at most two copies of the rays exist at any time
      // (tile + scratch here, scratch + output in step 1, output + tile at
      // the write-back); the arena reuses the freed blocks
      pt.resize(0);
      pt.shrink_to_fit();
      T.gather += now() - tg1;
    }
    check_err("gather");
    double t1b = now();
    T.sort += t1b - tp1;
    // ---- 1b. calc_ray_1: histograms of the live rays -> thresholds, pool guard ----
    i128 ngam_sum = 0;
    {
      const int Np = rrk::pdf_nbins();
      const int nside_cap = 1 << s.cfg.ray_lside_max;  // 8192 in the original
      zero(hist);
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        BoxScratch& S = scratch[mfi.LocalIndex()];
        const int np = static_cast<int>(S.rays.size());
        const RayP* rays = S.rays.data();
        if (kThreadBuffers) {
          // CPU: per-thread histograms (a shared histogram with atomics
          // serialises the threads), folded serially; the exact photon sum
          // per thread in 128 bits
          const int nt = nthreads_max();
          std::vector<Long> h(static_cast<std::size_t>(nt) * (2 * rrk::kNpdfMax + 1), 0);
          std::vector<i128> gs(nt, 0);
#pragma omp parallel
          {
            Long* ht = h.data() + static_cast<std::size_t>(thread_id()) * (2 * rrk::kNpdfMax + 1);
            i128 g = 0;
#pragma omp for schedule(static)
            for (int n = 0; n < np; ++n) {
              const RayP& r = rays[n];
              const double ntot = rrk::sum_ngam(r);
              const int b = rrk::pdf_bin(ntot, Np);
              ht[b] += 1;
              if (r.dr < 0 && r.nside() < nside_cap) ht[rrk::kNpdfMax + b] += 1;
              if (ntot > 0) ht[2 * rrk::kNpdfMax] += 1;
              g += to_fx128(ntot, kBitsNgam);
            }
            gs[thread_id()] = g;
          }
          for (int t = 0; t < nt; ++t) {
            for (int b = 0; b < 2 * rrk::kNpdfMax + 1; ++b) hist_p[b] += h[static_cast<std::size_t>(t) * (2 * rrk::kNpdfMax + 1) + b];
            ngam_sum += gs[t];
          }
        } else {
          ax::ParallelForOMP(np, [=] AMREX_GPU_DEVICE(int n) {
            const RayP& r = rays[n];
            const double ntot = rrk::sum_ngam(r);
            const int b = rrk::pdf_bin(ntot, Np);
            ax::HostDevice::Atomic::Add(hist_p + b, Long(1));
            if (r.dr < 0 && r.nside() < nside_cap) ax::HostDevice::Atomic::Add(hist_p + rrk::kNpdfMax + b, Long(1));
            if (ntot > 0) ax::HostDevice::Atomic::Add(hist_p + 2 * rrk::kNpdfMax, Long(1));
          });
          // exact sum of the photons (ngam_avg of ray.log), serial per box
          for (int n = 0; n < np; ++n) ngam_sum += to_fx128(rrk::sum_ngam(rays[n]), kBitsNgam);
        }
      }
      std::vector<Long> h(2 * rrk::kNpdfMax + 1);
      ax::Gpu::copy(ax::Gpu::deviceToHost, hist.begin(), hist.end(), h.begin());
      ax::ParallelDescriptor::ReduceLongSum(h.data(), 2 * rrk::kNpdfMax + 1);
      allreduce_i128(&ngam_sum, 1);
      std::vector<std::int64_t> ngam_pdf(h.begin(), h.begin() + rrk::kNpdfMax);
      std::vector<std::int64_t> spl_pdf(h.begin() + rrk::kNpdfMax, h.begin() + 2 * rrk::kNpdfMax);
      std::int64_t L = 0;
      for (int n = 1; n <= Np; ++n) L += ngam_pdf[n];
      const double ngam_avg = h[2 * rrk::kNpdfMax] > 0 ? from_fx128(ngam_sum, kBitsNgam) : 0.0;
      // the level's ray pool: Nray_max = nray_max_factor x its cells (the
      // base level's is the global one); with the base pool a refined level
      // got the base grid's ray budget, its split/merge thresholds and pool
      // guard throttling it to the base resolution's angular sampling
      const std::int64_t nray_max =
          lev == 0 ? s.rays.Nray_max
                   : static_cast<std::int64_t>(static_cast<double>(s.rays.Nray_max) * static_cast<double>(ba.numPts()) /
                                               std::pow(static_cast<double>(s.cfg.Nrt), 3));
      calc_ngam_ray(ngam_pdf.data(), Np, ngam_avg, L > 0 ? L : 1, nray_max, false, s.rays.ngam_ray, s.raylog);
      // F3 pool guard: source cells (stellar) of the level
      std::int64_t nsrc = 0;
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        auto c = C.const_array(mfi);
        const Box_t bx = mfi.validbox();
        const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
        for (int k = lo.z; k <= hi.z; ++k)
          for (int j = lo.y; j <= hi.y; ++j)
            for (int i = lo.x; i <= hi.x; ++i)
              if (static_cast<double>(cf(c, i, j, k, kSfr)) > sfr_min) ++nsrc;
      }
      ax::ParallelDescriptor::ReduceLongSum(nsrc);
      pool_guard(spl_pdf.data(), Np, L, nsrc, 0, nray_max, s.rays.ngam_ray, s.rays.npool_limited,
                 s.rays.npool_forced, s.raylog, rrk::nray_from_nside(rrk::emit_nside(cells)));
    }
    const rrk::RTP P = params_of(s);
    last_P = P;  // amrex_split_on_entry: the level's thresholds for arriving rays
    have_last_P = true;
    double t2 = now();
    T.hist += t2 - t1b;
    s.timers.calc_ray1 += t2 - t1b;

    double t2b = t2;

    // ---- 1d. per-cell emit/classify/split/merge: count, scan, write ----
    zero(cstat);
    const double tz = now();
    A.setVal(0);
    T.zero += now() - tz;
    Long* cmax = cmax_sub;
    cmax[0] = cmax[1] = cmax[2] = 0;
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      const Box_t bx = mfi.validbox();
      const auto lo = ax::lbound(bx), len = ax::length(bx);
      const int ncb = static_cast<int>(bx.numPts());
      const int np = static_cast<int>(S.rays.size());
      auto c = C.const_array(mfi);
      auto acc = A.array(mfi);
      const int* off = S.bins.offsetsPtr();
      const RayP* rays = S.rays.data();
      S.cnt.resize(ncb + 1);
      S.ostart.resize(ncb + 1);
      S.cmax.resize(3 * ncb);
      Long* cnt = S.cnt.data();
      Long* cm = S.cmax.data();
      par_for_dyn(ncb + 1, [=] AMREX_GPU_DEVICE(int q) {
        if (q == ncb) {
          cnt[q] = 0;
          return;
        }
        const int i = lo.x + q % len.x, j = lo.y + (q / len.x) % len.y, k = lo.z + q / (len.x * len.y);
        float tau[5];
        for (int m = 0; m < 5; ++m) tau[m] = cf(c, i, j, k, kTau + m);
        const bool src = static_cast<double>(cf(c, i, j, k, kSfr)) > sfr_min;
        const bool thick = src && rrk::source_is_thick(tau);
        rrk::SourceSpec spec;
        if (src && !thick) spec = rrk::source_spec(i, j, k, cf(c, i, j, k, kLuv), P);
        if (src && !thick && P.ray_rotate) {
          // B16 fix ray_rotate: the serial code's frame rotation (1-based cell)
          double rot[3][3];
          rrk::frame_rotation(P, i + 1, j + 1, k + 1, 0, rot);
          rrk::set_rotation(spec, rot);
        }
        // plane_parallel = 1: the face rays of this cell (rrk::plane_rays)
        rrk::RayP padd[6];
        const int nadd = rrk::plane_rays(i, j, k, P, padd);
        rrk::CellStats cs;
        cnt[q] = rrk::step1_count(rays + off[q], off[q + 1] - off[q], (src && !thick) ? &spec : nullptr, P, cs,
                                  padd, nadd);
        cm[3 * q] = cs.ncst;
        cm[3 * q + 1] = cs.nspl;
        cm[3 * q + 2] = cs.nmrg;
        if (cs.ncst) ax::HostDevice::Atomic::Add(cstat_p + 0, Long(cs.ncst));
        if (cs.nspl) ax::HostDevice::Atomic::Add(cstat_p + 1, Long(cs.nspl));
        if (cs.nmrg) ax::HostDevice::Atomic::Add(cstat_p + 2, Long(cs.nmrg));
        if (cs.ndel) ax::HostDevice::Atomic::Add(cstat_p + 3, Long(cs.ndel));
      });
      for (int q = 0; q < ncb; ++q)
        for (int m = 0; m < 3; ++m) cmax[m] = std::max(cmax[m], cm[3 * q + m]);
      S.nout = ax::Scan::ExclusiveSum(ncb + 1, S.cnt.data(), S.ostart.data(), ax::Scan::retSum);
      S.out.resize(S.nout);
      S.ocell.resize(S.nout);
      S.idx.resize(np);
      S.key.resize(np);
      const Long* ost = S.ostart.data();
      Long thick_acc = 0;
      Long* const thick_p = budget_on ? &thick_acc : nullptr;
      RayP* out = S.out.data();
      int* ocell = S.ocell.data();
      int* idx = S.idx.data();
      rrk::MergeKey* key = S.key.data();
      par_for_dyn(ncb, [=] AMREX_GPU_DEVICE(int q) {
        const int i = lo.x + q % len.x, j = lo.y + (q / len.x) % len.y, k = lo.z + q / (len.x * len.y);
        float tau[5];
        for (int m = 0; m < 5; ++m) tau[m] = cf(c, i, j, k, kTau + m);
        const float Luv = cf(c, i, j, k, kLuv);
        const bool src = static_cast<double>(cf(c, i, j, k, kSfr)) > sfr_min;
        const bool thick = src && rrk::source_is_thick(tau);
        if (thick) {
          // optically thick source cell: the photons go straight into the cell
          double v[rrk::kNdep];
          rrk::source_thick_deposit(Luv, P, v);
          if (thick_p)
            for (int m = 0; m < 5; ++m) ax::HostDevice::Atomic::Add(thick_p, Long(rrk::to_fx(v[m], rrk::dep_scale(m))));
          for (int m = 0; m < rrk::kNdep; ++m)
            ax::HostDevice::Atomic::Add(&acc(i, j, k, m), Long(rrk::to_fx(v[m], rrk::dep_scale(m))));
        }
        const Long n0 = ost[q], nc = ost[q + 1] - ost[q];
        if (nc == 0) return;
        rrk::SourceSpec spec;
        if (src && !thick) spec = rrk::source_spec(i, j, k, Luv, P);
        if (src && !thick && P.ray_rotate) {
          // B16 fix ray_rotate: the serial code's frame rotation (1-based cell)
          double rot[3][3];
          rrk::frame_rotation(P, i + 1, j + 1, k + 1, 0, rot);
          rrk::set_rotation(spec, rot);
        }
        rrk::RayP padd[6];
        const int nadd = rrk::plane_rays(i, j, k, P, padd);  // plane_parallel = 1
        const int w = rrk::step1_write(rays + off[q], off[q + 1] - off[q], (src && !thick) ? &spec : nullptr, i,
                                       j, k, P, idx + off[q], key + off[q], out + n0, padd, nadd);
        if (w != nc) ax::HostDevice::Atomic::Add(err_p, 1);
        for (Long r = n0; r < n0 + nc; ++r) ocell[r] = q;
      });
      if (budget_on) bud[5] += bud_fx(rrk::from_fx(thick_acc, rrk::kScaleNgam));
    }
    check_err("step1");
    // plane_parallel = 1: the photons emitted this substep (every rank the same)
    if (s.plane.on && !in_hierarchy) s.plane.emitted += plane_emitted_per_substep(s, P);
    // the cell-sorted input and its sort scratch are no longer needed
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      for (auto* v : {&S.rays}) {
        v->clear();
        v->shrink_to_fit();
      }
      S.idx.clear();
      S.idx.shrink_to_fit();
      S.key.clear();
      S.key.shrink_to_fit();
      S.hcell.clear();
      S.hcell.shrink_to_fit();
    }
    double t3 = now();
    T.step1 += t3 - t2b;

    // ---- 1d'. cast every output ray once (deposits incl. ghosts) ----
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      const Box_t bx = mfi.validbox();
      const Box_t gbx = ax::grow(bx, ngh);
      const auto lo = ax::lbound(bx), len = ax::length(bx), glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
      auto tfa = TF.const_array(mfi);
      auto acc = A.array(mfi);
      const RayP* out = S.out.data();
      const int* ocell = S.ocell.data();
      // CPU: each thread deposits into its own buffer of the grown box
      // (no atomics; adjacent rays target the same cells), the buffers are
      // then summed into A cell by cell (integers: any order)
      const int nt = kThreadBuffers ? nthreads_max() : 1;
      const Long ngc = gbx.numPts();
      const auto glen = ax::length(gbx);
      if (kThreadBuffers) {
        S.depbuf.resize(static_cast<std::size_t>(nt) * ngc * rrk::kNdep);
        std::fill(S.depbuf.begin(), S.depbuf.end(), Long(0));
      }
      Long* const dbuf = S.depbuf.data();
      const bool dbg = std::getenv("RADRAY_RT_DEBUG") != nullptr;
      const int lev_ = lev;
      ax::ParallelForOMP(S.nout, [=] AMREX_GPU_DEVICE(Long r) {
        const int q = ocell[r];
        const int hi = lo.x + q % len.x, hj = lo.y + (q / len.x) % len.y, hk = lo.z + q / (len.x * len.y);
        bool bad = false;
        auto map = [&](int i, int j, int k, int& ii, int& jj, int& kk) {
          ii = near_image(i, hi, NN);
          jj = near_image(j, hj, NN);
          kk = near_image(k, hk, NN);
          if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) {
            if (!bad && dbg) {
              const RayP& ry = out[r];
              std::fprintf(stderr,
                           "RT debug: level %d cast_1: ray at (%g,%g,%g) dx (%g,%g,%g) r %g dr %g nside %d home (%d,%d,%d) "
                           "reached cell (%d,%d,%d) -> (%d,%d,%d) outside the grown box [%d,%d,%d]-[%d,%d,%d] (cells %d)\n",
                           lev_, ry.x[0], ry.x[1], ry.x[2], ry.dx[0], ry.dx[1], ry.dx[2], ry.r, ry.dr, ry.nside(), hi, hj,
                           hk, i, j, k, ii, jj, kk, glo.x, glo.y, glo.z, ghi.x, ghi.y, ghi.z, P.cells);
            }
            bad = true;
            ii = hi;
            jj = hj;
            kk = hk;
          }
        };
        float tb[5];
        auto tau = [&](int i, int j, int k) -> const float* {
          int ii, jj, kk;
          map(i, j, k, ii, jj, kk);
          for (int m = 0; m < 5; ++m) tb[m] = tfa(ii, jj, kk, m);
          return tb;
        };
        Long* mine = kThreadBuffers ? dbuf + static_cast<std::size_t>(thread_id()) * ngc * rrk::kNdep : nullptr;
        auto dep = [&](int i, int j, int k, const double* v) {
          int ii, jj, kk;
          map(i, j, k, ii, jj, kk);
          if (kThreadBuffers) {
            Long* d = mine + (static_cast<Long>(ii - glo.x) + glen.x * (static_cast<Long>(jj - glo.y) + glen.y * static_cast<Long>(kk - glo.z))) * rrk::kNdep;
            for (int m = 0; m < rrk::kNdep; ++m) d[m] += rrk::to_fx(v[m], rrk::dep_scale(m));
          } else {
            for (int m = 0; m < rrk::kNdep; ++m)
              ax::HostDevice::Atomic::Add(&acc(ii, jj, kk, m), Long(rrk::to_fx(v[m], rrk::dep_scale(m))));
          }
        };
        rrk::cast_1(out[r], P, tau, dep);
        if (bad) ax::HostDevice::Atomic::Add(err_p, 1);
      });
      if (kThreadBuffers) {
        const double tr0 = now();
        ax::ParallelForOMP(gbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          const Long cidx = (static_cast<Long>(i - glo.x) + glen.x * (static_cast<Long>(j - glo.y) + glen.y * static_cast<Long>(k - glo.z))) * rrk::kNdep;
          for (int m = 0; m < rrk::kNdep; ++m) {
            Long sum = 0;
            for (int t = 0; t < nt; ++t) sum += dbuf[static_cast<std::size_t>(t) * ngc * rrk::kNdep + cidx + m];
            acc(i, j, k, m) += sum;
          }
        });
        T.depred += now() - tr0;
      }
      ray_substeps += S.nout;
    }
    // ---- plane_transport = sweep: the packets in flight cast as the rays they stand for ----
    if (plane_sweep && P.plane.L > 0) {  // (L = 0 before the turn-on: no face sources)
      const int L = P.plane.L, kc = P.cells;
      // plane_packet_rescale = 1: the packets in flight to the photons of
      // one substep of the current dtsec_rt (the change counts as emitted)
      const double scale = plane_packet_scale(s);
      if (scale != 1) {
        for (std::size_t fi = 0; fi < pfaces.size(); ++fi)
          for (ax::MFIter mfi(PF[fi]); mfi.isValid(); ++mfi) {
            auto pf = PF[fi].array(mfi);
            ax::ParallelForOMP(mfi.fabbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int q) {
              pf(i, j, k, q) = static_cast<float>(static_cast<double>(pf(i, j, k, q)) * scale);
            });
          }
        const double inf = from_fx128(plane_inflight_fx, kBitsNgam);
        if (!in_hierarchy) s.plane.emitted += (scale - 1) * inf;
        plane_inflight_fx = to_fx128(scale * inf, kBitsNgam);
      }
      for (std::size_t fi = 0; fi < pfaces.size(); ++fi) {
        const int f = pfaces[fi], d = f / 2, sgn = rrk::plane_face_sign(f);
        for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
          const Box_t bx = mfi.validbox();
          const Box_t gbx = ax::grow(bx, ngh);
          const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
          auto tfa = TF.const_array(mfi);
          auto acc = A.array(mfi);
          auto pf = PF[fi].const_array(mfi);
          ax::ParallelForOMP(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            const int idx[3] = {i, j, k};
            const int m = rrk::plane_packet_m(idx[d], L, sgn);
            if (m % kc != 0) return;
            float pk[5];
            for (int q = 0; q < 5; ++q) pk[q] = m == 0 ? P.plane.ngam[q] : pf(i, j, k, q);
            bool zero = true;
            for (int q = 0; q < 5; ++q) zero = zero && pk[q] == 0;
            if (m > 0 && zero) return;
            const RayP ry = rrk::plane_packet_ray(idx, f, m, P, pk);
            if (rrk::classify(ry, P) == rrk::kRemove) return;
            bool bad = false;
            auto map = [&](int a, int b, int c, int& ii, int& jj, int& kk) {
              ii = near_image(a, i, NN);
              jj = near_image(b, j, NN);
              kk = near_image(c, k, NN);
              if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) {
                bad = true;
                ii = i;
                jj = j;
                kk = k;
              }
            };
            float tb[5];
            auto tau = [&](int a, int b, int c) -> const float* {
              int ii, jj, kk;
              map(a, b, c, ii, jj, kk);
              for (int q = 0; q < 5; ++q) tb[q] = tfa(ii, jj, kk, q);
              return tb;
            };
            auto dep = [&](int a, int b, int c, const double* v) {
              int ii, jj, kk;
              map(a, b, c, ii, jj, kk);
              for (int q = 0; q < rrk::kNdep; ++q)
                ax::HostDevice::Atomic::Add(&acc(ii, jj, kk, q), Long(rrk::to_fx(v[q], rrk::dep_scale(q))));
            };
            rrk::cast_1(ry, P, tau, dep);
            if (bad) ax::HostDevice::Atomic::Add(err_p, 1);
          });
        }
      }
    }
    const double tsb = now();
    A.SumBoundary(period);  // fold ghost deposits into their owners (int64: exact)
    T.sumbnd += now() - tsb;
    check_err("cast_1");
    double t4 = now();
    T.cast1 += t4 - t3;
    s.timers.trace1 += t4 - t2;
    tp4 = t4;
  }

  void substep_phys(Simulation& s) {
    const int myproc = ax::ParallelDescriptor::MyProc();
    Long* const hist_p = hist.data();
    Long* const cstat_p = cstat.data();
    int* const err_p = err.data();
    const int NN = N;
    const int ngh = ng;
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    const double sfr_min = units_of(s).sfr_min;
    (void)myproc; (void)hist_p; (void)cstat_p; (void)err_p; (void)NN; (void)ngh; (void)sfr_min;
    // ---- 2. radiative_physics; statistics; fgam -> TF ghosts ----
    i128* stats = stats_sub;
    for (int a = 0; a < kSNstat; ++a) stats[a] = 0;
    Long nsfill = 0, ngfill = 0;
    {
      rrk::PhysCtx X;
      X.u = units_of(s);
      X.rates = rates_view(s);
      X.dtsec_rt = nsub > 1 ? s.clk.dtsec_rt / nsub : s.clk.dtsec_rt;  // (rt_level_cells_max: its own substep)
      X.cells = cells;  // the crossing speed of this level's path
      X.photon_conserve = s.cfg.photon_conserve;
      X.cool_suppress = s.cfg.cool_suppress_overdensity;
      X.sn_heating = s.cfg.sn_heating;
      X.photon_consume_dense = s.cfg.photon_consume_dense;
      X.ia = s.cfg.recomb_case_A ? 0 : 3;
      X.want_nrab = false;
      const bool he = has_e;
      // the box averages weight a cell by its volume: 8^-lev of a base cell
      const double Ncell = s.cfg.ncellr * static_cast<double>(1 << (3 * lev));
      const double nrtcr = s.cfg.nrtcr * static_cast<double>(1 << (3 * lev));
      const Units u = units_of(s);
      const double dtsec_rt = X.dtsec_rt;
      const bool plane_on = s.plane.on;
      const bool bud_on = budget_on;
      const bool diag_on = s.cfg.rt_absorb_diag != 0;
      if (diag_on) {
        if (!DG.ok() || !(DG.boxArray() == ba) || !(DG.DistributionMap() == dm)) DG.define(ba, dm, 1, ng);
        DG.setVal(-1.0f);
        dg_ready = true;
        absdiag::ensure();
        absdiag::add_nsub(lev);
      }
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        BoxScratch& S = scratch[mfi.LocalIndex()];
        const Box_t bx = mfi.validbox();
        const int ncb = static_cast<int>(bx.numPts());
        const auto lo = ax::lbound(bx), len = ax::length(bx);
        auto c = C.array(mfi);
        auto tf = TF.array(mfi);
        ax::Array4<float> dg;
        if (diag_on) dg = DG.array(mfi);
        auto acc = A.const_array(mfi);
        ax::Array4<int const> cov;
        if (covered) cov = covered->const_array(mfi);
        const bool has_cov = static_cast<bool>(covered);
        S.phys.resize(ncb);
        CellPhys* ph = S.phys.data();
        par_for_dyn(ncb, [=] AMREX_GPU_DEVICE(int q) {
          const int i = lo.x + q % len.x, j = lo.y + (q / len.x) % len.y, k = lo.z + q / (len.x * len.y);
          RTCell& d = c(i, j, k);
          if (has_cov && cov(i, j, k)) {  // under the finer level: its cells have the physics
            ph[q] = CellPhys{};
            for (int m = 0; m < 5; ++m) tf(i, j, k, 5 + m) = d.fgam[m];
            return;
          }
          for (int m = 0; m < 5; ++m) d.ngam[m] = static_cast<float>(rrk::from_fx(acc(i, j, k, m), rrk::kScaleNgam));
          for (int m = 0; m < 5; ++m) d.nu[m] = static_cast<float>(rrk::from_fx(acc(i, j, k, 5 + m), rrk::kScaleNu));
          for (int m = 0; m < 3; ++m) d.dx[m] = static_cast<float>(rrk::from_fx(acc(i, j, k, 10 + m), rrk::kScaleNgam));
          CellPhys& cp_ = ph[q];
          cp_ = CellPhys{};
          bool processed = false;
          double ngam_tot = 0;
          const double dep = static_cast<double>(rrf::sum4<5>(d.ngam));  // plane_parallel: the deposit
          float dep5[5];
          for (int m = 0; m < 5; ++m) dep5[m] = d.ngam[m];
          cp_.err = rrk::physics_cell(d, X, &cp_.st, he, &processed, &ngam_tot);
          cp_.plane_abs = processed ? dep - static_cast<double>(rrf::sum4<5>(d.ngam)) : 0;
          if (bud_on) {
            cp_.bud[0] = dep;
            cp_.bud[1] = cp_.plane_abs;
            double a = 0;
            for (int m = 0; m < 5; ++m) a += static_cast<double>(dep5[m]) * static_cast<double>(1.0f - d.fgam[m]);
            cp_.bud[2] = a;
          }
          if (processed) {
            cp_.flags |= 1;
            if (ngam_tot > u.ngam_min) cp_.flags |= 2;
            if (static_cast<double>(d.sfr) > u.sfr_min) {
              cp_.flags |= 4;
              rrk::source_stats(d.Luv, dtsec_rt, u, cp_.ngam_src);
            }
          }
          for (int m = 0; m < 5; ++m) tf(i, j, k, 5 + m) = d.fgam[m];
        });
        // fold the cell statistics into the fixed-point sums (serial per
        // box: order independent, so any order will do)
        for (int q = 0; q < ncb; ++q) {
          const CellPhys& cp_ = ph[q];
          if (cp_.err) throw std::runtime_error("radiative_physics: temperature index out of table");
          if (bud_on)
            for (int b = 0; b < 3; ++b) bud[2 + b] += bud_fx(cp_.bud[b]);
          if (diag_on) {  // rt_absorb_diag: reads only (serial per box)
            const int i = lo.x + q % len.x, j = lo.y + (q / len.x) % len.y, k = lo.z + q / (len.x * len.y);
            const RTCell& d = c(i, j, k);
            const bool srcc = static_cast<double>(d.sfr) > u.sfr_min;
            dg(i, j, k) = absdiag::ray_code(static_cast<double>(d.rhog), srcc);
            if (!(has_cov && cov(i, j, k))) {
              const double sc = 1.0 / static_cast<double>(1 << lev);
              const double pos[3] = {(i + 0.5) * sc, (j + 0.5) * sc, (k + 0.5) * sc};
              const bool on = (cp_.flags & 1) != 0;
              absdiag::add_cell(lev, pos, static_cast<double>(d.rhog), srcc, static_cast<double>(d.fHI),
                                static_cast<double>(d.gamma[0]), on ? cp_.st.nion[0] / u.nH_avg / Ncell : 0.0,
                                cp_.plane_abs / nrtcr, on ? cp_.st.nrec[0] / u.nH_avg / Ncell : 0.0, 1.0 / Ncell);
              if (cp_.flags & 4) {
                double e = 0;
                for (int inu = 0; inu < 5; ++inu) e += cp_.ngam_src[0][inu];
                absdiag::add_emit(lev, e / nrtcr);
              }
            }
          }
          if (!(cp_.flags & 1)) continue;
          if (cp_.flags & 2) ngfill += 1;
          if (cp_.flags & 4) {
            nsfill += 1;
            for (int inu = 0; inu < 5; ++inu)
              for (int sp = 0; sp < 3; ++sp)
                if (cp_.ngam_src[sp][inu] != 0) stats[kSNgam + sp] += to_fx128(cp_.ngam_src[sp][inu] / nrtcr, kBitsRate);
          }
          const double navg[3] = {u.nH_avg, u.nHe_avg, u.nHe_avg};
          const rrk::PhotoStats& st = cp_.st;
          for (int sp = 0; sp < 3; ++sp) {
            stats[kSNion + sp] += to_fx128(st.nion[sp] / navg[sp] / Ncell, kBitsRate);
            stats[kSNcol + sp] += to_fx128(st.ncol[sp] / navg[sp] / Ncell, kBitsRate);
            stats[kSNrec + sp] += to_fx128(st.nrec[sp] / navg[sp] / Ncell, kBitsRate);
            stats[kSNrab + sp] += to_fx128(st.nrab[sp] / navg[sp] / Ncell, kBitsRate);
            stats[kSGamma + sp] += to_fx128(st.gam[sp] / Ncell, kBitsGamma);
            stats[kSLambda + sp] += to_fx128(st.lam[sp] / Ncell, kBitsLambda);
          }
          stats[kSDtau] += to_fx128(st.dtau / Ncell, kBitsTau);
          if (plane_on) stats[kSPlaneAbs] += to_fx128(cp_.plane_abs, kBitsNgam);
        }
      }
      const double tf0 = now();
      TF.FillBoundary(5, 5, period);
      if (diag_on) DG.FillBoundary(period);
      T.fillbnd += now() - tf0;
    }
    double t5 = now();
    T.phys += t5 - tp4;
    s.timers.physics += t5 - tp4;
    tp5 = t5;
    nsfill_sub = nsfill;
    ngfill_sub = ngfill;
  }

  void substep_advance(Simulation& s) {
    const int myproc = ax::ParallelDescriptor::MyProc();
    Long* const hist_p = hist.data();
    Long* const cstat_p = cstat.data();
    int* const err_p = err.data();
    const int NN = N;
    const int ngh = ng;
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    const double sfr_min = units_of(s).sfr_min;
    (void)myproc; (void)hist_p; (void)cstat_p; (void)err_p; (void)NN; (void)ngh; (void)sfr_min;
    const rrk::RTP P = params_of(s);
    // ---- plane_transport = sweep: the packets move k cells on (cast_3) ----
    if (plane_sweep && P.plane.L > 0) {
      const int L = P.plane.L, kc = P.cells;
      i128 inf = 0, esc = 0;
      for (std::size_t fi = 0; fi < pfaces.size(); ++fi) {
        const int f = pfaces[fi], d = f / 2, sgn = rrk::plane_face_sign(f);
        PF[fi].FillBoundary(period);  // the upstream packets of the boxes' edges
        for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
          const Box_t bx = mfi.validbox();
          const Box_t gbx = ax::grow(bx, ngh);
          const auto glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
          auto tfa = TF.const_array(mfi);
          auto pfo = PF[fi].const_array(mfi);
          auto pfn = PFn[fi].array(mfi);
          // the transmitted packet of the upstream cell, k cells back
          ax::ParallelForOMP(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            int idx[3] = {i, j, k};
            const int m = rrk::plane_packet_m(idx[d], L, sgn);
            for (int q = 0; q < 5; ++q) pfn(i, j, k, q) = 0;
            if (m == 0 || m % kc != 0) return;
            idx[d] -= sgn * kc;
            const int mu = m - kc;
            float pk[5];
            for (int q = 0; q < 5; ++q) pk[q] = mu == 0 ? P.plane.ngam[q] : pfo(idx[0], idx[1], idx[2], q);
            bool zero = true;
            for (int q = 0; q < 5; ++q) zero = zero && pk[q] == 0;
            if (mu > 0 && zero) return;
            RayP ry = rrk::plane_packet_ray(idx, f, mu, P, pk);
            if (rrk::classify(ry, P) == rrk::kRemove) return;
            bool bad = false;
            float tb[5], fb[5];
            auto tf = [&](int a, int b, int c, const float*& tau, const float*& fgam) {
              int ii = near_image(a, i, NN), jj = near_image(b, j, NN), kk = near_image(c, k, NN);
              if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) {
                bad = true;
                ii = i;
                jj = j;
                kk = k;
              }
              for (int q = 0; q < 5; ++q) {
                tb[q] = tfa(ii, jj, kk, q);
                fb[q] = tfa(ii, jj, kk, 5 + q);
              }
              tau = tb;
              fgam = fb;
            };
            if (rrk::cast_3(ry, P, tf))
              for (int q = 0; q < 5; ++q) pfn(i, j, k, q) = ry.ngam[q];
            if (bad) ax::HostDevice::Atomic::Add(err_p, 1);
          });
          // the packets leaving at the far face (m + k = L), and the sum in flight
          const auto lo = ax::lbound(bx), hi = ax::ubound(bx);
          for (int k = lo.z; k <= hi.z; ++k)
            for (int j = lo.y; j <= hi.y; ++j)
              for (int i = lo.x; i <= hi.x; ++i) {
                for (int q = 0; q < 5; ++q) inf += to_fx128(static_cast<double>(pfn(i, j, k, q)), kBitsNgam);
                const int idx[3] = {i, j, k};
                const int m = rrk::plane_packet_m(idx[d], L, sgn);
                if (m + kc != L) continue;
                float pk[5];
                for (int q = 0; q < 5; ++q) pk[q] = m == 0 ? P.plane.ngam[q] : pfo(i, j, k, q);
                bool zero = true;
                for (int q = 0; q < 5; ++q) zero = zero && pk[q] == 0;
                if (m > 0 && zero) continue;
                RayP ry = rrk::plane_packet_ray(idx, f, m, P, pk);
                if (rrk::classify(ry, P) == rrk::kRemove) continue;
                float tb[5], fb[5];
                auto tf = [&](int a, int b, int c, const float*& tau, const float*& fgam) {
                  const int ii = near_image(a, i, NN), jj = near_image(b, j, NN), kk = near_image(c, k, NN);
                  for (int q = 0; q < 5; ++q) {
                    tb[q] = tfa(ii, jj, kk, q);
                    fb[q] = tfa(ii, jj, kk, 5 + q);
                  }
                  tau = tb;
                  fgam = fb;
                };
                if (rrk::cast_3(ry, P, tf)) esc += to_fx128(rrk::sum_ngam(ry), kBitsNgam);
              }
        }
        std::swap(PF[fi], PFn[fi]);
      }
      check_err("plane sweep");
      allreduce_i128(&inf, 1);
      plane_inflight_fx = inf;
      stats_sub[kSPlaneEsc] += esc;
    }
    // ---- 3. advance (cast_3) ----
    Long nout_loc = 0, nkeep_loc = 0;
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      const Box_t bx = mfi.validbox();
      const Box_t gbx = ax::grow(bx, ngh);
      const auto lo = ax::lbound(bx), len = ax::length(bx), glo = ax::lbound(gbx), ghi = ax::ubound(gbx);
      auto tfa = TF.const_array(mfi);
      RayP* out = S.out.data();
      const int* ocell = S.ocell.data();
      S.keep.resize(S.nout + 1);
      S.wpos.resize(S.nout + 1);
      int* keep = S.keep.data();
      const Long nout = S.nout;
      if (budget_on)
        for (Long r = 0; r < nout; ++r) bud[0] += bud_fx(rrk::sum_ngam(out[r]));
      // rt_absorb_diag: what each ray is about to lose, by its travelled
      // distance and the class of the cell (reads only)
      const bool diag_on = s.cfg.rt_absorb_diag != 0 && dg_ready;
      ax::Array4<float const> dga;
      if (diag_on) dga = DG.const_array(mfi);
      const double diag_r = 1.0 / static_cast<double>(1 << lev);
      const double diag_n = 1.0 / (s.cfg.nrtcr * static_cast<double>(1 << (3 * lev)));
      ax::ParallelForOMP(nout + 1, [=] AMREX_GPU_DEVICE(Long r) {
        if (r == nout) {
          keep[r] = 0;
          return;
        }
        const int q = ocell[r];
        const int hi = lo.x + q % len.x, hj = lo.y + (q / len.x) % len.y, hk = lo.z + q / (len.x * len.y);
        bool bad = false;
        float tb[5], fb[5];
        auto tf = [&](int i, int j, int k, const float*& tau, const float*& fgam) {
          int ii = near_image(i, hi, NN), jj = near_image(j, hj, NN), kk = near_image(k, hk, NN);
          if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) {
            bad = true;
            ii = hi;
            jj = hj;
            kk = hk;
          }
          for (int m = 0; m < 5; ++m) {
            tb[m] = tfa(ii, jj, kk, m);
            fb[m] = tfa(ii, jj, kk, 5 + m);
          }
          tau = tb;
          fgam = fb;
        };
        if (diag_on) {
          rrk::cast_3_absorbed(out[r], P, tf, [&](int i, int j, int k, double rr, double a) {
            int ii = near_image(i, hi, NN), jj = near_image(j, hj, NN), kk = near_image(k, hk, NN);
            if (ii < glo.x || ii > ghi.x || jj < glo.y || jj > ghi.y || kk < glo.z || kk > ghi.z) return;
            absdiag::add_ray(dga(ii, jj, kk), rr * diag_r, a * diag_n);
          });
          bad = false;  // (cast_3 below reports a cell outside the ghosts)
        }
        keep[r] = rrk::cast_3(out[r], P, tf) ? 1 : 0;
        // plane_parallel = 1: a ray that crossed its domain is deleted (2:
        // its photons are counted below, then it is dropped)
        if (keep[r] && rrk::plane_done(out[r], P)) keep[r] = 2;
        if (bad) ax::HostDevice::Atomic::Add(err_p, 1);
      });
      if (P.plane.L > 0) {
        i128 esc = 0;
        for (Long r = 0; r < nout; ++r)
          if (keep[r] == 2) {
            esc += to_fx128(rrk::sum_ngam(out[r]), kBitsNgam);
            keep[r] = 0;
          }
        stats_sub[kSPlaneEsc] += esc;
      }
      if (budget_on)
        for (Long r = 0; r < nout; ++r)
          if (keep[r]) bud[1] += bud_fx(rrk::sum_ngam(out[r]));
      nout_loc += nout;
    }
    check_err("cast_3");
    double t6 = now();
    T.cast3 += t6 - tp5;
    // ---- write survivors back into the particle tiles ----
    leaving.clear();
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      const Long nout = S.nout;
      if (lev > 0) {
        // a ray whose new home cell lies outside this level's grids goes to
        // the parent (in_patch: 1 on the level's cells, its ghosts included)
        auto inp = in_patch->const_array(mfi);
        const int* ocell = S.ocell.data();
        RayP* out = S.out.data();
        int* keep = S.keep.data();
        const auto lo = ax::lbound(mfi.validbox()), len = ax::length(mfi.validbox());
        for (Long r = 0; r < nout; ++r) {
          if (!keep[r]) continue;
          const int q = ocell[r];
          const int h[3] = {lo.x + q % len.x, lo.y + (q / len.x) % len.y, lo.z + q / (len.x * len.y)};
          int c3[3];
          for (int d = 0; d < 3; ++d) c3[d] = near_image(rrk::cell_of(out[r].x[d], NN), h[d], NN);
          if (!inp(c3[0], c3[1], c3[2])) {
            leaving.push_back(rescaled(out[r], 0.5));
            keep[r] = 0;
          }
        }
      }
      const Long nkeep = ax::Scan::ExclusiveSum(nout + 1, S.keep.data(), S.wpos.data(), ax::Scan::retSum);
      nkeep_loc += nkeep;
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      pt.resize(nkeep);
      const PTD p = pt.getParticleTileData();
      const int* keep = S.keep.data();
      const int* wpos = S.wpos.data();
      const RayP* out = S.out.data();
      const int* ocell = S.ocell.data();
      const auto lo = ax::lbound(mfi.validbox()), len = ax::length(mfi.validbox());
      ax::ParallelForOMP(nout, [=] AMREX_GPU_DEVICE(Long r) {
        if (!keep[r]) return;
        const int q = ocell[r];
        const int h[3] = {lo.x + q % len.x, lo.y + (q / len.x) % len.y, lo.z + q / (len.x * len.y)};
        store_ray(p, wpos[r], out[r], NN, myproc, h, ectx);
      });
    }
    nkeep_loc += static_cast<Long>(leaving.size());  // still live, on the parent
    // the output rays are in the tiles now
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      BoxScratch& S = scratch[mfi.LocalIndex()];
      S.out.clear();
      S.out.shrink_to_fit();
      S.ocell.clear();
      S.ocell.shrink_to_fit();
      S.keep.clear();
      S.keep.shrink_to_fit();
      S.wpos.clear();
      S.wpos.shrink_to_fit();
    }
    double t7 = now();
    T.sort += t7 - t6;
    T.writeback += t7 - t6;
    // ---- migrate rays to the owners of their new home cells ----
    if (redist_local > 0)
      pc->Redistribute(0, 0, 0, redist_local);
    else
      pc->Redistribute();
    double t8 = now();
    T.migrate += t8 - t7;
    s.timers.trace3 += t8 - tp5;

    // ---- the substep's statistics into s (every rank the same) ----
    {
      Long sv[9];
      ax::Gpu::copy(ax::Gpu::deviceToHost, cstat.begin(), cstat.end(), sv);
      sv[4] = nout_loc - nkeep_loc;  // deleted in cast_3
      sv[5] = nkeep_loc;             // live rays
      sv[6] = nsfill_sub;
      sv[7] = ngfill_sub;
      sv[8] = 0;
      for (int a = 0; a < 9; ++a) sv_loc[a] = sv[a];
      for (int a = 0; a < 3; ++a) cmax_loc[a] = cmax_sub[a];
      for (int a = 0; a < kSNstat; ++a) stats_loc[a] = stats_sub[a];
      if (in_hierarchy) {  // the hierarchy sums the levels and publishes once
        s.timers.sync += now() - t8;
        return;
      }
      publish_stats(s, sv, cmax_sub, stats_sub);
    }
    s.timers.sync += now() - t8;
  }

  // The reduced statistics of a substep into s (every rank the same)
  static void publish_stats(Simulation& s, Long sv[9], Long cmax[3], i128 stats[kSNstat]) {
    {
      ax::ParallelDescriptor::ReduceLongSum(sv, 8);
      ax::ParallelDescriptor::ReduceLongMax(cmax, 3);
      allreduce_i128(stats, kSNstat);
      RayStat& r = s.rays.stat;
      r.ncst1 = sv[0];
      r.nspl1 = sv[1];
      r.nmrg1 = sv[2];
      r.ndel1 = sv[3] + sv[4];
      r.ncst2 = cmax[0];
      r.nspl2 = cmax[1];
      r.nmrg2 = cmax[2];
      r.nfree = 0;
      s.rays.Nray = sv[5];
      s.rays.save.nfree = 0;
      RTStat& t = s.rt_stat;
      t.nsfill = sv[6];
      t.ngfill = sv[7];
      for (int sp = 0; sp < 3; ++sp) {
        t.ngam[sp] = from_fx128(stats[kSNgam + sp], kBitsRate);
        t.nion[sp] = from_fx128(stats[kSNion + sp], kBitsRate);
        t.ncol[sp] = from_fx128(stats[kSNcol + sp], kBitsRate);
        t.nrec[sp] = from_fx128(stats[kSNrec + sp], kBitsRate);
        t.nrab[sp] = from_fx128(stats[kSNrab + sp], kBitsRate);
        t.gamma[sp] = from_fx128(stats[kSGamma + sp], kBitsGamma);
        t.lambda[sp] = from_fx128(stats[kSLambda + sp], kBitsLambda);
      }
      t.dtau = from_fx128(stats[kSDtau], kBitsTau);
      if (s.plane.on) {  // plane_parallel = 1 (plane_parallel.hpp; the same fixed point)
        static_assert(kBitsNgam == PlaneState::kFxBits, "plane fixed point");
        s.plane.absorbed_fx += static_cast<__int128>(stats[kSPlaneAbs]);
        s.plane.escaped_fx += static_cast<__int128>(stats[kSPlaneEsc]);
      }
      accumulate_rt_stats(s);
    }
  }

  // ---- post_rt: redshift, calc_rt_f, photon total, fields back to s ------

  void post(Simulation& s) override {
    const double t0 = now();
    const RedshiftTable RT = make_redshift_table();
    // (a - da)/a, or per distance with redshift_per_distance (cosmology.hpp)
    const double fscale = redshift_fscale(s.cfg, s.clk);
    const double ngam_min = units_of(s).ngam_min;
    const Units u = units_of(s);
    const bool he = has_e;
    double sig[3][5];
    std::memcpy(sig, sig_init, sizeof sig);
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    i128 tot = 0;
    Long nr = 0, ndeep = 0, nsmax = 0;
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
      const int np = static_cast<int>(pt.numParticles());
      const PTD p = pt.getParticleTileData();
      if (budget_on)
        for (int n = 0; n < np; ++n) bud[6] += bud_fx(rrk::sum_ngam(Enc::load(p, n, ectx)));
      // plane_parallel = 1: the face rays keep their spectrum (ray_redshifting)
      if (!s.plane.on)
        ax::ParallelForOMP(np, [=] AMREX_GPU_DEVICE(int n) {
          RayP r = Enc::load(p, n, ectx);
          rrk::redshift_ray(r, RT, fscale, ngam_min);
          Enc::store(p, n, r, ectx);
        });
      for (int n = 0; n < np; ++n) {
        const RayP r = Enc::load(p, n, ectx);
        // each group in fixed point (as spike/serial rt_serial: exact sum)
        for (int m = 0; m < 5; ++m) tot += to_fx128(static_cast<double>(r.ngam[m]), kBitsNgam);
        if (budget_on) bud[7] += bud_fx(rrk::sum_ngam(r));
        if (r.nside() > rayp::nside_max) ++ndeep;
        if (r.nside() > nsmax) nsmax = r.nside();
      }
      nr += np;
      auto c = C.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        rrk::post_cell(c(i, j, k), u, sig, he);
      });
    }
    allreduce_i128(&tot, 1);
    ax::ParallelDescriptor::ReduceLongSum(nr);
    if (s.cfg.rt_absorb_diag && !in_hierarchy)
      absdiag::report("rays", s, 1, from_fx128(tot, kBitsNgam) / s.cfg.nrtcr);
    if (budget_on && !in_hierarchy) {  // one level: its budget is the total (the hierarchy prints its own)
      allreduce_i128(bud, kNbud);
      if (ax::ParallelDescriptor::IOProcessor()) {
        double v[kNbud];
        for (int q = 0; q < kNbud; ++q) v[q] = from_fx128(bud[q], kBitsNgam);
        std::printf("RTBUDGET step %d all cast %.9e kept %.9e loss %.9e dep %.9e abs %.9e absray %.9e thick %.9e "
                    "pre %.9e post %.9e | loss - absray %.6e, cast + thick - dep %.6e\n",
                    s.clk.istep, v[0], v[1], v[0] - v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[0] - v[1] - v[4],
                    v[0] + v[5] - v[2]);
        std::fflush(stdout);
      }
      for (int q = 0; q < kNbud; ++q) bud[q] = 0;
    }
    s.ngam_total_backend = from_fx128(tot, kBitsNgam);
    if (plane_sweep) s.ngam_total_backend = from_fx128(plane_inflight_fx, kBitsNgam);  // the packets in flight
    s.rays.Nray = nr;
    s.rays.save.nfree = 0;
    if (s.cfg.ray_lside_max > rayp::lside_max) {  // the census of the report (timers)
      ax::ParallelDescriptor::ReduceLongSum(ndeep);
      ax::ParallelDescriptor::ReduceLongMax(nsmax);
      census_rays = nr;
      census_deep = ndeep;
      census_nside = std::max(census_nside, nsmax);
      census_sum += nr;
      census_posts += 1;
    }
    T.post += now() - t0;
    s.timers.post += now() - t0;
    if (state) {
      // the gas the RT changed (w, u(5), e) back into the level's state,
      // locally; the host mirror is refreshed on demand (gather_fields)
      const double t1 = now();
      const bool he2 = has_e;
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        auto c = C.const_array(mfi);
        auto ga = state_G().array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          const RTCell& d = c(i, j, k);
          for (int m = 0; m < 5; ++m) ga(i, j, k, gs::kU + m) = d.u[m];
          for (int m = 0; m < 4; ++m) ga(i, j, k, gs::kW + m) = d.w[m];
          if (he2) ga(i, j, k, gs::kE) = d.e;
        });
      }
      T.sync += now() - t1;
      s.timers.sync += now() - t1;
      return;
    }
    sync_fields(s);
  }

  // ---- amrex_balance = 1: costs and the move to a new mapping ----------------

  void box_ray_counts(ax::Vector<ax::Real>& count) const override {
    if (static_cast<int>(count.size()) != static_cast<int>(ba.size())) count.resize(ba.size(), 0.0);
    std::vector<Long> n(static_cast<std::size_t>(ba.size()), 0);
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi)
      n[static_cast<std::size_t>(mfi.index())] =
          pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).numParticles();
    ax::ParallelDescriptor::ReduceLongSum(n.data(), static_cast<int>(n.size()));
    for (std::size_t b = 0; b < n.size(); ++b) count[static_cast<int>(b)] += static_cast<ax::Real>(n[b]);
  }

  // The cells by ParallelCopy, the rays by a Redistribute under the new
  // mapping (their positions are unchanged); the work arrays and the
  // per-box scratch rebuilt
  void remap(const ax::DistributionMapping& dm2) override {
    const double t0 = now();
    // the cells through float FabArrays (ParallelCopy needs an arithmetic
    // FAB type): pack, move, unpack
    FFab Cf(ba, dm, NC, 0);
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto c = C.const_array(mfi);
      auto f = Cf.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), NC, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        f(i, j, k, m) = cf(c, i, j, k, m);
      });
    }
    FFab Cf2(ba, dm2, NC, 0);
    Cf2.ParallelCopy(Cf, 0, 0, NC);
    CFab C2(ba, dm2, 1, 0);
    for (ax::MFIter mfi(C2); mfi.isValid(); ++mfi) {
      auto c = C2.array(mfi);
      auto f = Cf2.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        float* dp = reinterpret_cast<float*>(&c(i, j, k));
        for (int m = 0; m < NC; ++m) dp[m] = f(i, j, k, m);
      });
    }
    C = std::move(C2);
    // TF follows its cells (the previous substep's fgam, read by the next
    // substep's exchange_deposits; it was undefined after a remap)
    {
      FFab TF2(ba, dm2, 10, ng);
      TF2.setVal(0.0f);
      TF2.ParallelCopy(TF, 0, 0, 10, ng, ng);
      TF = std::move(TF2);
    }
    dm = dm2;
    A.define(ba, dm, rrk::kNdep, ng);
    if (plane_sweep) {  // the packets in flight follow their cells
      for (std::size_t fi = 0; fi < pfaces.size(); ++fi) {
        FFab nf(ba, dm, 5, cells);
        nf.setVal(0.0f);
        nf.ParallelCopy(PF[fi], 0, 0, 5);
        PF[fi] = std::move(nf);
        PFn[fi].define(ba, dm, 5, cells);
      }
    }
    pc->SetParticleDistributionMap(0, dm);
    pc->Redistribute();
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi)
      pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
    scratch.clear();
    scratch.resize(C.local_size());
    T.sync += now() - t0;
  }

  // ---- the cells to and from the host grids (amrex_state = 1 streams instead) ---

  // The first nc components of every cell (the rt_grid fields, then u, w,
  // e) into rank 0's s.rt and s.gas, slab by slab (gas_state.hpp)
  void stream(const std::vector<int>& comps, const StreamFn& fn) override {
    const double t0 = now();
    stream_cells(C, ba, dm, N, comps, fn);
    T.sync += now() - t0;
  }
  void fill(const std::vector<int>& comps, const FillFn& fn) override {
    const double t0 = now();
    fill_cells(C, ba, dm, N, comps, fn);
    T.sync += now() - t0;
  }

  void gather_fields(Simulation& s, bool stats_only) override {
    const double t0 = now();
    const int nc = stats_only ? 5 : NC;
    FFab Cf(ba, dm, nc, 0);
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto c = C.const_array(mfi);
      auto f = Cf.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), nc, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        f(i, j, k, m) = cf(c, i, j, k, m);
      });
    }
    RTGrid& G = s.rt;
    GasGrid& g = s.gas;
    const bool he = has_e;
    const int NN = N;
    gs::gather_slabs(Cf, N, nc, [&](int k0, int nk, ax::Array4<float const> const& a) {
      if (static_cast<std::int64_t>(G.rhog.size()) != G.ncell)
        throw std::runtime_error("amrex_state = 1: rank 0's RT grid is not allocated");
#pragma omp parallel for schedule(static) collapse(2)
      for (int k = k0; k < k0 + nk; ++k)
        for (int j = 0; j < NN; ++j)
          for (int i = 0; i < NN; ++i) {
            const std::int64_t c = i + static_cast<std::int64_t>(NN) * (j + static_cast<std::int64_t>(NN) * k);
            G.rhog[c] = a(i, j, k, 0);
            G.fHI[c] = a(i, j, k, 1);
            G.fHeI[c] = a(i, j, k, 2);
            G.fHeII[c] = a(i, j, k, 3);
            G.temp[c] = a(i, j, k, 4);
            if (stats_only) continue;
            RTCell d;
            float* dp = reinterpret_cast<float*>(&d);
            for (int m = 0; m < NC; ++m) dp[m] = a(i, j, k, m);
            for (int m = 0; m < 3; ++m) {
              G.dx[c * 3 + m] = d.dx[m];
              G.gamma[c * 3 + m] = d.gamma[m];
              G.lambda[c * 3 + m] = d.lambda[m];
            }
            for (int m = 0; m < 5; ++m) {
              G.nu[c * 5 + m] = d.nu[m];
              G.ngam[c * 5 + m] = d.ngam[m];
              G.fgam[c * 5 + m] = d.fgam[m];
              G.tau[c * 5 + m] = d.tau[m];
            }
            for (int m = 0; m < 5; ++m) g.u[c * 5 + m] = d.u[m];
            for (int m = 0; m < 4; ++m) g.w[c * 4 + m] = d.w[m];
            if (he) g.e[c] = d.e;
          }
    });
    T.sync += now() - t0;
    s.timers.sync += now() - t0;
  }

  // Rank 0's rt_grid fields (the first 36 floats of a cell) onto the cells
  // (a restart); u, w, e come from the gas state at the next prep
  void scatter_fields(Simulation& s) override {
    constexpr int nf = kTau + 5;  // rhog .. tau: the rt_grid fields
    static_assert(nf == 36, "rt_grid fields");
    FFab Cf(ba, dm, nf, 0);
    const RTGrid& G = s.rt;
    const int NN = N;
    gs::scatter_slabs(Cf, N, nf, [&](int k0, int nk, ax::Array4<float> const& a) {
      if (static_cast<std::int64_t>(G.rhog.size()) != G.ncell)
        throw std::runtime_error("amrex_state = 1: rank 0's RT grid is not allocated");
#pragma omp parallel for schedule(static) collapse(2)
      for (int k = k0; k < k0 + nk; ++k)
        for (int j = 0; j < NN; ++j)
          for (int i = 0; i < NN; ++i) {
            const std::int64_t c = i + static_cast<std::int64_t>(NN) * (j + static_cast<std::int64_t>(NN) * k);
            RTCell d{};
            d.rhog = G.rhog[c];
            d.fHI = G.fHI[c];
            d.fHeI = G.fHeI[c];
            d.fHeII = G.fHeII[c];
            d.temp = G.temp[c];
            d.Luv = G.Luv[c];
            d.sfr = G.sfr[c];
            for (int m = 0; m < 3; ++m) {
              d.dx[m] = G.dx[c * 3 + m];
              d.gamma[m] = G.gamma[c * 3 + m];
              d.lambda[m] = G.lambda[c * 3 + m];
            }
            for (int m = 0; m < 5; ++m) {
              d.nu[m] = G.nu[c * 5 + m];
              d.ngam[m] = G.ngam[c * 5 + m];
              d.fgam[m] = G.fgam[c * 5 + m];
              d.tau[m] = G.tau[c * 5 + m];
            }
            const float* dp = reinterpret_cast<const float*>(&d);
            for (int m = 0; m < nf; ++m) a(i, j, k, m) = dp[m];
          }
    });
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
      auto c = C.array(mfi);
      auto f = Cf.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        float* dp = reinterpret_cast<float*>(&c(i, j, k));
        for (int m = 0; m < nf; ++m) dp[m] = f(i, j, k, m);
      });
    }
  }

  std::int64_t nrays() const override {
    Long nr = 0;
    for (ax::MFIter mfi(C); mfi.isValid(); ++mfi)
      nr += pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).numParticles();
    ax::ParallelDescriptor::ReduceLongSum(nr);
    return nr;
  }
  int bytes_per_ray() const override { return Enc::kBytes; }

  // All rays in the float layout, gathered on rank 0: every rank sends its
  // list to rank 0 in chunks of kGatherChunk rays (an MPI_Gatherv would be
  // limited to 2 GB, 25 M rays; a 512^3 production run holds 1.1 G)
  static constexpr std::size_t kGatherChunk = std::size_t(1) << 23;  // 8 M rays, 640 MB
  void gather_rays(std::vector<RayP>& out) const override {
    out.clear();
    gather_rays_chunks([&](const std::vector<RayP>& chunk) { out.insert(out.end(), chunk.begin(), chunk.end()); });
  }

  // The streaming gather, in a canonical order: box by box in the global
  // box order, each box's rays sorted by home cell and then by their bytes
  // (a total order; identical rays are interchangeable), so the checkpoint
  // does not depend on the mapping or the rank count (the tiles' order
  // after a step depends on the arrival order of the migration). The
  // owner of a box sends it to rank 0 in chunks of kGatherChunk; rank 0
  // hands every chunk to sink.
  void gather_rays_chunks(const std::function<void(const std::vector<RayP>&)>& sink) const override {
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    const int nranks = ax::ParallelDescriptor::NProcs();
    const int myproc = ax::ParallelDescriptor::MyProc();
    const int root = ax::ParallelDescriptor::IOProcessorNumber();
    const bool io = ax::ParallelDescriptor::IOProcessor();
    const int NN = N;
    auto key_less = [NN](const RayP& a, const RayP& b) {
      const std::int64_t ca = rrk::cell_of(a.x[0], NN) +
                              static_cast<std::int64_t>(NN) * (rrk::cell_of(a.x[1], NN) +
                                                               static_cast<std::int64_t>(NN) * rrk::cell_of(a.x[2], NN));
      const std::int64_t cb = rrk::cell_of(b.x[0], NN) +
                              static_cast<std::int64_t>(NN) * (rrk::cell_of(b.x[1], NN) +
                                                               static_cast<std::int64_t>(NN) * rrk::cell_of(b.x[2], NN));
      if (ca != cb) return ca < cb;
      return std::memcmp(&a, &b, sizeof(RayP)) < 0;
    };
    std::vector<RayP> box_rays, chunk;
#ifdef AMREX_USE_MPI
    const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
#endif
    for (int b = 0; b < static_cast<int>(ba.size()); ++b) {
      const int owner = dm[b];
      if (myproc == owner) {
        auto& pt = pc->DefineAndReturnParticleTile(0, b, 0);
        const int np = static_cast<int>(pt.numParticles());
        const PTD p = pt.getParticleTileData();
        box_rays.resize(static_cast<std::size_t>(np));
        for (int n = 0; n < np; ++n) box_rays[static_cast<std::size_t>(n)] = Enc::load(p, n, ectx);
        std::sort(box_rays.begin(), box_rays.end(), key_less);
      }
      if (owner == root) {
        if (io)
          for (std::size_t off = 0; off < box_rays.size(); off += kGatherChunk) {
            const std::size_t n = std::min(kGatherChunk, box_rays.size() - off);
            chunk.assign(box_rays.begin() + off, box_rays.begin() + off + n);
            sink(chunk);
          }
        continue;
      }
      if (nranks == 1) continue;
#ifdef AMREX_USE_MPI
      if (myproc == owner) {
        long long count = static_cast<long long>(box_rays.size());
        MPI_Send(&count, 1, MPI_LONG_LONG, root, 12, comm);
        for (std::size_t off = 0; off < box_rays.size(); off += kGatherChunk) {
          const int n = static_cast<int>(std::min(kGatherChunk, box_rays.size() - off));
          MPI_Send(box_rays.data() + off, n * static_cast<int>(sizeof(RayP)), MPI_BYTE, root, 11, comm);
        }
      } else if (io) {
        long long count = 0;
        MPI_Recv(&count, 1, MPI_LONG_LONG, owner, 12, comm, MPI_STATUS_IGNORE);
        const std::size_t total = static_cast<std::size_t>(count);
        for (std::size_t off = 0; off < total; off += kGatherChunk) {
          const int n = static_cast<int>(std::min(kGatherChunk, total - off));
          chunk.resize(static_cast<std::size_t>(n));
          MPI_Recv(chunk.data(), n * static_cast<int>(sizeof(RayP)), MPI_BYTE, owner, 11, comm, MPI_STATUS_IGNORE);
          sink(chunk);
        }
      }
#endif
    }
  }

  // The rays of a refined level in a layout-independent order (the
  // hierarchy's checkpoint): a refined level's own boxes are chopped by
  // AMReX according to the rank count, so visiting them box by box, as
  // gather_rays_chunks does, made the checkpoints of 1, 2 and 3 ranks list
  // the same rays in different orders. Here the rays are visited by the
  // boxes of `order` (the base level's boxes refined to this level and
  // chopped, kept where they meet the level: layout-independent), each
  // order box's rays sorted by home cell and then by their bytes (a total
  // order). Every rank contributes the rays of its tiles whose home cell
  // lies in the order box; rank 0 receives them, sorts the union and hands
  // it to sink in chunks. Collective. Throws if a ray lies in no order box.
  void gather_rays_ordered(const ax::BoxArray& order,
                           const std::function<void(const std::vector<RayP>&)>& sink) const {
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    const int nranks = ax::ParallelDescriptor::NProcs();
    const int root = ax::ParallelDescriptor::IOProcessorNumber();
    const bool io = ax::ParallelDescriptor::IOProcessor();
    const int NN = N;
    auto cell_index = [NN](const RayP& r) {
      return rrk::cell_of(r.x[0], NN) +
             static_cast<std::int64_t>(NN) * (rrk::cell_of(r.x[1], NN) +
                                              static_cast<std::int64_t>(NN) * rrk::cell_of(r.x[2], NN));
    };
    auto key_less = [&](const RayP& a, const RayP& b) {
      const std::int64_t ca = cell_index(a), cb = cell_index(b);
      if (ca != cb) return ca < cb;
      return std::memcmp(&a, &b, sizeof(RayP)) < 0;
    };
    std::vector<RayP> mine, all, chunk;
    Long ngathered = 0;
#ifdef AMREX_USE_MPI
    const MPI_Comm comm = ax::ParallelDescriptor::Communicator();
#endif
    for (int b = 0; b < static_cast<int>(order.size()); ++b) {
      const ax::Box ob = order[b];
      mine.clear();
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().intersects(ob)) continue;
        auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
        const int np = static_cast<int>(pt.numParticles());
        const PTD p = pt.getParticleTileData();
        for (int n = 0; n < np; ++n) {
          const RayP r = Enc::load(p, n, ectx);
          const ax::IntVect iv(rrk::cell_of(r.x[0], NN), rrk::cell_of(r.x[1], NN), rrk::cell_of(r.x[2], NN));
          if (ob.contains(iv)) mine.push_back(r);
        }
      }
      ngathered += static_cast<Long>(mine.size());
      all.clear();
      if (nranks == 1) {
        all.swap(mine);
      } else {
#ifdef AMREX_USE_MPI
        long long cnt = static_cast<long long>(mine.size());
        std::vector<long long> counts(static_cast<std::size_t>(nranks), 0);
        MPI_Gather(&cnt, 1, MPI_LONG_LONG, counts.data(), 1, MPI_LONG_LONG, root, comm);
        if (io) {
          all.insert(all.end(), mine.begin(), mine.end());
          for (int r = 0; r < nranks; ++r) {
            if (r == root || counts[static_cast<std::size_t>(r)] == 0) continue;
            const std::size_t total = static_cast<std::size_t>(counts[static_cast<std::size_t>(r)]);
            const std::size_t n0 = all.size();
            all.resize(n0 + total);
            for (std::size_t off = 0; off < total; off += kGatherChunk) {
              const int n = static_cast<int>(std::min(kGatherChunk, total - off));
              MPI_Recv(all.data() + n0 + off, n * static_cast<int>(sizeof(RayP)), MPI_BYTE, r, 13, comm,
                       MPI_STATUS_IGNORE);
            }
          }
        } else if (cnt > 0) {
          for (std::size_t off = 0; off < mine.size(); off += kGatherChunk) {
            const int n = static_cast<int>(std::min(kGatherChunk, mine.size() - off));
            MPI_Send(mine.data() + off, n * static_cast<int>(sizeof(RayP)), MPI_BYTE, root, 13, comm);
          }
        }
#endif
      }
      if (!io || all.empty()) continue;
      std::sort(all.begin(), all.end(), key_less);
      for (std::size_t off = 0; off < all.size(); off += kGatherChunk) {
        const std::size_t n = std::min(kGatherChunk, all.size() - off);
        chunk.assign(all.begin() + off, all.begin() + off + n);
        sink(chunk);
      }
    }
    // every ray of the level in exactly one order box (a ray's home cell
    // lies in the level's grids, which the order boxes cover, and the order
    // boxes are disjoint)
    ax::ParallelDescriptor::ReduceLongSum(ngathered);
    if (ngathered != static_cast<Long>(nrays()))
      throw std::runtime_error("checkpoint: level " + std::to_string(lev) + " has " + std::to_string(nrays()) +
                               " rays but the ordered gather found " + std::to_string(ngathered));
  }

  // Rank 0 holds the whole list (a checkpoint): the rays go to their owners
  // in chunks of kScatterChunk, each written into rank 0's first tile and
  // redistributed, so rank 0's peak holds one chunk of particles and its
  // migration buffers, not the whole pool (1.1 G rays = 110 GB of
  // particles plus their send buffers at 512^3). Every rank calls
  // Redistribute the same number of times (collective).
  static constexpr std::size_t kScatterChunk = std::size_t(1) << 25;
  void scatter_rays(const std::vector<RayP>& in, bool first) override {
    typename Enc::Ctx ectx = Enc::make_ctx(N, substep_count);
    if (first)
      for (ax::MFIter mfi(C); mfi.isValid(); ++mfi)
        pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).resize(0);
    const bool root = ax::ParallelDescriptor::IOProcessor();
    ax::Long nchunk = root ? static_cast<ax::Long>((in.size() + kScatterChunk - 1) / kScatterChunk) : 0;
    ax::ParallelDescriptor::ReduceLongMax(nchunk);
    if (nchunk == 0) nchunk = 1;
    for (ax::Long ic = 0; ic < nchunk; ++ic) {
      if (root && !in.empty()) {
        ax::MFIter mfi(C);
        if (!mfi.isValid()) throw std::runtime_error("checkpoint: rank 0 owns no box");
        auto& pt = pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
        const std::size_t n0 = static_cast<std::size_t>(ic) * kScatterChunk;
        const std::size_t n1 = std::min(in.size(), n0 + kScatterChunk);
        const int old = pt.numParticles();
        pt.resize(old + (n1 - n0));
        const PTD p = pt.getParticleTileData();
        const int myproc = ax::ParallelDescriptor::MyProc();
        const int NN = N;
        for (std::size_t n = n0; n < n1; ++n) {
          const int h[3] = {rrk::cell_of(in[n].x[0], NN), rrk::cell_of(in[n].x[1], NN),
                            rrk::cell_of(in[n].x[2], NN)};
          store_ray(p, old + static_cast<int>(n - n0), in[n], NN, myproc, h, ectx);
        }
      }
      pc->Redistribute();
    }
  }

  void level_slice(int axis, int base_index, std::vector<float>& out, int& nf, int& finest,
                   int& plane) const override {
    slice_of_levels(std::vector<const Level*>{this}, axis, base_index, out, nf, finest, plane);
  }
  std::string timers() const override {
    char buf[512];
    std::snprintf(buf, sizeof buf,
                  "AMReX RT timers [s]: prep %.3f cell %.3f hist %.3f step1 %.3f cast1 %.3f phys %.3f "
                  "cast3 %.3f sort %.3f migrate %.3f post %.3f sync %.3f (FillBoundary %.3f SumBoundary %.3f "
                  "setVal %.3f; sort: bins %.3f gather %.3f writeback %.3f; cast1: deposit reduce %.3f); "
                  "ray-substeps %lld",
                  T.prep, T.cell, T.hist, T.step1, T.cast1, T.phys, T.cast3, T.sort, T.migrate, T.post, T.sync,
                  T.fillbnd, T.sumbnd, T.zero, T.bins, T.gather, T.writeback, T.depred,
                  static_cast<long long>(ray_substeps));
    std::string out = buf;
    if (nsplit_entry_total > 0) out += "; splits on entry " + std::to_string(nsplit_entry_total);
    if (census_posts > 0) {
      // ray_lside_max > 13: the rays per cell this level evolves (the cells
      // not under a finer level)
      const double ncell = static_cast<double>(ba.numPts()) - static_cast<double>(census_covered);
      char cb[256];
      std::snprintf(cb, sizeof cb,
                    "; rays %lld at the last post (%.2f per cell of %.0f; mean over the posts %.2f per cell), "
                    "nside up to %lld, %lld rays above nside 8192",
                    static_cast<long long>(census_rays), static_cast<double>(census_rays) / ncell, ncell,
                    static_cast<double>(census_sum) / static_cast<double>(census_posts) / ncell,
                    static_cast<long long>(census_nside), static_cast<long long>(census_deep));
      out += cb;
    }
    return out;
  }
};


// ---------------------------------------------------------------------------
// The hierarchy (Stage F3b, docs/stage_f.md section 3): one Level per
// refinement level of the gas state, the base level first. Rays live on
// the finest level covering their position and move between levels after
// every substep; a level's cells under the finer level emit nothing and
// have no physics (the finer level has them), and after the RT step the
// finer levels are averaged down onto their parents (the gas state and the
// RT cells), so level 0 is always the composite. The statistics of a
// substep are the sum over the levels. With amrex_max_level = 0 the
// factory below makes a plain Level: nothing here runs.
// ---------------------------------------------------------------------------
template <class Enc>
struct Hierarchy : LevelBase {
  using L = Level<Enc>;
  using PTD = typename L::PTD;
  Config cfg;
  bool with_e = false;
  gs::GasState* state = nullptr;
  std::vector<std::unique_ptr<L>> levels;  // [0] the base level, always
  int finest = 0;

  Hierarchy(const Config& cfg_, bool with_e_) : cfg(cfg_), with_e(with_e_) {
    state = gs::active();
    if (!state) throw std::runtime_error("rt_backend = amrex with amrex_max_level > 0 needs amrex_state = 1");
    levels.push_back(std::make_unique<L>(cfg, with_e));
    levels[0]->in_hierarchy = true;
  }
  L& base() { return *levels[0]; }

  // The levels follow the gas state's: a refined level whose grids changed
  // (a regrid) is rebuilt, its rays parked on the parent meanwhile; then
  // the coverage masks and a full migration (keep_dr: restore_levels).
  // Collective.
  void sync(bool keep_dr = false) {
    const int nf = state->finest;
    for (int l = 1; l <= nf; ++l) {
      const gs::GasState::FineLevel& F = state->fine[static_cast<std::size_t>(l) - 1];
      const bool have = static_cast<int>(levels.size()) > l;
      if (have && levels[static_cast<std::size_t>(l)]->ba == F.ba && levels[static_cast<std::size_t>(l)]->dm == F.dm)
        continue;
      std::vector<RayP> parked;
      auto nl = std::make_unique<L>(cfg, with_e, l, F.ba, F.dm);
      nl->in_hierarchy = true;
      nl->substep_count = base().substep_count;
      if (have) {
        // the old level's state carried over, its rays kept as they are
        // where the new grids hold their cells (a round trip through the
        // parent recomputed their dr and split them on entry again, so the
        // result depended on whether AmrMesh rechopped the region, i.e. on
        // the rank count), parked on the parent elsewhere
        L& old = *levels[static_cast<std::size_t>(l)];
        nl->inherit(old);
        std::vector<RayP> own, stay;
        old.take_own(own);
        const int Nl = nl->N;
        for (const RayP& r : own) {
          const ax::IntVect iv(rrk::cell_of(r.x[0], Nl), rrk::cell_of(r.x[1], Nl), rrk::cell_of(r.x[2], Nl));
          if (nl->ba.contains(iv))
            stay.push_back(r);
          else
            parked.push_back(L::rescaled(r, 0.5));
        }
        levels[static_cast<std::size_t>(l)] = std::move(nl);
        levels[static_cast<std::size_t>(l)]->add_rays(stay);  // collective
      } else {
        levels.push_back(std::move(nl));
      }
      place_rays(l - 1, parked);  // (empty on most ranks: collective)
    }
    while (static_cast<int>(levels.size()) > nf + 1) {
      std::vector<RayP> parked;
      levels.back()->take_all(parked);
      levels.pop_back();
      place_rays(static_cast<int>(levels.size()) - 1, parked);
    }
    finest = nf;
    for (int l = 0; l <= finest; ++l)
      levels[static_cast<std::size_t>(l)]->set_covered(l < finest ? &levels[static_cast<std::size_t>(l) + 1]->ba : nullptr);
    if (cfg.rt_level_cells_max > 0) check_nesting();
    print_grids();
    migrate(keep_dr);
  }

  // A restart: the levels of the checkpoint (the gas state's, just read)
  // built at once, and the rays of the checkpoint, scattered onto the base
  // level, moved down to them with the dr they had there (keep_dr, a
  // checkpoint of version >= 9; rescaled). Every ray under a refined level
  // here was on that level when the checkpoint was written (each substep
  // ends with a migration), so the rays are those of the uninterrupted
  // run; the first prep then regrids, if the hydro step did, as the
  // uninterrupted run does. Collective.
  // The parents' fgam of the last substep (TF components 5-9), which the
  // next substep's exchange_deposits weighs the deposits beyond a level
  // with, come from the checkpoint's level directory (write_levels; a
  // checkpoint without them leaves them 0), and the ghosts are filled as at
  // the end of a substep.
  void restore_levels(bool keep_dr, const std::string& dir) override {
    sync(keep_dr);
    if (finest == 0 || dir.empty()) return;
    for (int l = 0; l <= finest; ++l)
      if (!ax::VisMF::Exist(dir + "/RT_fgam_" + std::to_string(l))) return;
    for (int l = 0; l <= finest; ++l) {
      L& Ll = *levels[static_cast<std::size_t>(l)];
      ax::MultiFab p;
      ax::VisMF::Read(p, dir + "/RT_fgam_" + std::to_string(l));
      if (p.nComp() != 5 || !(p.boxArray().minimalBox() == Ll.ba.minimalBox()))
        throw std::runtime_error("amrex_rt_restore_levels: the checkpoint's fgam of level " + std::to_string(l) +
                                 " does not match the level");
      ax::MultiFab q(Ll.ba, Ll.dm, 5, 0);
      q.ParallelCopy(p, 0, 0, 5);
      for (ax::MFIter mfi(q); mfi.isValid(); ++mfi) {
        auto tf = Ll.TF.array(mfi);
        auto a = q.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
          tf(i, j, k, 5 + m) = static_cast<float>(a(i, j, k, m));
        });
      }
      Ll.TF.FillBoundary(5, 5, Ll.period);
    }
    for (int l = 1; l <= finest; ++l) fill_ghost_tf(l, 5, 5);
  }
  // The checkpoint's part of the levels next to the hydro's (the
  // directory amrex_hydro_write_levels made): every level's TF fgam, as
  // doubles (VisMF; exact). Collective.
  void write_levels(const std::string& dir) const override {
    if (finest == 0) return;
    if (ax::ParallelDescriptor::IOProcessor()) ax::UtilCreateDirectory(dir, 0755);
    ax::ParallelDescriptor::Barrier();
    for (int l = 0; l <= finest; ++l) {
      const L& Ll = *levels[static_cast<std::size_t>(l)];
      ax::MultiFab t(Ll.ba, Ll.dm, 5, 0);
      for (ax::MFIter mfi(t); mfi.isValid(); ++mfi) {
        auto a = t.array(mfi);
        auto tf = Ll.TF.const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
          a(i, j, k, m) = tf(i, j, k, 5 + m);
        });
      }
      ax::VisMF::Write(t, dir + "/RT_fgam_" + std::to_string(l));
    }
  }

  // Rays (in level-l units) onto level l, or, where level l has no grid
  // there, onto the next coarser level that has one (level 0 covers the
  // domain): a regrid can park rays where the rebuilt parent has no grid,
  // and a ray leaving a deep level moves up to 2^l + 1 of its cells, which
  // can carry it past a thin nesting margin (AMReX aborts on a particle
  // outside every box of its level: fesc512_b2.5_amr, 2026-10-17). The
  // rays that go down again do so at the next migration's collect_down.
  // Collective; the coarser levels are visited only when some rank has a
  // ray for them.
  void place_rays(int l, std::vector<RayP> rays) {
    for (int k = l;; --k) {
      std::vector<RayP> up;
      if (k > 0) {
        const L& Lk = *levels[static_cast<std::size_t>(k)];
        const int Nk = Lk.N;
        std::vector<RayP> keep;
        keep.reserve(rays.size());
        for (const RayP& r : rays) {
          const ax::IntVect iv(rrk::cell_of(r.x[0], Nk), rrk::cell_of(r.x[1], Nk), rrk::cell_of(r.x[2], Nk));
          if (Lk.ba.contains(iv))
            keep.push_back(r);
          else
            up.push_back(L::rescaled(r, 0.5));
        }
        rays.swap(keep);
      }
      levels[static_cast<std::size_t>(k)]->add_rays(rays);
      if (k == 0) break;
      Long nup = static_cast<Long>(up.size());
      ax::ParallelDescriptor::ReduceLongSum(nup);
      if (nup == 0) break;
      rays.swap(up);
    }
  }

  // amrex_split_on_entry: rays arriving on level F (in its units, their
  // radius doubled per level crossed) split while r > r_max(nside) and
  // their photons are above F's split threshold (ngam_ray32 of its last
  // substep), keeping r: the kernel's split clamps r to [r_min, r_min +
  // cells] of the new nside, which assumes a ray at most one substep past
  // its split radius and pulls a ray that arrived far past it back toward
  // its source by up to r_max(nside) - cells. Local to each rank.
  void split_on_entry(const L& F, std::vector<RayP>& rays) {
    if (!F.have_last_P || rays.empty()) return;
    rrk::RTP P = F.last_P;
    P.cells = 1 << 30;  // no clamp: the arriving radius is valid for the new nside
    std::vector<RayP> out, work;
    out.reserve(rays.size());
    work.swap(rays);
    while (!work.empty()) {
      RayP r = work.back();
      work.pop_back();
      if (r.dr < 0 && r.nside() < (1 << P.lside_max) && rrk::sum_ngam(r) > P.ngam_ray32) {
        RayP child[4];
        rrk::split(r, P, child);
        for (const RayP& c : child) work.push_back(c);
        ++F.nsplit_entry;
      } else {
        out.push_back(r);
      }
    }
    rays.swap(out);
  }

  // Rays that left a refined level go up, rays under a finer level go down
  // (collective: every level's add_rays is a Redistribute; keep_dr:
  // restore_levels)
  void migrate(bool keep_dr = false) {
    for (int l = finest; l >= 1; --l) {
      L& Ll = *levels[static_cast<std::size_t>(l)];
      std::vector<RayP> up;
      up.swap(Ll.leaving);
      place_rays(l - 1, up);
    }
    for (int l = 0; l < finest; ++l) {
      std::vector<RayP> down;
      levels[static_cast<std::size_t>(l)]->collect_down(down, keep_dr);
      levels[static_cast<std::size_t>(l)]->pc->Redistribute();  // drops the invalidated rays
      if (cfg.amrex_split_on_entry) {
        split_on_entry(*levels[static_cast<std::size_t>(l) + 1], down);
        place_rays(l + 1, down);  // a child may land outside the level's grids
      } else {
        levels[static_cast<std::size_t>(l) + 1]->add_rays(down);
      }
    }
  }

  // ---- rt_level_cells_max > 0: transport sub-cycling of the deep levels ----
  // (docs/zoom_turbulence.md section 4.4, "Deep levels"). The levels form
  // groups of equal Level::nsub (substeps per coarse substep): the levels
  // up to the one whose rays move K = rt_level_cells_max cells per coarse
  // substep are group 0 and step together exactly as the plain substep
  // (substep below) does; every deeper level is a group of its own with
  // twice its parent's substeps. A group's substep: its levels' tau and
  // casts, the deposits across its levels (exchange_deposits); then the
  // next group's two substeps (recursively), during which that group
  // receives an exact half of the parent's deposits under it in each and
  // sends its deposits beyond its grids to the parent, summed over both;
  // then the physics of this group (its parent's deposits complete), the
  // parent's covered cells taking the children's fgam averaged over the
  // finer group's substeps (a coarse ray loses what the children absorbed
  // of its deposit), the advance and the migration. Rays that leave a
  // group's top level wait (park) until the parent group's substep ends
  // (at most one parent substep late); rays enter a finer group at the
  // end of the parent's substep, when both are synchronised. With every
  // level in group 0 (K >= rt_cells_per_substep 2^finest) this is the plain
  // substep, step for step.
  std::vector<std::vector<RayP>> park;  // per level l: rays that left group top l (level l-1 units)
  std::vector<std::unique_ptr<LFab>> xup;          // per group top l: its ghost deposits, per parent cell
  std::vector<std::unique_ptr<ax::MultiFab>> xfg;  // per group top l: the sum of its fgam per parent cell
  struct Acc {
    Long sv[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, cmax[3] = {0, 0, 0};
    i128 stats[kSNstat] = {};
  };
  std::vector<Acc> acc;

  // rt_level_cells_max > 0: a level's ghost region (its rays' reach, cells
  // + 1 of its cells) must lie on the parent's grids, or the ghosts there
  // get no optical depth and the deposits there are lost: the nesting
  // margin must be at least (cells + 2) / 2 parent cells. Warns (I/O rank)
  // with the parent cells missing, once per change of the hierarchy.
  std::vector<Long> nest_warned;
  // RADRAY_RT_GRIDS: the refined levels' grids and their ranks on stderr
  // after each rebuild (a diagnostic: which rank holds which sub-region)
  void print_grids() const {
    if (!std::getenv("RADRAY_RT_GRIDS") || !ax::ParallelDescriptor::IOProcessor()) return;
    for (int l = 1; l <= finest; ++l) {
      const L& F = *levels[static_cast<std::size_t>(l)];
      std::string s;
      for (int b = 0; b < static_cast<int>(F.ba.size()); ++b) {
        const ax::Box& x = F.ba[b];
        s += " " + std::to_string(x.smallEnd(0)) + "," + std::to_string(x.smallEnd(1)) + "," +
             std::to_string(x.smallEnd(2)) + ".." + std::to_string(x.bigEnd(0)) + "," + std::to_string(x.bigEnd(1)) +
             "," + std::to_string(x.bigEnd(2)) + "@" + std::to_string(F.dm[b]);
      }
      std::fprintf(stderr, "RTGRIDS level %d:%s\n", l, s.c_str());
    }
  }
  void check_nesting() {
    // per connected region of the level (its grids that touch or overlap,
    // e.g. separate deep sub-regions): only a region whose margin is short
    // is named
    nest_warned.resize(static_cast<std::size_t>(finest) + 1, -1);
    for (int l = 2; l <= finest; ++l) {
      const L& F = *levels[static_cast<std::size_t>(l)];
      const L& P = *levels[static_cast<std::size_t>(l) - 1];
      const int nb = static_cast<int>(F.ba.size());
      ax::BoxArray g = F.ba;
      g.grow(F.ng);
      g.coarsen(2);
      std::vector<Long> mb(static_cast<std::size_t>(nb), 0);
      Long miss = 0;
      for (int b = 0; b < nb; ++b) {
        const ax::Box bx = g[b] & P.domain;
        if (bx.ok())
          for (const ax::Box& c : P.ba.complementIn(bx)) mb[static_cast<std::size_t>(b)] += c.numPts();
        miss += mb[static_cast<std::size_t>(b)];
      }
      // (overlapping grown boxes count twice: an upper bound)
      if (miss > 0 && miss != nest_warned[static_cast<std::size_t>(l)] && ax::ParallelDescriptor::IOProcessor()) {
        // the regions: grids joined when one, grown by a cell, meets the other
        std::vector<int> reg(static_cast<std::size_t>(nb));
        for (int b = 0; b < nb; ++b) reg[static_cast<std::size_t>(b)] = b;
        auto root = [&](int b) {
          while (reg[static_cast<std::size_t>(b)] != b) b = reg[static_cast<std::size_t>(b)];
          return b;
        };
        for (int a = 0; a < nb; ++a)
          for (int b = a + 1; b < nb; ++b)
            if (ax::grow(F.ba[a], 1).intersects(F.ba[b])) {
              const int ra = root(a), rb = root(b);
              if (ra != rb) reg[static_cast<std::size_t>(std::max(ra, rb))] = std::min(ra, rb);
            }
        std::vector<int> roots;
        for (int b = 0; b < nb; ++b)
          if (root(b) == b) roots.push_back(b);
        for (std::size_t q = 0; q < roots.size(); ++q) {
          Long m = 0;
          ax::Box hull;
          for (int b = 0; b < nb; ++b)
            if (root(b) == roots[q]) {
              m += mb[static_cast<std::size_t>(b)];
              hull = hull.ok() ? ax::minBox(hull, F.ba[b]) : F.ba[b];
            }
          if (m == 0) continue;
          char where[160] = "";
          if (roots.size() > 1)
            std::snprintf(where, sizeof where, " (region %zu of %zu, cells %d,%d,%d..%d,%d,%d)", q + 1, roots.size(),
                          hull.smallEnd(0), hull.smallEnd(1), hull.smallEnd(2), hull.bigEnd(0), hull.bigEnd(1),
                          hull.bigEnd(2));
          std::fprintf(stderr,
                       " rt_level_cells_max: level %d's ghost region%s (%d cells: rays moving %d cells per substep) "
                       "reaches up to %lld cells of level %d outside its grids; the nesting margin should be at least "
                       "%d cells of level %d (photons deposited there are lost)\n",
                       l, where, F.ng, F.cells, static_cast<long long>(m), l - 1, (F.ng + 1) / 2, l - 1);
        }
      }
      nest_warned[static_cast<std::size_t>(l)] = miss;
    }
  }

  int group_hi(int lo) const {
    int hi = lo;
    while (hi < finest && levels[static_cast<std::size_t>(hi) + 1]->nsub == levels[static_cast<std::size_t>(lo)]->nsub) ++hi;
    return hi;
  }
  // place_rays restricted to the levels lo.. of a group: rays outside level
  // lo (lo > 0) are parked for the parent group (in level lo-1's units).
  // With lo = 0, place_rays. Collective.
  void place_rays_group(int l, std::vector<RayP> rays, int lo) {
    for (int k = l;; --k) {
      std::vector<RayP> up;
      if (k > 0) {
        const L& Lk = *levels[static_cast<std::size_t>(k)];
        const int Nk = Lk.N;
        std::vector<RayP> keep;
        keep.reserve(rays.size());
        for (const RayP& r : rays) {
          const ax::IntVect iv(rrk::cell_of(r.x[0], Nk), rrk::cell_of(r.x[1], Nk), rrk::cell_of(r.x[2], Nk));
          if (Lk.ba.contains(iv))
            keep.push_back(r);
          else
            up.push_back(L::rescaled(r, 0.5));
        }
        rays.swap(keep);
      }
      levels[static_cast<std::size_t>(k)]->add_rays(rays);
      if (k == 0) break;
      Long nup = static_cast<Long>(up.size());
      ax::ParallelDescriptor::ReduceLongSum(nup);
      if (nup == 0) break;
      if (k == lo) {
        auto& pk = park[static_cast<std::size_t>(lo)];
        pk.insert(pk.end(), up.begin(), up.end());
        break;
      }
      rays.swap(up);
    }
  }
  // Group top l's ghost deposits outside its grids, summed per parent cell
  // (int64, exact) into xup[l] (exchange_deposits' first part)
  void up_collect(int l) {
    L& F = *levels[static_cast<std::size_t>(l)];
    constexpr int ND = rrk::kNdep;
    LFab& up = *xup[static_cast<std::size_t>(l)];
    for (ax::MFIter mfi(up); mfi.isValid(); ++mfi) {
      auto u = up.array(mfi);
      auto a = F.A.const_array(mfi);
      auto inp = F.in_patch->const_array(mfi);
      const ax::Box gbx = ax::grow(F.ba[mfi.index()], F.ng);
      ax::ParallelForOMP(mfi.validbox(), ND, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        Long sum = 0;
        for (int kk = 0; kk < 2; ++kk)
          for (int jj = 0; jj < 2; ++jj)
            for (int ii = 0; ii < 2; ++ii) {
              const int fi = 2 * i + ii, fj = 2 * j + jj, fk = 2 * k + kk;
              if (!gbx.contains(ax::IntVect(fi, fj, fk)) || inp(fi, fj, fk)) continue;
              sum += a(fi, fj, fk, m);
            }
        u(i, j, k, m) += sum;
      });
    }
  }
  // xup[l] into the parent's deposits, weighted as exchange_deposits does
  // (the parent's fgam of its previous substep, amrex_ghost_rule)
  void up_apply(int l) {
    L& F = *levels[static_cast<std::size_t>(l)];
    L& P = *levels[static_cast<std::size_t>(l) - 1];
    constexpr int ND = rrk::kNdep;
    LFab tot(P.ba, P.dm, ND, 0);
    tot.setVal(0);
    tot.ParallelCopy(*xup[static_cast<std::size_t>(l)], 0, 0, ND, 0, 0, P.period, ax::FabArrayBase::ADD);
    (void)F;
    const int rule = cfg.amrex_ghost_rule;
    for (ax::MFIter mfi(P.A); mfi.isValid(); ++mfi) {
      auto pa = P.A.array(mfi);
      auto t = tot.const_array(mfi);
      auto tf = P.TF.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        if (rule == 3) {
          double w[5], wn = 0, n = 0;
          for (int g = 0; g < 5; ++g) {
            const double f = std::min(1.0, std::max(0.0, static_cast<double>(tf(i, j, k, 5 + g))));
            w[g] = 1.0 / (1.0 + std::sqrt(f));
            wn += w[g] * static_cast<double>(t(i, j, k, g));
            n += static_cast<double>(t(i, j, k, g));
          }
          const double wdx = n > 0 ? wn / n : 0.5;
          for (int m = 0; m < ND; ++m) {
            const double wm = m < 5 ? w[m] : (m < 10 ? w[m - 5] : wdx);
            pa(i, j, k, m) += static_cast<Long>(std::llround(static_cast<double>(t(i, j, k, m)) * wm / 8));
          }
        } else {
          const Long d = rule == 2 ? 16 : 8;
          for (int m = 0; m < ND; ++m) {
            const Long v = t(i, j, k, m);
            pa(i, j, k, m) += (v + (v >= 0 ? d / 2 : -(d / 2))) / d;
          }
        }
      });
    }
  }
  // Group top l's share j of r of the parent's deposits under it: the
  // parent's value v of every covered cell split exactly (floor((j+1) v / r)
  // - floor(j v / r): the r shares sum to v)
  void down_share(int l, int j, int r) {
    L& F = *levels[static_cast<std::size_t>(l)];
    L& P = *levels[static_cast<std::size_t>(l) - 1];
    constexpr int ND = rrk::kNdep;
    const ax::BoxArray cba = ax::coarsen(F.ba, 2);
    LFab down(cba, F.dm, ND, 0);
    down.ParallelCopy(P.A, 0, 0, ND, 0, 0, P.period);
    for (ax::MFIter mfi(F.A); mfi.isValid(); ++mfi) {
      auto a = F.A.array(mfi);
      auto d = down.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), ND, [=] AMREX_GPU_DEVICE(int i, int j2, int k, int m) {
        const __int128 v = d(i >> 1, j2 >> 1, k >> 1, m);
        auto fdiv = [](__int128 x, int q) -> __int128 { return x >= 0 ? x / q : -((-x + q - 1) / q); };
        a(i, j2, k, m) += static_cast<Long>(fdiv(v * (j + 1), r) - fdiv(v * j, r));
      });
    }
  }
  // Group top l's fgam of this substep, summed over the 8 children of each
  // parent cell, added into xfg[l]
  void fg_collect(int l) {
    L& F = *levels[static_cast<std::size_t>(l)];
    ax::MultiFab& fg = *xfg[static_cast<std::size_t>(l)];
    for (ax::MFIter mfi(fg); mfi.isValid(); ++mfi) {
      auto f = F.TF.const_array(mfi);
      auto a = fg.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        double sum = 0;
        for (int kk = 0; kk < 2; ++kk)
          for (int jj = 0; jj < 2; ++jj)
            for (int ii = 0; ii < 2; ++ii) sum += f(2 * i + ii, 2 * j + jj, 2 * k + kk, 5 + m);
        a(i, j, k, m) += sum;
      });
    }
  }
  // The parent's covered cells take the children's fgam averaged over the
  // 8 children and the r substeps (each substep received an equal share of
  // the parent's deposit, so the parent's ray loses what they absorbed)
  void fg_apply(int l, int r) {
    L& P = *levels[static_cast<std::size_t>(l) - 1];
    const ax::MultiFab& fg = *xfg[static_cast<std::size_t>(l)];
    FFab Fc(fg.boxArray(), fg.DistributionMap(), 5, 0);
    const double inv = 1.0 / (8.0 * r);
    for (ax::MFIter mfi(Fc); mfi.isValid(); ++mfi) {
      auto a = Fc.array(mfi);
      auto f = fg.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        a(i, j, k, m) = static_cast<float>(f(i, j, k, m) * inv);
      });
    }
    FFab Pf(P.ba, P.dm, 5, 0);
    Pf.setVal(0.0f);
    Pf.ParallelCopy(Fc, 0, 0, 5, 0, 0, P.period);
    for (ax::MFIter mfi(P.TF); mfi.isValid(); ++mfi) {
      auto tf = P.TF.array(mfi);
      auto f = Pf.const_array(mfi);
      auto cov = P.covered->const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        if (cov(i, j, k)) tf(i, j, k, 5 + m) = f(i, j, k, m);
      });
    }
    P.TF.FillBoundary(5, 5, P.period);
  }
  // The end of a group's substep: rays parked by the finer group go onto
  // this group, rays leaving its levels up (those leaving its top parked
  // for the parent group), rays under a finer level down (into the finer
  // group too: it is synchronised now). With lo = 0 and no finer group,
  // migrate(). Collective.
  void migrate_group(int lo, int hi, bool finer) {
    if (finer) {
      std::vector<RayP> v;
      v.swap(park[static_cast<std::size_t>(hi) + 1]);
      place_rays_group(hi, std::move(v), lo);
    }
    for (int l = hi; l > lo; --l) {
      std::vector<RayP> up;
      up.swap(levels[static_cast<std::size_t>(l)]->leaving);
      place_rays_group(l - 1, std::move(up), lo);
    }
    if (lo > 0) {
      auto& lv = levels[static_cast<std::size_t>(lo)]->leaving;
      auto& pk = park[static_cast<std::size_t>(lo)];
      pk.insert(pk.end(), lv.begin(), lv.end());
      lv.clear();
    }
    const int top = finer ? hi : hi - 1;
    for (int l = lo; l <= top; ++l) {
      std::vector<RayP> down;
      levels[static_cast<std::size_t>(l)]->collect_down(down);
      levels[static_cast<std::size_t>(l)]->pc->Redistribute();
      if (cfg.amrex_split_on_entry) {
        split_on_entry(*levels[static_cast<std::size_t>(l) + 1], down);
        place_rays_group(l + 1, std::move(down), lo);
      } else {
        levels[static_cast<std::size_t>(l) + 1]->add_rays(down);
      }
    }
    // A ray that entered the finer group's top level may already lie inside
    // a still finer level (K >= 4, or a thin margin: it crossed more than
    // the margin in one substep). The finer groups are synchronised with
    // this one here, so it continues down now, as the plain migration does;
    // left where it was, it waited a substep on the coarser level, and a
    // restart, which places the rays by position, differed. Collective; the
    // levels below are visited only while some rank has a ray to move.
    if (finer)
      for (int l = hi + 1; l < finest; ++l) {
        std::vector<RayP> down;
        levels[static_cast<std::size_t>(l)]->collect_down(down);
        Long nd = static_cast<Long>(down.size());
        ax::ParallelDescriptor::ReduceLongSum(nd);
        if (nd == 0) break;
        levels[static_cast<std::size_t>(l)]->pc->Redistribute();
        if (cfg.amrex_split_on_entry) {
          split_on_entry(*levels[static_cast<std::size_t>(l) + 1], down);
          place_rays_group(l + 1, std::move(down), lo);
        } else {
          levels[static_cast<std::size_t>(l) + 1]->add_rays(down);
        }
      }
  }
  // One substep of the group whose top level is lo (share j of r of its
  // parent's substep), the finer groups inside it
  void run_group(Simulation& s, int lo, int j, int r) {
    const int hi = group_hi(lo);
    const bool finer = hi < finest;
    for (int l = lo; l <= hi; ++l) levels[static_cast<std::size_t>(l)]->substep_tau(s);
    for (int l = std::max(lo, 1); l <= hi; ++l) fill_ghost_tf(l, 0, 5);  // (the parent's tau is current)
    for (int l = lo; l <= hi; ++l) levels[static_cast<std::size_t>(l)]->substep_cast(s);
    if (lo > 0) {
      up_collect(lo);
      down_share(lo, j, r);
    }
    for (int l = hi; l > lo; --l) exchange_deposits(l);
    int rf = 1;
    if (finer) {
      const int f = hi + 1;
      L& F = *levels[static_cast<std::size_t>(f)];
      rf = F.nsub / levels[static_cast<std::size_t>(hi)]->nsub;
      ax::BoxArray gba = F.ba;
      gba.grow(F.ng);
      gba.coarsen(2);
      xup[static_cast<std::size_t>(f)] = std::make_unique<LFab>(gba, F.dm, rrk::kNdep, 0);
      xup[static_cast<std::size_t>(f)]->setVal(0);
      xfg[static_cast<std::size_t>(f)] = std::make_unique<ax::MultiFab>(ax::coarsen(F.ba, 2), F.dm, 5, 0);
      xfg[static_cast<std::size_t>(f)]->setVal(0.0);
      for (int jj = 0; jj < rf; ++jj) run_group(s, f, jj, rf);
      up_apply(f);
    }
    for (int l = lo; l <= hi; ++l) {
      L& Ll = *levels[static_cast<std::size_t>(l)];
      if (finer) Ll.tp4 = now();  // (the timers: the finer groups' substeps are not this level's physics)
      Ll.substep_phys(s);
    }
    if (lo > 0) fg_collect(lo);
    if (finer) fg_apply(hi + 1, rf);
    for (int l = hi; l > lo; --l) fill_covered_fgam(l);
    for (int l = std::max(lo, 1); l <= hi; ++l) fill_ghost_tf(l, 5, 5);  // (lo > 0: the parent's previous fgam)
    for (int l = lo; l <= hi; ++l) {
      L& Ll = *levels[static_cast<std::size_t>(l)];
      Ll.substep_advance(s);
      Acc& a = acc[static_cast<std::size_t>(l)];
      for (int q = 0; q < 9; ++q) a.sv[q] = q == 5 ? Ll.sv_loc[q] : a.sv[q] + Ll.sv_loc[q];
      for (int q = 0; q < 3; ++q) a.cmax[q] = std::max(a.cmax[q], Ll.cmax_loc[q]);
      for (int q = 0; q < kSNstat; ++q) a.stats[q] += Ll.stats_loc[q];
    }
    migrate_group(lo, hi, finer);
    if (finer) {
      xup[static_cast<std::size_t>(hi) + 1].reset();
      xfg[static_cast<std::size_t>(hi) + 1].reset();
    }
  }
  void substep_sub(Simulation& s) {
    const std::size_t nl = static_cast<std::size_t>(finest) + 1;
    park.assign(nl, {});
    xup.clear();
    xup.resize(nl);
    xfg.clear();
    xfg.resize(nl);
    acc.assign(nl, Acc{});
    run_group(s, 0, 0, 1);
    for (std::size_t l = 1; l < nl; ++l)
      if (!park[l].empty()) throw std::runtime_error("rt_level_cells_max: parked rays left after the coarse substep");
    // the levels' statistics: counts summed over a level's substeps, the
    // live rays of its last, the instantaneous rates and cell counts
    // averaged over its substeps
    Long sv[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, cmax[3] = {0, 0, 0};
    i128 stats[kSNstat] = {};
    // (the averages: summed over the ranks first, then divided, on the I/O
    // rank only, so they do not depend on the rank count)
    const bool io = ax::ParallelDescriptor::IOProcessor();
    for (std::size_t l = 0; l < nl; ++l) {
      Acc a = acc[l];
      const int n = levels[l]->nsub;
      if (n > 1) {
        Long v[2] = {a.sv[6], a.sv[7]};
        ax::ParallelDescriptor::ReduceLongSum(v, 2);
        a.sv[6] = io ? v[0] / n : 0;
        a.sv[7] = io ? v[1] / n : 0;
        allreduce_i128(a.stats + kSGamma, kSDtau - kSGamma);
        for (int q = kSGamma; q < kSDtau; ++q) a.stats[q] = io ? a.stats[q] / n : 0;
      }
      for (int q = 0; q < 9; ++q) sv[q] += a.sv[q];
      for (int q = 0; q < 3; ++q) cmax[q] = std::max(cmax[q], a.cmax[q]);
      for (int q = 0; q < kSNstat; ++q) stats[q] += a.stats[q];
    }
    L::publish_stats(s, sv, cmax, stats);
    debug_sums("substep_sub");
  }

  // The ghost cells of a refined level that lie outside its grids take the
  // parent's values of TF components [c0, c0 + nc): the optical depth per
  // cell halves with the cell size (comps 0-4), and fgam, the fraction of a
  // cell's deposit it transmits (rt_cell.hpp photo_cell_finish; cast_3
  // takes 1 - fgam of the deposit), is sqrt(fgam) for a half cell (5-9).
  // A ray about to leave the level
  // sees the parent's gas there; its deposits beyond the level go to the
  // parent (exchange_deposits). Collective.
  void fill_ghost_tf(int l, int c0, int nc) {
    L& F = *levels[static_cast<std::size_t>(l)];
    L& P = *levels[static_cast<std::size_t>(l) - 1];
    ax::BoxArray gba = F.ba;
    gba.grow(F.ng);
    gba.coarsen(2);
    FFab Pc(gba, F.dm, nc, 0);
    Pc.ParallelCopy(P.TF, c0, 0, nc, 0, 0, P.period);
    for (ax::MFIter mfi(F.TF); mfi.isValid(); ++mfi) {
      auto tf = F.TF.array(mfi);
      auto pc_ = Pc.const_array(mfi);
      auto inp = F.in_patch->const_array(mfi);
      const ax::Box gbx = ax::grow(mfi.validbox(), F.ng);
      const bool tau = c0 == 0;
      const bool parent_fgam = cfg.amrex_ghost_rule == 1;  // the ray loses what the parent absorbs
      ax::ParallelForOMP(gbx, nc, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        if (inp(i, j, k)) return;
        const float v = pc_(i >> 1, j >> 1, k >> 1, m);
        tf(i, j, k, c0 + m) = tau ? 0.5f * v
                                  : (parent_fgam ? v : static_cast<float>(std::sqrt(static_cast<double>(v))));
      });
    }
    // rt_absorb_diag: with the parent's fgam its class code (the cells a
    // ray leaving the level crosses are the parent's)
    if (c0 == 5 && cfg.rt_absorb_diag && F.dg_ready && P.dg_ready) {
      FFab Dc(gba, F.dm, 1, 0);
      Dc.setVal(-1.0f);
      Dc.ParallelCopy(P.DG, 0, 0, 1, 0, 0, P.period);
      for (ax::MFIter mfi(F.DG); mfi.isValid(); ++mfi) {
        auto dg = F.DG.array(mfi);
        auto dc = Dc.const_array(mfi);
        auto inp = F.in_patch->const_array(mfi);
        ax::ParallelForOMP(ax::grow(mfi.validbox(), F.ng), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          if (!inp(i, j, k)) dg(i, j, k) = dc(i >> 1, j >> 1, k >> 1);
        });
      }
    }
  }

  // The parent's cells under a refined level take the mean of their 8
  // children's fgam (TF components 5-9, this substep's physics), so that a
  // parent ray crossing a covered cell in cast_3 loses what the children
  // absorb of the deposit it gave them (each child takes the parent's value
  // per volume, exchange_deposits, and absorbs 1 - fgam of it). Without
  // this, the covered cells kept the fgam of the last average_down (one
  // step old): rays entering the refined level through gas ionised since
  // then lost too many photons. Collective.
  void fill_covered_fgam(int l) {
    L& F = *levels[static_cast<std::size_t>(l)];
    L& P = *levels[static_cast<std::size_t>(l) - 1];
    const ax::BoxArray cba = ax::coarsen(F.ba, 2);
    FFab Fc(cba, F.dm, 5, 0);
    for (ax::MFIter mfi(Fc); mfi.isValid(); ++mfi) {
      auto f = F.TF.const_array(mfi);
      auto a = Fc.array(mfi);
      ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        double sum = 0;
        for (int kk = 0; kk < 2; ++kk)
          for (int jj = 0; jj < 2; ++jj)
            for (int ii = 0; ii < 2; ++ii) sum += f(2 * i + ii, 2 * j + jj, 2 * k + kk, 5 + m);
        a(i, j, k, m) = static_cast<float>(sum / 8);
      });
    }
    FFab Pf(P.ba, P.dm, 5, 0);
    Pf.setVal(0.0f);
    Pf.ParallelCopy(Fc, 0, 0, 5, 0, 0, P.period);
    for (ax::MFIter mfi(P.TF); mfi.isValid(); ++mfi) {
      auto tf = P.TF.array(mfi);
      auto f = Pf.const_array(mfi);
      auto cov = P.covered->const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), 5, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        if (cov(i, j, k)) tf(i, j, k, 5 + m) = f(i, j, k, m);
      });
    }
    P.TF.FillBoundary(5, 5, P.period);  // the level's ghosts, as after its physics
  }

  // The deposits of a refined level's rays beyond its grids (in its ghost
  // cells outside the level) summed into the parent's cells, and the
  // parent's deposits under the level (rays that entered it from outside)
  // given to the 8 children. The deposits are per <nH> and RT cell volume
  // (ray_source, photo_cell: photons / vol_rt / nH_avg), so a parent cell
  // takes the sum of its 8 fine ghost cells divided by 8 (photons add,
  // the volume is 8x), and each child takes the parent's value as it is
  // (an eighth of the photons in an eighth of the volume). After both
  // levels' SumBoundary. Collective.
  void exchange_deposits(int l) {
    L& F = *levels[static_cast<std::size_t>(l)];
    L& P = *levels[static_cast<std::size_t>(l) - 1];
    constexpr int ND = rrk::kNdep;
    // fine ghosts outside the level -> parent cells. Each fine box sums its
    // ghost deposits per parent cell exactly (int64); the partial sums of
    // the boxes are added in the parent, and only then divided (or
    // weighted) and rounded, once per parent cell: rounding each box's
    // partial sum made the result depend on where the fine level's box
    // boundaries fall, i.e. on the rank count (AMReX chops the fine grids
    // by it; docs/stage_f.md section 3)
    ax::BoxArray gba = F.ba;
    gba.grow(F.ng);
    gba.coarsen(2);
    LFab up(gba, F.dm, ND, 0);
    for (ax::MFIter mfi(up); mfi.isValid(); ++mfi) {
      auto u = up.array(mfi);
      auto a = F.A.const_array(mfi);
      auto inp = F.in_patch->const_array(mfi);
      const ax::Box gbx = ax::grow(ax::refine(mfi.validbox(), 2), 0) & ax::grow(F.ba[mfi.index()], F.ng);
      ax::ParallelForOMP(mfi.validbox(), ND, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        Long sum = 0;
        for (int kk = 0; kk < 2; ++kk)
          for (int jj = 0; jj < 2; ++jj)
            for (int ii = 0; ii < 2; ++ii) {
              const int fi = 2 * i + ii, fj = 2 * j + jj, fk = 2 * k + kk;
              if (!gbx.contains(ax::IntVect(fi, fj, fk)) || inp(fi, fj, fk)) continue;
              sum += a(fi, fj, fk, m);
            }
        u(i, j, k, m) = sum;
      });
    }
    LFab tot(P.ba, P.dm, ND, 0);
    tot.setVal(0);
    tot.ParallelCopy(up, 0, 0, ND, 0, 0, P.period, ax::FabArrayBase::ADD);
    const int rule = cfg.amrex_ghost_rule;
    for (ax::MFIter mfi(P.A); mfi.isValid(); ++mfi) {
      auto pa = P.A.array(mfi);
      auto t = tot.const_array(mfi);
      auto tf = P.TF.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        if (rule == 3) {
          // conserve: weight w = 1/(1 + sqrt(fgam)) per frequency group
          // (fgam: this parent cell's transmitted fraction of the previous
          // substep), so that the parent absorbs (1 - fgam) w = 1 - sqrt(fgam)
          // of the deposit, what the ray loses in the ghost cell (its ghost
          // fgam is sqrt(fgam)): w -> 1/2 in thin gas, -> 1 in thick gas. The
          // direction components (dx sum(ngam)) take the photon-weighted mean
          // of the groups' w.
          double w[5], wn = 0, n = 0;
          for (int g = 0; g < 5; ++g) {
            const double f = std::min(1.0, std::max(0.0, static_cast<double>(tf(i, j, k, 5 + g))));
            w[g] = 1.0 / (1.0 + std::sqrt(f));
            wn += w[g] * static_cast<double>(t(i, j, k, g));
            n += static_cast<double>(t(i, j, k, g));
          }
          const double wdx = n > 0 ? wn / n : 0.5;
          for (int m = 0; m < ND; ++m) {
            const double wm = m < 5 ? w[m] : (m < 10 ? w[m - 5] : wdx);
            pa(i, j, k, m) += static_cast<Long>(std::llround(static_cast<double>(t(i, j, k, m)) * wm / 8));
          }
        } else {
          // sqrt and parent: per the parent's volume (/8); half: and half the path (/16)
          const Long d = rule == 2 ? 16 : 8;
          for (int m = 0; m < ND; ++m) {
            const Long v = t(i, j, k, m);
            pa(i, j, k, m) += (v + (v >= 0 ? d / 2 : -(d / 2))) / d;
          }
        }
      });
    }
    // parent cells under the level -> the children
    const ax::BoxArray cba = ax::coarsen(F.ba, 2);
    LFab down(cba, F.dm, ND, 0);
    down.ParallelCopy(P.A, 0, 0, ND, 0, 0, P.period);
    for (ax::MFIter mfi(F.A); mfi.isValid(); ++mfi) {
      auto a = F.A.array(mfi);
      auto d = down.const_array(mfi);
      ax::ParallelForOMP(mfi.validbox(), ND, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
        a(i, j, k, m) += d(i >> 1, j >> 1, k >> 1, m);  // per the child's volume: the parent's value
      });
    }
    // the parent's cells under the level keep their copy only as a
    // diagnostic (no physics there; averaged over after the step)
  }

  // The finer levels' cells and gas averaged down onto their parents
  // (plain averages of the 8 children of every covered cell, in double,
  // rounded once), finest first
  void average_down() {
    for (int l = finest; l >= 1; --l) {
      L& F = *levels[static_cast<std::size_t>(l)];
      L& P = *levels[static_cast<std::size_t>(l) - 1];
      // the fine cells as floats, averaged onto the coarse grid of the fine
      // boxes, then copied onto the parent's cells where covered
      FFab Ff(F.ba, F.dm, NC, 0);
      for (ax::MFIter mfi(F.C); mfi.isValid(); ++mfi) {
        auto c = F.C.const_array(mfi);
        auto f = Ff.array(mfi);
        ax::ParallelForOMP(mfi.validbox(), NC, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
          f(i, j, k, m) = cf(c, i, j, k, m);
        });
      }
      const ax::BoxArray cba = ax::coarsen(F.ba, 2);
      FFab Fc(cba, F.dm, NC, 0);
      for (ax::MFIter mfi(Fc); mfi.isValid(); ++mfi) {
        auto f = Ff.const_array(mfi);
        auto a = Fc.array(mfi);
        ax::ParallelForOMP(mfi.validbox(), NC, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
          double sum = 0;
          for (int kk = 0; kk < 2; ++kk)
            for (int jj = 0; jj < 2; ++jj)
              for (int ii = 0; ii < 2; ++ii) sum += f(2 * i + ii, 2 * j + jj, 2 * k + kk, m);
          a(i, j, k, m) = static_cast<float>(sum / 8);
        });
      }
      FFab Pf(P.ba, P.dm, NC, 0);
      Pf.setVal(0.0f);
      Pf.ParallelCopy(Fc, 0, 0, NC, 0, 0, P.period);
      for (ax::MFIter mfi(P.C); mfi.isValid(); ++mfi) {
        auto c = P.C.array(mfi);
        auto f = Pf.const_array(mfi);
        auto cov = P.covered->const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          if (!cov(i, j, k)) return;
          float* dp = reinterpret_cast<float*>(&c(i, j, k));
          for (int m = 0; m < NC; ++m) dp[m] = f(i, j, k, m);
        });
      }
      // the gas state of the parent: the averaged u, w, e
      gs::FFab& G = P.state_G();
      for (ax::MFIter mfi(G); mfi.isValid(); ++mfi) {
        auto g = G.array(mfi);
        auto c = P.C.const_array(mfi);
        auto cov = P.covered->const_array(mfi);
        ax::ParallelForOMP(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          if (!cov(i, j, k)) return;
          const RTCell& d = c(i, j, k);
          for (int m = 0; m < 5; ++m) g(i, j, k, gs::kU + m) = d.u[m];
          for (int m = 0; m < 4; ++m) g(i, j, k, gs::kW + m) = d.w[m];
          g(i, j, k, gs::kE) = d.e;
        });
      }
    }
  }

  void prep(Simulation& s) override {
    sync();
    for (auto& l : levels) l->prep(s);
    place_sources(s);
    if (cfg.rt_absorb_diag) absdiag::prep(s);
    for (auto& l : levels) l->check_cells("after prep");
  }

  // The sources of the cells covered by a finer level, on the finest level
  // covering their positions: a covered base cell's Luv and sfr (the host
  // arrays, every rank) are shared among its sources in proportion to
  // their L (one source per cell in practice), each going to the finest
  // cell holding it; the base cells themselves emit nothing there (prep)
  void place_sources(Simulation& s) {
    if (finest == 0 || s.rt_sources.empty()) return;
    const int N0 = base().N;
    const RTGrid& G = s.rt;
    // the sum of L per covered base cell
    std::unordered_map<std::int64_t, double> lsum;
    auto cell0 = [&](const Simulation::RTSource& q, int c[3]) {
      for (int d = 0; d < 3; ++d) c[d] = rrk::cell_of(q.x[d], N0);
      return c[0] + static_cast<std::int64_t>(N0) * (c[1] + static_cast<std::int64_t>(N0) * c[2]);
    };
    for (const auto& q : s.rt_sources) {
      if (!(q.L > 0)) continue;
      int c[3];
      lsum[cell0(q, c)] += q.L;
    }
    for (const auto& q : s.rt_sources) {
      if (!(q.L > 0)) continue;
      int c[3];
      const std::int64_t gc = cell0(q, c);
      // the finest level whose grids hold the source's cell
      int lev = 0;
      for (int l = 1; l <= finest; ++l) {
        int cl[3];
        for (int d = 0; d < 3; ++d) cl[d] = rrk::cell_of(q.x[d] * (1 << l), N0 << l);
        if (levels[static_cast<std::size_t>(l)]->ba.contains(ax::IntVect(cl[0], cl[1], cl[2])))
          lev = l;
        else
          break;
      }
      if (lev == 0) continue;  // the base cell emits as before
      const double share = q.L / lsum[gc];
      // the cell's Luv and sfr from calc_halo's sparse list (the ranks other
      // than 0 hold no dense Luv / sfr with amrex_state = 1); 0 if absent,
      // as the dense grid
      float gLuv = 0.0f, gsfr = 0.0f;
      const auto it = std::lower_bound(G.src_cell.begin(), G.src_cell.end(), gc);
      if (it != G.src_cell.end() && *it == gc) {
        const std::size_t n = static_cast<std::size_t>(it - G.src_cell.begin());
        gLuv = G.src_Luv[n];
        gsfr = G.src_sfr[n];
      }
      const float Luv = static_cast<float>(static_cast<double>(gLuv) * share);
      const float sfr = static_cast<float>(static_cast<double>(gsfr) * share);
      L& Ll = *levels[static_cast<std::size_t>(lev)];
      int cl[3];
      for (int d = 0; d < 3; ++d) cl[d] = rrk::cell_of(q.x[d] * (1 << lev), N0 << lev);
      const ax::IntVect iv(cl[0], cl[1], cl[2]);
      for (ax::MFIter mfi(Ll.C); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) continue;
        RTCell& d = Ll.C.array(mfi)(cl[0], cl[1], cl[2]);
        d.Luv = static_cast<float>(d.Luv + Luv);
        d.sfr = static_cast<float>(d.sfr + sfr);
        break;
      }
    }
  }
  // RADRAY_RT_LEVEL_DEBUG=N: order- and layout-independent checksums of
  // every level's cells, optical depths and fgam (TF), deposits (A; valid
  // cells only) and rays, printed by the I/O rank after each phase of a
  // substep (the first divergence between two rank counts). Collective.
  static std::uint64_t mix64(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }
  // (=N: from the global substep N on)
  const char* level_debug = std::getenv("RADRAY_RT_LEVEL_DEBUG");
  void debug_sums(const char* where) {
    if (!level_debug || base().substep_count < std::atoll(level_debug)) return;
    for (int l = 0; l <= finest; ++l) {
      L& Ll = *levels[static_cast<std::size_t>(l)];
      unsigned long long cs[5] = {0, 0, 0, 0, 0};
      const std::uint64_t NN = static_cast<std::uint64_t>(Ll.N);
      typename Enc::Ctx ectx = Enc::make_ctx(Ll.N, Ll.substep_count);
      for (ax::MFIter mfi(Ll.C); mfi.isValid(); ++mfi) {
        auto c = Ll.C.const_array(mfi);
        auto tf = Ll.TF.const_array(mfi);
        auto a = Ll.A.const_array(mfi);
        ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
          const std::uint64_t cell =
              static_cast<std::uint64_t>(i) + NN * (static_cast<std::uint64_t>(j) + NN * static_cast<std::uint64_t>(k));
          std::uint32_t w[NC];
          std::memcpy(w, &c(i, j, k), sizeof w);
          for (int m = 0; m < NC; ++m) cs[0] += mix64((cell * 64 + static_cast<std::uint64_t>(m)) * 0x100000000ULL + w[m]);
          for (int m = 0; m < 10; ++m) {
            std::uint32_t b;
            const float v = tf(i, j, k, m);
            std::memcpy(&b, &v, 4);
            cs[1] += mix64((cell * 64 + static_cast<std::uint64_t>(m)) * 0x100000000ULL + b);
          }
          for (int m = 0; m < rrk::kNdep; ++m)
            cs[2] += mix64(cell * 64 + static_cast<std::uint64_t>(m) + mix64(static_cast<std::uint64_t>(a(i, j, k, m))));
        });
        auto hray = [&](const RayP& r) {
          std::uint64_t w[10];
          std::memcpy(w, &r, sizeof w);
          std::uint64_t h = 0;
          for (int m = 0; m < 10; ++m) h = mix64(h ^ w[m]);
          cs[3] += h;
          cs[4] += 1;
        };
        auto& pt = Ll.pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
        const PTD p = pt.getParticleTileData();
        for (int n = 0; n < static_cast<int>(pt.numParticles()); ++n) {
          if (!ax::ParticleIDWrapper(p.m_idcpu[n]).is_valid()) continue;
          hray(Enc::load(p, n, ectx));
        }
        // between the cast and the write-back the rays live in the scratch
        const BoxScratch& S = Ll.scratch[static_cast<std::size_t>(mfi.LocalIndex())];
        for (Long n = 0; n < static_cast<Long>(S.out.size()); ++n) hray(S.out[static_cast<std::size_t>(n)]);
      }
      if (const char* dd = std::getenv("RADRAY_RT_LEVEL_DUMP"); dd && Ll.substep_count == std::atoll(dd)) {
        // the level's TF and rays, one file per rank (sort and compare offline)
        const std::string fn = std::string("rtlev_") + where + "_l" + std::to_string(l) + "_r" +
                               std::to_string(ax::ParallelDescriptor::MyProc()) + ".txt";
        FILE* f = std::fopen(fn.c_str(), "w");
        for (ax::MFIter mfi(Ll.C); mfi.isValid(); ++mfi) {
          auto tf = Ll.TF.const_array(mfi);
          ax::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
            std::fprintf(f, "TF %d %d %d", i, j, k);
            for (int m = 0; m < 10; ++m) std::fprintf(f, " %a", static_cast<double>(tf(i, j, k, m)));
            std::fprintf(f, "\n");
          });
          auto& pt = Ll.pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex());
          const PTD p = pt.getParticleTileData();
          for (int n = 0; n < static_cast<int>(pt.numParticles()); ++n) {
            if (!ax::ParticleIDWrapper(p.m_idcpu[n]).is_valid()) continue;
            const RayP r = Enc::load(p, n, ectx);
            std::fprintf(f, "RAY %d %lld %a %a %a %a %a %a %a %a", r.nside(), static_cast<long long>(r.ipix()), r.r, r.dr, r.x[0], r.x[1], r.x[2],
                         r.dx[0], r.dx[1], r.dx[2]);
            for (int m = 0; m < 5; ++m) std::fprintf(f, " %a %a", r.nu[m], r.ngam[m]);
            std::fprintf(f, "\n");
          }
        }
        std::fclose(f);
      }
      ax::ParallelDescriptor::ReduceLongSum(reinterpret_cast<Long*>(cs), 5);
      if (ax::ParallelDescriptor::IOProcessor())
        std::fprintf(stderr, "RTLEV %lld %s l%d C %llx TF %llx A %llx rays %llx n %llu\n",
                     static_cast<long long>(Ll.substep_count), where, l, cs[0], cs[1], cs[2], cs[3], cs[4]);
    }
  }
  void substep(Simulation& s) override {
    if (cfg.rt_level_cells_max > 0) {  // the deep levels' sub-cycling (below)
      substep_sub(s);
      return;
    }
    debug_sums("start");
    for (auto& l : levels) l->check_cells("before tau");
    for (auto& l : levels) l->substep_tau(s);
    for (int l = 1; l <= finest; ++l) fill_ghost_tf(l, 0, 5);  // the parent's tau in the ghosts outside the level
    debug_sums("tau");
    for (auto& l : levels) l->check_cells("after tau");
    for (auto& l : levels) l->substep_cast(s);
    debug_sums("cast");
    for (int l = finest; l >= 1; --l) exchange_deposits(l);
    debug_sums("exchange");
    for (auto& l : levels) l->substep_phys(s);
    debug_sums("phys");
    for (auto& l : levels) l->check_cells("after phys");
    for (int l = finest; l >= 1; --l) fill_covered_fgam(l);  // the children's fgam under a level
    for (int l = 1; l <= finest; ++l) fill_ghost_tf(l, 5, 5);  // the parent's fgam likewise
    debug_sums("fgam");
    for (auto& l : levels) l->substep_advance(s);
    debug_sums("advance");
    migrate();
    debug_sums("migrate");
    Long sv[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, cmax[3] = {0, 0, 0};
    i128 stats[kSNstat] = {};
    for (auto& l : levels) {
      for (int a = 0; a < 9; ++a) sv[a] += l->sv_loc[a];
      for (int a = 0; a < 3; ++a) cmax[a] = std::max(cmax[a], l->cmax_loc[a]);
      for (int a = 0; a < kSNstat; ++a) stats[a] += l->stats_loc[a];
    }
    L::publish_stats(s, sv, cmax, stats);
  }
  // RADRAY_RT_BUDGET: each level's photon budget since the last post (base
  // units; L::bud) on stdout, one line per level and a total
  void print_budget(Simulation& s) {
    i128 tot[L::kNbud] = {};
    for (int l = 0; l <= finest; ++l) {
      L& Ll = *levels[static_cast<std::size_t>(l)];
      i128 b[L::kNbud];
      for (int q = 0; q < L::kNbud; ++q) b[q] = Ll.bud[q];
      allreduce_i128(b, L::kNbud);
      for (int q = 0; q < L::kNbud; ++q) {
        tot[q] += b[q];
        Ll.bud[q] = 0;
      }
      if (ax::ParallelDescriptor::IOProcessor()) {
        double v[L::kNbud];
        for (int q = 0; q < L::kNbud; ++q) v[q] = from_fx128(b[q], kBitsNgam);
        std::printf("RTBUDGET step %d lev %d cast %.9e kept %.9e loss %.9e dep %.9e abs %.9e absray %.9e thick %.9e "
                    "pre %.9e post %.9e\n",
                    s.clk.istep, l, v[0], v[1], v[0] - v[1], v[2], v[3], v[4], v[5], v[6], v[7]);
      }
    }
    if (ax::ParallelDescriptor::IOProcessor()) {
      double v[L::kNbud];
      for (int q = 0; q < L::kNbud; ++q) v[q] = from_fx128(tot[q], kBitsNgam);
      std::printf("RTBUDGET step %d all cast %.9e kept %.9e loss %.9e dep %.9e abs %.9e absray %.9e thick %.9e "
                  "pre %.9e post %.9e | loss - absray %.6e, cast + thick - dep %.6e\n",
                  s.clk.istep, v[0], v[1], v[0] - v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[0] - v[1] - v[4],
                  v[0] + v[5] - v[2]);
      std::fflush(stdout);
    }
  }
  void post(Simulation& s) override {
    // the photons in flight in base units: a ray's ngam is per RT-cell volume
    // (ray_source: ngam / vol_rt / nH_avg), 8^l times the base value on level l
    double ngam_total = 0;
    std::int64_t nray = 0;
    for (std::size_t l = 0; l < levels.size(); ++l) {
      if (cfg.amrex_split_on_entry) {  // collective, every rank
        Long n = levels[l]->nsplit_entry;
        ax::ParallelDescriptor::ReduceLongSum(n);
        levels[l]->nsplit_entry_total += n;
        levels[l]->nsplit_entry = 0;
      }
      levels[l]->post(s);
      ngam_total += s.ngam_total_backend / std::ldexp(1.0, 3 * static_cast<int>(l));
      nray += s.rays.Nray;
    }
    s.ngam_total_backend = ngam_total;
    s.rays.Nray = nray;
    if (std::getenv("RADRAY_RT_BUDGET")) print_budget(s);
    if (cfg.rt_absorb_diag) absdiag::report("rays", s, finest + 1, ngam_total / cfg.nrtcr);
    average_down();
    amrex_hydro_level0_is_current();  // the hydro must not push this change down again
  }
  void level_slice(int axis, int base_index, std::vector<float>& out, int& nf, int& fin,
                   int& plane) const override {
    std::vector<const L*> lv;
    for (int l = 0; l <= finest; ++l) lv.push_back(levels[static_cast<std::size_t>(l)].get());
    slice_of_levels(lv, axis, base_index, out, nf, fin, plane);
  }
  void sync_fields(Simulation& s) override { base().sync_fields(s); }
  void gather_fields(Simulation& s, bool stats_only) override { base().gather_fields(s, stats_only); }
  void stream(const std::vector<int>& comps, const StreamFn& fn) override { base().stream(comps, fn); }
  void fill(const std::vector<int>& comps, const FillFn& fn) override { base().fill(comps, fn); }
  void scatter_fields(Simulation& s) override { base().scatter_fields(s); }
  // the live rays per base box: the base level's, plus every refined
  // level's per fine box mapped to the base box holding its lower corner
  void box_ray_counts(ax::Vector<ax::Real>& count) const override {
    base_c().box_ray_counts(count);
    for (int l = 1; l <= finest; ++l) {
      const L& F = *levels[static_cast<std::size_t>(l)];
      std::vector<Long> n(static_cast<std::size_t>(F.ba.size()), 0);
      for (ax::MFIter mfi(F.C); mfi.isValid(); ++mfi)
        n[static_cast<std::size_t>(mfi.index())] =
            F.pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).numParticles();
      ax::ParallelDescriptor::ReduceLongSum(n.data(), static_cast<int>(n.size()));
      const ax::BoxArray& ba0 = base_c().ba;
      for (int b = 0; b < static_cast<int>(F.ba.size()); ++b) {
        if (n[static_cast<std::size_t>(b)] == 0) continue;
        const ax::Box fb = F.ba[b];
        ax::IntVect lo = fb.smallEnd();
        for (int d = 0; d < 3; ++d) lo[d] >>= l;
        const auto isects = ba0.intersections(ax::Box(lo, lo));
        if (!isects.empty()) count[isects[0].first] += static_cast<ax::Real>(n[static_cast<std::size_t>(b)]);
      }
    }
  }
  void remap(const ax::DistributionMapping& dm2) override { base().remap(dm2); }
  std::int64_t nrays() const override {
    std::int64_t n = 0;
    for (auto& l : levels) n += l->nrays();
    return n;
  }
  int bytes_per_ray() const override { return base_c().bytes_per_ray(); }
  // the checkpoint: every level's rays in the base level's units (a restart
  // scatters them onto the base level; the first prep moves them down).
  // Level 0 box by box (its boxes are fixed); a refined level by the order
  // boxes of gather_rays_ordered: the base boxes refined to the level,
  // chopped to kOrderBox cells, where they meet the level, so the file does
  // not depend on how AMReX chopped the refined grids (the rank count)
  void gather_rays(std::vector<RayP>& out) const override {
    out.clear();
    gather_rays_chunks([&](const std::vector<RayP>& chunk) { out.insert(out.end(), chunk.begin(), chunk.end()); });
  }
  static constexpr int kOrderBox = 32;
  void gather_rays_chunks(const std::function<void(const std::vector<RayP>&)>& sink) const override {
    levels[0]->gather_rays_chunks(sink);
    for (int l = 1; l <= finest; ++l) {
      const L& Ll = *levels[static_cast<std::size_t>(l)];
      ax::BoxArray fine0 = levels[0]->ba;
      fine0.refine(1 << l);
      fine0.maxSize(kOrderBox);
      ax::BoxList kept;
      for (int b = 0; b < static_cast<int>(fine0.size()); ++b)
        if (Ll.ba.intersects(fine0[b])) kept.push_back(fine0[b]);
      const ax::BoxArray order(kept);
      const double f = std::ldexp(1.0, -l);
      Ll.gather_rays_ordered(order, [&](const std::vector<RayP>& chunk) {
        std::vector<RayP> c2(chunk.size());
        for (std::size_t n = 0; n < chunk.size(); ++n) c2[n] = L::rescaled(chunk[n], f, true);
        sink(c2);
      });
    }
  }
  void scatter_rays(const std::vector<RayP>& in, bool first) override {
    if (first)
      for (int l = 1; l <= finest; ++l)
        for (ax::MFIter mfi(levels[static_cast<std::size_t>(l)]->C); mfi.isValid(); ++mfi)
          levels[static_cast<std::size_t>(l)]->pc->DefineAndReturnParticleTile(0, mfi.index(), mfi.LocalTileIndex()).resize(0);
    base().scatter_rays(in, first);
  }
  std::string timers() const override {
    std::string s;
    for (int l = 0; l <= finest; ++l) {
      if (l) s += "\n level " + std::to_string(l) + ": ";
      s += levels[static_cast<std::size_t>(l)]->timers();
    }
    return s;
  }
  const L& base_c() const { return *levels[0]; }
};

}  // namespace

struct AmrexRT {
  std::unique_ptr<LevelBase> level;
};

namespace {
bool g_initialized = false;

// SIGTERM (scancel, the time limit, srun --kill-on-bad-exit): every rank
// writes its call stack to Backtrace.<rank> in the working directory,
// unbuffered, and dies by the signal. Where a hung run was
// (docs/stage_e_state.md section 5; tools/hyak/backtrace_lines.py resolves
// the addresses). AMReX's own handler goes through stdio and MPI_Abort,
// and the first rank done killed the others before their files were
// written.
int g_sig_rank = 0;
void sigterm_backtrace(int sig) {
  void* frames[64];
  const int n = backtrace(frames, 64);
  char name[32];
  std::snprintf(name, sizeof name, "Backtrace.%d", g_sig_rank);
  const int fd = open(name, O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (fd >= 0) {
    backtrace_symbols_fd(frames, n, fd);
    close(fd);
  }
  std::signal(sig, SIG_DFL);
  raise(sig);
}

LevelBase& level_of(Simulation& s) {
  if (!s.amrex) {
    check_rt_backend_param(s.cfg);
    s.amrex = std::make_shared<AmrexRT>();
    const bool with_e = s.gas.has_e();
    const bool hier = s.cfg.amrex_max_level > 0 && use_amrex_hydro(s.cfg);  // the hierarchy (F3b)
    if (use_moments(s.cfg)) {
      // rt_method = m1 | otvet (moment_level.cpp): the base level, or the
      // moment hierarchy on the refined levels (docs/moment_amr.md)
      s.amrex->level = hier ? make_moment_hierarchy(s.cfg, with_e) : make_moment_level(s.cfg, with_e);
    } else if (s.cfg.ray_encoding == RayEncoding::RStruct)
      s.amrex->level = hier ? std::unique_ptr<LevelBase>(std::make_unique<Hierarchy<amrex_enc::RStructEnc>>(s.cfg, with_e))
                            : std::unique_ptr<LevelBase>(std::make_unique<Level<amrex_enc::RStructEnc>>(s.cfg, with_e));
    else
      s.amrex->level = hier ? std::unique_ptr<LevelBase>(std::make_unique<Hierarchy<amrex_enc::FloatEnc>>(s.cfg, with_e))
                            : std::unique_ptr<LevelBase>(std::make_unique<Level<amrex_enc::FloatEnc>>(s.cfg, with_e));
  }
  return *s.amrex->level;
}
}  // namespace

bool amrex_available() { return true; }

void backend_init(int& argc, char**& argv) {
  if (g_initialized) return;
  amrex::Initialize(argc, argv, false, MPI_COMM_WORLD, []() {
    amrex::ParmParse pp("amrex");
    pp.add("verbose", 0);
    pp.add("the_arena_is_managed", 0);
  });
  g_initialized = true;
  g_sig_rank = amrex::ParallelDescriptor::MyProc();
  std::signal(SIGTERM, sigterm_backtrace);  // Backtrace.<rank> on scancel or the time limit
}
void backend_finalize() {
  if (!g_initialized) return;
  amrex_hydro_release();  // the hydro level's FabArrays before the arenas go
  amrex_state_release();
  amrex::Finalize();
  g_initialized = false;
}
void backend_abort(int code) {
  if (!g_initialized || amrex::ParallelDescriptor::NProcs() <= 1) return;
  std::fflush(stdout);
  std::fflush(stderr);
  MPI_Abort(MPI_COMM_WORLD, code);
}
bool io_rank() { return !g_initialized || amrex::ParallelDescriptor::IOProcessor(); }
int backend_rank() { return g_initialized ? amrex::ParallelDescriptor::MyProc() : 0; }
int backend_nranks() { return g_initialized ? amrex::ParallelDescriptor::NProcs() : 1; }
void backend_barrier() {
  if (g_initialized) amrex::ParallelDescriptor::Barrier();
}
void backend_reduce_minmax(double& lo, double& hi) {
  if (!g_initialized) return;
  amrex::ParallelDescriptor::ReduceRealMin(lo);
  amrex::ParallelDescriptor::ReduceRealMax(hi);
}
void backend_bcast(double* v, int n) {
  if (!g_initialized || amrex::ParallelDescriptor::NProcs() == 1) return;
  amrex::ParallelDescriptor::Bcast(v, n, amrex::ParallelDescriptor::IOProcessorNumber());
}
void backend_bcast_bytes(void* p, std::size_t n) {
  if (!g_initialized || amrex::ParallelDescriptor::NProcs() == 1) return;
  const std::size_t chunk = std::size_t(1) << 30;
  for (std::size_t off = 0; off < n; off += chunk) {
    const int cnt = static_cast<int>(std::min(chunk, n - off));
    MPI_Bcast(static_cast<char*>(p) + off, cnt, MPI_BYTE, amrex::ParallelDescriptor::IOProcessorNumber(),
              amrex::ParallelDescriptor::Communicator());
  }
}
void amrex_state_gather_rt(Simulation& s, bool stats_only) { level_of(s).gather_fields(s, stats_only); }
void amrex_state_gather_rt_movie(Simulation& s) { level_of(s).gather_movie(s); }
void amrex_state_stream_rt(Simulation& s, int c0, int ncomp, const StreamFn& fn) {
  std::vector<int> comps(static_cast<std::size_t>(std::max(ncomp, 0)));
  for (int m = 0; m < ncomp; ++m) comps[static_cast<std::size_t>(m)] = c0 + m;
  level_of(s).stream(comps, fn);
}
void amrex_state_stream_rt(Simulation& s, const std::vector<int>& comps, const StreamFn& fn) {
  level_of(s).stream(comps, fn);
}
void amrex_state_fill_rt(Simulation& s, const std::vector<int>& comps, const FillFn& fn) { level_of(s).fill(comps, fn); }
void amrex_gamma_avg_stream(Simulation& s, const StreamFn& fn) {
  if (!s.amrex) {  // no RT step yet: zeros, as the serial code
    stream_zeros(s.cfg.Nrt, fn);
    return;
  }
  s.amrex->level->gamma_avg_stream(s, fn);
}
void amrex_gamma_avg_field(Simulation& s, std::vector<float>& out) {
  out.assign(io_rank() ? static_cast<std::size_t>(s.rt.ncell) : 0, 0.0f);
  amrex_gamma_avg_stream(s, [&](const StreamSlab& sl) {
    std::copy(sl.data, sl.data + sl.ncell(), out.begin() + sl.c0());
  });
}
void amrex_rt_level_slice(Simulation& s, int axis, int base_index, std::vector<float>& out, int& nf, int& finest,
                          int& plane) {
  level_of(s).level_slice(axis, base_index, out, nf, finest, plane);
}
void rt_box_ray_counts(Simulation& s, amrex::Vector<amrex::Real>& count) { level_of(s).box_ray_counts(count); }
void rt_remap(Simulation& s, const amrex::DistributionMapping& dm) { level_of(s).remap(dm); }
void amrex_state_scatter_rt(Simulation& s) { level_of(s).scatter_fields(s); }
void amrex_rt_restore_levels(Simulation& s, bool keep_dr, const std::string& dir) {
  level_of(s).restore_levels(keep_dr, dir);
}
void amrex_rt_write_levels(Simulation& s, const std::string& dir) { level_of(s).write_levels(dir); }

void amrex_rt_prep(Simulation& s) { level_of(s).prep(s); }
void amrex_rt_substep(Simulation& s) { level_of(s).substep(s); }
void amrex_rt_post(Simulation& s) { level_of(s).post(s); }
void amrex_rt_sync_fields(Simulation& s) { level_of(s).sync_fields(s); }
std::int64_t amrex_rt_nrays(const Simulation& s) { return s.amrex ? s.amrex->level->nrays() : 0; }
int amrex_rt_bytes_per_ray(const Simulation& s) { return s.amrex ? s.amrex->level->bytes_per_ray() : 0; }
void amrex_rt_gather_rays(const Simulation& s, std::vector<rrk::RayP>& out) {
  out.clear();
  if (s.amrex) s.amrex->level->gather_rays(out);
}
void amrex_rt_scatter_rays(Simulation& s, const std::vector<rrk::RayP>& in) { level_of(s).scatter_rays(in, true); }
void amrex_rt_scatter_rays(Simulation& s, const std::vector<rrk::RayP>& in, bool first) {
  level_of(s).scatter_rays(in, first);
}
void amrex_rt_gather_rays_chunks(const Simulation& s,
                                 const std::function<void(const std::vector<rrk::RayP>&)>& sink) {
  if (s.amrex) s.amrex->level->gather_rays_chunks(sink);
}
std::string amrex_rt_timers(const Simulation& s) { return s.amrex ? s.amrex->level->timers() : ""; }

void amrex_moment_ckpt_write(const Simulation& s, const std::function<void(const void*, std::size_t)>& sink) {
  if (s.amrex) {
    s.amrex->level->ckpt_write(sink);
    return;
  }
  // no RT step yet: the serial checkpoint's empty moment and recombination
  // state (as before prep_rt allocated it)
  const std::int64_t zero = 0;
  for (int q = 0; q < 5; ++q) sink(&zero, sizeof zero);
  const double b[3] = {0, 0, 0};
  sink(b, sizeof b);
  for (int q = 0; q < 4; ++q) sink(&zero, sizeof zero);
  sink(b, sizeof b);
}
void amrex_moment_ckpt_read(Simulation& s, const std::function<void(void*, std::size_t)>& rd, int version) {
  level_of(s).ckpt_read(rd, version);
}

}  // namespace radray
