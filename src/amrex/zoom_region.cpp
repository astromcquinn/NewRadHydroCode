// The refined region at the finest resolution, streamed onto rank 0
// (include/radray/zoom_region.hpp; radhydro's zoom_movie and zoom_cube, WP6
// of docs/zoom_turbulence.md section 4.6).
//
// How it works: the box is cut into z-slabs. For each slab and each level,
// coarse to fine, the level's cells under the slab are copied onto a
// one-box FabArray on rank 0 (ParallelCopy, the transfer of
// gs::gather_slabs), and rank 0 writes them over the slab's fine cells, so
// the finest level that covers a cell wins and a coarser cell fills its
// fine cells unchanged. Each cell of a level has one owner, so the result
// does not depend on the number of ranks or on the mapping.
//
// Two sources (zoom_region.hpp): the gas state of the levels, from which
// rank 0 derives the RT-cell quantities with rrk::prep_cell, or the RT
// levels' cells themselves. The RT cells are not an arithmetic FabArray, so
// their components under the slab go through a float FabArray on the
// intersections of the level's grids with the slab (never the whole level).
#include "radray/zoom_region.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <AMReX_BoxArray.H>
#include <AMReX_BoxList.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include "gas_state.hpp"
#include "radray/constants.hpp"
#include "radray/kernels/rt_cell.hpp"
#include "radray/simulation.hpp"
#include "rt_level_base.hpp"

namespace radray {

namespace {

namespace ax = amrex;
using gs::FFab;

// rank 0's copy marks the cells no grid of the level covers: a density of
// -FLT_MAX in component 0
constexpr float kNone = -std::numeric_limits<float>::max();

// The raw record of a cell on rank 0. Gas source: the gas state's 10
// components (u(5), e, w(4)). RT source: rhog, fHI, temp, gamma(1), u(1..4).
constexpr int kRawGas = gs::kNC, kRawRT = 8;

// The components comps of the cells C under `box` onto s0 (a one-box
// FabArray on rank 0 over `box`), through a float FabArray on the
// intersections of C's grids with the box, each on its owner. Collective.
void cells_to_root(const rtl::CFab& C, const std::vector<int>& comps, const ax::Box& box, FFab& s0) {
  const std::vector<std::pair<int, ax::Box>> is = C.boxArray().intersections(box);
  if (is.empty()) return;
  const int nc = static_cast<int>(comps.size());
  ax::BoxList bl;
  ax::Vector<int> owner;
  for (const auto& p : is) {
    bl.push_back(p.second);
    owner.push_back(C.DistributionMap()[p.first]);
  }
  const ax::BoxArray bi(bl);
  const ax::DistributionMapping di(owner);
  FFab tmp(bi, di, nc, 0);
  const int* cm = comps.data();
  for (ax::MFIter mfi(tmp); mfi.isValid(); ++mfi) {
    auto c = C.const_array(is[static_cast<std::size_t>(mfi.index())].first);
    auto f = tmp.array(mfi);
    ax::ParallelForOMP(mfi.validbox(), nc, [=] AMREX_GPU_DEVICE(int i, int j, int k, int m) {
      f(i, j, k, m) = rtl::cf(c, i, j, k, cm[m]);
    });
  }
  s0.ParallelCopy(tmp, 0, 0, nc);
}

}  // namespace

ZoomRegionGeom amrex_zoom_region_geom(int region_level) {
  const gs::GasState* st = gs::active();
  if (!st) throw std::runtime_error("the refined region's diagnostics (zoom_movie, zoom_cube) need amrex_state = 1");
  ZoomRegionGeom g;
  g.finest = st->finest;
  g.nf = st->N << g.finest;
  g.level = (region_level <= 0 || region_level > g.finest) ? g.finest : region_level;
  if (g.finest == 0) {
    for (int d = 0; d < 3; ++d) {
      g.lo[d] = 0;
      g.n[d] = st->N;
      g.mid[d] = st->N / 2;
    }
    return g;
  }
  const int sh = g.finest - g.level;
  const ax::Box b = st->fine[static_cast<std::size_t>(g.level) - 1].ba.minimalBox();
  const ax::Box fb = st->fine[static_cast<std::size_t>(g.finest) - 1].ba.minimalBox();
  for (int d = 0; d < 3; ++d) {
    g.lo[d] = b.smallEnd(d) << sh;
    g.n[d] = b.length(d) << sh;
    g.mid[d] = (fb.smallEnd(d) + fb.bigEnd(d) + 1) / 2;
  }
  return g;
}

namespace {
// The stream of the fields that are a cell's own (zoom_region.hpp)
void stream_raw(Simulation& s, const int lo[3], const int n[3], const std::vector<int>& fields, bool from_rt,
                const ZoomRegionFn& fn, std::int64_t max_slab_cells) {
  const gs::GasState* st = gs::active();
  if (!st) throw std::runtime_error("the refined region's diagnostics (zoom_movie, zoom_cube) need amrex_state = 1");
  const rtl::LevelBase* rt = rtl::rt_level_ptr(s);
  if (from_rt && (!rt || !rt->level_cells(0)))
    throw std::runtime_error("zoom region: the RT levels' cells were asked for before the first RT step");
  const int fin = st->finest;
  const std::int64_t nfine = static_cast<std::int64_t>(st->N) << fin;
  for (int d = 0; d < 3; ++d)
    if (n[d] < 1 || lo[d] < 0 || static_cast<std::int64_t>(lo[d]) + n[d] > nfine)
      throw std::runtime_error("zoom region: the box is not inside the domain");
  const int nfld = static_cast<int>(fields.size()), ncomp = nfld + 1;
  bool want_gamma = false;
  for (int f : fields) {
    if (f < 0 || f >= kZfCount) throw std::runtime_error("zoom region: unknown field");
    want_gamma = want_gamma || f == kZfGammaHI;
  }
  // a plane of the box at the finest resolution is the largest single
  // transfer (kRawGas floats per cell): it must stay below 2^31 bytes
  const std::int64_t plane = static_cast<std::int64_t>(n[0]) * n[1];
  if (plane * kRawGas * static_cast<std::int64_t>(sizeof(float)) >= (std::int64_t(1) << 31) ||
      plane * ncomp >= (std::int64_t(1) << 31))
    throw std::runtime_error("zoom region: one plane of the box (" + std::to_string(n[0]) + " x " + std::to_string(n[1]) +
                             " fine cells) exceeds 2^31 bytes per transfer");
  const int nk_max = static_cast<int>(std::max<std::int64_t>(1, std::min<std::int64_t>(n[2], max_slab_cells / plane)));

  using CD = rrk::CellData;
  constexpr int fl = sizeof(float);
  const int cU = offsetof(CD, u) / fl;
  const std::vector<int> rt_comps = {static_cast<int>(offsetof(CD, rhog) / fl), static_cast<int>(offsetof(CD, fHI) / fl),
                                     static_cast<int>(offsetof(CD, temp) / fl), static_cast<int>(offsetof(CD, gamma) / fl),
                                     cU, cU + 1, cU + 2, cU + 3};
  const std::vector<int> gamma_comps = {rt_comps[0], rt_comps[3]};
  const bool io = ax::ParallelDescriptor::IOProcessor();
  const ax::DistributionMapping dm0(ax::Vector<int>{ax::ParallelDescriptor::IOProcessorNumber()});
  const Units un = s.units;
  const bool he = s.gas.has_e();
  const double vk = s.units.vel_unit / 1e5;
  const int nx = n[0], ny = n[1];
  std::vector<float> out, der;

  for (int k0 = 0; k0 < n[2]; k0 += nk_max) {
    const int nk = std::min(nk_max, n[2] - k0);
    const ax::Box fb(ax::IntVect(lo[0], lo[1], lo[2] + k0), ax::IntVect(lo[0] + nx - 1, lo[1] + ny - 1, lo[2] + k0 + nk - 1));
    const std::size_t ncell = static_cast<std::size_t>(nk) * static_cast<std::size_t>(plane);
    if (io) {
      out.assign(ncell * static_cast<std::size_t>(ncomp), 0.0f);
      for (std::size_t c = 0; c < ncell; ++c) out[c * ncomp + nfld] = -1.0f;
    }
    // Rank 0: the derived record of every level-l cell under the slab (der:
    // kZfCount floats and a coverage flag per cell of the box bl), then over
    // the slab's fine cells. only_gamma: the pass of the RT levels' Gamma_HI
    // in a gas-source stream (the level index is left as the gas levels').
    auto paint = [&](int l, const ax::Box& bl, const FFab& s0, bool rt_record, bool only_gamma) {
      const int sh = fin - l;
      auto a = s0.const_array(0);
      const auto blo = ax::lbound(bl);
      const int mx = bl.length(0), my = bl.length(1), mz = bl.length(2);
      constexpr int nd = kZfCount + 1;
      der.resize(static_cast<std::size_t>(mx) * my * mz * nd);
      float* dp = der.data();
#pragma omp parallel for schedule(static) collapse(2)
      for (int kk = 0; kk < mz; ++kk)
        for (int jj = 0; jj < my; ++jj)
          for (int ii = 0; ii < mx; ++ii) {
            const int i = blo.x + ii, j = blo.y + jj, k = blo.z + kk;
            float* q = dp + (static_cast<std::size_t>(ii) + static_cast<std::size_t>(mx) * (jj + static_cast<std::size_t>(my) * kk)) * nd;
            if (a(i, j, k, 0) == kNone) {
              q[kZfCount] = 0.0f;
              continue;
            }
            q[kZfCount] = 1.0f;
            if (only_gamma) {
              q[kZfGammaHI] = a(i, j, k, 1);
              continue;
            }
            double u0, p[3];
            if (rt_record) {
              q[kZfRho] = a(i, j, k, 0);
              q[kZfXHI] = a(i, j, k, 1);
              q[kZfTemp] = a(i, j, k, 2);
              q[kZfGammaHI] = a(i, j, k, 3);
              u0 = static_cast<double>(a(i, j, k, 4));
              for (int m = 0; m < 3; ++m) p[m] = static_cast<double>(a(i, j, k, 5 + m));
            } else {
              CD d{};
              for (int m = 0; m < 5; ++m) d.u[m] = a(i, j, k, gs::kU + m);
              for (int m = 0; m < 4; ++m) d.w[m] = a(i, j, k, gs::kW + m);
              d.e = he ? a(i, j, k, gs::kE) : 0.0f;
              rrk::prep_cell(d, un, he);
              q[kZfRho] = d.rhog;
              q[kZfXHI] = d.fHI;
              q[kZfTemp] = d.temp;
              q[kZfGammaHI] = 0.0f;
              u0 = static_cast<double>(d.u[0]);
              for (int m = 0; m < 3; ++m) p[m] = static_cast<double>(d.u[1 + m]);
            }
            for (int m = 0; m < 3; ++m) q[kZfVx + m] = static_cast<float>(p[m] / u0 * vk);
          }
      float* op = out.data();
      const int* fld = fields.data();
#pragma omp parallel for schedule(static) collapse(2)
      for (int k = 0; k < nk; ++k)
        for (int j = 0; j < ny; ++j) {
          const int kk = ((lo[2] + k0 + k) >> sh) - blo.z, jj = ((lo[1] + j) >> sh) - blo.y;
          for (int i = 0; i < nx; ++i) {
            const int ii = ((lo[0] + i) >> sh) - blo.x;
            const float* q = dp + (static_cast<std::size_t>(ii) + static_cast<std::size_t>(mx) * (jj + static_cast<std::size_t>(my) * kk)) * nd;
            if (!(q[kZfCount] > 0)) continue;
            float* o = op + (static_cast<std::size_t>(i) + static_cast<std::size_t>(nx) * (j + static_cast<std::size_t>(ny) * k)) *
                                static_cast<std::size_t>(ncomp);
            if (only_gamma) {
              for (int m = 0; m < nfld; ++m)
                if (fld[m] == kZfGammaHI) o[m] = q[kZfGammaHI];
              continue;
            }
            for (int m = 0; m < nfld; ++m) o[m] = q[fld[m]];
            o[nfld] = static_cast<float>(l);
          }
        }
    };
    for (int l = 0; l <= fin; ++l) {
      const rtl::CFab* C = from_rt ? rt->level_cells(l) : nullptr;
      if (from_rt && !C) break;  // (no such RT level: the coarser levels' values stay)
      const ax::Box bl = ax::coarsen(fb, 1 << (fin - l));
      FFab s0(ax::BoxArray(bl), dm0, from_rt ? kRawRT : kRawGas, 0);
      s0.setVal(kNone);
      if (from_rt)
        cells_to_root(*C, rt_comps, bl, s0);
      else
        s0.ParallelCopy(l == 0 ? st->G : st->fine[static_cast<std::size_t>(l) - 1].G, 0, 0, kRawGas);
      if (io) paint(l, bl, s0, from_rt, false);
    }
    // the gas source's Gamma_HI: from the RT levels' cells, where they exist
    if (!from_rt && want_gamma && rt) {
      for (int l = 0; l <= fin; ++l) {
        const rtl::CFab* C = rt->level_cells(l);
        if (!C) break;
        const ax::Box bl = ax::coarsen(fb, 1 << (fin - l));
        FFab s0(ax::BoxArray(bl), dm0, 2, 0);
        s0.setVal(kNone);
        cells_to_root(*C, gamma_comps, bl, s0);
        if (io) paint(l, bl, s0, true, true);
      }
    }
    if (!io) continue;
    ZoomRegionSlab sl;
    sl.k0 = k0;
    sl.nk = nk;
    sl.nx = nx;
    sl.ny = ny;
    sl.ncomp = ncomp;
    sl.data = out.data();
    fn(sl);
  }
}
}  // namespace

void amrex_zoom_region_stream(Simulation& s, const int lo[3], const int n[3], const std::vector<int>& fields,
                              bool from_rt, const ZoomRegionFn& fn, std::int64_t max_slab_cells, const int* stencil_lo,
                              const int* stencil_n) {
  const int nfld = static_cast<int>(fields.size());
  bool want_vort = false;
  for (int f : fields) {
    if (f < 0 || f >= kZfAll) throw std::runtime_error("zoom region: unknown field");
    want_vort = want_vort || f == kZfVort;
  }
  if (!want_vort) {
    stream_raw(s, lo, n, fields, from_rt, fn, max_slab_cells);
    return;
  }
  const gs::GasState* st = gs::active();
  if (!st) throw std::runtime_error("the refined region's diagnostics (zoom_movie, zoom_cube) need amrex_state = 1");
  // the box gathered: one more cell on every side, inside the stencil box
  int e0[3], en[3], off[3];
  for (int d = 0; d < 3; ++d) {
    const int L = stencil_lo ? stencil_lo[d] : lo[d];
    const int H = stencil_lo && stencil_n ? stencil_lo[d] + stencil_n[d] - 1 : lo[d] + n[d] - 1;
    if (n[d] < 1 || L > lo[d] || H < lo[d] + n[d] - 1) throw std::runtime_error("zoom region: the stencil box must contain the box");
    e0[d] = std::max(lo[d] - 1, L);
    en[d] = std::min(lo[d] + n[d], H) - e0[d] + 1;
    off[d] = lo[d] - e0[d];
  }
  // the fields gathered: the cells' own among those asked, and the velocities
  std::vector<int> raw, src(static_cast<std::size_t>(nfld), -1);
  auto pos_of = [&](int f) {
    for (std::size_t m = 0; m < raw.size(); ++m)
      if (raw[m] == f) return static_cast<int>(m);
    raw.push_back(f);
    return static_cast<int>(raw.size()) - 1;
  };
  for (int m = 0; m < nfld; ++m)
    if (fields[static_cast<std::size_t>(m)] != kZfVort) src[static_cast<std::size_t>(m)] = pos_of(fields[static_cast<std::size_t>(m)]);
  const int pv[3] = {pos_of(kZfVx), pos_of(kZfVy), pos_of(kZfVz)};
  const int rnc = static_cast<int>(raw.size()) + 1, ncomp = nfld + 1;
  const double cell_kpc = s.units.x_unit / static_cast<double>(1 << st->finest) / (pc::Mpc2cm / 1e3);  // proper
  const std::size_t ex = static_cast<std::size_t>(en[0]), ey = static_cast<std::size_t>(en[1]), eplane = ex * ey;
  const int nx = n[0], ny = n[1];

  // Rank 0 holds the slab before the newest one (held), the velocities of
  // the plane before it (below) and, while a slab is worked on, a pointer to
  // the plane after it.
  std::vector<float> held, below, out;
  int hk0 = 0, hnk = 0;
  auto work = [&](const float* above) {
    if (hnk == 0) return;
    // the planes of the held slab that are in the box
    const int k_first = std::max(hk0, off[2]), k_last = std::min(hk0 + hnk - 1, off[2] + n[2] - 1);
    if (k_last >= k_first) {
      const int nk = k_last - k_first + 1;
      out.resize(static_cast<std::size_t>(nk) * nx * ny * ncomp);
      const float* hp = held.data();
      const float* bp = below.data();
      float* op = out.data();
      // the velocity component c of the cell (i, j, k) of the gathered box
      auto V = [&](int c, int i, int j, int k) -> double {
        const std::size_t q = static_cast<std::size_t>(i) + ex * static_cast<std::size_t>(j);
        if (k < hk0) return static_cast<double>(bp[q * 3 + static_cast<std::size_t>(c)]);
        if (k >= hk0 + hnk) return static_cast<double>(above[q * static_cast<std::size_t>(rnc) + static_cast<std::size_t>(pv[c])]);
        return static_cast<double>(hp[(q + eplane * static_cast<std::size_t>(k - hk0)) * static_cast<std::size_t>(rnc) +
                                      static_cast<std::size_t>(pv[c])]);
      };
      // d v_c / d x_d in velocity per cell
      auto D = [&](int c, int d, int i, int j, int k) -> double {
        int a[3] = {i, j, k}, b[3] = {i, j, k};
        a[d] = std::max(a[d] - 1, 0);
        b[d] = std::min(b[d] + 1, en[d] - 1);
        if (a[d] == b[d]) return 0.0;
        return (V(c, b[0], b[1], b[2]) - V(c, a[0], a[1], a[2])) / static_cast<double>(b[d] - a[d]);
      };
#pragma omp parallel for schedule(static) collapse(2)
      for (int kk = 0; kk < nk; ++kk)
        for (int jj = 0; jj < ny; ++jj) {
          const int k = k_first + kk, j = jj + off[1];
          for (int ii = 0; ii < nx; ++ii) {
            const int i = ii + off[0];
            const float* r = hp + (static_cast<std::size_t>(i) + ex * static_cast<std::size_t>(j) +
                                   eplane * static_cast<std::size_t>(k - hk0)) * static_cast<std::size_t>(rnc);
            float* o = op + (static_cast<std::size_t>(ii) + static_cast<std::size_t>(nx) *
                                                                 (static_cast<std::size_t>(jj) + static_cast<std::size_t>(ny) * kk)) *
                                static_cast<std::size_t>(ncomp);
            for (int m = 0; m < nfld; ++m)
              if (src[static_cast<std::size_t>(m)] >= 0) o[m] = r[src[static_cast<std::size_t>(m)]];
            const double wx = D(2, 1, i, j, k) - D(1, 2, i, j, k);
            const double wy = D(0, 2, i, j, k) - D(2, 0, i, j, k);
            const double wz = D(1, 0, i, j, k) - D(0, 1, i, j, k);
            const float w = static_cast<float>(std::sqrt(wx * wx + wy * wy + wz * wz) / cell_kpc);
            for (int m = 0; m < nfld; ++m)
              if (src[static_cast<std::size_t>(m)] < 0) o[m] = w;
            o[nfld] = r[rnc - 1];
          }
        }
      ZoomRegionSlab sl;
      sl.k0 = k_first - off[2];
      sl.nk = nk;
      sl.nx = nx;
      sl.ny = ny;
      sl.ncomp = ncomp;
      sl.data = out.data();
      fn(sl);
    }
    // the last plane's velocities, for the slab that follows
    below.resize(eplane * 3);
    const float* lp = held.data() + eplane * static_cast<std::size_t>(hnk - 1) * static_cast<std::size_t>(rnc);
    for (std::size_t q = 0; q < eplane; ++q)
      for (int c = 0; c < 3; ++c) below[q * 3 + static_cast<std::size_t>(c)] = lp[q * static_cast<std::size_t>(rnc) + static_cast<std::size_t>(pv[c])];
  };
  stream_raw(s, e0, en, raw, from_rt, [&](const ZoomRegionSlab& sl) {
    work(sl.data);
    held.assign(sl.data, sl.data + sl.ncell() * sl.ncomp);
    hk0 = sl.k0;
    hnk = sl.nk;
  }, max_slab_cells);
  work(nullptr);  // (rank 0: the last slab; nothing is held on the others)
}

}  // namespace radray
