// Ray storage: ray(Nray_max), ray_index(Nray_max), ray_stat/ray_save
// (radhydro_global.f90: ray_type, ray_stat_type) and the free-list buffer
// logic of ray_tracing_tools.f90.
//
// The Fortran allocator is reproduced exactly (ray_index permutation,
// per-thread free buffer ifree, Nray/Nrbuf bookkeeping). Results only depend
// on chain ORDER, not on storage indices, except through one quirk that we
// must keep: rt_step_1/calc_ray_1 histograms every storage slot with
// nside > 0, which includes freed-but-not-yet-zeroed rays sitting in the
// free buffer. Reproducing the allocator makes that quirk (and therefore
// the ngam_ray thresholds) identical, and gives identical storage indices,
// which is handy for debugging against the Fortran.
//
// All ray storage indices `ir` are Fortran 1-based; slot 0 is a dummy
// (ir == 0 means "no ray" in the chains).
//
// Memory: the Fortran allocates Nray_max = 64*N^3 rays up front. We map
// that capacity (calloc: virtual memory only, zero pages) and touch it
// lazily; only slots <= max(Nray) ever get handed out, because
// ray_index(1:hwm) is always a permutation of 1..hwm.
#pragma once

#include <array>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <mutex>
#include <vector>

#include "radray/constants.hpp"
#include "radray/kernels/ray_kernels.hpp"

namespace radray {

// radhydro_global.f90: ray_type. The payload (nside, ipix, r, dr, x, dx, nu,
// ngam: 80 B) is the kernels' rrk::RayP, the type every ray kernel takes
// (include/radray/kernels/ray_kernels.hpp), so a Ray can be passed to them
// directly; the chain links follow it. The links are int32 by default (int8
// in the original): RayState::init refuses Nray_max >= 2^31 - 1. This saves
// 8 B per ray (88 B instead of 96 B) and changes no result; see
// docs/parallel.md. A build with -DRADRAY_RAY_LINK64=ON (CMake option; the
// macro RADRAY_RAY_LINK64) has int64 links, 96 B per ray as the original,
// and no such limit: for pools of 2^31 rays and more (nray_max_factor > 15
// at 512^3). Every index of a ray's storage slot that is kept in memory
// (the links, ray_index, the free lists) has the type RayLink; no result
// depends on it. Code built by hand against a RADRAY_RAY_LINK64 library
// must define the macro too.
// (Before Stage D the links sat between ipix and r; checkpoint versions
// <= 4 hold that layout, checkpoint.cpp converts it.)
#ifdef RADRAY_RAY_LINK64
using RayLink = std::int64_t;
#else
using RayLink = std::int32_t;
#endif
// the largest Nray_max the links can address (slot Nray_max is the last)
constexpr std::int64_t kRayLinkMax = std::numeric_limits<RayLink>::max() - 1;
struct Ray : rrk::RayP {
  RayLink next = 0, prev = 0;
};
static_assert(sizeof(Ray) == 80 + 2 * sizeof(RayLink), "Ray layout");
static_assert(sizeof(rrk::RayP) == 80, "Ray payload layout");

// Provenance of a ray, kept only when a ray dump is enabled
// (include/radray/ray_dump.hpp); never read by the RT itself.
struct RayProv {
  enum : std::uint8_t {
    kMerged = 1,     // some ancestor was produced by ray_cast_merge
    kMixedSrc = 2,   // merged from rays of different sources
    kClamped = 4,    // a split clamped r, moving the effective origin
  };
  std::int32_t src = -1;     // emitting source cell (0-based), -1 if mixed
  std::int32_t birth = 0;    // global RT substep at emission
  std::uint16_t nmerge = 0;  // merges in the ancestry (saturating)
  std::uint8_t nclamp = 0;   // clamped splits in the ancestry (saturating)
  std::uint8_t flags = 0;
};

// radhydro_global.f90: ray_stat_type
struct RayStat {
  std::int64_t ncst1 = 0, ncst2 = 0;
  std::int64_t nmrg1 = 0, nmrg2 = 0;
  std::int64_t nspl1 = 0, nspl2 = 0;
  std::int64_t ndel1 = 0;
  std::int64_t nfree = 0;
  // ifree(1:nfree_max); element 0 unused (1-based like Fortran). RayLink
  // storage of the int8 Fortran indices.
  std::vector<RayLink> ifree;
};

// Per-thread ray bookkeeping of the deterministic parallel ray tracing
// (deterministic_parallel = 1): a local free list refilled from / spilled to
// the shared pool, and the ray_stat counters of the thread.
struct ThreadRays {
  std::vector<RayLink> free;
  std::int64_t ncst1 = 0, ncst2 = 0, nmrg1 = 0, nmrg2 = 0, nspl1 = 0, nspl2 = 0;
  std::int64_t ndel1 = 0, ncreated = 0;
  // plane_parallel = 1: the photons of the rays this thread deleted at their
  // domain's far face (2^40 fixed point, plane_parallel.hpp)
  __int128 plane_escaped_fx = 0;
  char pad[64];  // keep the counters of different threads on different lines
};

// Zero-initialised storage for Nray_max+1 rays. calloc of a large block
// maps zero pages lazily, so only the touched part costs memory (as the
// lazily grown std::vector did before).
struct RayBuffer {
  Ray* p = nullptr;
  std::int64_t cap = 0;
  void reset(std::int64_t n);
  ~RayBuffer() { std::free(p); }
  RayBuffer() = default;
  RayBuffer(const RayBuffer&) = delete;
  RayBuffer& operator=(const RayBuffer&) = delete;
  Ray& operator[](std::int64_t i) { return p[i]; }
  const Ray& operator[](std::int64_t i) const { return p[i]; }
};

// Provenance per storage slot (ray-dump only), like RayBuffer: calloc'd,
// so untouched pages cost nothing and threads can write distinct slots.
struct ProvBuffer {
  RayProv* p = nullptr;
  std::int64_t cap = 0;
  void reset(std::int64_t n) {
    std::free(p);
    p = n > 0 ? static_cast<RayProv*>(std::calloc(static_cast<std::size_t>(n), sizeof(RayProv)))
              : nullptr;
    cap = p ? n : 0;
  }
  bool empty() const { return cap == 0; }
  ~ProvBuffer() { std::free(p); }
  ProvBuffer() = default;
  ProvBuffer(const ProvBuffer&) = delete;
  ProvBuffer& operator=(const ProvBuffer&) = delete;
  RayProv& operator[](std::int64_t i) { return p[i]; }
  const RayProv& operator[](std::int64_t i) const { return p[i]; }
};

struct RayState {
  std::int64_t Nray_max = 0;
  std::int64_t Nfree_max = 0;

  // Fortran-emulating pool (deterministic_parallel = 0): number of ray_index
  // entries handed out. With deterministic_parallel = 1: the number of live
  // rays (updated after each sweep).
  std::int64_t Nray = 0;
  std::int64_t Nrbuf = 0;  // buffer size set in prep_rt

  RayBuffer ray;                         // ray(ir), ir >= 1; slot 0 dummy
  std::vector<RayLink> ray_index_;  // ray_index(i), i >= 1

  RayStat stat;  // ray_stat(1)   (Ncpu = 1)
  RayStat save;  // ray_save

  std::array<double, 64> ngam_ray{};  // ngam_ray(1:64) -> [0..63]

  // Ray-dump provenance (empty and untouched unless track_prov is set).
  bool track_prov = false;
  std::int64_t prov_substep = 0;  // global RT substep, for RayProv::birth
  ProvBuffer prov;                // prov[ir], allocated by ray_dump_enable
  // F3 pool guard (legacy_rt = 0): substeps in which the split threshold was
  // raised / splitting stopped and merging forced (cumulative)
  std::int64_t npool_limited = 0, npool_forced = 0;
  // HEALPix nside of the direction bins in which ray_tracing_1 merges the
  // faint rays of a cell: 2 in the original; recomb_prepare lowers it to 1
  // while recombination rays crowd the pool (recomb_rad.hpp). Only the value
  // 1 is read (rt_params): otherwise Config::nside_merge applies.
  int nside_merge = 2;

  // deterministic_parallel = 1: shared pool of free slots (beyond the
  // per-thread lists) and the next never-used slot.
  std::mutex pool_mtx;
  std::vector<RayLink> pool_free;
  std::int64_t next_fresh = 1;
  // Test hook (RADRAY_RAY_SLOT_BASE, docs/parallel.md section 4.1): the
  // deterministic pool hands out the slots slot_base + 1 ... slot_base +
  // Nray_max instead of 1 ... Nray_max; 0 otherwise.
  std::int64_t slot_base = 0;
  std::vector<ThreadRays> tl;

  void init(std::int64_t nray_max, std::int64_t nfree_max);

  // Highest storage slot materialised so far (slots above it are zero).
  std::int64_t hwm() const { return hwm_; }

  // Make positions/slots 1..i exist (identity ray_index, zeroed rays).
  void ensure(std::int64_t i);

  // ray_index(i) (Fortran 1-based). Untouched positions hold i.
  std::int64_t ray_index(std::int64_t i) {
    ensure(i);
    return ray_index_[i];
  }
  void set_ray_index(std::int64_t i, std::int64_t v) {
    ensure(i);
    ray_index_[i] = static_cast<RayLink>(v);
  }

  Ray& at(std::int64_t ir) { return ray[ir]; }
  const Ray& at(std::int64_t ir) const { return ray[ir]; }

  // deterministic_parallel: slot management (thread-safe)
  void det_take(ThreadRays& t, int nr, std::int64_t* indx);
  void det_give(ThreadRays& t, std::int64_t ir);
  void det_set_hwm(std::int64_t h) { hwm_ = h; }

 private:
  std::int64_t hwm_ = 0;
};

}  // namespace radray
