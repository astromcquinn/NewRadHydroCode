// NUMA page placement of the ray pool read from a checkpoint by parallel
// first touch (docs/cache_locality.md).
//
// Linux places an anonymous page on the NUMA node of the thread that first
// writes it. A checkpoint read fills the ray pool from the main thread, so
// after a restart every page of the pool would sit on the main thread's node
// (until the kernel's automatic NUMA balancing migrates some of them, which
// costs time of its own). first_touch_overwrite() releases the pages of the
// slots about to be read (madvise MADV_DONTNEED) and writes them from a
// parallel loop with the static schedule over the slots, so the pool's pages
// are spread over the nodes of the threads before the read. It affects only
// where the pages live, never a value: the contents are overwritten by the
// read. Serial runs and small arrays (par::worth) are left alone.
//
// (The same first touch of the grid arrays, in the static schedule over
// k-planes of the grid sweeps, was measured and dropped: radiative_physics
// and the output became slower at 128^3 on 192 threads; docs/cache_locality.md.)
#pragma once

#include <sys/mman.h>
#include <unistd.h>

#include <cstddef>
#include <cstdint>
#include <type_traits>

#include "radray/parallel.hpp"

namespace radray {
namespace par {

// The whole pages inside [p, p + bytes): their contents become zero-fill on
// demand (MADV_DONTNEED). The partial pages at either end, which may hold
// other data, are not touched. A failing madvise leaves the pages where they
// are, which is harmless.
inline void release_pages(void* p, std::size_t bytes) {
  const long ps = ::sysconf(_SC_PAGESIZE);
  if (ps <= 0 || p == nullptr || bytes == 0) return;
  const std::uintptr_t page = static_cast<std::uintptr_t>(ps);
  const std::uintptr_t b = reinterpret_cast<std::uintptr_t>(p);
  const std::uintptr_t e = b + bytes;
  const std::uintptr_t a0 = (b + page - 1) & ~(page - 1);
  const std::uintptr_t a1 = e & ~(page - 1);
  if (a1 > a0) (void)::madvise(reinterpret_cast<void*>(a0), a1 - a0, MADV_DONTNEED);
}

// The n elements at p are about to be overwritten whole (a checkpoint read
// into the ray pool): their pages are released and first-touched with the
// static schedule over elements, so the threads of both sockets own a share
// (the ray sweeps take their domains dynamically: no thread owns a ray, and
// spreading the pool spreads its bandwidth over both nodes). Only the
// placement depends on this; the contents are overwritten anyway.
template <class T>
void first_touch_overwrite(T* p, std::int64_t n) {
  static_assert(std::is_trivially_copyable<T>::value, "first_touch_overwrite: trivial types only");
  if (p == nullptr || n <= 0 || max_threads() <= 1 || !worth(n)) return;
  release_pages(p, static_cast<std::size_t>(n) * sizeof(T));
#pragma omp parallel for schedule(static)
  for (std::int64_t i = 0; i < n; ++i) p[i] = T{};
}

}  // namespace par
}  // namespace radray
