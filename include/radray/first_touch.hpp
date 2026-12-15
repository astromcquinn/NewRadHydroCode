// NUMA page placement of the large arrays by parallel first touch
// (docs/cache_locality.md).
//
// Linux places an anonymous page on the NUMA node of the thread that first
// writes it. std::vector<T>(n) / assign(n, 0) zero-fill on the calling
// thread, so every page of a grid array would sit on the node of the main
// thread and the threads of the other socket would sweep it remotely, through
// one socket's memory controllers. first_touch_zero() releases the pages of
// an all-zero vector (madvise MADV_DONTNEED: private anonymous memory then
// reads back as zero on the next access) and writes the zeros again from a
// parallel loop with the static schedule over k-planes that the grid sweeps
// use (prep_rt, calc_rt_1, post_rt: `omp for schedule(static)` over krt), so
// each thread's planes land on its own node. The values do not change (zero
// before and after): it affects only where the pages live, never a result.
// Serial runs and small arrays (par::worth) are left alone.
#pragma once

#include <sys/mman.h>
#include <unistd.h>

#include <cstdint>
#include <type_traits>
#include <vector>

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

// v must hold zeros only (just allocated by assign/resize from empty).
// nplane: the k-planes of the grid the array describes (v.size() = nplane *
// the elements of one plane, i fastest, components inside a cell); each
// thread first-touches the planes the static schedule over planes gives it.
// nplane = v.size() treats every element alone (static over elements).
template <class T>
void first_touch_zero(std::vector<T>& v, std::int64_t nplane) {
  static_assert(std::is_trivially_copyable<T>::value, "first_touch_zero: trivial types only");
  const std::int64_t n = static_cast<std::int64_t>(v.size());
  if (n == 0 || nplane <= 0 || n % nplane != 0 || max_threads() <= 1 || !worth(n)) return;
  const std::int64_t m = n / nplane;
  release_pages(v.data(), v.size() * sizeof(T));
  T* p = v.data();
#pragma omp parallel for schedule(static)
  for (std::int64_t k = 0; k < nplane; ++k)
    for (std::int64_t q = 0; q < m; ++q) p[k * m + q] = T{};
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
