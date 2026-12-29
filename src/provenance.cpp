// The build record and the checksums of the initial conditions
// (include/radray/provenance.hpp).
#include "radray/provenance.hpp"

#include <algorithm>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>

#include "radray_build_info.hpp"  // generated: RADRAY_GIT_COMMIT

#ifndef RADRAY_BUILD_TYPE
#define RADRAY_BUILD_TYPE "unknown"
#endif
#ifndef RADRAY_CXX_FLAGS
#define RADRAY_CXX_FLAGS "unknown"
#endif

namespace radray {

std::vector<std::pair<std::string, std::string>> build_info() {
#if defined(__clang__)
  const std::string cxx = "clang " __VERSION__;
#elif defined(__GNUC__)
  const std::string cxx = "gcc " __VERSION__;
#else
  const std::string cxx = "unknown";
#endif
  return {{"git_commit", RADRAY_GIT_COMMIT},
          {"compiler", cxx},
          {"build_type", RADRAY_BUILD_TYPE},
          {"cxx_flags", RADRAY_CXX_FLAGS}};
}

namespace {

constexpr std::uint64_t P1 = 0x9E3779B185EBCA87ull, P2 = 0xC2B2AE3D27D4EB4Full, P3 = 0x165667B19E3779F9ull,
                        P4 = 0x85EBCA77C2B2AE63ull, P5 = 0x27D4EB2F165667C5ull;

inline std::uint64_t rotl(std::uint64_t x, int r) { return (x << r) | (x >> (64 - r)); }
inline std::uint64_t round1(std::uint64_t a, std::uint64_t in) { return rotl(a + in * P2, 31) * P1; }
inline std::uint64_t merge(std::uint64_t h, std::uint64_t v) { return (h ^ round1(0, v)) * P1 + P4; }
// (little-endian hosts, as the raw files of this code are)
inline std::uint64_t r64(const unsigned char* p) {
  std::uint64_t x;
  std::memcpy(&x, p, 8);
  return x;
}
inline std::uint32_t r32(const unsigned char* p) {
  std::uint32_t x;
  std::memcpy(&x, p, 4);
  return x;
}

}  // namespace

void XXH64::update(const void* data, std::size_t n) {
  const unsigned char* p = static_cast<const unsigned char*>(data);
  total_ += n;
  auto stripe = [&](const unsigned char* q) {
    for (int i = 0; i < 4; ++i) v_[i] = round1(v_[i], r64(q + 8 * i));
  };
  if (nbuf_ > 0) {
    const std::size_t m = std::min(n, sizeof buf_ - nbuf_);
    if (m > 0) std::memcpy(buf_ + nbuf_, p, m);
    nbuf_ += m;
    p += m;
    n -= m;
    if (nbuf_ < sizeof buf_) return;
    stripe(buf_);
    nbuf_ = 0;
  }
  for (; n >= 32; p += 32, n -= 32) stripe(p);
  if (n > 0) std::memcpy(buf_, p, n);
  nbuf_ = n;
}

std::uint64_t XXH64::digest() const {
  std::uint64_t h;
  if (total_ >= 32) {
    h = rotl(v_[0], 1) + rotl(v_[1], 7) + rotl(v_[2], 12) + rotl(v_[3], 18);
    for (std::uint64_t v : v_) h = merge(h, v);
  } else {
    h = P5;
  }
  h += total_;
  const unsigned char* p = buf_;
  std::size_t n = nbuf_;
  for (; n >= 8; p += 8, n -= 8) h = rotl(h ^ round1(0, r64(p)), 27) * P1 + P4;
  if (n >= 4) {
    h = rotl(h ^ (r32(p) * P1), 23) * P2 + P3;
    p += 4;
    n -= 4;
  }
  for (; n > 0; ++p, --n) h = rotl(h ^ (*p * P5), 11) * P1;
  h = (h ^ (h >> 33)) * P2;
  h = (h ^ (h >> 29)) * P3;
  return h ^ (h >> 32);
}

bool file_xxh64(const std::string& path, std::uint64_t& h) {
  std::FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) return false;
  std::vector<unsigned char> buf(std::size_t{4} << 20);
  XXH64 x;
  for (std::size_t n; (n = std::fread(buf.data(), 1, buf.size(), f)) > 0;) x.update(buf.data(), n);
  const bool ok = !std::ferror(f);
  std::fclose(f);
  h = x.digest();
  return ok;
}

bool write_ics_checksums(const std::string& dir, const std::string& out) {
  namespace fs = std::filesystem;
  std::vector<std::string> names;
  std::error_code ec;
  for (fs::directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
    std::error_code e2;
    const std::string n = it->path().filename().string();
    if (!fs::is_regular_file(it->path(), e2)) continue;
    if (n.find(".init") != std::string::npos || (n.rfind("ics_", 0) == 0 && it->path().extension() == ".txt"))
      names.push_back(n);
  }
  std::sort(names.begin(), names.end());
  std::ofstream o(out);
  for (const std::string& n : names) {
    std::uint64_t h = 0;
    char hex[32];
    if (file_xxh64((fs::path(dir) / n).string(), h))
      std::snprintf(hex, sizeof hex, "%016" PRIx64, h);
    else
      std::snprintf(hex, sizeof hex, "unreadable");
    o << hex << "  " << n << "\n";
  }
  o.flush();
  return static_cast<bool>(o);
}

}  // namespace radray
