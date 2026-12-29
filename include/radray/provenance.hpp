// What a run was made with (docs/production_run.md section 11): the commit,
// compiler and flags of the build, and checksums of the initial conditions.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace radray {

// (name, value): git_commit ("-dirty": tracked files differed from the
// commit when the library was built), compiler, build_type, cxx_flags
std::vector<std::pair<std::string, std::string>> build_info();

// XXH64 with seed 0 (Y. Collet's xxHash; `xxhsum -H64` gives the same)
class XXH64 {
 public:
  void update(const void* data, std::size_t n);
  std::uint64_t digest() const;

 private:
  std::uint64_t v_[4] = {0x9E3779B185EBCA87ull + 0xC2B2AE3D27D4EB4Full, 0xC2B2AE3D27D4EB4Full, 0,
                         0 - 0x9E3779B185EBCA87ull};
  std::uint64_t total_ = 0;
  unsigned char buf_[32] = {};
  std::size_t nbuf_ = 0;
};

// The checksum of a whole file; false if it cannot be read
bool file_xxh64(const std::string& path, std::uint64_t& h);

// Writes `<hash>  <file>` (the format of xxhsum; `cd DIR; xxhsum -c OUT`)
// for the files of dir whose name contains ".init" and for ics_*.txt there, in
// name order. False if OUT cannot be written; a file that cannot be read is
// listed with "unreadable" in place of the hash.
bool write_ics_checksums(const std::string& dir, const std::string& out);

}  // namespace radray
