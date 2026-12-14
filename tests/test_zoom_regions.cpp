// Several zoom regions per level (docs/zoom_turbulence.md 4.2, "Several
// disjoint regions per level"), the AMReX-free parts:
//  * zoom::periodic_arc: the shortest arc and the trim (the arithmetic of
//    the single-region zoom_boxes);
//  * zoom::merge_region_boxes: the merging rule (overlap after the error
//    buffer and the blocking factor, the efficiency criterion, corner contact
//    kept separate, transitivity,
//    the order);
//  * zoom::region_tag_boxes: two separate regions under one shared level 1
//    (one box on level 0, two on level 1), and the cut to the parent region;
//  * the multi-patch ics_levels.txt: the reader, the patch table of the
//    mass classes (pfirst, plevel, pparent), the particles under level 1's
//    patches skipped, the refusals (overlap, outside the parent, mass).
//
// usage: test_zoom_regions <work dir>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "radray/zoom_levels.hpp"

using namespace radray;
using i64 = std::int64_t;
namespace fs = std::filesystem;

namespace {

zoom::RegionBox box(int lev, i64 x, i64 y, i64 z, i64 nx, i64 ny, i64 nz, int patch) {
  zoom::RegionBox b;
  b.level = lev;
  b.lo[0] = x;
  b.lo[1] = y;
  b.lo[2] = z;
  b.cnt[0] = nx;
  b.cnt[1] = ny;
  b.cnt[2] = nz;
  b.patches = {patch};
  return b;
}

void test_arc() {
  // cells 3..5 occupied on a circle of 16
  std::vector<i64> o(16, 0);
  o[3] = 1;
  o[4] = 5;
  o[5] = 1;
  i64 lo = -1, cnt = -1;
  CHECK(zoom::periodic_arc(o.data(), 16, 0.0, lo, cnt));
  CHECK(lo == 3 && cnt == 3);
  // the trim drops at most floor(trim/2 * 7) particles per end: 0.3 -> 1
  CHECK(zoom::periodic_arc(o.data(), 16, 0.3, lo, cnt));
  CHECK(lo == 4 && cnt == 1);
  // across the boundary: cells 14, 15, 0, 1
  std::vector<i64> w(16, 0);
  w[14] = w[15] = w[0] = w[1] = 1;
  CHECK(zoom::periodic_arc(w.data(), 16, 0.0, lo, cnt));
  CHECK(lo == 14 && cnt == 4);
  std::vector<i64> e(8, 0);
  CHECK(!zoom::periodic_arc(e.data(), 8, 0.0, lo, cnt));
}

void test_merge() {
  const i64 n = 128;
  // far apart: kept (sorted by their smallest patch)
  {
    auto m = zoom::merge_region_boxes({box(1, 80, 80, 80, 8, 8, 8, 2), box(1, 8, 8, 8, 8, 8, 8, 1)}, n, 1, 8, 0.7);
    CHECK(m.size() == 2);
    CHECK(m[0].patches == std::vector<int>{1} && m[1].patches == std::vector<int>{2});
  }
  // 16 cells apart along x: grown by 1 and rounded to 8 they touch -> merged
  {
    auto m = zoom::merge_region_boxes({box(1, 8, 8, 8, 8, 8, 8, 1), box(1, 32, 8, 8, 8, 8, 8, 2)}, n, 1, 8, 0.7);
    CHECK(m.size() == 1);
    CHECK(m[0].lo[0] == 8 && m[0].cnt[0] == 32 && m[0].lo[1] == 8 && m[0].cnt[1] == 8);
    CHECK((m[0].patches == std::vector<int>{1, 2}));
  }
  // 40 cells apart along x (coarse blocks [0, 3) and [6, 9), not touching):
  // union 2 x 3^3 = 54 blocks of a 9 x 3 x 3 = 81 bounding box, 0.67:
  // merged at eff 0.6, kept at 0.7
  {
    auto a = box(1, 8, 8, 8, 8, 8, 8, 1), b = box(1, 56, 8, 8, 8, 8, 8, 2);
    CHECK(zoom::merge_region_boxes({a, b}, n, 1, 8, 0.7).size() == 2);
    CHECK(zoom::merge_region_boxes({a, b}, n, 1, 8, 0.6).size() == 1);
  }
  // transitivity: a-b touch, the merged a+b touches c
  {
    auto m = zoom::merge_region_boxes({box(1, 8, 8, 8, 8, 8, 8, 1), box(1, 80, 8, 8, 8, 8, 8, 3),
                                       box(1, 32, 8, 8, 40, 8, 8, 2)},
                                      n, 1, 8, 0.7);
    CHECK(m.size() == 1);
    CHECK((m[0].patches == std::vector<int>{1, 2, 3}));
  }
  // meeting at a corner only (blocks [0, 3)^3 and [3, 6)^3): union 54 of a
  // 216-block bounding box, kept as two boxes (user decision 2026-12-13), but
  // reported as touching
  {
    auto a = box(1, 8, 8, 8, 8, 8, 8, 1), b = box(1, 32, 32, 32, 8, 8, 8, 2);
    CHECK(zoom::merge_region_boxes({a, b}, n, 1, 8, 0.7).size() == 2);
    CHECK(zoom::region_boxes_touch(a, b, 1, 8));
    CHECK(!zoom::region_boxes_touch(a, box(1, 80, 80, 80, 8, 8, 8, 3), 1, 8));
  }
  // overlapping (blocks [0, 3)^3 and [1, 4)^3): merged even below the
  // efficiency (46 of 64 = 0.72 < 0.9)
  {
    auto a = box(1, 8, 8, 8, 8, 8, 8, 1), b = box(1, 16, 16, 16, 8, 8, 8, 2);
    CHECK(zoom::merge_region_boxes({a, b}, n, 1, 8, 0.9).size() == 1);
  }
  // a box across the boundary is never merged
  {
    auto m = zoom::merge_region_boxes({box(1, 124, 8, 8, 8, 8, 8, 1), box(1, 8, 8, 8, 8, 8, 8, 2)}, n, 1, 8, 0.0);
    CHECK(m.size() == 2);
  }
}

// a ParticleClasses with patches: 0 the base, 1 a level-1 patch, 2 and 3
// two level-2 patches inside it
ParticleClasses two_regions() {
  ParticleClasses pc;
  pc.first = {0, 100, 200, 300};
  pc.weight = {1.0, 0.125, 0.015625};
  pc.pfirst = {0, 100, 200, 250, 300};
  pc.plevel = {0, 1, 2, 2};
  pc.pparent = {-1, 0, 1, 1};
  return pc;
}

void put(std::vector<i64>& line, int N, i64 lo, i64 hi) {  // occupancy cells lo..hi on all three axes
  for (int c = 0; c < 3; ++c)
    for (i64 i = lo; i <= hi; ++i) line[static_cast<std::size_t>(c * N + i)] += 1;
}

void test_tag_boxes() {
  const int N = 32;
  const ParticleClasses pc = two_regions();
  CHECK(pc.npatch() == 4 && pc.patch_of(150) == 1 && pc.patch_of(220) == 2 && pc.patch_of(299) == 3);
  CHECK(pc.ancestor(3, 1) == 1 && pc.ancestor(3, 0) == 0);
  std::vector<std::vector<i64>> occ(4);
  // patch 1 (level 1): its own and its children's particles on level 0, base cells 8..23
  occ[1].assign(3 * N, 0);
  put(occ[1], N, 8, 23);
  // patch 2 on level 1 (64 cells): 20..27; patch 3: 48..55
  occ[2].assign(3 * 2 * N, 0);
  put(occ[2], 2 * N, 20, 27);
  occ[3].assign(3 * 2 * N, 0);
  put(occ[3], 2 * N, 48, 55);
  std::vector<zoom::RegionBox> pb;
  auto b = zoom::region_tag_boxes(pc, 2, N, occ, 0.0, 1, 8, 0.7, &pb);
  CHECK(b.size() == 3);
  CHECK(b[0].level == 0 && b[0].lo[0] == 8 && b[0].cnt[0] == 16 && (b[0].patches == std::vector<int>{1}));
  CHECK(b[1].level == 1 && b[1].lo[0] == 20 && b[1].cnt[0] == 8 && (b[1].patches == std::vector<int>{2}));
  CHECK(b[2].level == 1 && b[2].lo[0] == 48 && b[2].cnt[0] == 8 && (b[2].patches == std::vector<int>{3}));
  CHECK(pb.size() == 4 && pb[0].level == -1 && pb[2].level == 1 && pb[3].lo[2] == 48);
  // only level 0 in use: one box
  CHECK(zoom::region_tag_boxes(pc, 1, N, occ, 0.0, 1, 8, 0.7).size() == 1);
  // closer together (28..35 and 36..43 touch): one box with both patches
  occ[2].assign(3 * 2 * N, 0);
  put(occ[2], 2 * N, 28, 35);
  occ[3].assign(3 * 2 * N, 0);
  put(occ[3], 2 * N, 36, 43);
  b = zoom::region_tag_boxes(pc, 2, N, occ, 0.0, 1, 8, 0.7);
  CHECK(b.size() == 2 && b[1].lo[0] == 28 && b[1].cnt[0] == 16 && (b[1].patches == std::vector<int>{2, 3}));
  // with a trim the level-1 boxes are cut to the parent's region (16..47):
  // a stray particle of patch 3 at cell 60 is outside after the cut
  occ[3][static_cast<std::size_t>(60)] += 1;  // (x only)
  b = zoom::region_tag_boxes(pc, 2, N, occ, 0.01, 1, 8, 0.7);
  CHECK(b.size() == 2 && b[1].lo[0] + b[1].cnt[0] <= 48);
}

void write_f32(const fs::path& p, std::size_t n, float v) {
  std::vector<float> a(n, v);
  std::ofstream f(p, std::ios::binary);
  f.write(reinterpret_cast<const char*>(a.data()), static_cast<std::streamsize>(a.size() * sizeof(float)));
}

// base 8, level 1 one patch (base cells 1..6 -> level-1 cells 2..13), level 2
// two patches (level-2 cells 6..9 and 18..21 in x; 6..9 in y, z)
void write_levels(const fs::path& d, const std::string& level2_extra) {
  fs::create_directories(d);
  const double m0 = 0.8;
  const i64 n0 = 512, c1 = 12 * 12 * 12, c2 = 4 * 4 * 4;
  write_f32(d / "xv_dm.init", static_cast<std::size_t>(6 * n0), 0.5f);
  write_f32(d / "xv_dm.L1", static_cast<std::size_t>(6 * (c1 - 2 * 2 * 2 * 2)), 0.5f);
  write_f32(d / "xv_dm.L2.p0", static_cast<std::size_t>(6 * c2), 0.5f);
  write_f32(d / "xv_dm.L2.p1", static_cast<std::size_t>(6 * c2), 0.5f);
  write_f32(d / "u_gas.init", static_cast<std::size_t>(5 * n0), 1.0f);
  write_f32(d / "u_gas.init.L1", static_cast<std::size_t>(5 * c1), 1.0f);
  write_f32(d / "u_gas.init.L2.p0", static_cast<std::size_t>(5 * c2), 2.0f);
  write_f32(d / "u_gas.init.L2.p1", static_cast<std::size_t>(5 * c2), 3.0f);
  std::ofstream f(d / "ics_levels.txt");
  f << "levels = 3\nN = 8\nbox = 10\n";
  f << "[level 0]\noffset = 0 0 0\nsize = 8 8 8\ngas_file = u_gas.init\ndm_file = xv_dm.init\nnpart = " << n0
    << "\nmass = " << m0 << "\n";
  f << "[level 1]\nparent = 0\noffset = 2 2 2\nsize = 12 12 12\ngas_file = u_gas.init.L1\ndm_file = xv_dm.L1\nnpart = "
    << c1 - 16 << "\nmass = " << m0 / 8 << "\n";
  f << "[level 2]\nparent = 0\noffset = 6 6 6\nsize = 4 4 4\ngas_file = u_gas.init.L2.p0\ndm_file = xv_dm.L2.p0\nnpart = "
    << c2 << "\nmass = " << m0 / 64 << "\n";
  f << "[level 2 patch 1]\nparent = 0\noffset = 18 6 6\nsize = 4 4 4\ngas_file = u_gas.init.L2.p1\n"
       "dm_file = xv_dm.L2.p1\nnpart = "
    << c2 << "\n"
    << level2_extra;
}

void test_reader(const fs::path& work) {
  const double m0 = 0.8;
  const fs::path d = work / "ok";
  write_levels(d, "mass = " + std::to_string(m0 / 64) + "\n");
  const zoom::LevelsFile L = zoom::read_levels_file(d.string());
  CHECK(L.nlev() == 3 && L.multi_patch());
  CHECK(L.patches[2].size() == 2 && L.patches[2][1].offset[0] == 18 && L.patches[2][1].parent == 0);
  const ParticleClasses pc = zoom::particle_classes(L, m0);
  // level 0: 512 - 6^3 = 296; level 1: 1728 - 16; level 2: 2 x 64
  CHECK(pc.nclass() == 3 && pc.first[1] == 296 && pc.first[2] == 296 + 1712 && pc.npart() == 296 + 1712 + 128);
  CHECK(pc.regions() && pc.npatch() == 4);
  CHECK((pc.plevel == std::vector<std::int32_t>{0, 1, 2, 2}) && (pc.pparent == std::vector<std::int32_t>{-1, 0, 1, 1}));
  CHECK(pc.pfirst[3] == 296 + 1712 + 64 && pc.patch_of(pc.npart() - 1) == 3);
  std::vector<float> xv;
  ParticleClasses pr;
  zoom::read_particles(L, m0, xv, pr);
  CHECK(xv.size() == static_cast<std::size_t>(6 * pc.npart()) && pr.pfirst == pc.pfirst);
  zoom::GasLevelFile g(L, 2, 1);
  float row[5 * 8];
  char have[8];
  g.read_row(16, 8, 7, 7, row, have);
  CHECK(!have[0] && !have[1] && have[2] && have[5] && !have[6] && row[5 * 2] == 3.0f);
  // the refusals
  auto refused = [&](const std::string& name, const std::string& extra, const std::string& what) {
    const fs::path e = work / name;
    write_levels(e, extra);
    try {
      (void)zoom::particle_classes(zoom::read_levels_file(e.string()), m0);
    } catch (const std::exception& ex) {
      const bool ok = std::string(ex.what()).find(what) != std::string::npos;
      if (!ok) std::fprintf(stderr, "%s: unexpected message: %s\n", name.c_str(), ex.what());
      CHECK(ok);
      return;
    }
    std::fprintf(stderr, "%s: not refused\n", name.c_str());
    CHECK(false);
  };
  refused("mass", "mass = " + std::to_string(m0 / 32) + "\n", "same particle mass");
  // patch 1 moved onto patch 0: overlap; outside level 1's grid: refused
  {
    const fs::path e = work / "overlap";
    write_levels(e, "mass = " + std::to_string(m0 / 64) + "\n");
    std::ifstream in(e / "ics_levels.txt");
    std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const auto p = s.find("offset = 18 6 6");
    std::string o = s, x = s;
    o.replace(p, 15, "offset = 8 6 6");
    x.replace(p, 15, "offset = 26 6 6");
    std::ofstream(e / "ics_levels.txt") << o;
    bool thrown = false;
    try {
      (void)zoom::read_levels_file(e.string());
    } catch (const std::exception& ex) {
      thrown = std::string(ex.what()).find("overlap") != std::string::npos;
    }
    CHECK(thrown);
    std::ofstream(e / "ics_levels.txt") << x;
    thrown = false;
    try {
      (void)zoom::read_levels_file(e.string());
    } catch (const std::exception& ex) {
      thrown = std::string(ex.what()).find("not inside its parent") != std::string::npos;
    }
    CHECK(thrown);
  }
}

}  // namespace

int main(int argc, char** argv) {
  const fs::path work = argc > 1 ? fs::path(argv[1]) : fs::temp_directory_path() / "test_zoom_regions";
  fs::remove_all(work);
  fs::create_directories(work);
  test_arc();
  test_merge();
  test_tag_boxes();
  test_reader(work);
  TEST_MAIN_END();
}
