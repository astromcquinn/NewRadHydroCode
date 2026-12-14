// The reader of a zoom set of initial conditions (include/radray/zoom_levels.hpp;
// zoom_levels = 1, WP2 of docs/zoom_turbulence.md section 4.2). New code: the
// original has neither refined levels nor particles of more than one mass.
#include "radray/zoom_levels.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <stdexcept>

namespace radray::zoom {

namespace {

using i64 = std::int64_t;

std::string trim(const std::string& s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos) return "";
  const auto b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

void triple(const std::string& v, i64 out[3], const std::string& what) {
  std::istringstream is(v);
  if (!(is >> out[0] >> out[1] >> out[2])) throw std::runtime_error("ics_levels.txt: bad " + what + " = " + v);
}

i64 pmod(i64 a, i64 n) { return ((a % n) + n) % n; }

// The level-0 cells under level 1's grid (each of its patches): per patch
// and axis the first cell and the count (a level-1 grid is on even level-1
// cells: MUSIC's refinement)
struct Under {
  std::vector<std::array<i64, 3>> lo, n;
  bool contains(i64 N, i64 i, i64 j, i64 k) const {
    for (std::size_t q = 0; q < lo.size(); ++q)
      if (pmod(i - lo[q][0], N) < n[q][0] && pmod(j - lo[q][1], N) < n[q][1] && pmod(k - lo[q][2], N) < n[q][2])
        return true;
    return false;
  }
  i64 cells() const {
    i64 t = 0;
    for (const auto& v : n) t += v[0] * v[1] * v[2];
    return t;
  }
};

Under under_level1(const LevelsFile& L) {
  Under u;
  if (L.nlev() < 2) return u;
  for (const LevelInfo& l1 : L.patches[1]) {
    std::array<i64, 3> lo{}, n{};
    for (int c = 0; c < 3; ++c) {
      if (l1.offset[c] % 2 != 0 || l1.size[c] % 2 != 0)
        throw std::runtime_error("ics_levels.txt: level 1's grid is not aligned with the base cells");
      lo[static_cast<std::size_t>(c)] = pmod(l1.offset[c] / 2, L.N);
      n[static_cast<std::size_t>(c)] = l1.size[c] / 2;
      if (n[static_cast<std::size_t>(c)] > L.N) throw std::runtime_error("ics_levels.txt: level 1 is larger than the box");
    }
    u.lo.push_back(lo);
    u.n.push_back(n);
  }
  return u;
}

// Several patches: on each level the patches do not overlap, and each lies
// inside its parent's grid (refined); the patches of a level are listed in
// order. Periodic grids are compared through the offsets modulo the level.
void check_patches(const LevelsFile& L) {
  for (int l = 1; l < L.nlev(); ++l) {
    const auto& P = L.patches[static_cast<std::size_t>(l)];
    const i64 nl = static_cast<i64>(L.N) << l;
    for (std::size_t q = 0; q < P.size(); ++q) {
      const LevelInfo& v = P[q];
      if (v.parent < 0 || v.parent >= static_cast<int>(L.patches[static_cast<std::size_t>(l) - 1].size()))
        throw std::runtime_error("ics_levels.txt: level " + std::to_string(l) + " patch " + std::to_string(q) +
                                 " has no parent patch " + std::to_string(v.parent) + " on level " + std::to_string(l - 1));
      if (l >= 2) {
        const LevelInfo& p = L.patches[static_cast<std::size_t>(l) - 1][static_cast<std::size_t>(v.parent)];
        for (int c = 0; c < 3; ++c) {
          const i64 rel = pmod(v.offset[c] - 2 * p.offset[c], nl);
          if (rel + v.size[c] > 2 * p.size[c])
            throw std::runtime_error("ics_levels.txt: level " + std::to_string(l) + " patch " + std::to_string(q) +
                                     " is not inside its parent patch " + std::to_string(v.parent));
        }
      }
      for (std::size_t r = 0; r < q; ++r) {
        const LevelInfo& w = P[r];
        bool overlap = true;
        for (int c = 0; c < 3 && overlap; ++c) {
          // two periodic intervals overlap when one's start lies in the other
          overlap = pmod(w.offset[c] - v.offset[c], nl) < v.size[c] || pmod(v.offset[c] - w.offset[c], nl) < w.size[c];
        }
        if (overlap)
          throw std::runtime_error("ics_levels.txt: level " + std::to_string(l) + " patches " + std::to_string(r) +
                                   " and " + std::to_string(q) + " overlap (overlapping sub-regions are one region)");
      }
    }
  }
}

void check_mass(const LevelsFile& L, double dm_mass0) {
  if (L.lev.empty()) throw std::runtime_error("ics_levels.txt: no level");
  if (!(std::fabs(L.lev[0].mass / dm_mass0 - 1) < 1e-5))
    throw std::runtime_error("ics_levels.txt: the base particle mass " + std::to_string(L.lev[0].mass) +
                             " is not the run's " + std::to_string(dm_mass0) +
                             " (1 - omegab/omegam with Ndm = N): the cosmology or Ndm differs");
  for (int l = 1; l < L.nlev(); ++l)
    if (!(L.lev[static_cast<std::size_t>(l)].mass > 0) ||
        !(L.lev[static_cast<std::size_t>(l)].mass <= L.lev[static_cast<std::size_t>(l) - 1].mass))
      throw std::runtime_error("ics_levels.txt: the class masses must be positive and not increase with the level");
}

}  // namespace

LevelsFile read_levels_file(const std::string& dir) {
  const std::string path = dir + "/ics_levels.txt";
  std::ifstream f(path);
  if (!f) throw std::runtime_error("zoom_levels = 1: cannot open " + path + " (tools/ics/music_convert.py writes it)");
  LevelsFile L;
  L.dir = dir;
  int nlev = -1;
  std::vector<LevelInfo> blocks;  // every block, in the file's order
  bool parent_set = false;
  std::string line;
  auto close_block = [&]() {
    if (blocks.empty()) return;
    LevelInfo& b = blocks.back();
    if (b.level == 0) b.parent = -1;
    else if (!parent_set) b.parent = 0;
  };
  while (std::getline(f, line)) {
    line = trim(line.substr(0, line.find('#')));
    if (line.empty()) continue;
    if (line.front() == '[') {
      close_block();
      int l = -1, q = 0;
      char tail = 0;
      const bool plain = std::sscanf(line.c_str(), "[level %d%c", &l, &tail) == 2 && tail == ']';
      const bool patch = !plain && std::sscanf(line.c_str(), "[level %d patch %d%c", &l, &q, &tail) == 3 && tail == ']';
      // [level l] opens level l (= the number of levels so far); [level l
      // patch q] adds patch q (= the level's patches so far) to the last level
      const int have = L.nlev();
      if (plain ? l != have : !(patch && l == have - 1 && q >= 1 &&
                                 q == static_cast<int>(L.patches[static_cast<std::size_t>(l)].size())))
        throw std::runtime_error(path + ": the level blocks must be [level 0], [level 1], ... in order, each level's "
                                        "further patches [level l patch 1], [level l patch 2], ... right after it: " + line);
      blocks.emplace_back();
      blocks.back().level = l;
      blocks.back().patch = plain ? 0 : q;
      parent_set = false;
      if (plain) {
        L.lev.emplace_back();  // (filled below)
        L.patches.emplace_back();
      }
      L.patches[static_cast<std::size_t>(l)].emplace_back();
      continue;
    }
    const auto eq = line.find('=');
    if (eq == std::string::npos) throw std::runtime_error(path + ": not key = value: " + line);
    const std::string key = trim(line.substr(0, eq)), val = trim(line.substr(eq + 1));
    if (blocks.empty()) {
      if (key == "levels")
        nlev = std::stoi(val);
      else if (key == "N")
        L.N = std::stoi(val);
      else if (key == "box")
        L.box = std::stod(val);
      continue;
    }
    LevelInfo* cur = &blocks.back();
    if (key == "offset")
      triple(val, cur->offset, key);
    else if (key == "size")
      triple(val, cur->size, key);
    else if (key == "npart")
      cur->npart = std::stoll(val);
    else if (key == "mass")
      cur->mass = std::stod(val);
    else if (key == "gas_file")
      cur->gas_file = val;
    else if (key == "dm_file")
      cur->dm_file = val;
    else if (key == "parent") {
      cur->parent = std::stoi(val);
      parent_set = true;
    }
    // (music_level, next_offset, next_size, mass_msun_h, children: not needed here)
  }
  close_block();
  if (L.N <= 0 || nlev != L.nlev() || nlev < 1)
    throw std::runtime_error(path + ": N or the level count is missing or does not match the blocks");
  for (const LevelInfo& v : blocks) {
    L.patches[static_cast<std::size_t>(v.level)][static_cast<std::size_t>(v.patch)] = v;
    if (v.patch == 0) L.lev[static_cast<std::size_t>(v.level)] = v;
  }
  if (L.patches[0].size() != 1) throw std::runtime_error(path + ": level 0 has one patch, the box");
  for (const LevelInfo& v : blocks) {
    const i64 nl = static_cast<i64>(L.N) << v.level;
    const std::string what = "level " + std::to_string(v.level) + (v.patch ? " patch " + std::to_string(v.patch) : "");
    for (int c = 0; c < 3; ++c)
      if (v.size[c] <= 0 || v.size[c] > nl || v.offset[c] < 0 || v.offset[c] >= nl)
        throw std::runtime_error(path + ": " + what + " has a bad grid");
    if (v.gas_file.empty() || v.dm_file.empty() || v.npart <= 0 || !(v.mass > 0))
      throw std::runtime_error(path + ": " + what + " is incomplete");
    if (v.patch > 0 && v.mass != L.lev[static_cast<std::size_t>(v.level)].mass)
      throw std::runtime_error(path + ": " + what + ": the patches of a level must have the same particle mass");
  }
  check_patches(L);
  return L;
}

ParticleClasses particle_classes(const LevelsFile& L, double dm_mass0) {
  check_mass(L, dm_mass0);
  const Under u = under_level1(L);
  ParticleClasses pc;
  pc.first.push_back(0);
  const i64 n3 = static_cast<i64>(L.N) * L.N * L.N;
  if (L.lev[0].npart != n3) throw std::runtime_error("ics_levels.txt: level 0 must hold N^3 particles");
  pc.first.push_back(n3 - u.cells());
  pc.weight.push_back(1.0);
  const bool regions = L.multi_patch();
  if (regions) {
    pc.pfirst = {0, pc.first.back()};
    pc.plevel = {0};
    pc.pparent = {-1};
  }
  std::vector<int> first_patch_of_level{0};  // global patch index of each level's patch 0
  for (int l = 1; l < L.nlev(); ++l) {
    i64 n = 0;
    first_patch_of_level.push_back(regions ? pc.npatch() : 0);
    for (const LevelInfo& v : L.patches[static_cast<std::size_t>(l)]) {
      n += v.npart;
      if (regions) {
        pc.pfirst.push_back(pc.pfirst.back() + v.npart);
        pc.plevel.push_back(l);
        pc.pparent.push_back(first_patch_of_level[static_cast<std::size_t>(l) - 1] + v.parent);
      }
    }
    pc.first.push_back(pc.first.back() + n);
    pc.weight.push_back(L.lev[static_cast<std::size_t>(l)].mass / L.lev[0].mass);
  }
  return pc;
}

void read_particles(const LevelsFile& L, double dm_mass0, std::vector<float>& xv, ParticleClasses& pc) {
  pc = particle_classes(L, dm_mass0);
  const Under u = under_level1(L);
  const i64 N = L.N;
  xv.assign(static_cast<std::size_t>(6 * pc.npart()), 0.0f);
  auto open = [&](const std::string& name, i64 npart) {
    const std::string path = L.dir + "/" + name;
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f) throw std::runtime_error("cannot open " + path);
    if (static_cast<i64>(f.tellg()) != 24 * npart)
      throw std::runtime_error(path + " does not hold " + std::to_string(npart) + " particles (ics_levels.txt)");
    f.seekg(0);
    return f;
  };
  // the base: plane by plane, the superseded particles dropped
  {
    std::ifstream f = open(L.lev[0].dm_file, N * N * N);
    std::vector<float> plane(static_cast<std::size_t>(6 * N * N));
    i64 out = 0;
    for (i64 k = 0; k < N; ++k) {
      f.read(reinterpret_cast<char*>(plane.data()), static_cast<std::streamsize>(plane.size() * sizeof(float)));
      if (!f) throw std::runtime_error("short read on " + L.dir + "/" + L.lev[0].dm_file);
      for (i64 j = 0; j < N; ++j) {
        for (i64 i = 0; i < N; ++i) {
          if (u.contains(N, i, j, k)) continue;
          std::copy_n(&plane[static_cast<std::size_t>(6 * (i + N * j))], 6, &xv[static_cast<std::size_t>(6 * out)]);
          ++out;
        }
      }
    }
    if (out != pc.first[1]) throw std::runtime_error("zoom_levels: the base particle count does not add up");
  }
  for (int l = 1; l < L.nlev(); ++l) {
    i64 at = pc.first[static_cast<std::size_t>(l)];  // the class's patches, in order
    for (const LevelInfo& v : L.patches[static_cast<std::size_t>(l)]) {
      std::ifstream f = open(v.dm_file, v.npart);
      f.read(reinterpret_cast<char*>(&xv[static_cast<std::size_t>(6 * at)]), static_cast<std::streamsize>(24 * v.npart));
      if (!f) throw std::runtime_error("short read on " + L.dir + "/" + v.dm_file);
      at += v.npart;
    }
  }
  // the classes' positions are in the base file's units, [0, N]
  const float fn = static_cast<float>(N);
  const i64 np = pc.npart();
  for (i64 p = 0; p < np; ++p)
    for (int c = 0; c < 3; ++c) {
      const float x = xv[static_cast<std::size_t>(6 * p + c)];
      if (!(x >= 0.0f && x <= fn)) throw std::runtime_error("zoom_levels: a particle position outside [0, N]");
    }
}

GasLevelFile::GasLevelFile(const LevelsFile& L, int level, int patch) {
  if (level < 1 || level >= L.nlev() || patch < 0 ||
      patch >= static_cast<int>(L.patches[static_cast<std::size_t>(level)].size()))
    throw std::runtime_error("zoom_levels: no gas file for level " + std::to_string(level) + " patch " +
                             std::to_string(patch));
  const LevelInfo& v = L.patches[static_cast<std::size_t>(level)][static_cast<std::size_t>(patch)];
  path_ = L.dir + "/" + v.gas_file;
  for (int c = 0; c < 3; ++c) {
    off_[c] = v.offset[c];
    size_[c] = v.size[c];
  }
  nl_ = static_cast<i64>(L.N) << level;
  f_.open(path_, std::ios::binary | std::ios::ate);
  if (!f_) throw std::runtime_error("cannot open " + path_);
  const i64 want = 5 * size_[0] * size_[1] * size_[2] * static_cast<i64>(sizeof(float));
  if (static_cast<i64>(f_.tellg()) != want) throw std::runtime_error(path_ + " is not 5 x the level's grid of floats");
}

void GasLevelFile::read_row(i64 i0, int ni, i64 j, i64 k, float* out, char* have) {
  std::fill(have, have + ni, char(0));
  const i64 rj = pmod(j - off_[1], nl_), rk = pmod(k - off_[2], nl_);
  if (rj >= size_[1] || rk >= size_[2]) return;
  int q = 0;
  while (q < ni) {
    const i64 ri = pmod(i0 + q - off_[0], nl_);
    if (ri >= size_[0]) {
      ++q;
      continue;
    }
    // the run of consecutive grid cells from here
    const int run = static_cast<int>(std::min<i64>(ni - q, size_[0] - ri));
    const i64 cell = ri + size_[0] * (rj + size_[1] * rk);
    f_.seekg(static_cast<std::streamoff>(5 * cell * static_cast<i64>(sizeof(float))));
    f_.read(reinterpret_cast<char*>(out + 5 * q), static_cast<std::streamsize>(5 * run * sizeof(float)));
    if (!f_) throw std::runtime_error("cannot read " + path_);
    std::fill(have + q, have + q + run, char(1));
    q += run;
  }
}

// ---- Several zoom regions: the tags per region ------------------------------

bool periodic_arc(const i64* occ, i64 n, double trim, i64& lo, i64& cnt) {
  i64 ones = 0;
  for (i64 q = 0; q < n; ++q) ones += occ[q];
  if (ones == 0) return false;
  // the longest run of empty cells on the circle (the first of equals)
  i64 best = 0, best_start = 0, run = 0;
  for (i64 q = 0; q < 2 * n; ++q) {
    if (occ[q % n]) {
      run = 0;
      continue;
    }
    ++run;
    if (run > best && run <= n) {
      best = run;
      best_start = q - run + 1;
    }
  }
  lo = (best_start + best) % n;
  cnt = n - best;
  if (trim > 0) {
    // at most kmax particles left out at each end of the arc
    const i64 kmax = static_cast<i64>(std::floor(0.5 * trim * static_cast<double>(ones)));
    i64 drop = 0;
    while (cnt > 1 && drop + occ[lo] <= kmax) {
      drop += occ[lo];
      lo = (lo + 1) % n;
      --cnt;
    }
    drop = 0;
    while (cnt > 1 && drop + occ[(lo + cnt - 1) % n] <= kmax) {
      drop += occ[(lo + cnt - 1) % n];
      --cnt;
    }
  }
  return true;
}

namespace {

i64 floor_div(i64 a, i64 b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }
i64 ceil_div(i64 a, i64 b) { return -floor_div(-a, b); }

// a box grown and rounded out to the blocking factor: [a, b) per axis in
// blocks
struct Coarse {
  i64 a[3], b[3];
  double vol() const { return static_cast<double>(b[0] - a[0]) * (b[1] - a[1]) * (b[2] - a[2]); }
};
Coarse coarse_of(const RegionBox& r, int grow, int bf) {
  Coarse c;
  const i64 f = std::max(bf, 1);
  for (int d = 0; d < 3; ++d) {
    c.a[d] = floor_div(r.lo[d] - grow, f);
    c.b[d] = ceil_div(r.lo[d] + r.cnt[d] + grow, f);
  }
  return c;
}

// (user decision 2026-12-13: boxes that only touch, at a face, an edge or a
// corner, are not merged unless the efficiency criterion holds, so that two
// regions meeting at a corner do not become one large bounding box)
bool should_merge(const RegionBox& x, const RegionBox& y, int grow, int bf, double eff) {
  const Coarse p = coarse_of(x, grow, bf), q = coarse_of(y, grow, bf);
  double over = 1, bbox = 1;
  for (int d = 0; d < 3; ++d) {
    over *= static_cast<double>(std::max<i64>(0, std::min(p.b[d], q.b[d]) - std::max(p.a[d], q.a[d])));
    bbox *= static_cast<double>(std::max(p.b[d], q.b[d]) - std::min(p.a[d], q.a[d]));
  }
  return over > 0 || p.vol() + q.vol() - over >= eff * bbox;
}

}  // namespace

bool region_boxes_touch(const RegionBox& x, const RegionBox& y, int grow, int bf) {
  const Coarse p = coarse_of(x, grow, bf), q = coarse_of(y, grow, bf);
  bool touch = true;
  for (int d = 0; d < 3; ++d) touch = touch && p.a[d] <= q.b[d] && q.a[d] <= p.b[d];
  return touch;
}

std::vector<RegionBox> merge_region_boxes(std::vector<RegionBox> boxes, i64 n, int grow, int bf, double eff) {
  for (;;) {
    bool merged = false;
    for (std::size_t i = 0; i < boxes.size() && !merged; ++i)
      for (std::size_t j = i + 1; j < boxes.size() && !merged; ++j) {
        RegionBox& x = boxes[i];
        const RegionBox& y = boxes[j];
        if (x.wraps(n) || y.wraps(n) || !should_merge(x, y, grow, bf, eff)) continue;
        for (int d = 0; d < 3; ++d) {
          const i64 lo = std::min(x.lo[d], y.lo[d]), hi = std::max(x.lo[d] + x.cnt[d], y.lo[d] + y.cnt[d]);
          x.lo[d] = lo;
          x.cnt[d] = hi - lo;
        }
        x.patches.insert(x.patches.end(), y.patches.begin(), y.patches.end());
        std::sort(x.patches.begin(), x.patches.end());
        boxes.erase(boxes.begin() + static_cast<std::ptrdiff_t>(j));
        merged = true;
      }
    if (!merged) break;
  }
  std::stable_sort(boxes.begin(), boxes.end(), [](const RegionBox& a, const RegionBox& b) {
    return (a.patches.empty() ? 0 : a.patches.front()) < (b.patches.empty() ? 0 : b.patches.front());
  });
  return boxes;
}

std::vector<RegionBox> region_tag_boxes(const ParticleClasses& pc, int nlev, int N, const std::vector<std::vector<i64>>& occ,
                                        double trim, int grow, int bf, double eff, std::vector<RegionBox>* patch_boxes) {
  const int np = pc.npatch();
  if (patch_boxes) {
    patch_boxes->assign(static_cast<std::size_t>(np), RegionBox());
    for (RegionBox& b : *patch_boxes) b.level = -1;
  }
  std::vector<int> mi(static_cast<std::size_t>(np), -1);  // a patch's merged box on its parent level
  std::vector<std::vector<RegionBox>> lev(static_cast<std::size_t>(std::max(nlev, 0)));
  for (int l = 0; l < nlev; ++l) {
    const i64 NL = static_cast<i64>(N) << l;
    std::vector<RegionBox> cand;
    for (int q = 1; q < np; ++q) {
      if (pc.plevel[static_cast<std::size_t>(q)] != l + 1) continue;
      const std::vector<i64>& o = occ[static_cast<std::size_t>(q)];
      if (static_cast<i64>(o.size()) != 3 * NL) throw std::runtime_error("region_tag_boxes: bad occupancy lines");
      RegionBox b;
      b.level = l;
      bool any = true;
      for (int c = 0; c < 3 && any; ++c) any = periodic_arc(&o[static_cast<std::size_t>(c * NL)], NL, trim, b.lo[c], b.cnt[c]);
      if (!any) continue;
      // nesting of the trimmed boxes: cut to the merged box of the parent
      // patch's region on the level above (neither wraps)
      const int par = pc.pparent[static_cast<std::size_t>(q)];
      if (trim > 0 && l > 0 && par >= 0 && mi[static_cast<std::size_t>(par)] >= 0) {
        const RegionBox& M = lev[static_cast<std::size_t>(l) - 1][static_cast<std::size_t>(mi[static_cast<std::size_t>(par)])];
        for (int c = 0; c < 3; ++c) {
          const i64 plo = 2 * M.lo[c], pcn = 2 * M.cnt[c];
          if (plo + pcn > NL || b.lo[c] + b.cnt[c] > NL) continue;
          const i64 a = std::max(b.lo[c], plo), e = std::min(b.lo[c] + b.cnt[c], plo + pcn);
          if (e > a) {
            b.lo[c] = a;
            b.cnt[c] = e - a;
          }
        }
      }
      b.patches = {q};
      if (patch_boxes) (*patch_boxes)[static_cast<std::size_t>(q)] = b;
      cand.push_back(b);
    }
    lev[static_cast<std::size_t>(l)] = merge_region_boxes(std::move(cand), NL, grow, bf, eff);
    for (std::size_t k = 0; k < lev[static_cast<std::size_t>(l)].size(); ++k)
      for (int q : lev[static_cast<std::size_t>(l)][k].patches) mi[static_cast<std::size_t>(q)] = static_cast<int>(k);
  }
  std::vector<RegionBox> out;
  for (auto& v : lev) out.insert(out.end(), v.begin(), v.end());
  return out;
}

}  // namespace radray::zoom
