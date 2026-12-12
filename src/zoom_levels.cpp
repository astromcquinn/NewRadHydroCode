// The reader of a zoom set of initial conditions (include/radray/zoom_levels.hpp;
// zoom_levels = 1, WP2 of docs/zoom_turbulence.md section 4.2). New code: the
// original has neither refined levels nor particles of more than one mass.
#include "radray/zoom_levels.hpp"

#include <algorithm>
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

// The level-0 cells under level 1's grid: per axis the first cell and the
// count (the grid of level 1 is on even level-1 cells: MUSIC's refinement)
void under_level1(const LevelsFile& L, i64 lo[3], i64 n[3]) {
  for (int c = 0; c < 3; ++c) {
    lo[c] = 0;
    n[c] = 0;
  }
  if (L.nlev() < 2) return;
  const LevelInfo& l1 = L.lev[1];
  for (int c = 0; c < 3; ++c) {
    if (l1.offset[c] % 2 != 0 || l1.size[c] % 2 != 0)
      throw std::runtime_error("ics_levels.txt: level 1's grid is not aligned with the base cells");
    lo[c] = pmod(l1.offset[c] / 2, L.N);
    n[c] = l1.size[c] / 2;
    if (n[c] > L.N) throw std::runtime_error("ics_levels.txt: level 1 is larger than the box");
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
  LevelInfo* cur = nullptr;
  std::string line;
  while (std::getline(f, line)) {
    line = trim(line.substr(0, line.find('#')));
    if (line.empty()) continue;
    if (line.front() == '[') {
      int l = -1;
      if (std::sscanf(line.c_str(), "[level %d]", &l) != 1 || l != L.nlev())
        throw std::runtime_error(path + ": the level blocks must be [level 0], [level 1], ... in order: " + line);
      L.lev.emplace_back();
      cur = &L.lev.back();
      cur->level = l;
      continue;
    }
    const auto eq = line.find('=');
    if (eq == std::string::npos) throw std::runtime_error(path + ": not key = value: " + line);
    const std::string key = trim(line.substr(0, eq)), val = trim(line.substr(eq + 1));
    if (!cur) {
      if (key == "levels")
        nlev = std::stoi(val);
      else if (key == "N")
        L.N = std::stoi(val);
      else if (key == "box")
        L.box = std::stod(val);
      continue;
    }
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
    // (music_level, next_offset, next_size, mass_msun_h: not needed here)
  }
  if (L.N <= 0 || nlev != L.nlev() || nlev < 1)
    throw std::runtime_error(path + ": N or the level count is missing or does not match the blocks");
  for (const LevelInfo& v : L.lev) {
    const i64 nl = static_cast<i64>(L.N) << v.level;
    for (int c = 0; c < 3; ++c)
      if (v.size[c] <= 0 || v.size[c] > nl || v.offset[c] < 0 || v.offset[c] >= nl)
        throw std::runtime_error(path + ": level " + std::to_string(v.level) + " has a bad grid");
    if (v.gas_file.empty() || v.dm_file.empty() || v.npart <= 0 || !(v.mass > 0))
      throw std::runtime_error(path + ": level " + std::to_string(v.level) + " is incomplete");
  }
  return L;
}

ParticleClasses particle_classes(const LevelsFile& L, double dm_mass0) {
  check_mass(L, dm_mass0);
  i64 lo[3], n[3];
  under_level1(L, lo, n);
  ParticleClasses pc;
  pc.first.push_back(0);
  const i64 n3 = static_cast<i64>(L.N) * L.N * L.N;
  if (L.lev[0].npart != n3) throw std::runtime_error("ics_levels.txt: level 0 must hold N^3 particles");
  pc.first.push_back(n3 - n[0] * n[1] * n[2]);
  pc.weight.push_back(1.0);
  for (int l = 1; l < L.nlev(); ++l) {
    const LevelInfo& v = L.lev[static_cast<std::size_t>(l)];
    pc.first.push_back(pc.first.back() + v.npart);
    pc.weight.push_back(v.mass / L.lev[0].mass);
  }
  return pc;
}

void read_particles(const LevelsFile& L, double dm_mass0, std::vector<float>& xv, ParticleClasses& pc) {
  pc = particle_classes(L, dm_mass0);
  i64 lo[3], n[3];
  under_level1(L, lo, n);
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
      const bool kin = pmod(k - lo[2], N) < n[2];
      for (i64 j = 0; j < N; ++j) {
        const bool jin = kin && pmod(j - lo[1], N) < n[1];
        for (i64 i = 0; i < N; ++i) {
          if (jin && pmod(i - lo[0], N) < n[0]) continue;
          std::copy_n(&plane[static_cast<std::size_t>(6 * (i + N * j))], 6, &xv[static_cast<std::size_t>(6 * out)]);
          ++out;
        }
      }
    }
    if (out != pc.first[1]) throw std::runtime_error("zoom_levels: the base particle count does not add up");
  }
  for (int l = 1; l < L.nlev(); ++l) {
    const LevelInfo& v = L.lev[static_cast<std::size_t>(l)];
    std::ifstream f = open(v.dm_file, v.npart);
    f.read(reinterpret_cast<char*>(&xv[static_cast<std::size_t>(6 * pc.first[static_cast<std::size_t>(l)])]),
           static_cast<std::streamsize>(24 * v.npart));
    if (!f) throw std::runtime_error("short read on " + L.dir + "/" + v.dm_file);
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

GasLevelFile::GasLevelFile(const LevelsFile& L, int level) {
  if (level < 1 || level >= L.nlev()) throw std::runtime_error("zoom_levels: no gas file for level " + std::to_string(level));
  const LevelInfo& v = L.lev[static_cast<std::size_t>(level)];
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

}  // namespace radray::zoom
