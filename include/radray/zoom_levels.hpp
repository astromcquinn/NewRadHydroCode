// Static zoom levels (zoom_levels = 1; WP2 of docs/zoom_turbulence.md
// section 4.2): the reader of a zoom set of initial conditions as
// tools/ics/music_convert.py writes it (tools/ics/music/README.md):
//
//   ics_levels.txt   one block per level (0 = the base): the level's grid
//                    (offset in its own cells from the box origin, modulo the
//                    box; size), the particle count and the class mass;
//   xv_dm.init       the base particles, all N^3 in lattice order (those
//                    whose lattice cell lies under level 1 are superseded);
//   xv_dm.L<l>       the particles of mass class l (base units);
//   u_gas.init       the base gas, as in every run;
//   u_gas.init.L<l>  the gas of refined level l on the level's grid (the
//                    five fields per cell, the component fastest, then i, j,
//                    k), velocities in level-0 cell units.
//
// The dark matter of a zoom run is the base particles not superseded
// followed by the classes 1, 2, ... in the files' order: the particle index
// (the id minus 1) gives the class through ParticleClasses::first, the class
// its mass relative to the base particle through ParticleClasses::weight
// (8^-l for the converter's files). AMReX-free; the levels' side is in
// src/amrex/pm_level.cpp (the particles, the tags, the contamination) and
// src/amrex/hydro_level.cpp (the tagging, the gas of new levels).
#pragma once

#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace radray {

// The mass classes of the dark matter (empty: one class, the single-mass
// run). Particle index p (0-based, the id minus 1) is of class c when
// first[c] <= p < first[c + 1]; its mass is weight[c] times the base
// particle's (weight[0] = 1).
struct ParticleClasses {
  std::vector<std::int64_t> first;  // nclass + 1 entries, ascending, first[0] = 0
  std::vector<double> weight;       // nclass entries, in (0, 1]
  int nclass() const { return static_cast<int>(weight.size()); }
  bool multi() const { return weight.size() > 1; }
  std::int64_t npart() const { return first.empty() ? 0 : first.back(); }
  int class_of(std::int64_t p) const {
    int c = 0;
    while (c + 1 < nclass() && p >= first[static_cast<std::size_t>(c) + 1]) ++c;
    return c;
  }
  double weight_of(std::int64_t p) const { return weight[static_cast<std::size_t>(class_of(p))]; }
};

namespace zoom {

struct LevelInfo {
  int level = 0;
  std::int64_t offset[3] = {0, 0, 0};  // the grid's first cell, this level's cells, modulo the box
  std::int64_t size[3] = {0, 0, 0};    // the grid's cells
  std::int64_t npart = 0;              // the particles of this class in dm_file
  double mass = 0;                     // per particle: mean matter density x base gas-cell volume
  std::string gas_file, dm_file;
};

struct LevelsFile {
  std::string dir;
  int N = 0;       // the base grid (cells per dimension)
  double box = 0;  // Mpc/h
  std::vector<LevelInfo> lev;
  int nlev() const { return static_cast<int>(lev.size()); }
};

// <dir>/ics_levels.txt; throws when it is missing or malformed.
LevelsFile read_levels_file(const std::string& dir);

// The zoom's particles: the base particles of xv_dm.init whose lattice cell
// (particle n at cell n, i fastest) is not under level 1's grid, then every
// class file. dm_mass0: the base particle's mass in the units of
// ics_levels.txt (1 - Omega_b/Omega_m with Ndm = N), checked against the
// file's to 1e-5. Fills xv (6 floats per particle) and the classes.
void read_particles(const LevelsFile& L, double dm_mass0, std::vector<float>& xv, ParticleClasses& pc);
// The classes alone (the counts as read_particles finds them), without
// reading the particle files.
ParticleClasses particle_classes(const LevelsFile& L, double dm_mass0);

// u_gas.init.L<l> read by rows. The level's grid covers the level-l cells
// offset .. offset + size - 1 of the periodic box of N 2^l cells.
class GasLevelFile {
 public:
  GasLevelFile(const LevelsFile& L, int level);
  // The cells (i0 .. i0 + ni - 1, j, k) of level l (any periodic image):
  // have[q] = 1 and out[5 q .. 5 q + 4] = the file's five fields where the
  // grid covers cell i0 + q, have[q] = 0 (out untouched) elsewhere.
  void read_row(std::int64_t i0, int ni, std::int64_t j, std::int64_t k, float* out, char* have);

 private:
  std::ifstream f_;
  std::string path_;
  std::int64_t off_[3], size_[3], nl_;
};

}  // namespace zoom
}  // namespace radray
