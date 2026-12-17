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
  // Several zoom regions (docs/zoom_turbulence.md 4.2, "Several disjoint
  // regions per level"): the patch tree of the initial conditions, empty
  // when every level has one patch (then nothing below is used and every
  // code path is the single-region one). Patch q holds the particles
  // pfirst[q] .. pfirst[q + 1] - 1, all of class plevel[q]; pparent[q] is
  // the patch it nests in (-1 for patch 0, the base). Patches are in
  // particle order: the base, then the patches of level 1, 2, ...
  std::vector<std::int64_t> pfirst;  // npatch + 1 entries
  std::vector<std::int32_t> plevel, pparent;
  int nclass() const { return static_cast<int>(weight.size()); }
  bool multi() const { return weight.size() > 1; }
  bool regions() const { return !plevel.empty(); }
  int npatch() const { return static_cast<int>(plevel.size()); }
  std::int64_t npart() const { return first.empty() ? 0 : first.back(); }
  int class_of(std::int64_t p) const {
    int c = 0;
    while (c + 1 < nclass() && p >= first[static_cast<std::size_t>(c) + 1]) ++c;
    return c;
  }
  double weight_of(std::int64_t p) const { return weight[static_cast<std::size_t>(class_of(p))]; }
  // the patch of particle index p (regions() only)
  int patch_of(std::int64_t p) const {
    int lo = 0, hi = npatch() - 1;  // the last q with pfirst[q] <= p
    while (lo < hi) {
      const int mid = (lo + hi + 1) / 2;
      if (pfirst[static_cast<std::size_t>(mid)] <= p)
        lo = mid;
      else
        hi = mid - 1;
    }
    return lo;
  }
  // the ancestor of patch q on level l (<= plevel[q]; q itself on its own level)
  int ancestor(int q, int l) const {
    while (q >= 0 && plevel[static_cast<std::size_t>(q)] > l) q = pparent[static_cast<std::size_t>(q)];
    return q;
  }
};

namespace zoom {

struct LevelInfo {
  int level = 0;
  int patch = 0;                       // its index among the level's patches ([level l patch q])
  int parent = 0;                      // the parent's patch index on level - 1 (-1 for level 0)
  std::int64_t offset[3] = {0, 0, 0};  // the grid's first cell, this level's cells, modulo the box
  std::int64_t size[3] = {0, 0, 0};    // the grid's cells
  std::int64_t npart = 0;              // the particles of this class in dm_file
  double mass = 0;                     // per particle: mean matter density x base gas-cell volume
  std::string gas_file, dm_file;
};

// Several patches per level (docs/zoom_turbulence.md 4.2, "Several disjoint
// regions per level"): [level l] is patch 0 of level l, [level l patch q]
// (q = 1, 2, ... in order, after the level's first block) the others, each
// with parent = its parent's patch index on level l - 1 (default 0). lev[l]
// is patch 0 (as before), patches[l] all of the level's.
struct LevelsFile {
  std::string dir;
  int N = 0;       // the base grid (cells per dimension)
  double box = 0;  // Mpc/h
  std::vector<LevelInfo> lev;
  std::vector<std::vector<LevelInfo>> patches;
  int nlev() const { return static_cast<int>(lev.size()); }
  // some level has more than one patch
  bool multi_patch() const {
    for (const auto& p : patches)
      if (p.size() > 1) return true;
    return false;
  }
};

// <dir>/ics_levels.txt; throws when it is missing or malformed.
LevelsFile read_levels_file(const std::string& dir);

// The zoom's particles: the base particles of xv_dm.init whose lattice cell
// (particle n at cell n, i fastest) is not under level 1's grid (any of its
// patches), then every class file (a class's patches in patch order).
// dm_mass0: the base particle's mass in the units of ics_levels.txt
// (1 - Omega_b/Omega_m with Ndm = N), checked against the file's to 1e-5.
// Fills xv (6 floats per particle) and the classes (with the patch table
// when some level has several patches).
void read_particles(const LevelsFile& L, double dm_mass0, std::vector<float>& xv, ParticleClasses& pc);
// The classes alone (the counts as read_particles finds them), without
// reading the particle files.
ParticleClasses particle_classes(const LevelsFile& L, double dm_mass0);

// u_gas.init.L<l> (or a patch's file) read by rows. The patch's grid covers
// the level-l cells offset .. offset + size - 1 of the periodic box of
// N 2^l cells.
class GasLevelFile {
 public:
  GasLevelFile(const LevelsFile& L, int level, int patch = 0);
  // The cells (i0 .. i0 + ni - 1, j, k) of level l (any periodic image):
  // have[q] = 1 and out[5 q .. 5 q + 4] = the file's five fields where the
  // grid covers cell i0 + q, have[q] = 0 (out untouched) elsewhere.
  void read_row(std::int64_t i0, int ni, std::int64_t j, std::int64_t k, float* out, char* have);

 private:
  std::ifstream f_;
  std::string path_;
  std::int64_t off_[3], size_[3], nl_;
};

// ---- Several zoom regions: the tags per region (AMReX-free; the occupancy
// counts come from src/amrex/pm_level.cpp, docs/zoom_turbulence.md 4.2,
// "Several disjoint regions per level") ---------------------------------

// A tag box of level `level`: first cell and count per axis in that level's
// cells, first + count > the level's width for a box across the periodic
// boundary; the patches (global indices, ParticleClasses) whose particles
// it holds.
struct RegionBox {
  int level = 0;
  std::int64_t lo[3] = {0, 0, 0}, cnt[3] = {0, 0, 0};
  std::vector<int> patches;
  bool wraps(std::int64_t nl) const { return lo[0] + cnt[0] > nl || lo[1] + cnt[1] > nl || lo[2] + cnt[2] > nl; }
};

// The shortest periodic arc of the cells with occ > 0 on a circle of n cells
// (the complement of the longest empty run, the first of equals), then
// trimmed: at most floor(trim/2 x the total count) particles dropped at each
// end, never below one cell (zoom_tag_trim). False when every cell is
// empty. The arithmetic of the single-region zoom_boxes (pm_level.cpp).
bool periodic_arc(const std::int64_t* occ, std::int64_t n, double trim, std::int64_t& lo, std::int64_t& cnt);

// The merging rule of a level's tag boxes (all of one level, n = the level's
// width): two boxes are replaced by their bounding box when, each grown by
// `grow` cells and rounded out to multiples of `bf` (what AMReX does to the
// tags of level l before clustering them: amrex_n_error_buf, then the
// coarsening by blocking_factor / ref_ratio), they overlap, or their union
// covers at least `eff` of its bounding box (AMReX's clustering criterion,
// amrex_grid_eff, on the grown, rounded boxes). Boxes that only touch (a
// face, an edge or a corner) stay separate unless the efficiency criterion
// holds (user decision 2026-12-13): two regions meeting at a corner would
// otherwise become a bounding box many times their volume; the level is
// then one connected, non-rectangular region for the level solve. Repeated
// until no pair merges; a merged box's patches are the union, and the boxes
// stay in the order of their smallest patch. Boxes across the periodic
// boundary are not merged.
std::vector<RegionBox> merge_region_boxes(std::vector<RegionBox> boxes, std::int64_t n, int grow, int bf, double eff);

// Whether two boxes of a level touch or overlap after growing by `grow` and
// rounding out to `bf` (the test merge_region_boxes no longer merges on;
// radhydro reports such pairs once).
bool region_boxes_touch(const RegionBox& x, const RegionBox& y, int grow, int bf);

// The tag boxes of levels 0 .. nlev - 1 from the per-patch occupancy lines:
// occ[q] (q = 1 .. npatch - 1; occ[0] unused) holds 3 lines of
// (N << (plevel[q] - 1)) counts, axis by axis, of the level-(plevel[q] - 1)
// cells holding a particle of patch q or of its descendants. Per level l:
// one box per patch of level l + 1 (periodic_arc per axis), cut to the
// merged box holding its parent patch on level l - 1 when trim > 0 (as
// zoom_boxes cuts to the level above), then merged (merge_region_boxes).
// patch_boxes (optional): every patch's own box before the merging (index
// q; level -1 when it had no particle or lies below nlev).
std::vector<RegionBox> region_tag_boxes(const ParticleClasses& pc, int nlev, int N,
                                        const std::vector<std::vector<std::int64_t>>& occ, double trim, int grow,
                                        int bf, double eff, std::vector<RegionBox>* patch_boxes = nullptr);

}  // namespace zoom
}  // namespace radray
