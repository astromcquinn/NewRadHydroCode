// The parameters of the RT backend switch (include/radray/rt_backend.hpp,
// docs/stage_d.md): rt_backend = serial (the original's ray chains,
// src/ray_tracing.cpp) | amrex (the sorted-ray-array RT on an AMReX level,
// src/amrex/rt_level.cpp, MPI + OpenMP). This file is AMReX-free and part of
// every build: it parses this group's params.txt keys into a Config
// (set_rt_backend_param, called by set_param in src/io.cpp, by radhydro and
// by pm_driver for amrex_max_grid_size), copies the group between Configs
// (the drivers fill s.cfg from ProblemParams::rtm), prints the run header's
// one-line summary and refuses the combinations the level does not implement
// (check_rt_backend_param). The meaning of every parameter is documented at
// its Config field (include/radray/config.hpp). The process functions
// (backend_init, io_rank, ...) and the level's entry points declared in the
// header live in src/amrex/rt_level.cpp or its stub rt_level_stub.cpp.
#include "radray/rt_backend.hpp"

#include <algorithm>
#include <stdexcept>

namespace radray {

// One params.txt entry: true if key belongs to this group (the value is
// then validated and stored, a bad value throws), false for any other key.
// Combinations of parameters are checked later, in check_rt_backend_param.
bool set_rt_backend_param(Config& c, const std::string& key, const std::string& val) {
  if (key == "rt_backend") {
    if (val == "serial")
      c.rt_backend = RTBackend::Serial;
    else if (val == "amrex")
      c.rt_backend = RTBackend::AMReX;
    else
      throw std::runtime_error("rt_backend must be serial or amrex");
    return true;
  }
  if (key == "ray_encoding") {
    if (val == "float")
      c.ray_encoding = RayEncoding::Float;
    else if (val == "rstruct")
      c.ray_encoding = RayEncoding::RStruct;
    else
      throw std::runtime_error("ray_encoding must be float or rstruct");
    return true;
  }
  // the deepest HEALPix level of a ray (config.hpp; 13 = the original);
  // both backends
  if (key == "ray_lside_max") {
    c.ray_lside_max = std::stoi(val);
    if (c.ray_lside_max < 13 || c.ray_lside_max > 17)
      throw std::runtime_error("ray_lside_max must be 13 (the original) .. 17");
    return true;
  }
  // the level of a stellar emission and the split radii (config.hpp; 2 and
  // 1 = the original); serial backend only (check_rt_backend_param)
  if (key == "ray_lside_init") {
    c.ray_lside_init = std::stoi(val);
    if (c.ray_lside_init < 0 || c.ray_lside_init > 2)
      throw std::runtime_error("ray_lside_init must be 0, 1 or 2 (the original)");
    return true;
  }
  if (key == "ray_per_cell") {
    c.ray_per_cell = std::stod(val);
    if (!(c.ray_per_cell > 0 && c.ray_per_cell <= 1))
      throw std::runtime_error("ray_per_cell must be in (0, 1] (1 = the original)");
    return true;
  }
  if (key == "ray_cap_keep") {
    c.ray_cap_keep = std::stoi(val);
    if (c.ray_cap_keep != 0 && c.ray_cap_keep != 1) throw std::runtime_error("ray_cap_keep must be 0 or 1");
    return true;
  }
  if (key == "amrex_max_grid_size") {
    c.amrex_max_grid_size = std::stoi(val);
    if (c.amrex_max_grid_size < 4) throw std::runtime_error("amrex_max_grid_size must be >= 4");
    return true;
  }
  // ghost layers of the level's optical depth and deposit arrays: a ray
  // moves at most 2 cells per substep with rt_cells_per_substep = 1; the
  // level raises the value to k + 1 for k cells per substep (the summary)
  if (key == "amrex_ghosts") {
    c.amrex_ghosts = std::stoi(val);
    if (c.amrex_ghosts < 2) throw std::runtime_error("amrex_ghosts must be >= 2 (the ray reach)");
    return true;
  }
  if (key == "amrex_slab") {
    if (val == "1")
      c.amrex_slab = true;
    else if (val == "0")
      c.amrex_slab = false;
    else
      throw std::runtime_error("amrex_slab must be 0 or 1");
    return true;
  }
  // the moment RT on the level (rt_method = m1 | otvet, src/amrex/moment_level.cpp,
  // docs/stage_e_moments.md): exact keeps the serial summation order of the
  // statistics, fixed uses decomposition-independent fixed-point sums
  if (key == "amrex_moment_stats") {
    if (val == "exact")
      c.amrex_moment_stats = 0;
    else if (val == "fixed")
      c.amrex_moment_stats = 1;
    else
      throw std::runtime_error("amrex_moment_stats must be exact or fixed");
    return true;
  }
  if (key == "amrex_moment_fft_threads") {
    c.amrex_moment_fft_threads = std::stoi(val);
    if (c.amrex_moment_fft_threads < 0) throw std::runtime_error("amrex_moment_fft_threads must be >= 0");
    return true;
  }
  // z-slabs (amrex_slab = 1): k-planes per slab; 0 = about N / ranks
  // (amrex_slab_planes below), an even number
  if (key == "amrex_slab_planes") {
    c.amrex_slab_planes = std::stoi(val);
    if (c.amrex_slab_planes < 0 || c.amrex_slab_planes % 2 != 0)
      throw std::runtime_error("amrex_slab_planes must be 0 (about N / ranks) or a positive even number");
    return true;
  }
  // Stage F3, the rays across refinement levels (docs/stage_f.md section 3;
  // both act only with amrex_max_level > 0): splitting on arrival in a finer
  // level, and the deposit of a fine ray in a ghost cell outside its level
  if (key == "amrex_split_on_entry") {
    c.amrex_split_on_entry = std::stoi(val);
    if (c.amrex_split_on_entry != 0 && c.amrex_split_on_entry != 1)
      throw std::runtime_error("amrex_split_on_entry must be 0 or 1");
    return true;
  }
  // the deep levels' transport sub-cycling (docs/zoom_turbulence.md 4.4)
  if (key == "rt_level_cells_max") {
    c.rt_level_cells_max = std::stoi(val);
    const int K = c.rt_level_cells_max;
    if (K < 0 || K > 16 || (K & (K - 1)) != 0)
      throw std::runtime_error("rt_level_cells_max must be 0 (off) or a power of 2 up to 16");
    return true;
  }
  if (key == "rt_absorb_diag") {
    c.rt_absorb_diag = std::stoi(val);
    if (c.rt_absorb_diag != 0 && c.rt_absorb_diag != 1) throw std::runtime_error("rt_absorb_diag must be 0 or 1");
    return true;
  }
  if (key == "amrex_ghost_rule") {
    // by name or by the Config code (0..3)
    if (val == "sqrt" || val == "0") c.amrex_ghost_rule = 0;
    else if (val == "parent" || val == "1") c.amrex_ghost_rule = 1;
    else if (val == "half" || val == "2") c.amrex_ghost_rule = 2;
    else if (val == "conserve" || val == "3") c.amrex_ghost_rule = 3;
    else throw std::runtime_error("amrex_ghost_rule must be sqrt, parent, half or conserve");
    return true;
  }
  // cells a ray may cross per substep for the neighbour-only Redistribute
  // of the rays; 0 = AMReX's global Redistribute (docs/stage_d.md)
  if (key == "amrex_redist_local") {
    c.amrex_redist_local = std::stoi(val);
    if (c.amrex_redist_local < 0) throw std::runtime_error("amrex_redist_local must be >= 0");
    return true;
  }
  return false;
}

// Every field of the group, from the parsed ProblemParams::rtm into the
// simulation's Config (the drivers, after init_simulation).
void copy_rt_backend_param(const Config& from, Config& to) {
  to.rt_backend = from.rt_backend;
  to.ray_encoding = from.ray_encoding;
  to.ray_lside_max = from.ray_lside_max;
  to.ray_cap_keep = from.ray_cap_keep;
  to.ray_lside_init = from.ray_lside_init;
  to.ray_per_cell = from.ray_per_cell;
  to.amrex_max_grid_size = from.amrex_max_grid_size;
  to.amrex_ghosts = from.amrex_ghosts;
  to.amrex_redist_local = from.amrex_redist_local;
  to.amrex_slab = from.amrex_slab;
  to.amrex_slab_planes = from.amrex_slab_planes;
  to.amrex_moment_stats = from.amrex_moment_stats;
  to.amrex_moment_fft_threads = from.amrex_moment_fft_threads;
  to.amrex_split_on_entry = from.amrex_split_on_entry;
  to.amrex_ghost_rule = from.amrex_ghost_rule;
  to.rt_level_cells_max = from.rt_level_cells_max;
  to.rt_absorb_diag = from.rt_absorb_diag;
}

// One line for the run header (rt_driver, radhydro): the values the level
// will actually use, not the raw parameters.
std::string rt_backend_summary(const Config& c) {
  if (!use_amrex(c)) return "rt_backend = serial";
  // the values the level uses: at least the reach k+1 of one substep for
  // rt_cells_per_substep = k (src/amrex/rt_level.cpp)
  const int reach = c.rt_cells_per_substep + 1;
  return "rt_backend = amrex (ray_encoding = " +
         std::string(c.ray_encoding == RayEncoding::RStruct ? "rstruct" : "float") +
         (c.amrex_slab ? ", z-slabs of " +
                             (c.amrex_slab_planes ? std::to_string(c.amrex_slab_planes) : std::string("N / ranks")) +
                             " planes"
                       : ", max_grid_size = " + std::to_string(c.amrex_max_grid_size)) +
         (c.rt_method != RTMethod::Rays
              ? std::string(", moment stats = ") + (c.amrex_moment_stats ? "fixed" : "exact")
              : ", ghosts = " + std::to_string(std::max(c.amrex_ghosts, reach))) +
         ", redist_local = " +
         std::to_string(c.amrex_redist_local > 0 ? std::max(c.amrex_redist_local, reach) : 0) + ")";
}

// Refuses what the level does not implement; called once by the drivers
// after all parameters are set. The serial backend only needs the float
// ray layout (rstruct is the level's compact encoding, docs/stage_d.md).
void check_rt_backend_param(const Config& c) {
  // the R-struct holds the HEALPix id in 30 bits and r in 16 (1/8 cell)
  if (c.ray_lside_max > rayp::lside_max && c.ray_encoding != RayEncoding::Float)
    throw std::runtime_error("ray_lside_max > 13 needs ray_encoding = float (rstruct holds the pixel id in "
                             "30 bits and the radius in 16)");
  // ray_lside_init, ray_per_cell: only where the geometry reaches every
  // user of the rays' levels (the serial ray tracer)
  if (c.ray_lside_init != rayp::lside_init || c.ray_per_cell != rayp::ray_per_cell) {
    const std::string what = "ray_lside_init != 2 or ray_per_cell != 1 ";
    if (use_amrex(c))
      throw std::runtime_error(what + "needs rt_backend = serial (the level's ray encoding and "
                                      "sub-cycling assume the original levels)");
    if (c.legacy_rt) throw std::runtime_error(what + "needs legacy_rt = 0");
    if (c.rt_method != RTMethod::Rays) throw std::runtime_error(what + "needs rt_method = rays");
    if (c.recomb_rad) throw std::runtime_error(what + "is not implemented with recomb_rad = 1");
    if (c.plane_parallel) throw std::runtime_error(what + "is not implemented with plane_parallel = 1");
  }
  if (!use_amrex(c)) {
    if (c.ray_encoding != RayEncoding::Float)
      throw std::runtime_error("ray_encoding = rstruct needs rt_backend = amrex");
    return;
  }
  if (!amrex_available())
    throw std::runtime_error("rt_backend = amrex: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
  if (c.legacy_rt)
    throw std::runtime_error(
        "rt_backend = amrex needs legacy_rt = 0: sorted ray arrays cannot reproduce the "
        "original's zombie-ray thresholds (docs/design_parallel_and_encoding.md section 0.1)");
  // (the moment hierarchy, amrex_max_level > 0, runs M1 on boxes: docs/moment_amr.md)
  if (c.rt_method != RTMethod::Rays && !c.amrex_slab && c.amrex_max_level == 0)
    throw std::runtime_error("rt_method = m1 | otvet with rt_backend = amrex needs amrex_slab = 1 (z-slabs)");
  if (c.recomb_rad && c.rt_method == RTMethod::Rays)
    throw std::runtime_error("rt_backend = amrex does not implement recomb_rad with the rays yet");
  // deterministic_parallel is the serial backend's thread scheme (docs/parallel.md);
  // the level is rank- and thread-independent by construction
  if (c.det_parallel && c.rt_method == RTMethod::Rays)
    throw std::runtime_error("rt_backend = amrex: deterministic_parallel applies to the serial backend only");
  if (c.rt_level_cells_max > 0) {
    if (c.rt_method != RTMethod::Rays)
      throw std::runtime_error("rt_level_cells_max > 0 sub-cycles the rays of the refined levels (rt_method = rays)");
    if (c.rt_level_cells_max < c.rt_cells_per_substep)
      throw std::runtime_error("rt_level_cells_max must be 0 or at least rt_cells_per_substep");
    if (c.plane_parallel)
      throw std::runtime_error("rt_level_cells_max > 0 is not implemented with plane_parallel = 1");
  }
  // the level holds one gas cell per RT cell (no averaging of N_rt_gas^3 cells)
  if (c.N_rt_gas != 1) throw std::runtime_error("rt_backend = amrex needs N_rt_gas = 1");
  if (c.otvet_background)
    throw std::runtime_error("otvet_background = ga01 is implemented on the serial moment solver only "
                             "(docs/otvet_background.md)");
}

// The k-planes per slab of amrex_slab = 1 (gs::make_decomposition builds
// the slabs; the moment RT's decomposition, docs/stage_e_moments.md).
int amrex_slab_planes(const Config& c, int N, int nranks) {
  if (c.amrex_slab_planes > 0) return c.amrex_slab_planes;
  // about N / ranks, even, dividing N (N even); at least 2
  int p = std::max(2, (N / std::max(nranks, 1)) / 2 * 2);
  while (p > 2 && N % p != 0) p -= 2;
  return p;
}

}  // namespace radray
