// The parameters of the hydro backend switch (include/radray/hydro_backend.hpp,
// docs/stage_e_hydro.md): hydro_backend = serial (the unsplit step on the
// host arrays, src/hydro_unsplit.cpp) | amrex (the same step on AMReX
// MultiFabs, src/amrex/hydro_level.cpp, MPI + OpenMP). Also the parameters
// of the refined gas hierarchy of Stage F (amrex_max_level and the AMReX
// gridding parameters, docs/stage_f.md section 1) and of the star-formation
// sink (sf_overdensity, sf_efficiency; docs/stage_f.md section 2), which
// only exist on that backend. This file is AMReX-free and part of every
// build: set_hydro_backend_param is called by the hydro_driver and radhydro
// parameter parsers, the copy / summary / check functions by the drivers
// after the parameters are read. The meaning of every parameter is
// documented at its Config field (include/radray/config.hpp). The level's
// entry points live in src/amrex/hydro_level.cpp or its stub.
#include "radray/hydro_backend.hpp"
#include "radray/params.hpp"

#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "radray/rt_backend.hpp"

namespace radray {

// One params.txt entry: true if key belongs to this group (the value is
// validated and stored, a bad value throws), false for any other key.
bool set_hydro_backend_param(Config& c, const std::string& key, const std::string& val) {
  if (key == "hydro_backend") {
    if (val == "serial")
      c.hydro_backend = HydroBackend::Serial;
    else if (val == "amrex")
      c.hydro_backend = HydroBackend::AMReX;
    else
      throw std::runtime_error("hydro_backend must be serial or amrex");
    return true;
  }
  // box size of the hydro level's own decomposition; 0 = amrex_max_grid_size
  // (required with amrex_state = 1, where the three levels share one
  // decomposition, check_amrex_state_param)
  if (key == "amrex_hydro_max_grid_size") {
    c.amrex_hydro_max_grid_size = param_int(key, val);
    if (c.amrex_hydro_max_grid_size != 0 && c.amrex_hydro_max_grid_size < 4)
      throw std::runtime_error("amrex_hydro_max_grid_size must be >= 4 (or 0: amrex_max_grid_size)");
    return true;
  }
  // Stage F: the hierarchy (docs/stage_f.md section 1). amrex_max_level is
  // the number of refined levels (0 = the single-level Stage E step);
  // amrex_refine_mass the Lagrangian tagging threshold (a level-l cell is
  // refined above amrex_refine_mass * 8^l times the mean gas density);
  // amrex_regrid_every counts hydro calls (two per radhydro step); the rest
  // are AMReX's gridding parameters of the refined levels.
  if (key == "amrex_max_level") {
    c.amrex_max_level = param_int(key, val);
    if (c.amrex_max_level < 0 || c.amrex_max_level > 8) throw std::runtime_error("amrex_max_level must be 0..8");
    return true;
  }
  if (key == "amrex_refine_mass") {
    c.amrex_refine_mass = param_double(key, val);
    if (!(c.amrex_refine_mass > 0)) throw std::runtime_error("amrex_refine_mass must be > 0");
    return true;
  }
  if (key == "amrex_regrid_every") {
    c.amrex_regrid_every = param_int(key, val);
    if (c.amrex_regrid_every < 1) throw std::runtime_error("amrex_regrid_every must be >= 1");
    return true;
  }
  if (key == "amrex_fine_max_grid_size") {
    c.amrex_fine_max_grid_size = param_int(key, val);
    if (c.amrex_fine_max_grid_size < 4) throw std::runtime_error("amrex_fine_max_grid_size must be >= 4");
    return true;
  }
  if (key == "amrex_blocking_factor") {
    c.amrex_blocking_factor = param_int(key, val);
    if (c.amrex_blocking_factor < 2) throw std::runtime_error("amrex_blocking_factor must be >= 2");
    return true;
  }
  if (key == "amrex_n_error_buf") {
    c.amrex_n_error_buf = param_int(key, val);
    if (c.amrex_n_error_buf < 0) throw std::runtime_error("amrex_n_error_buf must be >= 0");
    return true;
  }
  if (key == "amrex_grid_eff") {
    c.amrex_grid_eff = param_double(key, val);
    if (!(c.amrex_grid_eff > 0 && c.amrex_grid_eff <= 1)) throw std::runtime_error("amrex_grid_eff must be in (0, 1]");
    return true;
  }
  // a fixed region refined to amrex_max_level in addition to the density
  // criterion (the zoom and test hierarchies of docs/stage_f.md)
  if (key == "amrex_refine_box" || key == "amrex_refine_box_fine") {
    // amrex_refine_box_fine: box l in level-l cells, up to 8 boxes per chain,
    // up to 4 chains separated by ';' (each the same number of boxes)
    const bool fine = key == "amrex_refine_box_fine";
    const std::size_t nmax = fine ? 48 : 24;
    // i0,j0,k0,i1,j1,k1[,i0,...] (level-0 cells, inclusive): one box per level;
    // a malformed number empties the list so that the message below is thrown
    std::vector<std::vector<int>> chains;
    std::size_t cpos = 0;
    try {
      while (true) {
        const std::size_t ce = fine ? val.find(';', cpos) : std::string::npos;
        const std::string cv = val.substr(cpos, ce == std::string::npos ? std::string::npos : ce - cpos);
        std::vector<int> v;
        std::size_t pos = 0;
        while (pos <= cv.size()) {
          const std::size_t e = cv.find(',', pos);
          v.push_back(param_int(key, cv.substr(pos, e == std::string::npos ? std::string::npos : e - pos)));
          if (e == std::string::npos) break;
          pos = e + 1;
        }
        chains.push_back(v);
        if (ce == std::string::npos) break;
        cpos = ce + 1;
      }
    } catch (const std::exception&) {
      chains.clear();
    }
    bool ok = !chains.empty() && chains.size() <= 4;
    for (const std::vector<int>& v : chains)
      ok = ok && !v.empty() && v.size() % 6 == 0 && v.size() <= nmax && v.size() == chains[0].size();
    ok = ok && chains.size() * chains[0].size() <= static_cast<std::size_t>(Config::kRefineBoxInts);
    if (!ok)
      throw std::runtime_error(
          fine ? "amrex_refine_box_fine must be i0,j0,k0,i1,j1,k1 (level-l cells of box l, inclusive), up to 8 boxes; "
                 "up to 4 chains of as many boxes separated by ';', 24 boxes in all"
               : "amrex_refine_box must be i0,j0,k0,i1,j1,k1 (level-0 cells, inclusive), up to 4 boxes (one per level)");
    c.amrex_refine_box_fine = fine ? 1 : 0;
    c.amrex_refine_nchain = static_cast<int>(chains.size());
    for (std::size_t q = 0; q < chains.size(); ++q)
      for (std::size_t m = 0; m < chains[q].size(); ++m) c.amrex_refine_box[q * chains[0].size() + m] = chains[q][m];
    c.amrex_refine_nbox = static_cast<int>(chains[0].size() / 6);
    return true;
  }
  // the star-formation sink (docs/stage_f.md section 2): a cell above the gas
  // overdensity sf_overdensity loses min(1, sf_efficiency dt / t_ff) of its
  // mass per hydro call (to a star particle with amrex_state = 1)
  if (key == "sf_overdensity") {
    c.sf_overdensity = param_double(key, val);
    if (!(c.sf_overdensity >= 0)) throw std::runtime_error("sf_overdensity must be >= 0 (0 = off)");
    return true;
  }
  if (key == "sf_efficiency") {
    c.sf_efficiency = param_double(key, val);
    if (!(c.sf_efficiency > 0 && c.sf_efficiency <= 1e6)) throw std::runtime_error("sf_efficiency must be > 0");
    return true;
  }
  if (key == "sf_max_fraction") {
    c.sf_max_fraction = param_double(key, val);
    if (!(c.sf_max_fraction > 0 && c.sf_max_fraction <= 1))
      throw std::runtime_error("sf_max_fraction must be in (0, 1]");
    return true;
  }
  return false;
}

// Every field of the group, from the parsed Config into the simulation's.
void copy_hydro_backend_param(const Config& from, Config& to) {
  to.hydro_backend = from.hydro_backend;
  to.amrex_hydro_max_grid_size = from.amrex_hydro_max_grid_size;
  to.amrex_max_level = from.amrex_max_level;
  to.amrex_refine_mass = from.amrex_refine_mass;
  to.amrex_regrid_every = from.amrex_regrid_every;
  to.amrex_fine_max_grid_size = from.amrex_fine_max_grid_size;
  to.amrex_blocking_factor = from.amrex_blocking_factor;
  to.amrex_n_error_buf = from.amrex_n_error_buf;
  to.amrex_grid_eff = from.amrex_grid_eff;
  for (int m = 0; m < Config::kRefineBoxInts; ++m) to.amrex_refine_box[m] = from.amrex_refine_box[m];
  to.amrex_refine_box_fine = from.amrex_refine_box_fine;
  to.amrex_refine_nchain = from.amrex_refine_nchain;
  to.amrex_refine_nbox = from.amrex_refine_nbox;
  to.sf_overdensity = from.sf_overdensity;
  to.sf_efficiency = from.sf_efficiency;
  to.sf_max_fraction = from.sf_max_fraction;
}

// One line for the run header (hydro_driver, radhydro).
std::string hydro_backend_summary(const Config& c) {
  if (!use_amrex_hydro(c)) return "hydro_backend = serial";
  std::string s = "hydro_backend = amrex (max_grid_size = " +
                  std::to_string(c.amrex_hydro_max_grid_size ? c.amrex_hydro_max_grid_size : c.amrex_max_grid_size);
  if (c.amrex_max_level > 0)
    s += ", max_level = " + std::to_string(c.amrex_max_level) + ", refine_mass = " + std::to_string(c.amrex_refine_mass) +
         ", regrid_every = " + std::to_string(c.amrex_regrid_every) + ", fine boxes " +
         std::to_string(c.amrex_fine_max_grid_size) + "/" + std::to_string(c.amrex_blocking_factor);
  if (c.sf_overdensity > 0)
    s += ", sink above " + std::to_string(c.sf_overdensity) + " x mean, efficiency " + std::to_string(c.sf_efficiency) +
         " per t_ff" + (c.sf_max_fraction < 1 ? ", at most " + std::to_string(c.sf_max_fraction) + " of a cell" : std::string());
  return s + ")";
}

// Refuses what the backend does not implement; called once by the drivers
// after all parameters are set.
void check_hydro_backend_param(const Config& c) {
  if (c.sf_overdensity > 0 && !use_amrex_hydro(c) && c.hydro_scheme != HydroScheme::Unsplit)
    throw std::runtime_error("sf_overdensity > 0 (the star-formation sink) needs hydro_scheme = unsplit or hydro_backend = amrex");
  if (c.hydro_ppm && c.hydro_scheme != HydroScheme::Unsplit)
    throw std::runtime_error("hydro_recon = ppm needs hydro_scheme = unsplit");
  if (c.hydro_ppm && (use_amrex_hydro(c) || c.amrex_state))
    throw std::runtime_error("hydro_recon = ppm is implemented on the serial unsplit step only (the AMReX levels "
                             "carry 2 ghost cells, the parabolae need 3; docs/hydro_unsplit.md section 11)");
  if (!use_amrex_hydro(c)) return;
  if (!amrex_available())
    throw std::runtime_error("hydro_backend = amrex: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
  if (c.hydro_scheme != HydroScheme::Unsplit)
    throw std::runtime_error("hydro_backend = amrex needs hydro_scheme = unsplit (the legacy split scheme "
                             "with its pencil FFT stays on the serial code)");
  // AMReX requires every box of a hierarchy to be a multiple of the
  // blocking factor, level 0's boxes included
  if (c.amrex_max_level > 0) {
    if (c.amrex_fine_max_grid_size % c.amrex_blocking_factor != 0)
      throw std::runtime_error("amrex_fine_max_grid_size must be a multiple of amrex_blocking_factor");
    const int mgs0 = c.amrex_hydro_max_grid_size ? c.amrex_hydro_max_grid_size : c.amrex_max_grid_size;
    if (mgs0 % c.amrex_blocking_factor != 0)
      throw std::runtime_error("amrex_max_level > 0: the level-0 box size must be a multiple of amrex_blocking_factor");
  }
}

}  // namespace radray
