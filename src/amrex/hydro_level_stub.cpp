// hydro_backend = amrex without AMReX in the build (RADRAY_AMREX off): the
// level functions throw.
#include <stdexcept>

#include "radray/hydro_backend.hpp"

namespace radray {

void amrex_hydro_take_sink_events(std::vector<SinkEvent>& out) { out.clear(); }
void amrex_hydro_step(const Config&, const Units&, double, double, GasGrid&, HydroState&) {
  throw std::runtime_error("hydro_backend = amrex: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}
std::string amrex_hydro_timers() { return ""; }
int amrex_hydro_finest_level() { return 0; }
void amrex_hydro_write_levels(const std::string&) {}
void amrex_hydro_read_levels(const Config&, int, const std::string&) { throw std::runtime_error("hydro_backend = amrex: this build has no AMReX"); }
void amrex_hydro_release() {}
void amrex_hydro_set_zoom_tags(const std::vector<std::int64_t>&, bool, int) {
  throw std::runtime_error("zoom_levels = 1: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}
void amrex_hydro_set_level_ics(const std::string&, LevelIcsCell) {
  throw std::runtime_error("zoom_levels = 1: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}
std::vector<std::int64_t> amrex_hydro_level_boxes() { return {}; }
std::vector<std::int64_t> amrex_hydro_level_region_boxes() { return {}; }
int amrex_hydro_level_regions(int) { return 0; }
int amrex_hydro_leaf_regions() { return 0; }
void amrex_hydro_gas_slice_stack(int, int, std::vector<GasSliceLevel>&, int&) {
  throw std::runtime_error("zoom_levels = 1: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}
void amrex_hydro_set_zoom_region_tags(const std::vector<std::int64_t>&) {
  throw std::runtime_error("zoom_levels = 1: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}
void amrex_hydro_gas_slice(int, int, std::vector<float>&, int&, int&, int&, int[4], int) {
  throw std::runtime_error("zoom_levels = 1: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}

}  // namespace radray
