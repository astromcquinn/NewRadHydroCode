// pm_backend = amrex without AMReX in the build (RADRAY_AMREX off): the
// level functions throw (the process functions are in rt_level_stub.cpp).
#include <stdexcept>

#include "radray/pm_backend.hpp"

namespace radray {

namespace {
[[noreturn]] void no_amrex() {
  throw std::runtime_error("pm_backend = amrex: this build has no AMReX (cmake -DRADRAY_AMREX=ON)");
}
}  // namespace

void amrex_pm_step(pm::PMState&, float*, float*, SimClock&, const Units&) { no_amrex(); }
void amrex_pm_step_unsplit(pm::PMState&, float*, const float*, double, SimClock&, const Units&) {
  no_amrex();
}
void amrex_pm_fields(pm::PMState&, const float*, double) { no_amrex(); }
void amrex_pm_power_spectrum(pm::PMState&, double, std::vector<double>&, std::vector<double>&) { no_amrex(); }
void amrex_pm_force_at(pm::PMState&, const std::vector<float>&, std::vector<double>&, std::vector<int>*) { no_amrex(); }
std::string amrex_pm_timers(const pm::PMState&) { return ""; }
void amrex_pm_load_particles(pm::PMState&) { no_amrex(); }
void amrex_pm_zoom_boxes(pm::PMState&, int, std::vector<std::int64_t>&, double) { no_amrex(); }
void amrex_pm_zoom_contamination(pm::PMState&, const std::vector<std::int64_t>&, ZoomContamination&) { no_amrex(); }
void amrex_pm_zoom_regions(pm::PMState&, int, double, int, int, double, std::vector<zoom::RegionBox>&,
                           std::vector<zoom::RegionBox>*) {
  no_amrex();
}
void amrex_pm_zoom_region_contamination(pm::PMState&, const std::vector<zoom::RegionBox>&,
                                        std::vector<ZoomRegionContamination>&) {
  no_amrex();
}
std::int64_t amrex_pm_add_stars(pm::PMState&, const std::vector<SinkEvent>&, double) { no_amrex(); }
std::int64_t amrex_pm_gather_stars(pm::PMState&) { no_amrex(); }
void amrex_pm_load_stars(pm::PMState&) { no_amrex(); }
void amrex_pm_gather_particles(pm::PMState&) { no_amrex(); }
void amrex_pm_drift(pm::PMState&, double) { no_amrex(); }
bool amrex_pm_subcycled(const pm::PMState&) { return false; }
void amrex_pm_subcycle_call(pm::PMState&, const SimClock&) { no_amrex(); }
void amrex_pm_subcycle_finish(pm::PMState&, SimClock&) { no_amrex(); }

}  // namespace radray
