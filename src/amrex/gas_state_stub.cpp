// amrex_state = 1 without AMReX (RADRAY_AMREX off): check_amrex_state_param
// refuses it, so none of these is reached.
#include <stdexcept>

#include "radray/amrex_state.hpp"
#include "radray/zoom_region.hpp"

namespace radray {

namespace {
[[noreturn]] void no_amrex() { throw std::runtime_error("amrex_state = 1: this build has no AMReX"); }
}  // namespace

void amrex_state_init(Simulation&) { no_amrex(); }
void amrex_state_scatter_gas(Simulation&) { no_amrex(); }
void amrex_state_gather_gas(Simulation&) { no_amrex(); }
void amrex_state_stream_gas(Simulation&, int, int, const StreamFn&) { no_amrex(); }
void amrex_state_fill_gas(Simulation&, int, int, const FillFn&) { no_amrex(); }
void amrex_state_clamp_gas(Simulation&) { no_amrex(); }
void amrex_state_add_metals(Simulation&, const std::vector<std::int64_t>&, const std::vector<double>&) { no_amrex(); }
void amrex_state_release() {}
bool amrex_balance_step(Simulation&, pm::PMState&, double&, double&) { no_amrex(); }
ZoomRegionGeom amrex_zoom_region_geom(int) { no_amrex(); }
void amrex_zoom_region_stream(Simulation&, const int[3], const int[3], const std::vector<int>&, bool, const ZoomRegionFn&,
                              std::int64_t, const int*, const int*) {
  no_amrex();
}

}  // namespace radray
