// Cosmology, unit conversions and time stepping.
// Ports of cosmo_tools.f90 (calc_sim_var, calc_dt_from_da, calc_da_from_dt),
// radhydro.f90 (init_variables: year; calc_timestep: RT part; radhydro:
// clock update) restricted to what the RT step needs.
#pragma once

#include <cmath>
#include <cstdint>
#include <iosfwd>
#include <string>

#include "radray/config.hpp"

namespace radray {

// radhydro_global.f90 time-stepping parameters (real(8) parameters; ra_max
// is initialised from the real(4) literal 0.1)
namespace stepp {
constexpr double ra_max = static_cast<double>(0.1f);
constexpr double dt_gas_factor = 0.5;
constexpr double dt_pm_factor = 0.5;
}  // namespace stepp

// Time-stepping state (radhydro_global.f90 "Sim" + "Cosmo" time variables).
struct SimClock {
  int istep = 0;
  int istep_rt = 0;
  int nstep_rt = 0;
  double da_sim = 0, dt_sim = 0;
  double dt_rt = 0, dtyr_rt = 0, dtsec_rt = 0;
  double dt_yr = 0, dt_sec = 0;
  double redshift = 0, scalefactor = 0, year = 0;
  // light-travel cells owed to / by the next hydro step (rt_substep_carry)
  double rt_carry = 0;

  // radhydro_global.f90 "Sim" speed variables. Set by summarize_gas (gas)
  // and pm_tools.f90 calc_kick (DM) in grid units; calc_timestep reads
  // cmax_gas and amax_dm and then converts all of them to km/s and
  // km/s/Gyr in place, as the original does (docs/port_notes_pm.md Q3).
  double cmax_gas = 0, vmax_gas = 0, vrms_gas = 0;
  double amax_dm = 0, arms_dm = 0, vmax_dm = 0, vrms_dm = 0;
};

// Quantities set by calc_sim_var (radhydro_global.f90 "Cosmo",
// "Unit conversions", "Gas", "RT" variables).
struct Units {
  double Hubble = 0, Tcmb = 0;
  double rho_crit = 0, rhob_avg = 0, rhom_avg = 0;
  double nH_avg = 0, nHe_avg = 0;

  double x_unit = 0, vel_unit = 0, acc_unit = 0;
  double time_unit = 0, year_unit = 0;
  double rho_unit = 0, mass_unit = 0, mp_unit = 0, Msun_unit = 0;
  double eden_unit = 0, cs_unit = 0;
  double temp1_unit = 0, temp2_unit = 0, temp3_unit = 0;
  double H_unit = 0, He_unit = 0;

  double len_gas = 0, vol_gas = 0;
  double Dgas_avg = 0, Dgas_min = 0, Dgas_max = 0, Dgas_frz = 0;
  double vgas_min = 0, vgas_max = 0;
  double Tgas_min = 0, Tgas_max = 0;
  double Tmf_min = 0, Tmf_max = 0;  // MF temperature limits (hydro smooth)
  double temp_min = 0, temp_max = 0;
  // The lower temperature limit of the RT cell physics (photo_cell):
  // temp_min, or max(temp_min, cfg.T_min) at z < cfg.z_floor (the
  // preheating floor, docs/production_run.md section 10). Not an output.
  double temp_floor = 0;
  // The hydro's temperature floor in the units of Tgas_min:
  // Config::thermal_floor / temp1_unit (1/temp1_unit, i.e. 1 K, by default)
  double Thydro_min = 0;
  // The temperature cap (Config::T_max; infinite = off): temp_cap for the
  // RT cell physics [K], Thydro_max for the hydro (thermal energy per unit
  // density, T_max / temp2_unit: the cap is T_max in ionised gas and ~2
  // T_max in neutral gas, where temp1_unit applies)
  double temp_cap = HUGE_VAL;
  double Thydro_max = HUGE_VAL;

  double len_rt = 0, vol_rt = 0;
  double sfr_min = 0, ngam_min = 0, fgam_min = 0, seg_min = 0;
};

// cosmo_tools.f90: calc_sim_var
void calc_sim_var(const Config& cfg, const SimClock& clk, Units& u);

// cosmo_tools.f90: calc_dt_from_da(a,da,dt,dy), in the cosmology c
// (cfg.cosmo)
void calc_dt_from_da(const Cosmology& c, double a, double da, double& dt, double& dy);

// cosmo_tools.f90: calc_da_from_dt(a,da,dt,dy), in the cosmology c
void calc_da_from_dt(const Cosmology& c, double a, double& da, double dt, double& dy);

// radhydro.f90: init_variables (redshift, scalefactor, year at z_init) in
// the cosmology c. The original starts at zinit = 300 (cosmo_parameters.f90);
// here z_init is a params.txt key of every driver.
void init_variables(const Cosmology& c, double z_init, SimClock& clk);

// The params.txt keys of the runtime cosmology (omegam, omegab, hubble0,
// sigma8, ns; cosmo_params.hpp) and of the preheating floor (T_min,
// z_floor), parsed into cfg (a driver's parse-only Config). Returns false
// for any other key.
bool set_cosmology_param(Config& cfg, const std::string& key, const std::string& val);
// Copies them from the parse-only Config `from` into the run's `to`, derives
// the cosmology and checks the floor (T_min >= 0; T_min > 0 needs z_floor).
void copy_cosmology_param(const Config& from, Config& to);
// One line for the run summary, empty when the cosmology is the original
// and the floor is off.
std::string cosmology_summary(const Config& cfg);

// The ICs of tools/ics/make_ics.py record their z_init and cosmology in
// <dir>/ics_info.txt. Throws std::runtime_error if that file exists and its
// z_init or cosmology (omegam, omegab, hubble0, sigma8, ns; the original's
// when absent, as in ICs made before the runtime cosmology) differ from the
// run's. Nothing without the file.
void check_ics_info(const std::string& dir, double z_init, const Cosmology& c);

// radhydro.f90: calc_timestep. One implementation for every driver.
//   Original : the original: istep == 0 -> da = a*ra_max/(1-ra_max);
//              otherwise dt_sim = min(2*dt_gas_factor/cmax_gas,
//              dt_pm_factor/sqrt(amax_dm)), calc_da_from_dt, ra_max limit,
//              calc_dt_from_da.
//   Courant  : the istep > 0 branch from the first step on (hydro tests).
//   Fixed    : da_sim = da_fixed, dt from calc_dt_from_da (the form of the
//              istep == 0 branch; RT and PM tests).
// Then the RT step count (nstep_rt, dt_rt, dtyr_rt, dtsec_rt), istep + 1,
// and the in-place conversion of the speed variables of clk to km/s and
// km/s/Gyr. Prints the original's summary to *out if non-null.
enum class TimestepMode { Original, Courant, Fixed };
struct TimestepInfo {
  int ns_rt = 0;
  double dt_vg = 0, dt_ap = 0;  // years (0 in the istep == 0 / fixed branch)
  double z1 = 0, z2 = 0, a1 = 0, a2 = 0, y1 = 0, y2 = 0;
  // plane_turnon_cfl (the step that starts at plane_z_re): c_hot in code
  // units (0 when the rule did not apply) and whether it shortened the step
  double c_hot = 0;
  bool turnon_capped = false;
  // The RT substep count of the step (docs/rt_substep_carry.md). Output
  // only: nothing in the step depends on these.
  //   rt_dl_c, rt_dl_sub: the comoving light distance of the step and the
  //             length of one substep, k = rt_cells_per_substep RT cells [cm];
  //   rt_x:     the light substeps of the step at c_reduced,
  //             dl_c / dl_sub * c_reduced (what nint rounds);
  //   rt_want:  rt_x plus the carry of the steps before (= rt_x without
  //             rt_substep_carry);
  //   rt_guard: nint(rt_want) < 1, so the at-least-one-substep rule set
  //             nstep_rt = 1 and the radiation moves further than asked;
  //   rt_debt_cut: the carry debt removed by rt_carry_debt_max [substeps];
  //   rt_fixed: nstep_rt is plane_xray_substeps, not a light travel.
  double rt_dl_c = 0, rt_dl_sub = 0;
  double rt_x = 0, rt_want = 0;
  double rt_debt_cut = 0;
  bool rt_guard = false;
  bool rt_fixed = false;
};
TimestepInfo calc_timestep(const Config& cfg, const Units& u, TimestepMode mode, double da_fixed,
                           SimClock& clk, std::ostream* out = nullptr);

// Fixed-da form used by the RT-only driver (= calc_timestep(..., Fixed,
// da_fixed, ...)). Returns ns_rt; *info, if given, receives the step's
// TimestepInfo.
int calc_timestep(const Config& cfg, double da_fixed, SimClock& clk, TimestepInfo* info = nullptr);

// The light travel of the radiation against the request, summed over the
// hydro steps with RT (docs/rt_substep_carry.md). Rays (and the moments'
// signal) move k = rt_cells_per_substep RT cells per substep, so a step of
// nstep_rt substeps moves the radiation nstep_rt k dl_rt, whatever
// c_reduced asked for: c_eff = nstep_rt k dl_rt / dl_c. The two differ by
// the nint rounding (which rt_substep_carry repays) and, when the light of
// a hydro step at c_reduced is less than one substep, by the
// at-least-one-substep rule, which makes the radiation faster than asked.
// Kept by the driver, outside the clock: it is not in the checkpoints, so
// after a restart the sums start again at zero (the carry itself is in the
// clock and continues).
struct RtLightDiag {
  long steps = 0;        // hydro steps with RT added
  long guard_steps = 0;  // of them: the at-least-one-substep rule acted (TimestepInfo::rt_guard)
  long low_steps = 0;    // of them: less than one substep of light at c_reduced (rt_x < 1)
  long guard_run = 0, guard_run_max = 0;  // consecutive guard steps: now, the longest
  // comoving distances [cm]: light at c, at c_reduced (the request), and
  // the distance the radiation moved
  double light = 0, requested = 0, actual = 0;
  double x_min = 0;                     // the smallest rt_x
  double carry = 0, carry_min = 0, carry_max = 0;  // the substep carry after the last step; its range
  double debt_cut = 0;                  // debt removed by rt_carry_debt_max [substeps]
  // the last step added
  int istep = 0, nstep_rt = 0;
  double c_req = 0, c_eff = 0, x = 0, want = 0;
  bool guard = false;

  // Adds the step calc_timestep just set up (clk after it: nstep_rt and the
  // carry). Steps with TimestepInfo::rt_fixed are skipped. Returns true
  // when this step should be warned about: the rule acted with
  // rt_substep_carry = 1 (where calc_timestep itself is silent) for the 1st,
  // 10th, 100th, ... time.
  bool add(const Config& cfg, const SimClock& clk, const TimestepInfo& t);
  // " calc_timestep: warning: ..." for the last step added (one line)
  std::string warning(const Config& cfg) const;
  // "rt_light_step ..." for the last step added; step_header() names the columns
  std::string step_line(const Config& cfg) const;
  static std::string step_header();
  // "rt_light steps ... requested_Mpc_h ..." (one line of key value pairs)
  std::string summary(const Config& cfg) const;
};

// rt_carry_debt_max needs rt_substep_carry and D >= 0.5 (throws)
void check_rt_carry_param(const Config& cfg);

// Distance the radiation moves in the hydro step that just ended (nstep_rt
// RT substeps of k = rt_cells_per_substep RT cells, k dl_rt, each; 1 cell in
// the original) over the comoving light distance
// of the step, dl_c = 2c/(H0 sqrt(omegam)) (sqrt(a2) - sqrt(a1)), as in
// calc_timestep. Reads the clock at the end of the step (post_rt):
// a2 = scalefactor, a1 = scalefactor - da_sim, and the actual nstep_rt
// (after nint, the rt_substep_carry remainder and the nstep_rt >= 1 guard).
// About c_reduced (exactly so only up to the nint rounding).
double rt_path_fraction(const Config& cfg, const SimClock& clk);

// The factor by which the radiation's frequencies are scaled once per hydro
// step (ray_redshifting, moment_redshift), at the end of the step:
// fscale = (a - da)/a, the original (per time). With
// cfg.redshift_per_distance and cfg.c_reduced < 1: fscale^s with
// s = min(rt_path_fraction, 1), the redshift per distance travelled.
double redshift_fscale(const Config& cfg, const SimClock& clk);

// radhydro.f90: radhydro -- the two half-step clock updates (without hydro
// and PM), each followed by calc_sim_var.
void advance_clock_hydro_step(const Config& cfg, SimClock& clk, Units& u);

}  // namespace radray
