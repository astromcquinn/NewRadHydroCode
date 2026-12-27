// Unit tests of the RT substep count of calc_timestep where the light of a
// hydro step at c_reduced is less than one substep, of its record
// (TimestepInfo::rt_*, RtLightDiag) and of the debt limit rt_carry_debt_max
// (cosmology.hpp; docs/rt_substep_carry.md):
//   * TimestepInfo: rt_x = dl_c/(k dl_rt) c_reduced and rt_want = rt_x +
//     carry against an independent copy of the geometry; rt_guard is
//     nint(rt_want) < 1;
//   * the audit's case (N = 32, z = 10, da = 1e-4, c_reduced = 0.01,
//     rt_substep_carry = 1): 0.12 substeps of light per step, one substep
//     taken in every step, the radiation at 0.082 c instead of 0.01 c, the
//     carry -8.8 after 10 steps; RtLightDiag's sums, and its warning at the
//     1st and 10th step only;
//   * without the carry the same steps are flagged and calc_timestep warns
//     itself (RtLightDiag does not ask for a second warning);
//   * rt_cells_per_substep = 4 at 0.1c with 2.3 cells of light per step
//     (docs/rt_multicell.md section 4): the radiation at 1.7 c_reduced;
//   * the carry arithmetic with rt_carry_debt_max = 0 is the one of before
//     (nstep_rt = max(nint(x + carry), 1), carry = x + carry - nstep_rt), and
//     a limit that never binds changes nothing, bit for bit;
//   * a spell of short steps followed by long ones: without the limit the
//     debt is repaid by long steps of one substep (the radiation far slower
//     than c_reduced), sum(nstep_rt) = sum(x) - carry exactly; with
//     rt_carry_debt_max = 1 the long steps take their own count at once and
//     sum(nstep_rt) = sum(x) - carry + debt_cut;
//   * plane_xray_substeps steps are not light travel and are not counted;
//   * the parameters: rt_carry_debt_max needs rt_substep_carry and D >= 0.5.
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "radray/constants.hpp"
#include "radray/cosmology.hpp"
#include "radray/rt.hpp"

using namespace radray;

namespace {

// Independent copy of the calc_timestep geometry (as test_redshift_distance)
double light_dist(double a1, double da) {
  return 2 * pc::c_cgs / (pc::H0_cgs * cp::hubble0 * std::sqrt(cp::omegam)) *
         (std::sqrt(a1 + da) - std::sqrt(a1));
}
double rt_cell(const Config& cfg) { return cfg.box / cp::hubble0 * pc::Mpc2cm / cfg.Nrt; }

// One hydro step of the RT clock, as rt_driver: calc_timestep (fixed da),
// then the clock at the end of the step
TimestepInfo step(Simulation& s, double da) {
  TimestepInfo t;
  calc_timestep(s.cfg, da, s.clk, &t);
  s.clk.scalefactor += s.clk.da_sim;
  s.clk.redshift = 1 / s.clk.scalefactor - 1;
  calc_sim_var(s.cfg, s.clk, s.units);
  return t;
}

std::unique_ptr<Simulation> make_sim(double c_reduced, bool carry, int k = 1) {
  auto s = std::make_unique<Simulation>();
  init_simulation(*s, 32, 4, 10.0);  // tests/problems/uniform_1src: N = 32, z = 10, box 5 Mpc/h
  s->cfg.c_reduced = c_reduced;
  s->cfg.rt_substep_carry = carry;
  s->cfg.rt_cells_per_substep = k;
  return s;
}

int nint(double x) { return static_cast<int>(std::lround(x)); }

// The audit's case: persistently less than one substep of light per step
void test_persistent() {
  auto sp = make_sim(0.01, true);
  Simulation& s = *sp;
  RtLightDiag d;
  double carry = 0, sum_x = 0, light = 0;
  int warned = 0;
  for (int n = 1; n <= 10; ++n) {
    const double a1 = s.clk.scalefactor, da = 1e-4;
    const TimestepInfo t = step(s, da);
    const double dl_c = light_dist(a1, da), x = dl_c / rt_cell(s.cfg) * 0.01;
    CHECK_CLOSE(t.rt_dl_c, dl_c, 1e-12);
    CHECK_CLOSE(t.rt_dl_sub, rt_cell(s.cfg), 1e-12);
    CHECK_CLOSE(t.rt_x, x, 1e-12);
    CHECK(x > 0.12 && x < 0.125);  // 12.2 cells of light at c
    CHECK_CLOSE(t.rt_want, x + carry, 1e-9);
    CHECK(t.rt_guard && !t.rt_fixed && t.rt_debt_cut == 0);
    CHECK(s.clk.nstep_rt == 1);
    carry += x - 1;
    sum_x += x;
    light += dl_c;
    CHECK_CLOSE(s.clk.rt_carry, carry, 1e-9);
    const bool w = d.add(s.cfg, s.clk, t);
    CHECK(w == (n == 1 || n == 10));
    if (w) {
      ++warned;
      const std::string msg = d.warning(s.cfg);
      CHECK(msg.find("warning") != std::string::npos);
      CHECK(msg.find("rt_substep_carry = 1") != std::string::npos);
      CHECK(msg.back() == '\n');
    }
    // the radiation moves one cell in the step: 8.2 times the request
    CHECK_CLOSE(d.c_eff, rt_cell(s.cfg) / dl_c, 1e-12);
    CHECK(d.c_eff > 0.0816 && d.c_eff < 0.0822);
    CHECK_CLOSE(d.c_eff, rt_path_fraction(s.cfg, s.clk), 1e-9);
    CHECK(d.c_req == 0.01 && d.guard && d.nstep_rt == 1 && d.istep == n);
  }
  CHECK(warned == 2);
  CHECK(d.steps == 10 && d.guard_steps == 10 && d.low_steps == 10 && d.guard_run_max == 10);
  CHECK_CLOSE(d.actual, 10 * rt_cell(s.cfg), 1e-12);
  CHECK_CLOSE(d.requested, 0.01 * light, 1e-12);
  CHECK_CLOSE(d.light, light, 1e-12);
  CHECK(d.actual / d.requested > 8.1 && d.actual / d.requested < 8.3);
  CHECK_CLOSE(d.carry, sum_x - 10, 1e-9);
  CHECK(d.carry < -8.7 && d.carry == d.carry_min && d.carry_max < -0.87);
  CHECK(d.x_min > 0.12 && d.x_min < 0.1222);
  const std::string sum = d.summary(s.cfg);
  CHECK(sum.rfind("rt_light steps 10 ", 0) == 0);
  CHECK(sum.find(" guard_steps 10 ") != std::string::npos);
  CHECK(d.step_line(s.cfg).rfind("rt_light_step 10 0.01 ", 0) == 0);
  CHECK(RtLightDiag::step_header().rfind("rt_light_step istep ", 0) == 0);
}

// The same steps without the carry: the guard of the original; calc_timestep
// prints its warning in every step, RtLightDiag does not ask for another
void test_no_carry() {
  auto sp = make_sim(0.01, false);
  Simulation& s = *sp;
  RtLightDiag d;
  for (int n = 1; n <= 3; ++n) {
    const TimestepInfo t = step(s, 1e-4);
    CHECK(t.rt_guard && s.clk.nstep_rt == 1 && s.clk.rt_carry == 0);
    CHECK(t.rt_want == t.rt_x);
    CHECK(!d.add(s.cfg, s.clk, t));
  }
  CHECK(d.guard_steps == 3 && d.carry == 0 && d.carry_min == 0);
  CHECK(d.actual / d.requested > 8.1 && d.actual / d.requested < 8.3);
  // c_reduced = 1: 12 substeps, nothing flagged, the nint rounding only
  auto s1 = make_sim(1.0, false);
  RtLightDiag d1;
  for (int n = 1; n <= 3; ++n) {
    const TimestepInfo t = step(*s1, 1e-4);
    CHECK(!t.rt_guard && s1->clk.nstep_rt == 12);
    CHECK(!d1.add(s1->cfg, s1->clk, t));
  }
  CHECK(d1.guard_steps == 0 && d1.low_steps == 0);
  CHECK(std::fabs(d1.actual / d1.requested - 1) < 0.5 / 12);
}

// rt_cells_per_substep = 4 on the ifront_rsla steps (da = 2e-4, 0.1c: 2.3
// cells of light per step): "light 1.67x" of docs/rt_multicell.md section 4
void test_multicell() {
  auto sp = make_sim(0.1, true, 4);
  Simulation& s = *sp;
  RtLightDiag d;
  for (int n = 1; n <= 15; ++n) {
    const double a1 = s.clk.scalefactor;
    const TimestepInfo t = step(s, 2e-4);
    CHECK_CLOSE(t.rt_dl_sub, 4 * rt_cell(s.cfg), 1e-12);
    CHECK_CLOSE(t.rt_x, light_dist(a1, 2e-4) / (4 * rt_cell(s.cfg)) * 0.1, 1e-12);
    CHECK(s.clk.nstep_rt == 1);
    d.add(s.cfg, s.clk, t);
  }
  CHECK(d.x_min > 0.55 && d.x_min < 0.65);
  CHECK(d.actual / d.requested > 1.6 && d.actual / d.requested < 1.75);
  // not every step is a guard step (the first rounds 0.6 up), but the debt grows
  CHECK(d.guard_steps >= 13 && d.guard_steps < 15 && d.carry < -5);
}

// A mixed sequence of steps: short (0.12 substeps of light), long (5 to 6),
// and in between (0.8, 1.8)
std::vector<double> mixed_da() {
  std::vector<double> v;
  for (int n = 0; n < 30; ++n) v.push_back(1e-4);
  for (int n = 0; n < 12; ++n) v.push_back(5e-3);
  for (int n = 0; n < 8; ++n) v.push_back(n % 2 ? 9e-4 : 2e-3);
  return v;
}

struct Run {
  std::vector<int> nstep;
  std::vector<double> carry, x;
  RtLightDiag d;
};

Run run_mixed(double debt_max) {
  auto sp = make_sim(0.01, true);
  Simulation& s = *sp;
  s.cfg.rt_carry_debt_max = debt_max;
  check_rt_carry_param(s.cfg);
  Run r;
  for (double da : mixed_da()) {
    const TimestepInfo t = step(s, da);
    r.d.add(s.cfg, s.clk, t);
    r.nstep.push_back(s.clk.nstep_rt);
    r.carry.push_back(s.clk.rt_carry);
    r.x.push_back(t.rt_x);
  }
  return r;
}

void test_debt_limit() {
  const Run r0 = run_mixed(0);
  // (1) the default is the arithmetic of before
  {
    double carry = 0, sum_x = 0;
    long sum_n = 0;
    for (std::size_t i = 0; i < r0.nstep.size(); ++i) {
      const double want = r0.x[i] + carry;
      const int n = std::max(nint(want), 1);
      carry = want - n;
      CHECK(r0.nstep[i] == n);
      CHECK(r0.carry[i] == carry);  // the same operations: bit for bit
      sum_x += r0.x[i];
      sum_n += n;
    }
    // the carry closes the sum exactly, also through the guard steps
    CHECK_CLOSE(static_cast<double>(sum_n), sum_x - r0.carry.back(), 1e-12);
    CHECK(r0.d.debt_cut == 0);
  }
  // (2) a limit that never binds: bit for bit the default
  {
    const Run r = run_mixed(1e9);
    CHECK(r.nstep == r0.nstep);
    CHECK(r.carry == r0.carry);
  }
  // (3) without the limit: 30 short steps leave a debt of 26 substeps, and
  // the long steps (5 to 6 substeps of light each) repay it with one substep
  // per step: the radiation at c_reduced / 5.5 for five steps
  CHECK(r0.carry[29] < -26 && r0.carry[29] > -26.6);
  int slow0 = 0;
  for (int i = 30; i < 42; ++i) {
    CHECK(r0.x[i] > 4.5 && r0.x[i] < 6.5);
    if (r0.nstep[i] == 1) ++slow0;
  }
  CHECK(slow0 == 5);
  CHECK(r0.d.guard_run_max == 30 + slow0);  // the rule acts in the long steps too
  CHECK(r0.d.carry_min < -26);
  // over the whole sequence the distance is the requested one to the carry
  CHECK(std::fabs(r0.d.actual / r0.d.requested - 1) < 0.005);
  // (4) rt_carry_debt_max = 1: the same substeps while the steps are short
  // (nothing can make them fewer than one), the debt held at one substep,
  // and every long step takes its own count
  const Run r1 = run_mixed(1.0);
  for (int i = 0; i < 30; ++i) {
    CHECK(r1.nstep[i] == 1);
    CHECK(r1.carry[i] >= -1.0);
  }
  CHECK(r1.carry[29] == -1.0);
  CHECK(r1.nstep[30] == nint(r1.x[30] - 1.0));
  for (int i = 30; i < 42; ++i) {
    CHECK(std::abs(r1.nstep[i] - r1.x[i]) <= 1.5);
    if (i > 30) CHECK(std::fabs(r1.carry[i]) <= 0.5);
  }
  for (int i = 42; i < 50; ++i) CHECK(r1.carry[i] >= -1.0 && r1.carry[i] <= 0.5);
  CHECK(r1.d.guard_run_max == 30);
  CHECK(r1.d.carry_min == -1.0);
  // the debt forgiven is the distance by which the run is ahead:
  // sum(nstep_rt) = sum(x) - carry + debt_cut
  double sum_x = 0;
  long sum_n = 0;
  for (std::size_t i = 0; i < r1.nstep.size(); ++i) {
    sum_x += r1.x[i];
    sum_n += r1.nstep[i];
  }
  CHECK(r1.d.debt_cut > 25 && r1.d.debt_cut < 25.7);
  CHECK_CLOSE(static_cast<double>(sum_n), sum_x - r1.carry.back() + r1.d.debt_cut, 1e-12);
  CHECK(r1.d.actual > r0.d.actual);
}

// plane_xray_substeps before plane_z_re: a fixed count, not light travel
void test_fixed_count() {
  auto sp = make_sim(0.01, true);
  Simulation& s = *sp;
  s.cfg.plane_parallel = true;
  s.cfg.plane_z_re = 7.0;
  s.cfg.plane_xray_substeps = 10;
  RtLightDiag d;
  const TimestepInfo t = step(s, 1e-4);
  CHECK(t.rt_fixed && s.clk.nstep_rt == 10);
  CHECK(!d.add(s.cfg, s.clk, t));
  CHECK(d.steps == 0 && d.guard_steps == 0 && d.actual == 0);
}

template <class F>
bool throws(F f) {
  try {
    f();
  } catch (const std::runtime_error&) {
    return true;
  }
  return false;
}

void test_params() {
  Config c;
  CHECK(c.rt_carry_debt_max == 0 && !c.rt_light_diag);  // the defaults: off
  CHECK(set_cosmology_param(c, "rt_carry_debt_max", "1.5") && c.rt_carry_debt_max == 1.5);
  CHECK(set_cosmology_param(c, "rt_light_diag", "1") && c.rt_light_diag);
  CHECK(throws([&] { set_cosmology_param(c, "rt_carry_debt_max", "0.25"); }));
  CHECK(throws([&] { set_cosmology_param(c, "rt_carry_debt_max", "-1"); }));
  CHECK(throws([&] { set_cosmology_param(c, "rt_light_diag", "2"); }));
  Config to;
  copy_cosmology_param(c, to);
  CHECK(to.rt_carry_debt_max == 1.5 && to.rt_light_diag);
  CHECK(throws([&] { check_rt_carry_param(to); }));  // no rt_substep_carry
  to.rt_substep_carry = true;
  check_rt_carry_param(to);
  to.rt_carry_debt_max = 0.25;
  CHECK(throws([&] { check_rt_carry_param(to); }));
  to.rt_carry_debt_max = 0;
  to.rt_substep_carry = false;
  check_rt_carry_param(to);
}

}  // namespace

int main() {
  test_persistent();
  test_no_carry();
  test_multicell();
  test_debt_limit();
  test_fixed_count();
  test_params();
  TEST_MAIN_END();
}
