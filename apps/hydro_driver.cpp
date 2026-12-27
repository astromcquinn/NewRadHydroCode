// Hydro-only driver: the C++ counterpart of
// reference/harness_hydro/src/hydro_harness.f90 (see its header and
// docs/port_notes_hydro.md).
//
// usage: hydro_driver <problem_dir> <outdir> [--nsteps n] [--quiet]
//                     [--set key=value ...] [--strict-params]
//                     [--strict-output]
//
// --set takes nsteps and the keys of the hydro scheme, the hydro backend and
// the cosmology; an unknown key is an error. An unknown params.txt key is a
// warning, or an error with --strict-params. The parameters in effect are
// written to <outdir>/params_effective.txt (docs/production_run.md
// section 11). An output file that cannot be written is reported and listed
// in <outdir>/OUTPUT_FAILURES.txt; the run goes on and ends with exit code
// 3, or stops at once with --strict-output (section 12).
//
// Reads  <problem_dir>/params.txt (N, z_init, nsteps, timestep = fixed|courant,
//        da_sim), u_gas.bin (5,N^3), w_gas.bin (4,N^3), optional v_gas.bin
//        (3,N^3).
// Writes <outdir>/step_%04d/{u_gas,w_gas,v_gas}.bin, stats.txt,
//        gas_summary.txt for the initial state (step_0000) and every step,
//        and <outdir>/domain_gas.txt.
//
// Per step, as radhydro.f90 without PM and RT:
//   calc_sim_var; calc_timestep (hydro part); radhydro (transposes and the
//   six sweeps, two half clock steps); summarize_gas.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "radray/cosmology.hpp"
#include "radray/hydro.hpp"
#include "radray/hydro_backend.hpp"
#include "radray/hydro_unsplit.hpp"
#include "radray/rt_backend.hpp"
#include "radray/io.hpp"
#include "radray/params.hpp"

namespace {

using namespace radray;

struct HydroParams {
  int N = -1;
  double z_init = 10;
  int nsteps = 10;
  TimestepMode mode = TimestepMode::Fixed;
  double da_sim = 1e-4;
  Config hydro;  // hydro_scheme and the unsplit parameters (docs/hydro_unsplit.md)
};

// One params.txt entry; false for a key that no parser knows. The numbers
// are the whole value (params.hpp; Fortran exponents in the reals).
bool set_hydro_param(HydroParams& p, const std::string& key, const std::string& val) {
  if (key == "timestep") {
    if (val == "fixed")
      p.mode = TimestepMode::Fixed;
    else if (val == "courant")
      p.mode = TimestepMode::Courant;
    else
      throw std::runtime_error("timestep must be fixed or courant: " + val);
  } else if (key == "N") {
    p.N = param_int(key, val);
    if (p.N < 1) throw std::runtime_error("N must be >= 1");
  } else if (key == "z_init") {
    p.z_init = param_double(key, val);
    if (!(p.z_init > -1)) throw std::runtime_error("z_init must be > -1");
  } else if (key == "da_sim")
    p.da_sim = param_double(key, val);
  else if (key == "nsteps") {
    p.nsteps = param_int(key, val);
    if (p.nsteps < 0) throw std::runtime_error("nsteps must be >= 0");
  } else if (set_hydro_scheme_param(p.hydro, key, val)) {
  } else if (set_hydro_backend_param(p.hydro, key, val)) {
  } else if (set_cosmology_param(p.hydro, key, val)) {  // omegam, ... (cosmology.hpp)
  } else
    return false;
  return true;
}

// The keys of set_hydro_param with the values in effect (cfg: the groups'
// keys; the keys of the defaults are the known keys).
ParamRecord record_hydro_params(const HydroParams& p, const Config& cfg) {
  ParamRecord r;
  r.put("N", p.N);
  r.put("z_init", p.z_init);
  r.put("nsteps", p.nsteps);
  r.put("timestep", p.mode == TimestepMode::Fixed ? "fixed" : "courant");
  r.put("da_sim", p.da_sim);
  record_hydro_scheme_params(r, cfg);
  record_hydro_backend_params(r, cfg);
  record_cosmology_params(r, cfg);
  return r;
}

HydroParams read_hydro_params(const std::string& path, ParamOrigins& o) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  HydroParams p;
  std::string line;
  while (std::getline(in, line)) {
    const auto h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    std::string key, val;
    if (!split_key_value(line, key, val)) continue;
    if (set_hydro_param(p, key, val))
      o.origin[key] = "params.txt";
    else
      o.unknown_file.push_back(key);
  }
  if (p.N <= 0) throw std::runtime_error("params.txt: N missing");
  return p;
}

void read_field(const std::string& path, std::vector<float>& a) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  const auto size = std::filesystem::file_size(path);
  if (size != a.size() * sizeof(float))
    throw std::runtime_error(path + ": wrong size " + std::to_string(size) + ", expected " +
                             std::to_string(a.size() * sizeof(float)));
  in.read(reinterpret_cast<char*>(a.data()), static_cast<std::streamsize>(size));
  if (!in) throw std::runtime_error("read error on " + path);
}

void write_domain_gas_test(const std::string& fn, Domains dom) {
  std::FILE* fp = std::fopen(fn.c_str(), "w");
  if (!fp) {  // reported and counted; the run goes on (io.hpp)
    finish_output(fp, fn);
    return;
  }
  std::fprintf(fp, "Ndomain_gas = %d\n", dom.Ndomain);
  std::fprintf(fp, "N_dom_gas =  %d %d %d\n", dom.Nx_dom, dom.Nx_dom, dom.Nx_dom);
  for (int n = 1; n <= dom.Ndomain; ++n) {
    std::fprintf(fp, "indx_dom_gas_%d =", n);
    for (int x : dom.box[n - 1]) std::fprintf(fp, " %d", x);
    std::fprintf(fp, "\ndomain_gas_%d =", n);
    for (int x : dom.domain[n - 1]) std::fprintf(fp, " %d", x);
    std::fprintf(fp, "\n");
  }
  for (int pass = 1; pass <= 3; ++pass) {
    std::fprintf(fp, "order_pass_%d =", pass);
    for (int n = 1; n <= dom.Ndomain; ++n) {
      const int idom = set_domain_gas(dom);
      std::fprintf(fp, " %d", idom + 1);
      end_domain_gas(dom, idom);
    }
    std::fprintf(fp, "\n");
  }
  std::fprintf(fp, "status_after =");
  for (int n = 1; n <= dom.Ndomain; ++n) std::fprintf(fp, " %d", dom.domain[n - 1][0]);
  std::fprintf(fp, "\n");
  finish_output(fp, fn);
}

void write_step_output(const std::string& dir, const SimClock& clk, const Units& un,
                       const GasGrid& gas, const HydroState& hs) {
  write_raw_f32(dir + "/u_gas.bin", gas.u);
  write_raw_f32(dir + "/w_gas.bin", gas.w);
  write_raw_f32(dir + "/v_gas.bin", hs.v);
  if (!gas.e.empty()) write_raw_f32(dir + "/e_gas.bin", gas.e);

  // Conserved totals, exactly as hydro_harness.f90: write_step_output
  double mass = 0, mom[3] = {0, 0, 0}, ener = 0, ener_grid = 0, eth_tot = 0;
  double wsum[4] = {0, 0, 0, 0}, vsum[3] = {0, 0, 0};
  for (std::int64_t c = 0; c < gas.ncell; ++c) {
    const float* u = &gas.u[c * 5];
    const float* w = &gas.w[c * 4];
    const float* v = &hs.v[c * 3];
    const double d = u[0];
    const double px = static_cast<double>(u[1]) + d * static_cast<double>(v[0]);
    const double py = static_cast<double>(u[2]) + d * static_cast<double>(v[1]);
    const double pz = static_cast<double>(u[3]) + d * static_cast<double>(v[2]);
    const double ekg = (static_cast<double>(u[1]) * u[1] + static_cast<double>(u[2]) * u[2] +
                        static_cast<double>(u[3]) * u[3]) /
                       d / 2;
    const double ekl = (px * px + py * py + pz * pz) / d / 2;
    mass = mass + d;
    mom[0] = mom[0] + px;
    mom[1] = mom[1] + py;
    mom[2] = mom[2] + pz;
    ener_grid = ener_grid + static_cast<double>(u[4]);
    eth_tot = eth_tot + (static_cast<double>(u[4]) - ekg);
    ener = ener + ((static_cast<double>(u[4]) - ekg) + ekl);
    for (int m = 0; m < 4; ++m) wsum[m] = wsum[m] + static_cast<double>(w[m]);
    for (int m = 0; m < 3; ++m) vsum[m] = vsum[m] + static_cast<double>(v[m]);
  }

  std::FILE* fp = std::fopen((dir + "/stats.txt").c_str(), "w");
  if (!fp) {
    finish_output(fp, dir + "/stats.txt");
    return;
  }
  auto d1 = [&](const char* k, double x) { std::fprintf(fp, "%s = %.17g\n", k, x); };
  std::fprintf(fp, "istep = %d\n", clk.istep);
  d1("redshift", clk.redshift);
  d1("scalefactor", clk.scalefactor);
  d1("year", clk.year);
  d1("da_sim", clk.da_sim);
  d1("dt_sim", clk.dt_sim);
  d1("dt_yr", clk.dt_yr);
  d1("dt_hy", hs.dt_hy);
  d1("c_limit", hs.c_limit);
  d1("cmax_gas", clk.cmax_gas);
  d1("vmax_gas", clk.vmax_gas);
  d1("vrms_gas", clk.vrms_gas);
  d1("vel_unit", un.vel_unit);
  d1("temp1_unit", un.temp1_unit);
  d1("mass", mass);
  std::fprintf(fp, "momentum = %.17g %.17g %.17g\n", mom[0], mom[1], mom[2]);
  d1("energy", ener);
  d1("energy_grid", ener_grid);
  d1("thermal", eth_tot);
  std::fprintf(fp, "w_total = %.17g %.17g %.17g %.17g\n", wsum[0], wsum[1], wsum[2], wsum[3]);
  std::fprintf(fp, "v_total = %.17g %.17g %.17g\n", vsum[0], vsum[1], vsum[2]);
  finish_output(fp, dir + "/stats.txt");
}

void write_summary(const std::string& dir, const GasSummary& s) {
  std::ofstream f(dir + "/gas_summary.txt");
  f << "summary = " << format_gas_record(s.record) << "\n";
  finish_output(f, dir + "/gas_summary.txt");
}

std::string step_dir(const std::string& odir, int istep) {
  char name[32];
  std::snprintf(name, sizeof name, "step_%04d", istep);
  const std::string d = odir + "/" + name;
  output_mkdir(d);
  return d;
}

}  // namespace

int main(int argc, char** argv) {
  backend_init(argc, argv);  // hydro_backend = amrex: amrex::Initialize (MPI)
  struct Fin {
    ~Fin() { backend_finalize(); }
  } fin;
  if (argc < 3) {
    std::fprintf(stderr,
                 "usage: %s <problem_dir> <outdir> [--nsteps n] [--set key=value ...] [--quiet] [--strict-params] "
                 "[--strict-output]\n",
                 argv[0]);
    return 2;
  }
  const std::string pdir = argv[1];
  const std::string odir = argv[2];
  std::string nsteps_arg;
  bool quiet = false, strict_params = false, strict_output = false;
  std::vector<std::pair<std::string, std::string>> sets;  // --set key=value (params.txt overrides)
  for (int a = 3; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--nsteps" && a + 1 < argc)
      nsteps_arg = argv[++a];
    else if (s == "--quiet")
      quiet = true;
    else if (s == "--strict-params")
      strict_params = true;
    else if (s == "--strict-output")
      strict_output = true;
    else if (s == "--set" && a + 1 < argc) {
      const std::string kv = argv[++a];
      std::string key, val;
      if (!split_key_value(kv, key, val)) {
        std::fprintf(stderr, "hydro_driver: --set needs key=value, got '%s'\n", kv.c_str());
        return 2;
      }
      sets.emplace_back(key, val);
    } else {
      std::fprintf(stderr, "hydro_driver: unknown argument '%s'\n", s.c_str());
      return 2;
    }
  }
  // With MPI (hydro_backend = amrex) every rank runs the driver on the full
  // state and only rank 0 writes files and prints.
  const bool io = io_rank();
  std::ostream* out = (quiet || !io) ? nullptr : &std::cout;
  // --strict-output: the first failed output write ends the run (exit code
  // 1); otherwise it is reported and counted, the run goes on and ends with
  // exit code 3 (kExitOutputLost; docs/production_run.md section 12)
  set_strict_output(strict_output);
  int rc = 0;

  try {
    const auto t0 = std::chrono::steady_clock::now();
    ParamOrigins origins;
    const std::vector<std::string> known = record_hydro_params(HydroParams(), Config()).keys();
    HydroParams P = read_hydro_params(pdir + "/params.txt", origins);
    if (io || strict_params)
      report_unknown_file_keys("hydro_driver", pdir + "/params.txt", origins, known, strict_params);
    for (const auto& [key, val] : sets) {
      // the problem's N, z_init, timestep and da_sim belong to its files
      if (key == "N" || key == "z_init" || key == "timestep" || key == "da_sim")
        throw std::runtime_error("--set: " + key + " is set in the problem's params.txt only");
      if (!set_hydro_param(P, key, val)) throw std::runtime_error("--set: " + unknown_param_message(key, known));
      origins.origin[key] = "--set";
    }
    if (!nsteps_arg.empty()) {
      P.nsteps = param_int("--nsteps", nsteps_arg);
      if (P.nsteps < 0) throw std::runtime_error("--nsteps must be >= 0");
      origins.origin["nsteps"] = "--nsteps";
    }
    if (io) {
      std::filesystem::create_directories(odir);
      // the list of the outputs that could not be written (io.hpp,
      // docs/production_run.md section 12): created at the first failure only
      std::error_code ec;
      std::filesystem::remove(odir + "/OUTPUT_FAILURES.txt", ec);
      set_output_failure_file(odir + "/OUTPUT_FAILURES.txt");
    }

    Config cfg = Config::make(P.N);
    copy_hydro_scheme(P.hydro, cfg);
    copy_hydro_backend_param(P.hydro, cfg);
    copy_cosmology_param(P.hydro, cfg);
    check_hydro_backend_param(cfg);
    if (io) {
      // the parameters in effect (docs/production_run.md section 11)
      ParamRecord rec = record_hydro_params(P, cfg);
      rec.put("derived.ranks", backend_nranks());
      const std::string pe = odir + "/params_effective.txt";
      if (!write_effective_params(pe, {"hydro_driver: the effective parameters of this run", "problem: " + pdir},
                                  rec, origins))
        report_output_write_failure(pe);
    }
    SimClock clk;
    Units un;
    GasGrid gas;
    HydroState hs;
    Domains dom;

    init_variables(cfg.cosmo, P.z_init, clk);
    init_domain_gas(cfg, dom, out);
    init_hydro(cfg, gas, hs);
    if (io) write_domain_gas_test(odir + "/domain_gas.txt", dom);
    calc_sim_var(cfg, clk, un);

    read_field(pdir + "/u_gas.bin", gas.u);
    read_field(pdir + "/w_gas.bin", gas.w);
    if (std::filesystem::exists(pdir + "/v_gas.bin")) read_field(pdir + "/v_gas.bin", hs.v);

    if (out)
      *out << " Problem    : " << pdir << "\n N          : " << P.N
           << "\n z_init     : " << P.z_init << "\n timestep   : "
           << (P.mode == TimestepMode::Fixed ? "fixed" : "courant")
           << "\n da_sim     : " << P.da_sim << "\n nsteps     : " << P.nsteps << "\n "
           << hydro_scheme_summary(cfg) << "\n " << hydro_backend_summary(cfg) << ", ranks = " << backend_nranks()
           << "\n";

    calc_sim_var(cfg, clk, un);
    init_unsplit_state(cfg, un, gas, hs);  // hydro_scheme = unsplit only
    const GasSummary sum0 = summarize_gas(cfg, un, clk, gas, hs, out);
    if (io) {
      const std::string sdir = step_dir(odir, clk.istep);
      write_summary(sdir, sum0);
      write_step_output(sdir, clk, un, gas, hs);
    }

    double thy = 0;
    for (int step = 1; step <= P.nsteps; ++step) {
      const auto t1 = std::chrono::steady_clock::now();
      calc_sim_var(cfg, clk, un);
      // amax_dm = 0 (no particles): dt_ap = +Infinity
      calc_timestep(cfg, un, P.mode, P.da_sim, clk, out);
      radhydro_hydro_step(cfg, clk, un, gas, hs);
      const GasSummary sum = summarize_gas(cfg, un, clk, gas, hs, out);
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
      thy += dt;
      if (io) {
        const std::string sdir = step_dir(odir, clk.istep);
        write_summary(sdir, sum);
        write_step_output(sdir, clk, un, gas, hs);
      }
      if (out) {
        char buf[128];
        std::snprintf(buf, sizeof buf, " hydro_driver: step %5d wall %10.4f s\n", clk.istep, dt);
        *out << buf;
      }
    }
    const HydroCounters& c = hs.counters;
    const double secs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    // the outputs lost during the run: the summary and the exit code, the
    // same on every rank (the IO rank writes nearly all the files)
    double lost = static_cast<double>(output_failure_summary("hydro_driver")), lost_lo = lost;
    backend_reduce_minmax(lost_lo, lost);  // the largest count of any rank
    if (lost > 0) rc = kExitOutputLost;
    if (!io) return rc;
    if (cfg.hydro_scheme == HydroScheme::Unsplit) {
      const UnsplitCounters& U = hs.ucounters;
      std::printf(" unsplit hydro: %lld calls, %lld substeps (max %lld per call), dt_cfl min %.4g; "
                  "cell-substeps with p from e %lld (E reset %lld), synced %lld; floors T %lld, rho %lld\n",
                  static_cast<long long>(U.calls), static_cast<long long>(U.substeps),
                  static_cast<long long>(U.max_substeps), U.dt_cfl_min, static_cast<long long>(U.cells_from_e),
                  static_cast<long long>(U.cells_reset), static_cast<long long>(U.cells_synced),
                  static_cast<long long>(U.floor_T), static_cast<long long>(U.floor_rho));
      if (use_amrex_hydro(cfg)) std::printf(" %s\n", amrex_hydro_timers().c_str());
    }
    std::printf(
        " hydro_driver: %s: %d steps, hydro %.3f s, total %.3f s\n"
        "   counters: smooth_cells_1 %lld, smooth_cells_2 %lld, c_limit branches %lld, "
        "freeze %lld, check_temp %lld\n"
        "   euler pencils %lld (subcycled %lld, max nt %lld), advect pencils %lld "
        "(subcycled %lld, max nt %lld)\n",
        pdir.c_str(), P.nsteps, thy, secs, static_cast<long long>(c.smooth_cells_1),
        static_cast<long long>(c.smooth_cells_2), static_cast<long long>(c.climit_branch),
        static_cast<long long>(c.freeze_smooth), static_cast<long long>(c.check_temp_fix),
        static_cast<long long>(c.euler_pencils), static_cast<long long>(c.euler_subcycled),
        static_cast<long long>(c.euler_max_nt), static_cast<long long>(c.advect_pencils),
        static_cast<long long>(c.advect_subcycled), static_cast<long long>(c.advect_max_nt));
  } catch (const std::exception& e) {
    std::fprintf(stderr, "hydro_driver: error: %s\n", e.what());
    backend_abort(1);  // more than one rank: end the job (the others would wait)
    return 1;
  }
  return rc;  // 0, or kExitOutputLost (3): the run finished, outputs were lost
}
