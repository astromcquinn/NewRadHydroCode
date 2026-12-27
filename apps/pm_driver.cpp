// Gravity-only (PM) driver: the C++ counterpart of
// reference/harness_pm/src/pm_harness.f90.
//
// usage: pm_driver <problem_dir> <outdir> [--nsteps n] [--quiet] [--set key=value ...]
//                  [--strict-params] [--strict-output]
//
// --set overrides a params.txt key (pm_backend = serial | amrex and the
// amrex_pm_* parameters of docs/stage_e_pm.md among them; with
// pm_backend = amrex the driver runs under MPI and rank 0 writes). A --set
// key that no parser knows is an error; an unknown params.txt key is a
// warning, or an error with --strict-params. The parameters in effect are
// written to <outdir>/params_effective.txt (docs/production_run.md
// section 11). An output file that cannot be written is reported and listed
// in <outdir>/OUTPUT_FAILURES.txt; the run goes on and ends with exit code
// 3, or stops at once with --strict-output (section 12).
//
// Reads <problem_dir>/params.txt and the initial conditions
// <problem_dir>/{xv_dm.init,u_gas.init}. For each step it does what
// radhydro.f90's main loop does with hydro and RT switched off:
//   calc_sim_var; calc_timestep (complete: PM/hydro constraints, ra_max, or
//   a fixed da_sim); half clock step + calc_sim_var; particle_mesh; half clock
//   step + calc_sim_var; summarize_dm; summarize_gas (the full routine of
//   the hydro port); calc_power_spectrum every pk_every steps
// and writes <outdir>/step_%04d/{xv_dm,u_gas,v_gas,phi}.bin + stats.txt
// (step_0000: the initial state, plus w_gas.bin) and <outdir>/Pk/pk.<ztag>.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "radray/cosmology.hpp"
#include "radray/fft.hpp"
#include "radray/hydro.hpp"
#include "radray/io.hpp"
#include "radray/params.hpp"
#include "radray/pm.hpp"
#include "radray/pm_backend.hpp"
#include "radray/rt_backend.hpp"

namespace {

struct PMParams {
  int Ngas = 32;
  int Ndm = -1;
  int pm_refine = 1;
  int mf = 1;
  double z_init = 300;
  double da_sim = 0;
  int nsteps = 10;
  int pk_every = 0;
  int ics_check = 1;  // 1: z_init and the cosmology must match ics_info.txt
  radray::Config backend;  // pm_backend, amrex_pm_max_grid_size, amrex_pm_fft, amrex_max_grid_size
};

// One params.txt entry (k and v trimmed); false for a key that no parser
// knows. The numbers are the whole value (params.hpp).
bool set_pm_param(PMParams& p, const std::string& k, const std::string& v) {
  using radray::param_double;
  using radray::param_int;
  if (k == "Ngas") {
    p.Ngas = param_int(k, v);
    if (p.Ngas < 1) throw std::runtime_error("Ngas must be >= 1");
  } else if (k == "Ndm") p.Ndm = param_int(k, v);
  else if (k == "pm_refine") p.pm_refine = param_int(k, v);
  else if (k == "mf") p.mf = param_int(k, v);
  else if (k == "z_init") {
    p.z_init = param_double(k, v);
    if (!(p.z_init > -1)) throw std::runtime_error("z_init must be > -1");
  } else if (k == "da_sim") p.da_sim = param_double(k, v);
  else if (k == "nsteps") {
    p.nsteps = param_int(k, v);
    if (p.nsteps < 0) throw std::runtime_error("nsteps must be >= 0");
  } else if (k == "pk_every") p.pk_every = param_int(k, v);
  else if (k == "ics_check") p.ics_check = param_int(k, v);
  else if (radray::set_pm_backend_param(p.backend, k, v)) {
  } else if (radray::set_rt_backend_param(p.backend, k, v)) {  // amrex_max_grid_size
  } else if (radray::set_cosmology_param(p.backend, k, v)) {  // omegam, ... (cosmology.hpp)
  } else
    return false;
  return true;
}

// The keys of set_pm_param with the values in effect (the keys of the
// defaults are the known keys). Of the RT backend's group the driver uses
// amrex_max_grid_size only; the group's other keys are accepted and unused.
radray::ParamRecord record_pm_params(const PMParams& p) {
  const radray::Config& cfg = p.backend;
  radray::ParamRecord r;
  r.put("Ngas", p.Ngas);
  r.put("Ndm", p.Ndm, "derived: Ngas / 2 of params.txt");
  r.put("pm_refine", p.pm_refine);
  r.put("mf", p.mf);
  r.put("z_init", p.z_init);
  r.put("da_sim", p.da_sim);
  r.put("nsteps", p.nsteps);
  r.put("pk_every", p.pk_every);
  r.put("ics_check", p.ics_check);
  radray::record_pm_backend_params(r, cfg);
  radray::record_rt_backend_params(r, cfg);
  radray::record_cosmology_params(r, cfg);
  return r;
}

PMParams read_pm_params(const std::string& path, radray::ParamOrigins& o) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cannot open " + path);
  PMParams p;
  std::string line;
  while (std::getline(f, line)) {
    const auto h = line.find('#');
    if (h != std::string::npos) line.resize(h);
    std::string k, v;
    if (!radray::split_key_value(line, k, v)) continue;
    if (set_pm_param(p, k, v))
      o.origin[k] = "params.txt";
    else
      o.unknown_file.push_back(k);
  }
  if (p.Ndm < 0) p.Ndm = p.Ngas / 2;
  return p;
}

}  // namespace

int main(int argc, char** argv) {
  using namespace radray;
  backend_init(argc, argv);  // pm_backend = amrex: amrex::Initialize (MPI)
  struct Fin {
    ~Fin() { backend_finalize(); }
  } fin;
  if (argc < 3) {
    std::fprintf(stderr,
                 "usage: %s <problem_dir> <outdir> [--nsteps n] [--quiet] [--set key=value ...] [--strict-params] "
                 "[--strict-output]\n",
                 argv[0]);
    return 2;
  }
  const std::string pdir = argv[1];
  const std::string odir = argv[2];
  std::string nsteps_arg;
  bool quiet = false, strict_params = false, strict_output = false;
  std::vector<std::string> sets;
  for (int a = 3; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--nsteps" && a + 1 < argc) nsteps_arg = argv[++a];
    else if (s == "--quiet") quiet = true;
    else if (s == "--strict-params") strict_params = true;
    else if (s == "--strict-output") strict_output = true;
    else if (s == "--set" && a + 1 < argc) sets.push_back(argv[++a]);
    else {
      std::fprintf(stderr, "pm_driver: unknown argument '%s'\n", s.c_str());
      return 2;
    }
  }
  // --strict-output: the first failed output write ends the run (exit code
  // 1); otherwise it is reported and counted, the run goes on and ends with
  // exit code 3 (kExitOutputLost; docs/production_run.md section 12)
  set_strict_output(strict_output);
  int rc = 0;

  try {
    const auto t0 = std::chrono::steady_clock::now();
    const bool io = io_rank();  // rank 0 writes (pm_backend = amrex)
    ParamOrigins origins;
    const std::vector<std::string> known = record_pm_params(PMParams()).keys();
    PMParams P = read_pm_params(pdir + "/params.txt", origins);
    if (io || strict_params)
      report_unknown_file_keys("pm_driver", pdir + "/params.txt", origins, known, strict_params);
    for (const std::string& kv : sets) {
      std::string k, v;
      if (!split_key_value(kv, k, v)) throw std::runtime_error("--set expects key=value: " + kv);
      if (!set_pm_param(P, k, v)) throw std::runtime_error("--set: " + unknown_param_message(k, known));
      origins.origin[k] = "--set";
    }
    if (!nsteps_arg.empty()) {
      P.nsteps = param_int("--nsteps", nsteps_arg);
      if (P.nsteps < 0) throw std::runtime_error("--nsteps must be >= 0");
      origins.origin["nsteps"] = "--nsteps";
    }
    std::ostream* out = quiet || !io ? nullptr : &std::cout;

    if (io) {
      std::filesystem::create_directories(odir + "/Pk");
      // the list of the outputs that could not be written (io.hpp,
      // docs/production_run.md section 12): created at the first failure only
      std::error_code ec;
      std::filesystem::remove(odir + "/OUTPUT_FAILURES.txt", ec);
      set_output_failure_file(odir + "/OUTPUT_FAILURES.txt");
    }

    Config cfg = Config::make(P.Ngas, 64, P.Ndm);
    cfg.pm_refine = P.pm_refine;
    copy_pm_backend_param(P.backend, cfg);
    copy_cosmology_param(P.backend, cfg);
    cfg.amrex_max_grid_size = P.backend.amrex_max_grid_size;
    check_pm_backend_param(cfg);
    if (io) {
      // the parameters in effect (docs/production_run.md section 11)
      ParamRecord rec = record_pm_params(P);
      rec.put("derived.ranks", backend_nranks());
      const std::string pe = odir + "/params_effective.txt";
      if (!write_effective_params(pe, {"pm_driver: the effective parameters of this run", "problem: " + pdir}, rec,
                                  origins))
        report_output_write_failure(pe);
    }
    if (out) *out << " pm_driver: " << pm_backend_summary(cfg) << ", ranks = " << backend_nranks() << "\n";
    pm::PMState pm;
    SimClock clk;
    Units units;
    Domains dom;
    GasGrid gas;
    HydroState hs;

    // Initialize (order as in radhydro.f90)
    init_variables(cfg.cosmo, P.z_init, clk);
    init_domain_gas(cfg, dom);
    init_hydro(cfg, gas, hs);
    pm::init_pm(pm, pm::PMConfig::make(cfg, P.mf != 0), dom);
    pm.gather_potential = true;  // phi.bin below
    fft::fft_3d('f', pm.pc.Nm, pm.pc.Nm, pm.pc.Nm, pm.density.data());  // init_fft
    calc_sim_var(cfg, clk, units);

    if (P.ics_check) check_ics_info(pdir, P.z_init, cfg.cosmo);  // the ICs' z_init and cosmology
    pm::read_init_conditions(pdir, pm, gas.u, gas.w, units);

    calc_sim_var(cfg, clk, units);
    pm::summarize_dm(pm, units, out);
    summarize_gas(cfg, units, clk, gas, hs, nullptr);
    std::vector<float>& u_gas = gas.u;
    std::vector<float>& v_gas = hs.v;
    std::vector<float>& w_gas = gas.w;

    auto write_step = [&](bool initial) {
      if (!io) return;
      char name[32];
      std::snprintf(name, sizeof name, "step_%04d", clk.istep);
      const std::string d = odir + "/" + name;
      output_mkdir(d);
      write_raw_f32(d + "/xv_dm.bin", pm.xv);
      write_raw_f32(d + "/u_gas.bin", u_gas);
      write_raw_f32(d + "/v_gas.bin", v_gas);
      // the potential on the PM mesh (Nm^3; the gas grid with pm_refine = 1)
      std::vector<float> phi(pm.pc.Nmcell);
      for (int k = 1; k <= pm.pc.Nm; ++k)
        for (int j = 1; j <= pm.pc.Nm; ++j)
          for (int i = 1; i <= pm.pc.Nm; ++i) phi[pm.mcell(i, j, k)] = pm.density[pm.dcell(i, j, k)];
      write_raw_f32(d + "/phi.bin", phi);
      if (initial) write_raw_f32(d + "/w_gas.bin", w_gas);

      const pm::DMSummary ds = pm::summarize_dm(pm, units, nullptr);
      std::FILE* fp = std::fopen((d + "/stats.txt").c_str(), "w");
      if (!fp) {  // reported and counted; the run goes on (io.hpp)
        finish_output(fp, d + "/stats.txt");
        return;
      }
      auto d1 = [&](const std::string& k, double x) { std::fprintf(fp, "%s = %.17g\n", k.c_str(), x); };
      std::fprintf(fp, "istep = %d\n", clk.istep);
      std::fprintf(fp, "nstep_rt = %d\n", clk.nstep_rt);
      d1("redshift", clk.redshift);
      d1("scalefactor", clk.scalefactor);
      d1("year", clk.year);
      d1("da_sim", clk.da_sim);
      d1("dt_sim", clk.dt_sim);
      d1("dt_yr", clk.dt_yr);
      d1("amax_dm", clk.amax_dm);
      d1("arms_dm", clk.arms_dm);
      d1("vmax_dm", clk.vmax_dm);
      d1("vrms_dm", clk.vrms_dm);
      d1("cmax_gas", clk.cmax_gas);
      d1("vmax_gas", clk.vmax_gas);
      d1("vrms_gas", clk.vrms_gas);
      const char* ax = "xyz";
      for (int m = 0; m < 3; ++m) {
        d1(std::string("dm_") + ax[m] + "_avg", ds.xavg[m]);
        d1(std::string("dm_") + ax[m] + "_min", ds.xmin[m]);
        d1(std::string("dm_") + ax[m] + "_max", ds.xmax[m]);
      }
      for (int m = 0; m < 3; ++m) {
        d1(std::string("dm_v") + ax[m] + "_avg", ds.vavg[m]);
        d1(std::string("dm_v") + ax[m] + "_min", ds.vmin[m]);
        d1(std::string("dm_v") + ax[m] + "_max", ds.vmax[m]);
      }
      finish_output(fp, d + "/stats.txt");
    };
    write_step(true);

    double t_pm = 0;
    std::vector<double> pk_dm, pk_gas;
    for (int step = 1; step <= P.nsteps; ++step) {
      calc_sim_var(cfg, clk, units);
      calc_timestep(cfg, units, P.da_sim > 0 ? TimestepMode::Fixed : TimestepMode::Original,
                    P.da_sim, clk, out);

      // radhydro: forward hydro skipped
      clk.year = clk.year + clk.dt_yr / 2;
      clk.scalefactor = clk.scalefactor + clk.da_sim / 2;
      clk.redshift = 1 / clk.scalefactor - 1;
      calc_sim_var(cfg, clk, units);

      const auto tp0 = std::chrono::steady_clock::now();
      pm::particle_mesh(pm, u_gas.data(), v_gas.data(), clk, units);
      t_pm += std::chrono::duration<double>(std::chrono::steady_clock::now() - tp0).count();

      // reverse hydro skipped
      clk.year = clk.year + clk.dt_yr / 2;
      clk.scalefactor = clk.scalefactor + clk.da_sim / 2;
      clk.redshift = 1 / clk.scalefactor - 1;
      calc_sim_var(cfg, clk, units);

      pm::summarize_dm(pm, units, out);
      summarize_gas(cfg, units, clk, gas, hs, nullptr);

      if (P.pk_every > 0 && clk.istep % P.pk_every == 0) {
        pm::calc_power_spectrum(pm, u_gas.data(), cfg.box, pk_dm, pk_gas);
        if (io) pm::write_power_spectrum(odir + "/Pk/pk." + pm::ztag(clk.redshift), pm, pk_dm, pk_gas);
      }
      write_step(false);
    }

    const double total =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (io) {
      std::printf(" pm_driver: particle_mesh wall time %10.4f s\n", t_pm);
      std::printf(" pm_driver: total wall time %10.4f s\n", total);
      if (use_amrex_pm(cfg)) std::printf(" %s\n", amrex_pm_timers(pm).c_str());
    }
    // the outputs lost during the run: the summary and the exit code, the
    // same on every rank (the IO rank writes nearly all the files)
    double lost = static_cast<double>(output_failure_summary("pm_driver")), lost_lo = lost;
    backend_reduce_minmax(lost_lo, lost);  // the largest count of any rank
    if (lost > 0) rc = kExitOutputLost;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "pm_driver: %s\n", e.what());
    backend_abort(1);  // more than one rank: end the job (the others would wait)
    return 1;
  }
  return rc;  // 0, or kExitOutputLost (3): the run finished, outputs were lost
}
