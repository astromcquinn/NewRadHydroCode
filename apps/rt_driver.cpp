// RT-only driver implementing docs/validation_spec.md.
//
// usage: rt_driver <problem_dir> <outdir> [--nsteps n] [--set key=value ...]
//                  [--strict-params] [--strict-output]
//
// --set overrides (or adds) one params.txt entry, e.g. --set legacy_rt=0 or
// --set legacy_physics=0. A --set key that no parser knows is an error; an
// unknown params.txt key is a warning, or an error with --strict-params.
// The parameters in effect are written to <outdir>/params_effective.txt
// (docs/production_run.md section 11). An output file that cannot be written
// is reported and listed in <outdir>/OUTPUT_FAILURES.txt; the run goes on
// and ends with exit code 3, or stops at once with --strict-output
// (section 12). Ray snapshots for the compression study:
// --set ray_dump_dir=DIR --set ray_dump_every=K (or ray_dump_at="k1 k2").
// Lossy-precision experiment (changes results; research only):
// --set ray_quant_bits=m [--set ray_quant_dither=0] [--set ray_quant_struct=1].
// Moment RT instead of the rays (docs/rt_moments.md): --set rt_method=m1|otvet.
// Rays crossing k RT cells per substep (docs/rt_multicell.md):
// --set rt_cells_per_substep=k (legacy_rt = 0); --set rt_substep_carry=1;
// --set photon_conserve=1 (the B17 fix of photo_cell's photon limit);
// --set photon_consume_dense=0|1 (P11; both follow legacy_physics by default);
// --set ray_deposit=exposure.
// Runtime cosmology and the preheating floor (docs/production_run.md
// section 10): --set omegam=..|omegab=..|hubble0=..|sigma8=..|ns=..,
// --set T_min=K --set z_floor=z.
//
// For each "hydro step" this does what radhydro.f90's main loop does with
// hydro and PM switched off:
//   calc_sim_var; calc_timestep (fixed da_sim); radhydro clock update
//   (two half steps, each followed by calc_sim_var); calc_halo (sources
//   from sources.txt, as add_halo_to_rt); radiative_transfer; summarize_rt
// and then writes <outdir>/step_%04d/{<field>.bin,stats.txt}.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "radray/cosmology.hpp"
#include "radray/io.hpp"
#include "radray/ray_dump.hpp"
#include "radray/parallel.hpp"
#include "radray/plane_parallel.hpp"
#include "radray/rt.hpp"
#include "radray/rt_backend.hpp"
#include "radray/recomb_rad.hpp"
#include "radray/rt_moments.hpp"
#include "radray/simulation.hpp"

int main(int argc, char** argv) {
  using namespace radray;
  backend_init(argc, argv);  // rt_backend = amrex: amrex::Initialize (MPI)
  struct Fin {
    ~Fin() { backend_finalize(); }
  } fin;
  if (argc < 3) {
    std::fprintf(stderr,
                 "usage: %s <problem_dir> <outdir> [--nsteps n] [--set key=value ...] [--strict-params] "
                 "[--strict-output]\n",
                 argv[0]);
    return 2;
  }
  const std::string pdir = argv[1];
  const std::string odir = argv[2];
  std::string nsteps_arg;
  bool strict_params = false, strict_output = false;
  std::vector<std::string> sets;
  for (int a = 3; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--nsteps" && a + 1 < argc) {
      nsteps_arg = argv[++a];
    } else if (s == "--set" && a + 1 < argc) {
      sets.emplace_back(argv[++a]);
    } else if (s == "--strict-params") {
      strict_params = true;
    } else if (s == "--strict-output") {
      strict_output = true;
    } else {
      std::fprintf(stderr, "rt_driver: unknown argument '%s'\n", s.c_str());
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
    const bool io = io_rank();  // with MPI only rank 0 writes files
    ParamOrigins origins;
    const std::vector<std::string> known = record_params(ProblemParams()).keys();
    ProblemParams P = read_params(pdir + "/params.txt", &origins);
    if (io || strict_params)
      report_unknown_file_keys("rt_driver", pdir + "/params.txt", origins, known, strict_params);
    for (const std::string& kv : sets) {
      std::string key, val;
      if (!split_key_value(kv, key, val)) throw std::runtime_error("--set needs key=value: " + kv);
      if (!set_param(P, key, val)) throw std::runtime_error("--set: " + unknown_param_message(key, known));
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
    backend_barrier();
    std::ofstream raylog;
    if (io) {
      raylog.open(odir + "/ray.log");
      if (!raylog.is_open()) report_output_write_failure(odir + "/ray.log");
    }

    auto sim = std::make_unique<Simulation>();
    Simulation& s = *sim;
    init_simulation(s, P.N, P.nray_max_factor, P.z_init, P.box, P.rtm.rt_method);
    s.cfg.legacy_rt = (P.legacy_rt == 1);
    s.cfg.legacy_physics = (P.legacy_physics == 1);
    s.cfg.c_reduced = P.c_reduced;
    s.cfg.det_parallel = (P.deterministic_parallel == 1);
    s.cfg.ray_rotate = P.ray_rotate;
    s.cfg.ray_rotate_seed = static_cast<std::uint64_t>(P.ray_rotate_seed);
    s.cfg.redshift_per_distance = (P.redshift_per_distance == 1);
    s.cfg.rt_cells_per_substep = P.rt_cells_per_substep;  // docs/rt_multicell.md
    s.cfg.photon_conserve = Config::photon_conserve_effective(P.photon_conserve, s.cfg.legacy_physics);  // B17
    s.cfg.photon_consume_dense =
        Config::photon_consume_dense_effective(P.photon_consume_dense, s.cfg.legacy_physics);  // P11
    s.cfg.ray_deposit = P.ray_deposit;                     // share | exposure
    s.cfg.nside_merge = P.nside_merge;                     // merge cones (2 = original)
    s.cfg.cool_suppress_overdensity = P.cool_suppress_overdensity;
    s.cfg.sn_heating = P.sn_heating != 0;
    if (P.rt_substep_carry) {
      if (s.cfg.legacy_rt) throw std::runtime_error("rt_substep_carry requires legacy_rt = 0");
      s.cfg.rt_substep_carry = true;
    }
    copy_rt_method(P.rtm, s.cfg);  // rt_method = rays | m1 | otvet
    // The runtime cosmology and the preheating floor (cosmology.hpp);
    // init_simulation set the clock in the default cosmology: again here
    copy_cosmology_param(P.rtm, s.cfg);
    check_rt_carry_param(s.cfg);  // rt_carry_debt_max (docs/rt_substep_carry.md)
    init_variables(s.cfg.cosmo, P.z_init, s.clk);
    calc_sim_var(s.cfg, s.clk, s.units);
    copy_rt_backend_param(P.rtm, s.cfg);  // rt_backend = serial | amrex
    copy_plane_param(P.rtm, s.cfg);       // plane_parallel (plane_parallel.hpp)
    check_recomb_param(s.cfg);     // recomb_case, recomb_rad (recomb_rad.hpp)
    check_rt_backend_param(s.cfg);
    check_rt_cells_param(s.cfg);
    check_plane_param(s.cfg);
    plane_init(s);  // plane_parallel = 1: the face sources (the RT runs every step here)
    par::set_threads(P.threads);
    // The rate tables were built by init_rt with the default (legacy) physics.
    if (!s.cfg.legacy_physics) calc_atomic_rates(s.rates, s.cfg.legacy_physics);
    s.raylog = io ? &raylog : nullptr;
    RayDumpConfig dump;
    dump.dir = P.ray_dump_dir;
    dump.every = P.ray_dump_every;
    dump.at = parse_substep_list(P.ray_dump_at);
    ray_dump_enable(s, dump);
    s.ray_quant.bits = P.ray_quant_bits;
    s.ray_quant.dither = (P.ray_quant_dither != 0);
    s.ray_quant.structural = (P.ray_quant_struct != 0);
    s.ray_quant.offbits = P.ray_quant_offbits;
    if (s.ray_quant.enabled())
      std::cout << " RESEARCH: ray_quant bits=" << P.ray_quant_bits << " dither="
                << P.ray_quant_dither << " struct=" << P.ray_quant_struct
                << " (results differ from the original on purpose)\n";
    s.out = io ? &std::cout : nullptr;

    if (io) {
      // the parameters in effect (docs/production_run.md section 11)
      ParamRecord rec = record_params(P);
      rec.put("derived.Nray_max", static_cast<long long>(s.cfg.Nray_max));
      rec.put("derived.ranks", backend_nranks());
      rec.put("derived.threads", par::max_threads());
      const std::string pe = odir + "/params_effective.txt";
      if (!write_effective_params(pe, {"rt_driver: the effective parameters of this run", "problem: " + pdir}, rec,
                                  origins))
        report_output_write_failure(pe);
    }

    read_gas(pdir + "/gas.bin", s.gas);
    const std::vector<Source> sources = read_sources(pdir + "/sources.txt");

    if (io) std::cout << " Problem    : " << pdir << "\n"
              << " N          : " << P.N << "\n"
              << " Nray_max   : " << s.cfg.Nray_max << "\n"
              << " z_init     : " << P.z_init << "\n"
              << " da_sim     : " << P.da_sim << "\n"
              << " nsteps     : " << P.nsteps << "\n"
              << " legacy_rt  : " << P.legacy_rt << "\n"
              << " legacy_phys: " << P.legacy_physics << "\n"
              << " c_reduced  : " << P.c_reduced << "\n"
              << " det_par    : " << P.deterministic_parallel << "\n"
              << " ray_rotate : " << P.ray_rotate << "\n"
              << " z_per_dist : " << P.redshift_per_distance << "\n"
              << (P.rt_cells_per_substep != 1 || P.rt_substep_carry
                      ? " rt_cells   : " + std::to_string(P.rt_cells_per_substep) +
                            " per substep, substep carry " + std::to_string(P.rt_substep_carry) + "\n"
                      : std::string())
              << (s.cfg.photon_conserve != !s.cfg.legacy_physics
                      ? " photon_cons: " + std::to_string(int(s.cfg.photon_conserve)) + " (B17 fix; set explicitly)\n"
                      : std::string())
              << (s.cfg.photon_consume_dense != !s.cfg.legacy_physics
                      ? " consume_den: " + std::to_string(int(s.cfg.photon_consume_dense)) +
                            " (P11 fix; set explicitly)\n"
                      : std::string())
              << (P.ray_deposit ? " ray_deposit: exposure\n" : "")
              << " rt_method  : " << rt_method_summary(s.cfg) << "\n"
              << (plane_summary(s.cfg).empty() ? std::string() : " plane      : " + plane_summary(s.cfg) + "\n")
              << (P.box != 5 ? " box        : " + std::to_string(P.box) + " Mpc/h\n" : std::string())
              << " backend    : " << rt_backend_summary(s.cfg) << ", ranks " << backend_nranks() << "\n"
              << " threads    : " << par::max_threads() << "\n"
              << " sources    : " << sources.size() << "\n"
              << (cosmology_summary(s.cfg).empty() ? std::string()
                                                   : " cosmology  : " + cosmology_summary(s.cfg) + "\n");

    calc_sim_var(s.cfg, s.clk, s.units);
    if (io) plane_write_spectrum(odir, s);  // plane_parallel = 1: the bins and fluxes
    // The light travel of the radiation against c_reduced (RtLightDiag,
    // docs/rt_substep_carry.md): output only
    RtLightDiag rtl;
    if (io && s.cfg.rt_light_diag) std::cout << " " << RtLightDiag::step_header() << "\n";
    for (int step = 1; step <= P.nsteps; ++step) {
      calc_sim_var(s.cfg, s.clk, s.units);
      const double z1 = s.clk.redshift;
      TimestepInfo ti;
      calc_timestep(s.cfg, P.da_sim, s.clk, &ti);
      // the warning calc_timestep cannot give with rt_substep_carry = 1 (the
      // 1st, 10th, 100th, ... step the at-least-one-substep rule acts in)
      if (rtl.add(s.cfg, s.clk, ti) && io) std::fputs(rtl.warning(s.cfg).c_str(), stderr);
      advance_clock_hydro_step(s.cfg, s.clk, s.units);
      calc_halo(s, sources);
      radiative_transfer(s);

      if (io)
        std::cout << "\n Step number  : " << s.clk.istep << "\n"
                  << " Redshift     : " << z1 << " -> " << s.clk.redshift << "\n"
                  << " RT           : " << s.clk.nstep_rt << "  dtyr_rt = "
                  << static_cast<float>(s.clk.dtyr_rt) << "\n";
      if (io && s.cfg.rt_light_diag) std::cout << " " << rtl.step_line(s.cfg) << "\n";
      summarize_rt(s);

      if (io) {
        char name[32];
        std::snprintf(name, sizeof name, "step_%04d", s.clk.istep);
        const std::string sdir = odir + "/" + name;
        output_mkdir(sdir);
        write_step_output(sdir, s);
        if (raylog.is_open()) {  // the step's lines of the log
          raylog.flush();
          check_output_log(raylog, odir + "/ray.log");
        }
      }
    }
    backend_barrier();
    const double secs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (io)
      std::cout << "\n Simulation completed in " << secs << " s\n " << format_rt_timers(s.timers)
                << "\n ray pool guard: split limited in " << s.rays.npool_limited
                << " substeps, merging forced in " << s.rays.npool_forced << "\n"
                << (use_amrex(s.cfg) ? " " + amrex_rt_timers(s) + "\n" : std::string())
                << (s.loss.substeps > 0 ? " " + s.loss.summary(s.cfg.nrtcr) + "\n" : std::string())
                // only when there is something to report (the output of the other runs is unchanged)
                << (rtl.guard_steps > 0 || s.cfg.rt_light_diag ? " " + rtl.summary(s.cfg) + "\n" : std::string());
    // the outputs lost during the run: the summary and the exit code, the
    // same on every rank (the IO rank writes nearly all the files)
    double lost = static_cast<double>(output_failure_summary("rt_driver")), lost_lo = lost;
    backend_reduce_minmax(lost_lo, lost);  // the largest count of any rank
    if (lost > 0) rc = kExitOutputLost;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "rt_driver: error: %s\n", e.what());
    backend_abort(1);  // more than one rank: end the job (the others would wait)
    return 1;
  }
  return rc;  // 0, or kExitOutputLost (3): the run finished, outputs were lost
}
