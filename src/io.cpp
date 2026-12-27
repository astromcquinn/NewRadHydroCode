// The RT validation problems' input and output (include/radray/io.hpp,
// docs/validation_spec.md): params.txt parsing into ProblemParams
// (read_params, and set_param for the drivers' --set key=value), the problem
// inputs gas.bin (the gas state at z_init) and sources.txt (the RT sources),
// and the per-step validation outputs of rt_driver: the rt_grid and gas
// fields as raw float32 files, stats.txt and rt_stats.txt, in the layout of
// the gfortran harness (reference/fortran/harness) so that
// tools/compare/compare.py can check them bit for bit.
//
// The flat ProblemParams fields are the keys the RT driver itself applies
// to Config; the keys of the parameter groups owned by other modules (the
// RT method and moment solvers, the RT backend, the plane-parallel mode,
// the cosmology) go through their set_*_param functions into the Config
// ProblemParams::rtm, which the drivers copy into the simulation's Config.
// set_param says whether a parser recognised the key: an unknown --set key is
// an error in the drivers, an unknown params.txt key a warning (an error
// with --strict-params; the Fortran harness ignores unknown keys). The
// numbers are parsed strictly (params.hpp). radhydro has its own parser
// (apps/radhydro.cpp) that calls the same group functions.
#include "radray/io.hpp"

#include "radray/cosmology.hpp"
#include "radray/params.hpp"
#include "radray/plane_parallel.hpp"

#include "radray/rt_backend.hpp"
#include "radray/rt_moments.hpp"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <sstream>
#include <stdexcept>

namespace radray {

namespace {
// leading and trailing blanks of a key or value
std::string trim(const std::string& s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos) return "";
  const auto b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

// the binary files are raw little-endian float32 (docs/validation_spec.md);
// no byte swapping is implemented
bool little_endian() {
  const std::uint32_t one = 1;
  unsigned char b;
  std::memcpy(&b, &one, 1);
  return b == 1;
}
}  // namespace

// One `key = value` entry (a params.txt line or a --set argument). The
// numbers are the whole value (param_int, param_double: no trailing
// characters, no NaN or infinity; Fortran exponents such as 1d-4 in the
// reals). False for a key that no parser knows; nothing is set then.
bool set_param(ProblemParams& p, const std::string& key_in, std::string val) {
  const std::string key = trim(key_in);
  val = trim(val);
  if (key == "ray_dump_dir") {
    p.ray_dump_dir = val;
    return true;
  }
  if (set_rt_method_param(p.rtm, key, val)) return true;  // rt_moments.hpp
  if (set_rt_backend_param(p.rtm, key, val)) return true;  // rt_backend.hpp
  if (set_plane_param(p.rtm, key, val)) return true;       // plane_parallel.hpp
  // omegam, omegab, hubble0, sigma8, ns, T_min, z_floor (cosmology.hpp)
  if (set_cosmology_param(p.rtm, key, val)) return true;
  if (key == "N") {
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
  } else if (key == "nray_max_factor") {  // the ray pool: Nray_max = nray_max_factor * N^3
    p.nray_max_factor = param_int(key, val);
    if (p.nray_max_factor < 0) throw std::runtime_error("nray_max_factor must be >= 0");
  } else if (key == "box") {
    p.box = param_double(key, val);
    if (!(p.box > 0)) throw std::runtime_error("box must be > 0");
  }
  // the ray snapshots of the compression study (ray_dump.hpp) and the lossy
  // ray-precision experiment (ray_quant.hpp); research only
  else if (key == "ray_dump_every")
    p.ray_dump_every = param_ll(key, val);
  else if (key == "ray_dump_at")
    p.ray_dump_at = val;
  else if (key == "ray_quant_bits")
    p.ray_quant_bits = param_int(key, val);
  else if (key == "ray_quant_dither")
    p.ray_quant_dither = param_int(key, val);
  else if (key == "ray_quant_struct")
    p.ray_quant_struct = param_int(key, val);
  else if (key == "ray_quant_offbits")
    p.ray_quant_offbits = param_int(key, val);
  // the mirrored legacy flags (also in the Fortran harness) and the C++-only
  // options, each documented at its Config field (config.hpp); the drivers
  // copy them into s.cfg after init_simulation
  else if (key == "legacy_rt") {
    p.legacy_rt = param_int(key, val);
    if (p.legacy_rt != 0 && p.legacy_rt != 1)
      throw std::runtime_error("legacy_rt must be 0 or 1");
  } else if (key == "deterministic_parallel") {
    p.deterministic_parallel = param_int(key, val);
    if (p.deterministic_parallel != 0 && p.deterministic_parallel != 1)
      throw std::runtime_error("deterministic_parallel must be 0 or 1");
  } else if (key == "threads") {
    p.threads = param_int(key, val);
  } else if (key == "c_reduced") {
    p.c_reduced = param_double(key, val);
    if (!(p.c_reduced > 0)) throw std::runtime_error("c_reduced must be > 0");
  } else if (key == "ray_rotate") {
    p.ray_rotate = param_int(key, val);
    if (p.ray_rotate < 0 || p.ray_rotate > 3) throw std::runtime_error("ray_rotate must be 0..3");
  } else if (key == "ray_rotate_seed") {
    p.ray_rotate_seed = param_ll(key, val);
  } else if (key == "redshift_per_distance") {
    p.redshift_per_distance = param_int(key, val);
    if (p.redshift_per_distance != 0 && p.redshift_per_distance != 1)
      throw std::runtime_error("redshift_per_distance must be 0 or 1");
  } else if (key == "rt_cells_per_substep") {
    p.rt_cells_per_substep = param_int(key, val);
    if (p.rt_cells_per_substep < 1) throw std::runtime_error("rt_cells_per_substep must be >= 1");
  } else if (key == "nside_merge") {
    p.nside_merge = param_int(key, val);
    if (p.nside_merge != 1 && p.nside_merge != 2 && p.nside_merge != 4)
      throw std::runtime_error("nside_merge must be 1, 2 or 4");
  } else if (key == "ray_deposit") {
    if (val == "share" || val == "0")
      p.ray_deposit = 0;
    else if (val == "exposure" || val == "1")
      p.ray_deposit = 1;
    else
      throw std::runtime_error("ray_deposit must be share or exposure");
  } else if (key == "cool_suppress_overdensity") {
    p.cool_suppress_overdensity = param_double(key, val);
    if (!(p.cool_suppress_overdensity >= 0)) throw std::runtime_error("cool_suppress_overdensity must be >= 0 (0 = off)");
  } else if (key == "sn_heating") {
    p.sn_heating = param_int(key, val);
    if (p.sn_heating != 0 && p.sn_heating != 1) throw std::runtime_error("sn_heating must be 0 or 1");
  } else if (key == "photon_conserve") {
    p.photon_conserve = param_int(key, val);  // -1: follow legacy_physics (the default)
    if (p.photon_conserve < -1 || p.photon_conserve > 1)
      throw std::runtime_error("photon_conserve must be -1 (follow legacy_physics), 0 or 1");
  } else if (key == "photon_consume_dense") {
    p.photon_consume_dense = param_int(key, val);  // -1: follow legacy_physics (the default)
    if (p.photon_consume_dense < -1 || p.photon_consume_dense > 1)
      throw std::runtime_error("photon_consume_dense must be -1 (follow legacy_physics), 0 or 1");
  } else if (key == "rt_substep_carry") {
    p.rt_substep_carry = param_int(key, val);
    if (p.rt_substep_carry != 0 && p.rt_substep_carry != 1)
      throw std::runtime_error("rt_substep_carry must be 0 or 1");
  } else if (key == "legacy_physics") {
    p.legacy_physics = param_int(key, val);
    if (p.legacy_physics != 0 && p.legacy_physics != 1)
      throw std::runtime_error("legacy_physics must be 0 or 1");
  } else {
    return false;
  }
  return true;
}

// The keys of set_param with the values of p, in the order of the parser
// (the keys of a default ProblemParams are rt_driver's known keys).
ParamRecord record_params(const ProblemParams& p) {
  ParamRecord r;
  r.put("N", p.N);
  r.put("z_init", p.z_init);
  r.put("da_sim", p.da_sim);
  r.put("nsteps", p.nsteps);
  r.put("nray_max_factor", p.nray_max_factor);
  r.put("box", p.box);
  r.put("legacy_rt", p.legacy_rt);
  r.put("legacy_physics", p.legacy_physics);
  r.put("deterministic_parallel", p.deterministic_parallel);
  r.put("threads", p.threads);
  r.put("c_reduced", p.c_reduced);
  r.put("ray_rotate", p.ray_rotate);
  r.put("ray_rotate_seed", p.ray_rotate_seed);
  r.put("redshift_per_distance", p.redshift_per_distance);
  r.put("rt_cells_per_substep", p.rt_cells_per_substep);
  r.put("rt_substep_carry", p.rt_substep_carry);
  r.put("nside_merge", p.nside_merge);
  r.put("ray_deposit", p.ray_deposit ? "exposure" : "share");
  r.put("cool_suppress_overdensity", p.cool_suppress_overdensity);
  r.put("sn_heating", p.sn_heating);
  // -1 follows legacy_physics: the value in effect
  r.put("photon_conserve", Config::photon_conserve_effective(p.photon_conserve, p.legacy_physics == 1),
        p.photon_conserve < 0 ? "derived: follows legacy_physics" : "");
  r.put("photon_consume_dense", Config::photon_consume_dense_effective(p.photon_consume_dense, p.legacy_physics == 1),
        p.photon_consume_dense < 0 ? "derived: follows legacy_physics" : "");
  r.put("ray_dump_dir", p.ray_dump_dir);
  r.put("ray_dump_every", p.ray_dump_every);
  r.put("ray_dump_at", p.ray_dump_at);
  r.put("ray_quant_bits", p.ray_quant_bits);
  r.put("ray_quant_dither", p.ray_quant_dither);
  r.put("ray_quant_struct", p.ray_quant_struct);
  r.put("ray_quant_offbits", p.ray_quant_offbits);
  record_rt_method_params(r, p.rtm);
  record_rt_backend_params(r, p.rtm);
  record_plane_params(r, p.rtm);
  record_cosmology_params(r, p.rtm);
  return r;
}

// params.txt: `key = value` per line, '#' to the end of the line is a
// comment, lines without '=' are skipped; the defaults of ProblemParams
// stand for every key not listed. With o, the keys' origin and the keys
// that no parser recognised are recorded (params.hpp); the caller reports
// them (report_unknown_file_keys).
ProblemParams read_params(const std::string& path, ParamOrigins* o) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  ProblemParams p;
  std::string line;
  while (std::getline(in, line)) {
    const auto h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    const auto eq = line.find('=');
    if (eq == std::string::npos) continue;
    const std::string key = trim(line.substr(0, eq));
    const bool known = set_param(p, key, line.substr(eq + 1));
    if (!o) continue;
    if (known)
      o->origin[key] = "params.txt";
    else
      o->unknown_file.push_back(key);
  }
  return p;
}

// gas.bin: float32 (9, N, N, N) in Fortran order (component fastest, then
// i, j, k): u_gas(1:5) then w_gas(1:4) per cell, in code units at z_init.
// The file must hold exactly 9 N^3 values; gas.u / gas.w are the host's
// (5, N^3) and (4, N^3) arrays.
void read_gas(const std::string& path, GasGrid& gas) {
  if (!little_endian()) throw std::runtime_error("big-endian hosts not supported");
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::vector<float> buf(static_cast<std::size_t>(9 * gas.ncell));
  in.read(reinterpret_cast<char*>(buf.data()), buf.size() * sizeof(float));
  if (!in || in.gcount() != static_cast<std::streamsize>(buf.size() * sizeof(float)))
    throw std::runtime_error("gas.bin has wrong size: " + path);
  in.peek();
  if (!in.eof()) throw std::runtime_error("gas.bin larger than (9,N,N,N): " + path);
  for (std::int64_t c = 0; c < gas.ncell; ++c) {
    for (int m = 0; m < 5; ++m) gas.u[c * 5 + m] = buf[c * 9 + m];
    for (int m = 0; m < 4; ++m) gas.w[c * 4 + m] = buf[c * 9 + 5 + m];
  }
}

// sources.txt: `i j k Luv sfr` per line, 1-based RT cell indices, '#'
// comments, Fortran exponents accepted. The driver assigns them to
// rt_grid%Luv / %sfr as halo_tools.f90: add_halo_to_rt would.
std::vector<Source> read_sources(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::vector<Source> v;
  std::string line;
  while (std::getline(in, line)) {
    const auto h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    if (trim(line).empty()) continue;
    for (auto& ch : line)
      if (ch == 'd' || ch == 'D') ch = 'e';
    std::istringstream ss(line);
    Source s;
    double L, sfr;
    if (!(ss >> s.i >> s.j >> s.k >> L >> sfr))
      throw std::runtime_error("bad line in " + path + ": " + line);
    // source_type%L and %sfr are real(4)
    s.Luv = static_cast<float>(L);
    s.sfr = static_cast<float>(sfr);
    v.push_back(s);
  }
  return v;
}

// One field as raw little-endian float32, in memory order (the host arrays
// are already in Fortran order with the component index fastest). A failed
// open, write or close is reported and the incomplete file removed
// (finish_output).
void write_raw_f32(const std::string& path, const std::vector<float>& v) {
  if (!little_endian()) throw std::runtime_error("big-endian hosts not supported");
  std::ofstream out(path, std::ios::binary);
  if (out) out.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(float));
  finish_output(out, path);
}

// ---------------------------------------------------------------------------
// Failed output writes (io.hpp, docs/production_run.md section 12)
// ---------------------------------------------------------------------------
namespace {
std::atomic<long long> g_output_write_failures{0};
std::atomic<bool> g_strict_output{false};
std::mutex g_output_mutex;                 // the three below
std::vector<std::string> g_failed_paths;   // distinct, in the order of the first failure
std::size_t g_failed_logged = 0;           // how many of them are in the failure file
std::string g_failure_file;
long long g_failed_earlier = 0;            // paths the file held when it was set (earlier legs)

// Appends the paths not yet in the failure file (g_output_mutex held); the
// header when the file is new. False if a line could not be written.
bool log_failed_paths() {
  if (g_failure_file.empty()) return false;
  if (g_failed_logged == g_failed_paths.size()) return true;
  std::error_code ec;
  const bool fresh = !std::filesystem::exists(g_failure_file, ec) || std::filesystem::file_size(g_failure_file, ec) == 0;
  std::FILE* fp = std::fopen(g_failure_file.c_str(), "a");
  if (!fp) return false;
  if (fresh)
    std::fprintf(fp, "# output files that could not be written (docs/production_run.md section 12); "
                     "one path per line\n");
  std::size_t n = g_failed_logged;
  for (; n < g_failed_paths.size(); ++n) std::fprintf(fp, "%s\n", g_failed_paths[n].c_str());
  const bool bad = std::ferror(fp) != 0;
  if (std::fclose(fp) != 0 || bad) return false;
  g_failed_logged = n;
  return true;
}

// removes the incomplete output that this writer opened (and so cut to
// zero); a regular file only (the path itself: not a device such as
// /dev/full, nor a link to one)
bool remove_incomplete(const std::string& path) {
  std::error_code ec;
  if (!std::filesystem::is_regular_file(std::filesystem::symlink_status(path, ec))) return false;
  return std::filesystem::remove(path, ec);
}
}  // namespace

void report_output_write_failure(const std::string& path) {
  const long long n = ++g_output_write_failures;
  {
    std::lock_guard<std::mutex> lock(g_output_mutex);
    if (std::find(g_failed_paths.begin(), g_failed_paths.end(), path) == g_failed_paths.end())
      g_failed_paths.push_back(path);
    log_failed_paths();
  }
  const bool strict = g_strict_output.load();
  std::fprintf(stderr, "radray: output error: writing %s failed (disk full or quota exceeded?); %s "
                       "(%lld failed writes so far)\n",
               path.c_str(), strict ? "strict output: the run stops" : "the output is lost, the run continues", n);
  std::fflush(stderr);
  if (strict) throw OutputWriteError("writing " + path + " failed (--strict-output)");
}

long long output_write_failures() { return g_output_write_failures.load(); }

std::vector<std::string> output_failed_paths() {
  std::lock_guard<std::mutex> lock(g_output_mutex);
  return g_failed_paths;
}

void set_strict_output(bool on) { g_strict_output.store(on); }

void set_output_failure_file(const std::string& path) {
  std::lock_guard<std::mutex> lock(g_output_mutex);
  g_failure_file = path;
  g_failed_earlier = 0;
  std::ifstream in(path);
  for (std::string line; std::getline(in, line);)
    if (!line.empty() && line[0] != '#') g_failed_earlier += 1;
}

long long output_failure_summary(const char* driver) {
  const long long n = g_output_write_failures.load();
  std::lock_guard<std::mutex> lock(g_output_mutex);
  if (n == 0 && g_failed_earlier == 0) return 0;
  if (n == 0) {  // this leg lost nothing, an earlier leg of the run did
    std::fprintf(stderr, "%s: OUTPUT LOST: %lld output files could not be written in an earlier leg of this run; "
                         "exit code %d. The files are listed in %s\n",
                 driver, g_failed_earlier, kExitOutputLost, g_failure_file.c_str());
    std::fflush(stderr);
    return g_failed_earlier;
  }
  const bool listed = log_failed_paths();
  std::fprintf(stderr, "%s: OUTPUT LOST: %zu output files could not be written (%lld failed writes); exit code %d. ",
               driver, g_failed_paths.size(), n, kExitOutputLost);
  if (listed) {
    std::fprintf(stderr, "The files are listed in %s\n", g_failure_file.c_str());
  } else {
    std::fprintf(stderr, "%s could not be written; the files:\n",
                 g_failure_file.empty() ? "A failure file" : g_failure_file.c_str());
    for (const std::string& p : g_failed_paths) std::fprintf(stderr, "  %s\n", p.c_str());
  }
  std::fflush(stderr);
  return n;
}

bool finish_output(std::FILE* fp, const std::string& path) {
  bool ok = fp != nullptr;
  if (fp) {
    ok = std::ferror(fp) == 0;
    ok = std::fflush(fp) == 0 && ok;
    ok = std::fclose(fp) == 0 && ok;
  }
  if (ok) return true;
  if (fp) remove_incomplete(path);  // a file that was not opened was not touched
  report_output_write_failure(path);
  return false;
}

bool finish_output(std::ofstream& f, const std::string& path) {
  const bool opened = f.is_open();
  bool ok = opened && !f.fail();
  if (opened) {
    f.flush();
    ok = ok && !f.fail();
    f.close();
    ok = ok && !f.fail();
  }
  if (ok) return true;
  if (opened) remove_incomplete(path);
  report_output_write_failure(path);
  return false;
}

void check_output_log(std::ostream& f, const std::string& path) {
  if (!f.fail()) return;
  f.clear();  // later lines are tried again
  report_output_write_failure(path);
}

bool output_mkdir(const std::string& dir) {
  std::error_code ec;
  std::filesystem::create_directories(dir, ec);
  if (!ec && std::filesystem::is_directory(dir, ec)) return true;
  report_output_write_failure(dir);
  return false;
}

// <dir>/<field>.bin for the rt_grid fields (N^3, (Nfreq, N^3) or (3, N^3))
// and the gas (u_gas (5, N^3), w_gas (4, N^3)), then stats.txt, the keys of
// docs/validation_spec.md: the clock, the live ray count, the ray counters
// of ray_save (RayStat: casts ncst1, merges nmrg1, splits nspl1, deletions
// ndel1, as the harness writes them) and the photon total of the live rays
// in double. %.17g keeps every double exactly.
void write_step_output(const std::string& dir, const Simulation& s) {
  const RTGrid& G = s.rt;
  const auto P = [&](const char* name) { return dir + "/" + name + ".bin"; };
  write_raw_f32(P("fHI"), G.fHI);
  write_raw_f32(P("fHeI"), G.fHeI);
  write_raw_f32(P("fHeII"), G.fHeII);
  write_raw_f32(P("temp"), G.temp);
  write_raw_f32(P("rhog"), G.rhog);
  write_raw_f32(P("ngam"), G.ngam);
  write_raw_f32(P("nu"), G.nu);
  write_raw_f32(P("fgam"), G.fgam);
  write_raw_f32(P("tau"), G.tau);
  write_raw_f32(P("gamma"), G.gamma);
  write_raw_f32(P("lambda"), G.lambda);
  write_raw_f32(P("dx"), G.dx);
  write_raw_f32(P("u_gas"), s.gas.u);
  write_raw_f32(P("w_gas"), s.gas.w);

  // a failed open or write of the text files is reported like the fields'
  // (finish_output): no partial stats.txt is left
  std::FILE* fp = std::fopen((dir + "/stats.txt").c_str(), "w");
  if (fp) {
    const RayStat& rv = s.rays.save;
    std::fprintf(fp, "istep = %d\n", s.clk.istep);
    std::fprintf(fp, "redshift = %.17g\n", s.clk.redshift);
    std::fprintf(fp, "scalefactor = %.17g\n", s.clk.scalefactor);
    std::fprintf(fp, "nstep_rt = %d\n", s.clk.nstep_rt);
    // live rays = allocated slots minus the free list of rt_step_1's save
    std::fprintf(fp, "nray_active = %lld\n",
                 static_cast<long long>(s.rays.Nray - s.rays.save.nfree));
    std::fprintf(fp, "ncst1 = %lld\n", static_cast<long long>(rv.ncst1));
    std::fprintf(fp, "nmrg1 = %lld\n", static_cast<long long>(rv.nmrg1));
    std::fprintf(fp, "nspl1 = %lld\n", static_cast<long long>(rv.nspl1));
    std::fprintf(fp, "ndel1 = %lld\n", static_cast<long long>(rv.ndel1));
    std::fprintf(fp, "ngam_rays_total = %.17g\n", ngam_rays_total(s));
    if (s.plane.on) {  // plane_parallel = 1: the step's photon bookkeeping (plane_parallel.hpp)
      std::fprintf(fp, "plane_emitted = %.17g\n", s.plane.emitted);
      std::fprintf(fp, "plane_absorbed = %.17g\n", s.plane.absorbed());
      std::fprintf(fp, "plane_escaped = %.17g\n", s.plane.escaped());
    }
  }
  finish_output(fp, dir + "/stats.txt");

  // rt_stats.txt: the extra diagnostics written by the Fortran harness
  // (reference/fortran/harness/src/rt_harness.f90: write_step_output), same
  // keys: the timestep quantities, the mean densities and RT cell volume of
  // the Units, the pool size, the fill counts, the step's RTStat sums (the
  // source totals, the per-species photon, ionisation, collision and
  // recombination counters, the mean rates, the optical depths) and the
  // ngam_ray threshold table (64 entries, rays.hpp).
  fp = std::fopen((dir + "/rt_stats.txt").c_str(), "w");
  if (fp) {
    const RTStat& v = s.rt_save;
    const Units& u = s.units;
    auto d1 = [&](const char* k, double x) { std::fprintf(fp, "%s = %.17g\n", k, x); };
    auto d3 = [&](const char* k, const std::array<double, 3>& a) {
      std::fprintf(fp, "%s = %.17g %.17g %.17g\n", k, a[0], a[1], a[2]);
    };
    d1("year", s.clk.year);
    d1("dt_sim", s.clk.dt_sim);
    d1("dt_yr", s.clk.dt_yr);
    d1("dtsec_rt", s.clk.dtsec_rt);
    d1("temp_min", u.temp_min);
    d1("nH_avg", u.nH_avg);
    d1("nHe_avg", u.nHe_avg);
    d1("vol_rt", u.vol_rt);
    std::fprintf(fp, "Nray = %lld\n", static_cast<long long>(s.rays.Nray));
    std::fprintf(fp, "Nsfill = %lld\n", static_cast<long long>(v.nsfill));
    std::fprintf(fp, "Ngfill = %lld\n", static_cast<long long>(v.ngfill));
    d1("Luv", v.Luv);
    d1("sfr", v.sfr);
    d3("ngam", v.ngam);
    d3("nion", v.nion);
    d3("ncol", v.ncol);
    d3("nrec", v.nrec);
    d3("nrab", v.nrab);
    d3("gamma", v.gamma);
    d3("lambda", v.lambda);
    d1("tau", v.tau);
    d1("dtau", v.dtau);
    std::fprintf(fp, "ngam_ray =");
    for (double x : s.rays.ngam_ray) std::fprintf(fp, " %.17g", x);
    std::fprintf(fp, "\n");
  }
  finish_output(fp, dir + "/rt_stats.txt");
}

}  // namespace radray
