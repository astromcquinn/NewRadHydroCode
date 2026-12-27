// Problem input and validation output (docs/validation_spec.md).
#pragma once

#include <cstdio>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "radray/params.hpp"
#include "radray/rt.hpp"
#include "radray/simulation.hpp"

namespace radray {

struct ProblemParams {
  int N = 32;
  double z_init = 10;
  double da_sim = 1e-4;
  int nsteps = 10;
  int nray_max_factor = 64;
  int legacy_rt = 1;  // 1: original RT bookkeeping; 0: fixes B1-B4, B8, B9
  int legacy_physics = 1;  // 1: original atomic physics; 0: fixes P1-P11 and B17
  // Ray snapshots (ray_dump.hpp); off unless ray_dump_dir is set and
  // ray_dump_every > 0 or ray_dump_at lists global RT substeps.
  std::string ray_dump_dir;
  long long ray_dump_every = 0;
  std::string ray_dump_at;
  // Lossy ray-precision experiment (ray_quant.hpp); research only, off.
  int ray_quant_bits = 0;
  int ray_quant_dither = 1;
  int ray_quant_struct = 0;
  int ray_quant_offbits = 16;
  double c_reduced = 1.0;  // reduced speed of light (calc_timestep cscale)
  int deterministic_parallel = 0;  // 1: parallel ray tracing (docs/parallel.md)
  int threads = 0;                 // OpenMP threads (0: OpenMP default)
  int ray_rotate = 0;              // B16 fix: Config::ray_rotate (0 = original)
  long long ray_rotate_seed = 0;   // Config::ray_rotate_seed
  int redshift_per_distance = 0;   // Config::redshift_per_distance (0 = original)
  int rt_cells_per_substep = 1;    // Config::rt_cells_per_substep (1 = original)
  int rt_substep_carry = 0;        // Config::rt_substep_carry (0 = original; legacy_rt = 0)
  int photon_conserve = -1;        // Config::photon_conserve (B17): -1 = !legacy_physics, else 0 | 1
  int photon_consume_dense = -1;   // Config::photon_consume_dense (P11): -1 = !legacy_physics, else 0 | 1
  int ray_deposit = 0;             // Config::ray_deposit (0 = share, the original; 1 = exposure)
  int nside_merge = 2;             // Config::nside_merge (2 = original; 1, 2 or 4)
  double cool_suppress_overdensity = 200.0;  // Config::cool_suppress_overdensity (200 = original; 0 = off)
  int sn_heating = 1;                        // Config::sn_heating (1 = original; 0 = off)
  double box = 5;                  // Config::box in Mpc/h (the original's 5; sets the cell size)
  // rt_method = rays | m1 | otvet and the moment-solver parameters
  // (set_rt_method_param, rt_moments.hpp; docs/rt_moments.md); also the
  // runtime cosmology and the preheating floor (set_cosmology_param,
  // cosmology.hpp) and the plane-parallel mode's keys (set_plane_param,
  // plane_parallel.hpp)
  Config rtm;
};

// params.txt: `key = value` lines; '#' starts a comment. With o, the origin
// of every key and the keys no parser recognised (params.hpp).
ProblemParams read_params(const std::string& path, ParamOrigins* o = nullptr);

// Sets one params.txt entry (also used for the driver's --set key=value).
// False for a key that no parser recognises (nothing is set): an error for
// --set, a warning for params.txt (the Fortran harness ignores unknown
// keys). Numbers must be the whole value (params.hpp).
bool set_param(ProblemParams& p, const std::string& key, std::string val);

// The keys of set_param with the values of p (params_effective.txt; the
// keys of record_params(ProblemParams()) are the known keys).
ParamRecord record_params(const ProblemParams& p);

// gas.bin: float32 (9,N,N,N) -> u_gas(1:5), w_gas(1:4)
void read_gas(const std::string& path, GasGrid& gas);

// sources.txt: `i j k Luv sfr` per line
std::vector<Source> read_sources(const std::string& path);

// Writes <dir>/<field>.bin for all spec fields and <dir>/stats.txt.
void write_step_output(const std::string& dir, const Simulation& s);

void write_raw_f32(const std::string& path, const std::vector<float>& v);

// ---------------------------------------------------------------------------
// Failed output writes (docs/production_run.md section 12)
// ---------------------------------------------------------------------------
// An output write that failed (disk full, quota exceeded, a directory that
// is gone): the open, a write, the flush or the close. The policy: a
// diagnostic output (snapshot, field, movie frame, statistics, log) that
// cannot be written is reported and counted, and the run goes on, because
// the state in memory is intact; a failed checkpoint write still aborts
// (checkpoint.cpp). A run that finished but lost outputs exits with
// kExitOutputLost and lists the lost files in <outdir>/OUTPUT_FAILURES.txt.
constexpr int kExitOutputLost = 3;

// One failed write of `path`: a line on stderr, the count, the path into
// the list and, at once, into the failure file (set_output_failure_file).
// With set_strict_output(true) it then throws OutputWriteError, which ends
// the run as any error does (exit code 1). Does not touch the file itself.
void report_output_write_failure(const std::string& path);
struct OutputWriteError : std::runtime_error {
  using std::runtime_error::runtime_error;
};
// the number of failed writes so far, and the distinct paths in the order of
// their first failure
long long output_write_failures();
std::vector<std::string> output_failed_paths();

// --strict-output: the first failed output write aborts the run (default
// off: the run goes on).
void set_strict_output(bool on);
// The failure file, <outdir>/OUTPUT_FAILURES.txt: created at the first
// failure only, one path per line, appended to by every invocation that
// loses an output. The drivers remove an old one when a run starts and keep
// it at a restart, so that it lists the lost outputs of all the legs of a
// run; the paths it holds when it is set count as lost in an earlier leg.
// A line that cannot be written (the disk is full) is retried at every
// later failure and by output_failure_summary, which prints the paths on
// stderr if it fails again.
void set_output_failure_file(const std::string& path);
// The end of a run: with failures (in this leg, or listed in the failure
// file by an earlier leg), the summary line on stderr (and the paths, if
// the failure file could not take them); nothing without. Returns this
// rank's number of failed writes (or the earlier legs' lost files): the
// drivers take the maximum over the ranks, and every rank exits with
// kExitOutputLost when it is not zero.
long long output_failure_summary(const char* driver);

// The end of a file that one writer wrote whole: flush and close. If the
// open (a null fp, an unopened stream), any write, the flush or the close
// failed, the failure is reported, and the incomplete file is removed if it
// was opened (a regular file only: never a device or a link; a file that
// could not be opened was not touched and stays). True if the file is
// complete.
bool finish_output(std::FILE* fp, const std::string& path);
bool finish_output(std::ofstream& f, const std::string& path);
// A log that stays open and is appended to (Log/hydro.log, timing.txt,
// movie/frames.txt): after a flush, a failed stream is reported once per
// call and cleared, so that later lines are written again; the file stays.
void check_output_log(std::ostream& f, const std::string& path);
// create_directories for an output written during the run: a failure is
// reported (the files meant for the directory then fail one by one)
// instead of thrown. True if the directory exists.
bool output_mkdir(const std::string& dir);

}  // namespace radray
