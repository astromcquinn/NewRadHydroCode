// Complete binary checkpoint of a radhydro run, for a bit-identical restart
// (docs/production_run.md). Unlike the original's write_data_1 files (which
// do not hold the ray free lists, the stale thresholds, the RT statistics or
// the clock), this holds every piece of state the time loop reads, so a run
// restarted from step n produces exactly the files of an uninterrupted run
// from step n+1 on, in every mode (legacy and fixed, deterministic_parallel
// or not, any thread count).
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "radray/hydro.hpp"
#include "radray/pm.hpp"
#include "radray/simulation.hpp"

namespace radray {

// Driver state of apps/radhydro that is not part of Simulation/HydroState/PM
struct DriverState {
  int idata1 = 1, idata2 = 1;
  bool data1_out = false, data2_out = false;
  std::int64_t Nhalo = 0;
  std::int32_t movie_frame = 0;
  double movie_next = 0;
};

// Writes the checkpoint into path + ".tmp" (flushed, closed and synced to
// disk; any failure throws) and, with publish, renames it to path. With
// publish = false the caller publishes it with publish_checkpoint once the
// refined levels' directory is complete (below). Collective; only io_rank()
// writes.
void write_checkpoint(const std::string& path, const Simulation& s, const HydroState& hs,
                      const pm::PMState& pm, const DriverState& d, bool publish = true);

// Reads a checkpoint into an initialised Simulation/HydroState/PMState of the
// same sizes (N, Ndm, Nray_max are checked). Returns its version.
// amrex_state = 1: the grid blocks are skipped on every rank (rank 0 holds
// no copy of the grid, docs/rank0_streaming.md); read_checkpoint_grids then
// copies them from the file onto the levels.
int read_checkpoint(const std::string& path, Simulation& s, HydroState& hs, pm::PMState& pm,
                     DriverState& d);
// amrex_state = 1: the checkpoint's grids (the RT grid, u, w, e) from the
// file onto the levels, rank 0 reading slab by slab (collective). Call
// after read_checkpoint.
void read_checkpoint_grids(const std::string& path, Simulation& s);

// ---- Publication of a checkpoint with a levels directory -------------------
// (docs/production_run.md section 3, "Publication")
//
// A run with refined levels keeps them in a directory next to the checkpoint
// file, <path>.amr (the AMReX backends write it, docs/stage_f.md). The file
// and the directory are one checkpoint, and the rename of the file is the
// one point at which a new checkpoint replaces the previous one:
//
//   write_checkpoint(path, ..., false)   <path>.tmp, complete and on disk
//   checkpoint_levels_begin(path)        (io rank) an empty <path>.amr.tmp
//   ... the backends write the levels into checkpoint_levels_tmp(path) ...
//   checkpoint_sync_tree(dir)            (every rank) its writes on disk
//   checkpoint_levels_commit(path)       (io rank) <path>.amr.tmp/Commit:
//                                        the identity of <path>.tmp and the
//                                        size of every file of the directory
//   publish_checkpoint(path, true)       (io rank) rename <path>.tmp -> path,
//                                        then <path>.amr.tmp replaces <path>.amr
//
// Until the rename the previous checkpoint (file and directory) is intact;
// after it the new one is complete, whether its directory is still called
// .amr.tmp or already .amr. checkpoint_levels_dir finds the directory that
// belongs to a checkpoint file by the Commit record and refuses one that
// belongs to another file or lacks files. Any failure throws.

// "<path>.amr.tmp": where the levels of the checkpoint being written go
std::string checkpoint_levels_tmp(const std::string& path);
// io rank, before the levels are written: completes the publication of
// `path`, and of the other checkpoints of its directory, where an earlier
// run was interrupted between the rename and the directory swap, and
// removes any other <path>.amr.tmp
void checkpoint_levels_begin(const std::string& path);
// Every rank, after the levels are written: fsync of the regular files
// under dir (each rank's own writes; a write error that the file system
// reports late surfaces here)
void checkpoint_sync_tree(const std::string& dir);
// io rank, after every rank's checkpoint_sync_tree: the Commit record
void checkpoint_levels_commit(const std::string& path);
// io rank: publishes <path>.tmp. levels = false: a checkpoint without a
// levels directory (stale <path>.amr and <path>.amr.tmp of an earlier
// checkpoint of the same name are removed).
void publish_checkpoint(const std::string& path, bool levels);

// The levels directory of the checkpoint file `path`: <path>.amr or (a
// publication interrupted after the rename) <path>.amr.tmp, whichever has
// the Commit record of this file; every file the record lists must be there
// with its size. Returns "" when the checkpoint has none. A directory
// <path>.amr without a Commit record was written before 2026-12-27 and is
// returned as it is (its pairing cannot be verified; *note says so).
// Throws when <path>.amr belongs to another checkpoint file and no
// directory of this one exists, or when the directory of this one is
// incomplete. note (optional): a line for the log, empty if there is none.
std::string checkpoint_levels_dir(const std::string& path, std::string* note = nullptr);

// The step of a numbered checkpoint's file name, "checkpoint_NNNN.bin" as
// apps/radhydro writes it (%04d: four digits, more from step 10000 on);
// -1 for any other name.
long long checkpoint_name_step(const std::string& filename);
// Keeps the `keep` newest numbered checkpoints of `dir` (by step number)
// and removes the older ones, each with its levels directory and the
// leftovers of an interrupted write (<name>.amr, .amr.tmp, .tmp). Nothing
// else in dir is touched. Returns the checkpoint files removed.
std::vector<std::string> prune_checkpoints(const std::string& dir, int keep);

}  // namespace radray
