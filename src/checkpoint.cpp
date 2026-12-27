// Complete binary checkpoint (see checkpoint.hpp).
#include "radray/checkpoint.hpp"

#include "radray/amrex_state.hpp"
#include "radray/recomb_rad.hpp"
#include "radray/rt.hpp"
#include "radray/rt_backend.hpp"
#include "radray/rt_moments.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <type_traits>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace radray {

namespace {

constexpr char kMagic[8] = {'R', 'A', 'D', 'R', 'A', 'Y', 'C', 'K'};
// Version 2 (hydro_scheme = unsplit, docs/hydro_unsplit.md): the internal
// energy density gas.e (empty with the legacy scheme) and the unsplit
// counters after the hydro scalars. Version 1 files are still read (e empty).
// Version 3 (rt_method = m1 | otvet, docs/rt_moments.md): the moment RT
// state before the trailer (empty with the rays). Versions 1-2 are read as
// ray runs.
// Version 4 (recomb_rad = 1, docs/recomb_radiation.md): the recombination
// photon buffers, on-the-spot counts, cell modes and budget before the
// trailer (empty when off).
// Version 5 (Stage D, docs/stage_d.md): the ray storage layout is
// rrk::RayP + links (the links moved from between ipix and r to the end;
// versions <= 4 are converted on reading), and the AMReX backend's section
// (rt_backend, then its rays gathered on rank 0) before the trailer.
// Version 6 (docs/rt_multicell.md): rt_cells_per_substep before the
// trailer (versions <= 5: 1). Version 8 adds the star particles of the
// star-formation sink (docs/stage_f.md section 2) after the FoF cache. The substep carry rt_carry of the clock is in
// substeps of that many cells; a restart with another value converts it.
// Version 7 (fof_dt_myr, docs/pm_refine.md): the on-the-fly FoF cache
// before the trailer (empty when off). Versions <= 6 are read as "no cache".
// Version 9 (docs/stage_g.md section 3): the same layout; the rays of the
// AMReX backend's refined levels (amrex_max_level > 0) keep the dr they had
// on their level (in base units otherwise), so a restart puts them back
// as they were (amrex_rt_restore_levels; with the levels' fgam of the last
// substep in the level directory, amrex_rt_write_levels); earlier
// checkpoints restore them with dr recomputed from r, as before.
// Version 10 (otvet_background = ga01, docs/otvet_background.md): the
// background field of the moment RT (n, fx, fy, fz, e) and its cumulative
// transfer after the star particles (empty when off).
// Version 11 (zoom_levels = 1, docs/zoom_turbulence.md section 4.2): the mass
// classes of the dark matter (ParticleClasses: first, weight) before the
// particles, whose count is then the classes' total instead of Ndm^3. Only
// a run with mass classes writes it; every other run still writes version
// 10, byte for byte as before.
// Version 12 (ray_lside_max > 13, docs/zoom_turbulence.md section 4.4):
// ray_lside_max before the trailer; the rays (host and backend) may hold
// nside > 8192 with the 64-bit pixel index packed into the two int32 words
// of the same layout (rrk::RayP). The mass classes' block is always there
// (two empty vectors in a run without classes). Written only by a run with
// ray_lside_max > 13: a run with the original cap writes version 10 or 11
// as before. A version-12 checkpoint needs ray_lside_max >= the stored value.
// Version 13 (several zoom regions, docs/zoom_turbulence.md section 4.2,
// "Several disjoint regions per level"): version 12's layout with the patch
// table of the mass classes (ParticleClasses: pfirst, plevel, pparent) right
// after the classes. Written only by a run whose initial conditions have
// several patches on some level; every other run writes 10, 11 or 12 as
// before.
// Version 14 (RADRAY_RAY_LINK64, rays.hpp): version 13's layout (the mass
// classes' block, the patch table and ray_lside_max always there, empty or
// 13 in a run without them) with the bytes of a ray link (8, an int32)
// before the rays; the rays' links, ray_index, the ifree lists and the free
// pool have that width. Written only by a build with int64 links: a build
// with int32 links writes versions 10 to 13 as before, byte for byte. A
// build with int64 links reads the files with int32 links (versions <= 13),
// which it widens; a build with int32 links refuses a file with int64
// links.
constexpr std::int32_t kVersion = 14;
constexpr std::int32_t kVersionLink = 14;       // the link width before the rays (int64 links)
constexpr std::int32_t kVersionRegions = 13;    // several zoom regions (the patch table)
constexpr std::int32_t kVersionLside = 12;      // the raised HEALPix cap
constexpr std::int32_t kVersionClasses = 11;    // mass classes, the original cap
constexpr std::int32_t kVersionNoClasses = 10;  // neither
inline std::int32_t version_to_write(const Config& c, bool classes, bool regions) {
  if (sizeof(RayLink) == 8) return kVersionLink;
  if (regions) return kVersionRegions;
  if (c.ray_lside_max > rayp::lside_max) return kVersionLside;
  return classes ? kVersionClasses : kVersionNoClasses;
}

// The ray layout of versions <= 4
struct RayV4 {
  std::int32_t nside, ipix;
  std::int32_t next, prev;
  float r, dr;
  float x[3], dx[3];
  float nu[kNfreq], ngam[kNfreq];
};
static_assert(sizeof(RayV4) == 88, "RayV4 layout");

// A ray with int32 links (versions 5-13)
struct RayL32 : rrk::RayP {
  std::int32_t next, prev;
};
static_assert(sizeof(RayL32) == 88, "RayL32 layout");

struct Out {
  std::ofstream f;
  template <class T>
  void pod(const T& x) {
    static_assert(std::is_trivially_copyable<T>::value, "POD only");
    f.write(reinterpret_cast<const char*>(&x), sizeof x);
  }
  template <class T>
  void vec(const std::vector<T>& v) {
    const std::int64_t n = static_cast<std::int64_t>(v.size());
    pod(n);
    if (n) f.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(n * sizeof(T)));
  }
};

struct In {
  std::ifstream f;
  std::string path;
  template <class T>
  void pod(T& x) {
    static_assert(std::is_trivially_copyable<T>::value, "POD only");
    f.read(reinterpret_cast<char*>(&x), sizeof x);
    if (!f) throw std::runtime_error("checkpoint truncated: " + path);
  }
  // skips a vector written by Out::vec
  template <class T>
  void skip_vec() {
    std::int64_t n = 0;
    pod(n);
    f.seekg(static_cast<std::streamoff>(n * static_cast<std::int64_t>(sizeof(T))), std::ios::cur);
    if (!f) throw std::runtime_error("checkpoint truncated: " + path);
  }
  template <class T>
  void vec(std::vector<T>& v, std::int64_t expect = -1) {
    std::int64_t n = 0;
    pod(n);
    if (expect >= 0 && n != expect)
      throw std::runtime_error("checkpoint does not match this run (array size " +
                               std::to_string(n) + " != " + std::to_string(expect) + "): " + path);
    v.resize(static_cast<std::size_t>(n));
    if (n) f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(n * sizeof(T)));
    if (!f) throw std::runtime_error("checkpoint truncated: " + path);
  }
};

// amrex_state = 1 (docs/rank0_streaming.md): the grid blocks of the
// checkpoint streamed from the levels slab by slab in Out::vec's layout
// (the count, then the data), so rank 0 holds no copy of the grid. o is
// null on the other ranks, which take part in the streams. The blocks
// that are zero under amrex_state = 1 (htoc: no host rays; hs.v: the
// unsplit hydro has no grid velocity) are written as zeros.
template <class T>
void zero_vec(Out* o, std::int64_t n) {
  if (!o) return;
  o->pod(n);
  const std::vector<T> z(static_cast<std::size_t>(std::min<std::int64_t>(n, std::int64_t(1) << 22)), T(0));
  for (std::int64_t done = 0; done < n;) {
    const std::int64_t m = std::min(static_cast<std::int64_t>(z.size()), n - done);
    o->f.write(reinterpret_cast<const char*>(z.data()), static_cast<std::streamsize>(m * sizeof(T)));
    done += m;
  }
}
void stream_vec_rt(Simulation& s, Out* o, int c0, int nc) {
  if (o) o->pod(static_cast<std::int64_t>(s.cfg.Nrtc) * nc);
  amrex_state_stream_rt(s, c0, nc, [&](const StreamSlab& sl) {
    if (o) o->f.write(reinterpret_cast<const char*>(sl.data), static_cast<std::streamsize>(sl.ncell() * nc * 4));
  });
}
void stream_vec_gas(Simulation& s, Out* o, int c0, int nc) {
  if (o) o->pod(static_cast<std::int64_t>(s.cfg.Ncell) * nc);
  amrex_state_stream_gas(s, c0, nc, [&](const StreamSlab& sl) {
    if (o) o->f.write(reinterpret_cast<const char*>(sl.data), static_cast<std::streamsize>(sl.ncell() * nc * 4));
  });
}
// The RT grid, htoc, u, w and the grid velocity (the blocks before the
// hydro scalars)
void stream_grids_a(Simulation& s, Out* o) {
  // rhog fHI fHeI fHeII temp Luv sfr dx(3) gamma(3) lambda(3) nu ngam fgam tau(5 each): the
  // first 36 floats of rrk::CellData, one block per field as in the host layout
  static const int nc[14] = {1, 1, 1, 1, 1, 1, 1, 3, 3, 3, kNfreq, kNfreq, kNfreq, kNfreq};
  int c0 = 0;
  for (int q = 0; q < 14; ++q) {
    stream_vec_rt(s, o, c0, nc[q]);
    c0 += nc[q];
  }
  zero_vec<std::int64_t>(o, 4 * static_cast<std::int64_t>(s.cfg.Nrtc));  // htoc
  stream_vec_gas(s, o, kStreamGasU, 5);
  stream_vec_gas(s, o, kStreamGasW, 4);
  zero_vec<float>(o, 3 * static_cast<std::int64_t>(s.cfg.Ncell));  // hs.v
}
// gas.e (after the hydro scalars)
void stream_grids_b(Simulation& s, Out* o) { stream_vec_gas(s, o, kStreamGasE, 1); }

// A vector of ray slots whose elements have `link` bytes in the file
void links_in(In& in, std::vector<RayLink>& v, int link) {
  if (link == static_cast<int>(sizeof(RayLink))) {
    in.vec(v);
    return;
  }
  std::vector<std::int32_t> t;  // an int32 file in an int64 build
  in.vec(t);
  v.assign(t.begin(), t.end());
}

template <class IO, class RS>
void ray_stat_pods(IO& io, RS& r) {
  io.pod(r.ncst1);
  io.pod(r.ncst2);
  io.pod(r.nmrg1);
  io.pod(r.nmrg2);
  io.pod(r.nspl1);
  io.pod(r.nspl2);
  io.pod(r.ndel1);
  io.pod(r.nfree);
}
void ray_stat_io(Out& o, const RayStat& r) {
  ray_stat_pods(o, r);
  o.vec(r.ifree);
}
void ray_stat_io(In& in, RayStat& r, int link) {
  ray_stat_pods(in, r);
  links_in(in, r.ifree, link);
}

// ---- Publication helpers (checkpoint.hpp, "Publication") -------------------

namespace fs = std::filesystem;

constexpr char kCommitName[] = "Commit";
constexpr char kCommitTag[] = "radray checkpoint levels 1";

std::string parent_of(const std::string& path) {
  const std::string d = fs::path(path).parent_path().string();
  return d.empty() ? "." : d;
}

// fsync of a regular file; returns its size. A file system that reports a
// failed write late (delayed allocation, quotas, network file systems)
// reports it here.
std::uintmax_t sync_file(const std::string& fn) {
  const int fd = ::open(fn.c_str(), O_RDONLY);
  if (fd < 0) throw std::runtime_error("cannot open " + fn + " to sync it: " + std::strerror(errno));
  struct stat st {};
  const bool ok = ::fsync(fd) == 0 && ::fstat(fd, &st) == 0;
  const int err = errno;
  ::close(fd);
  if (!ok) throw std::runtime_error("error syncing " + fn + " to disk: " + std::strerror(err));
  return static_cast<std::uintmax_t>(st.st_size);
}
// fsync of a directory, so that a rename in it survives a crash of the
// node. Best effort: some file systems do not sync directories.
void sync_dir(const std::string& dir) {
  const int fd = ::open(dir.c_str(), O_RDONLY | O_DIRECTORY);
  if (fd < 0) return;
  (void)::fsync(fd);
  ::close(fd);
}

// The identity of a checkpoint file in the Commit record of its levels
// directory: its size and a hash (FNV-1a, 64 bit) of its first and last
// 64 KiB. The head holds the header and the clock (step, time, redshift),
// the tail the run's counters and statistics, so the files of two steps or
// of two runs differ in it; reading 128 KiB costs nothing next to a
// checkpoint of many GB.
struct MainId {
  std::uintmax_t bytes = 0;
  std::uint64_t hash = 0;
  bool operator==(const MainId& o) const { return bytes == o.bytes && hash == o.hash; }
};
MainId main_id(const std::string& fn) {
  std::ifstream f(fn, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open checkpoint " + fn);
  MainId id;
  f.seekg(0, std::ios::end);
  id.bytes = static_cast<std::uintmax_t>(f.tellg());
  constexpr std::uintmax_t kPart = 65536;
  std::uint64_t h = 14695981039346656037ull;
  std::vector<char> buf(static_cast<std::size_t>(kPart));
  auto part = [&](std::uintmax_t at, std::uintmax_t n) {
    f.seekg(static_cast<std::streamoff>(at));
    f.read(buf.data(), static_cast<std::streamsize>(n));
    if (!f) throw std::runtime_error("cannot read checkpoint " + fn);
    for (std::uintmax_t i = 0; i < n; ++i) h = (h ^ static_cast<unsigned char>(buf[i])) * 1099511628211ull;
  };
  part(0, std::min(id.bytes, kPart));
  if (id.bytes > kPart) part(std::max(kPart, id.bytes - kPart), id.bytes - std::max(kPart, id.bytes - kPart));
  id.hash = h;
  return id;
}
std::string hex16(std::uint64_t x) {
  char b[17];
  std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(x));
  return b;
}

// <dir>/Commit: the checkpoint file the directory belongs to and its files
struct Commit {
  MainId main;
  std::vector<std::pair<std::string, std::uintmax_t>> files;  // relative name, bytes
};
// false: no record. A record that does not parse (another format, cut
// short) is returned with an identity that matches no file.
bool read_commit(const std::string& dir, Commit& c) {
  std::ifstream f(dir + "/" + kCommitName);
  if (!f) return false;
  c = Commit{};
  c.main = MainId{static_cast<std::uintmax_t>(-1), 0};
  MainId id;
  std::string line, key, hash;
  std::size_t n = 0;
  if (!std::getline(f, line) || line != kCommitTag) return true;
  if (!(f >> key >> id.bytes >> hash) || key != "main" || hash.size() != 16) return true;
  id.hash = std::strtoull(hash.c_str(), nullptr, 16);
  if (!(f >> key >> n) || key != "files") return true;
  for (std::size_t i = 0; i < n; ++i) {
    std::uintmax_t bytes = 0;
    std::string name;
    if (!(f >> bytes) || !std::getline(f >> std::ws, name)) return true;
    c.files.emplace_back(name, bytes);
  }
  if (!(f >> key) || key != "end") return true;
  c.main = id;
  return true;
}

// Fault injection for the tests of the publication (tests/checkpoint_crash_check.py):
// RADRAY_CKPT_CRASH = "<point>[@k]" ends the process (exit code 77, no
// cleanup, as a kill would) at the named point of the k-th checkpoint this
// process writes (default: the first). Points, in order: main_tmp,
// levels_tmp, committed, main_renamed, old_removed. Unset: no effect.
int g_ckpt_count = 0;
void crash_point(const char* point) {
  static const char* env = std::getenv("RADRAY_CKPT_CRASH");
  if (!env || !*env) return;
  const std::string e(env);
  const std::size_t at = e.find('@');
  const int k = at == std::string::npos ? 1 : std::atoi(e.c_str() + at + 1);
  if (e.substr(0, at) == point && k == g_ckpt_count) {
    std::fprintf(stderr, " checkpoint: RADRAY_CKPT_CRASH: stopping at %s of checkpoint %d\n", point, g_ckpt_count);
    std::fflush(nullptr);
    ::_exit(77);
  }
}

}  // namespace

void write_checkpoint(const std::string& path, const Simulation& s, const HydroState& hs,
                      const pm::PMState& pm, const DriverState& d, bool publish) {
  // rt_backend = amrex: the rays live on the level; rank 0 receives them in
  // chunks while it writes (collective: every rank takes part in the count
  // and the gather, only io_rank() writes; rank 0's transient is one chunk).
  // With the moment RT the level's moment and recombination blocks come the
  // same way (amrex_moment_ckpt_write).
  const bool level_moments = use_amrex(s.cfg) && use_moments(s.cfg);
  const std::int64_t nbrays = use_amrex(s.cfg) ? amrex_rt_nrays(s) : 0;
  // amrex_state = 1: the grids streamed from the levels (collective; the
  // streams make the RT level if it does not exist yet, as the gathers did)
  const bool streamed = use_amrex_state(s.cfg);
  Simulation& sm = const_cast<Simulation&>(s);
  if (!io_rank()) {
    if (streamed) {
      stream_grids_a(sm, nullptr);
      stream_grids_b(sm, nullptr);
    }
    if (level_moments) amrex_moment_ckpt_write(s, [](const void*, std::size_t) {});
    if (use_amrex(s.cfg)) amrex_rt_gather_rays_chunks(s, [](const std::vector<rrk::RayP>&) {});
    return;
  }
  const std::string tmp = path + ".tmp";
  ++g_ckpt_count;
  {
    Out o;
    o.f.open(tmp, std::ios::binary);
    if (!o.f) throw std::runtime_error("cannot write " + tmp);
    o.f.write(kMagic, 8);
    const std::int32_t wver = version_to_write(s.cfg, !pm.classes.weight.empty(), pm.classes.regions());
    o.pod(wver);
    o.pod(s.cfg.Ngas);
    o.pod(s.cfg.Ndm);
    o.pod(s.cfg.Nray_max);
    o.pod(s.clk);
    if (streamed) {
      stream_grids_a(sm, &o);
    } else {
      // RT grid
      const RTGrid& G = s.rt;
      for (const auto* v : {&G.rhog, &G.fHI, &G.fHeI, &G.fHeII, &G.temp, &G.Luv, &G.sfr, &G.dx,
                            &G.gamma, &G.lambda, &G.nu, &G.ngam, &G.fgam, &G.tau})
        o.vec(*v);
      o.vec(G.htoc);
      // gas, grid velocity
      o.vec(s.gas.u);
      o.vec(s.gas.w);
      o.vec(hs.v);
    }
    // hydro scalars
    o.pod(hs.c_limit);
    o.pod(hs.dt_hy);
    o.pod(hs.vmax_last);
    o.pod(hs.counters);
    if (streamed)
      stream_grids_b(sm, &o);
    else
      o.vec(s.gas.e);
    o.pod(hs.ucounters);
    // rays: storage up to the high-water mark, pool and thresholds
    const RayState& R = s.rays;
    if (wver >= kVersionLink) o.pod(static_cast<std::int32_t>(sizeof(RayLink)));
    o.pod(R.Nray);
    o.pod(R.Nrbuf);
    const std::int64_t hwm = R.hwm();
    o.pod(hwm);
    if (hwm > 0)
      o.f.write(reinterpret_cast<const char*>(&R.ray[1]),
                static_cast<std::streamsize>(hwm * sizeof(Ray)));
    o.vec(R.ray_index_);
    ray_stat_io(o, R.stat);
    ray_stat_io(o, R.save);
    o.pod(R.ngam_ray);
    o.pod(R.npool_limited);
    o.pod(R.npool_forced);
    // deterministic_parallel pool: all free slots in one list
    std::vector<RayLink> freel = R.pool_free;
    for (const ThreadRays& t : R.tl) freel.insert(freel.end(), t.free.begin(), t.free.end());
    o.vec(freel);
    o.pod(R.next_fresh);
    // RT statistics, sources
    o.pod(s.rt_stat);
    o.pod(s.rt_save);
    o.pod(s.Nsource);
    // particles (version 11: their mass classes first)
    if (wver >= 11) {
      o.vec(pm.classes.first);
      o.vec(pm.classes.weight);
    }
    if (wver >= 13) {  // the patch table (several zoom regions)
      o.vec(pm.classes.pfirst);
      o.vec(pm.classes.plevel);
      o.vec(pm.classes.pparent);
    }
    o.vec(pm.xv);
    o.pod(pm.dm_cpu);
    // driver
    // Copy d into a zeroed struct first: DriverState has padding bytes, and a
    // raw write of d would copy whatever the stack held there, so identical
    // runs would give checkpoints that differ in those bytes.
    DriverState dz;
    std::memset(static_cast<void*>(&dz), 0, sizeof dz);  // padding too (not a value-init)
    dz.idata1 = d.idata1;
    dz.idata2 = d.idata2;
    dz.data1_out = d.data1_out;
    dz.data2_out = d.data2_out;
    dz.Nhalo = d.Nhalo;
    dz.movie_frame = d.movie_frame;
    dz.movie_next = d.movie_next;
    o.pod(dz);
    // moment RT (version 3)
    const std::int32_t method = static_cast<std::int32_t>(s.cfg.rt_method);
    o.pod(method);
    const std::vector<float> none;
    if (level_moments) {
      // the moment and recombination blocks from the level (the same format)
      amrex_moment_ckpt_write(s, [&](const void* p, std::size_t n) {
        o.f.write(static_cast<const char*>(p), static_cast<std::streamsize>(n));
      });
    } else {
    const MomentState* M = s.moments.get();
    for (int q = 0; q < 5; ++q) {
      const std::vector<float>* v[5] = {&none, &none, &none, &none, &none};
      if (M) {
        v[0] = &M->n;
        v[1] = &M->fx;
        v[2] = &M->fy;
        v[3] = &M->fz;
        v[4] = &M->e;
      }
      o.vec(*v[q]);
    }
    const double budget[3] = {M ? M->injected : 0, M ? M->absorbed : 0, M ? M->lost : 0};
    o.pod(budget);
    // recombination radiation (version 4)
    const RecombState* Rc = s.recomb.get();
    const std::vector<std::uint8_t> none8;
    o.vec(Rc ? Rc->ngam : none);
    o.vec(Rc ? Rc->egam : none);
    o.vec(Rc ? Rc->ots : none);
    o.vec(Rc ? Rc->mode : none8);
    const double rbud[3] = {Rc ? Rc->launched : 0, Rc ? Rc->dropped : 0, Rc ? Rc->onspot : 0};
    o.pod(rbud);
    }
    // AMReX backend (version 5): its rays in the float layout
    const std::int32_t backend = static_cast<std::int32_t>(s.cfg.rt_backend);
    o.pod(backend);
    o.pod(nbrays);  // the vec layout: the count, then the rays, streamed
    if (use_amrex(s.cfg))
      amrex_rt_gather_rays_chunks(s, [&](const std::vector<rrk::RayP>& chunk) {
        o.f.write(reinterpret_cast<const char*>(chunk.data()),
                  static_cast<std::streamsize>(chunk.size() * sizeof(rrk::RayP)));
      });
    o.pod(s.ngam_total_backend);
    // rt_cells_per_substep (version 6)
    const std::int32_t cells = s.cfg.rt_cells_per_substep;
    o.pod(cells);
    // FoF cache (version 7)
    const FofCache& fc = s.fof;
    const std::int32_t fvalid = fc.valid ? 1 : 0;
    o.pod(fvalid);
    const double fd[3] = {fc.year, fc.vel_unit, fc.dtau};
    o.pod(fd);
    const std::int64_t fn[2] = {fc.nfof, fc.nreuse};
    o.pod(fn);
    o.vec(fc.halos);
    // the star-formation sink's particles (version 8): rank 0's mirror
    // (amrex_pm_gather_stars before the call) and the running count
    o.pod(pm.nstar);
    o.vec(pm.stars);
    // the ga01 background (version 10): the serial moment solver only
    {
      const MomentState* M = level_moments ? nullptr : s.moments.get();
      const std::vector<float> nobg;
      const std::vector<float>* b[5] = {&nobg, &nobg, &nobg, &nobg, &nobg};
      if (M && !M->bn.empty()) {
        b[0] = &M->bn;
        b[1] = &M->bfx;
        b[2] = &M->bfy;
        b[3] = &M->bfz;
        b[4] = &M->be;
      }
      for (int q = 0; q < 5; ++q) o.vec(*b[q]);
      const double moved = M ? M->bg_moved : 0;
      o.pod(moved);
    }
    // ray_lside_max (version 12)
    if (wver >= 12) {
      const std::int32_t lmax = s.cfg.ray_lside_max;
      o.pod(lmax);
    }
    o.f.write(kMagic, 8);
    // the last buffer goes out at the flush, and a full disk or a quota can
    // show only there or at the close: check both before the file is used
    o.f.flush();
    if (!o.f) throw std::runtime_error("error writing " + tmp);
    o.f.close();
    if (o.f.fail()) throw std::runtime_error("error closing " + tmp);
  }
  sync_file(tmp);  // on disk before it replaces the previous checkpoint
  crash_point("main_tmp");
  if (publish) publish_checkpoint(path, false);
}

// ---- Publication (checkpoint.hpp) -------------------------------------------

std::string checkpoint_levels_tmp(const std::string& path) { return path + ".amr.tmp"; }

void checkpoint_sync_tree(const std::string& dir) {
  std::error_code ec;
  if (!fs::is_directory(dir, ec)) return;
  for (const auto& e : fs::recursive_directory_iterator(dir))
    if (e.is_regular_file()) sync_file(e.path().string());
}

void checkpoint_levels_begin(const std::string& path) {
  const std::string tmp = checkpoint_levels_tmp(path);
  const std::string ext = ".amr.tmp";
  std::error_code ec;
  // A publication interrupted after the rename of its file left the levels
  // in <file>.amr.tmp. Finish it: for `path`, or this write would destroy
  // them while `path` is still the newest complete checkpoint; for the
  // other checkpoints of the directory (numbered ones are not rewritten),
  // so that they do not keep the temporary name.
  bool mine = false;
  std::vector<std::string> staged;
  for (const auto& e : fs::directory_iterator(parent_of(path), ec)) {
    const std::string d = e.path().string();
    if (d.size() > ext.size() && d.compare(d.size() - ext.size(), ext.size(), ext) == 0 && e.is_directory())
      staged.push_back(d);
  }
  for (const std::string& d : staged) {
    const std::string file = d.substr(0, d.size() - ext.size());
    Commit c;
    if (fs::is_regular_file(file, ec) && read_commit(d, c) && c.main == main_id(file)) {
      fs::remove_all(file + ".amr");
      fs::rename(d, file + ".amr");
      mine = mine || d == tmp;
    }
  }
  if (!staged.empty()) sync_dir(parent_of(path));
  // anything else under this checkpoint's temporary name is a write that
  // did not reach its rename
  if (!mine && fs::exists(tmp, ec)) fs::remove_all(tmp);
}

void checkpoint_levels_commit(const std::string& path) {
  const std::string dir = checkpoint_levels_tmp(path);
  if (!fs::is_directory(dir)) throw std::runtime_error("checkpoint: no levels directory " + dir);
  crash_point("levels_tmp");
  Commit c;
  c.main = main_id(path + ".tmp");
  for (const auto& e : fs::recursive_directory_iterator(dir)) {
    if (!e.is_regular_file()) continue;
    const std::string rel = fs::relative(e.path(), dir).generic_string();
    if (rel == kCommitName) continue;
    // synced and measured through one open file (a file other ranks
    // appended to: the open revalidates the size on a network file system)
    c.files.emplace_back(rel, sync_file(e.path().string()));
  }
  std::sort(c.files.begin(), c.files.end());
  const std::string fn = dir + "/" + kCommitName;
  {
    std::ofstream f(fn);
    f << kCommitTag << "\n"
      << "main " << c.main.bytes << " " << hex16(c.main.hash) << "\n"
      << "files " << c.files.size() << "\n";
    for (const auto& x : c.files) f << x.second << " " << x.first << "\n";
    f << "end\n";
    f.flush();
    if (!f) throw std::runtime_error("error writing " + fn);
    f.close();
    if (f.fail()) throw std::runtime_error("error closing " + fn);
  }
  sync_file(fn);
  sync_dir(dir);
  crash_point("committed");
}

void publish_checkpoint(const std::string& path, bool levels) {
  const std::string tmp = path + ".tmp", ltmp = checkpoint_levels_tmp(path), cur = path + ".amr";
  if (levels) {
    Commit c;
    if (!read_commit(ltmp, c) || !(c.main == main_id(tmp)))
      throw std::runtime_error("checkpoint: " + ltmp + " has no Commit record of " + tmp);
  }
  // the commit point: from here on `path` is the new checkpoint
  if (std::rename(tmp.c_str(), path.c_str()) != 0)
    throw std::runtime_error("cannot rename " + tmp + " to " + path + ": " + std::strerror(errno));
  sync_dir(parent_of(path));
  crash_point("main_renamed");
  // the directory of the checkpoint this one replaced
  std::error_code ec;
  if (fs::exists(cur, ec)) fs::remove_all(cur);
  if (levels) {
    crash_point("old_removed");
    fs::rename(ltmp, cur);
  } else if (fs::exists(ltmp, ec)) {
    fs::remove_all(ltmp);
  }
  sync_dir(parent_of(path));
}

std::string checkpoint_levels_dir(const std::string& path, std::string* note) {
  if (note) note->clear();
  const std::string cur = path + ".amr", tmp = checkpoint_levels_tmp(path);
  std::error_code ec;
  const MainId id = main_id(path);
  bool cur_other = false;
  for (const std::string& dir : {cur, tmp}) {
    Commit c;
    if (!fs::is_directory(dir, ec) || !read_commit(dir, c)) continue;
    if (!(c.main == id)) {
      cur_other = cur_other || dir == cur;
      continue;
    }
    for (const auto& x : c.files) {
      const std::string f = dir + "/" + x.first;
      const std::uintmax_t n = fs::is_regular_file(f, ec) ? fs::file_size(f, ec) : static_cast<std::uintmax_t>(-1);
      if (ec || n != x.second)
        throw std::runtime_error("checkpoint: the levels directory " + dir + " of " + path +
                                 " is incomplete: " + x.first +
                                 (n == static_cast<std::uintmax_t>(-1) ? " is missing"
                                                                       : " has " + std::to_string(n) + " bytes, not " +
                                                                             std::to_string(x.second)) +
                                 ". Restart from an earlier checkpoint.");
    }
    if (note && dir == tmp)
      *note = "the levels directory " + dir + " (a publication interrupted after the checkpoint file was renamed)";
    return dir;
  }
  if (cur_other)
    throw std::runtime_error(
        "checkpoint: the levels directory " + cur + " belongs to another checkpoint file than " + path +
        " (its Commit record names a file of another size or content), and no directory of this file exists. "
        "Restart from an earlier checkpoint; removing the directory restarts with level 0 only, which is not "
        "the run that wrote the checkpoint.");
  if (fs::is_directory(cur, ec)) {
    // written before 2026-12-27: no Commit record
    if (note)
      *note = "the levels directory " + cur + " has no Commit record (written before 2026-12-27): "
              "its pairing with the checkpoint file is not verified";
    return cur;
  }
  if (note && fs::exists(tmp, ec)) *note = "ignoring " + tmp + ", the levels of an interrupted write of another checkpoint";
  return "";
}

long long checkpoint_name_step(const std::string& filename) {
  static const std::string pre = "checkpoint_", suf = ".bin";
  if (filename.size() < pre.size() + 4 + suf.size() || filename.size() > pre.size() + 18 + suf.size() ||
      filename.compare(0, pre.size(), pre) != 0 ||
      filename.compare(filename.size() - suf.size(), suf.size(), suf) != 0)
    return -1;
  long long n = 0;
  for (std::size_t i = pre.size(); i < filename.size() - suf.size(); ++i) {
    if (filename[i] < '0' || filename[i] > '9') return -1;
    n = 10 * n + (filename[i] - '0');
  }
  // exactly the name %04d gives: no extra leading zeros
  char name[64];
  std::snprintf(name, sizeof name, "checkpoint_%04lld.bin", n);
  return filename == name ? n : -1;
}

std::vector<std::string> prune_checkpoints(const std::string& dir, int keep) {
  std::vector<std::pair<long long, std::string>> ck;
  for (const auto& e : fs::directory_iterator(dir)) {
    const long long n = checkpoint_name_step(e.path().filename().string());
    if (n >= 0 && e.is_regular_file()) ck.emplace_back(n, e.path().string());
  }
  std::sort(ck.begin(), ck.end());  // by step number (the names do not sort past step 9999)
  std::vector<std::string> removed;
  for (std::size_t i = 0; i + static_cast<std::size_t>(std::max(keep, 0)) < ck.size(); ++i) {
    const std::string& f = ck[i].second;
    fs::remove(f);
    fs::remove_all(f + ".amr");      // its refined levels, if any
    fs::remove_all(f + ".amr.tmp");  // and what an interrupted write left
    fs::remove(f + ".tmp");
    removed.push_back(f);
  }
  return removed;
}

int read_checkpoint(const std::string& path, Simulation& s, HydroState& hs, pm::PMState& pm,
                     DriverState& d) {
  In in;
  in.path = path;
  in.f.open(path, std::ios::binary);
  if (!in.f) throw std::runtime_error("cannot open checkpoint " + path);
  char m[8];
  in.f.read(m, 8);
  if (!in.f || std::memcmp(m, kMagic, 8) != 0) throw std::runtime_error("not a checkpoint: " + path);
  std::int32_t ver = 0, Ngas = 0, Ndm = 0;
  std::int64_t nrmax = 0;
  in.pod(ver);
  in.pod(Ngas);
  in.pod(Ndm);
  in.pod(nrmax);
  if (ver < 1 || ver > kVersion)
    throw std::runtime_error("checkpoint version mismatch: " + path);
  if (Ngas != s.cfg.Ngas || Ndm != s.cfg.Ndm || nrmax != s.cfg.Nray_max)
    throw std::runtime_error("checkpoint is for N = " + std::to_string(Ngas) + ", Ndm = " +
                             std::to_string(Ndm) + ", Nray_max = " + std::to_string(nrmax) +
                             "; this run has different sizes");
  in.pod(s.clk);
  // amrex_state = 1: every rank skips the grid blocks; read_checkpoint_grids
  // copies them onto the levels afterwards (docs/rank0_streaming.md). Luv
  // and sfr are only stored (the sources come from the next calc_halo).
  const bool skip_grids = use_amrex_state(s.cfg);
  // the particles stay rank 0's (the halo finder's copy); the other ranks skip them
  const bool skip_parts = use_amrex_state(s.cfg) && !io_rank();
  RTGrid& G = s.rt;
  for (auto* v : {&G.rhog, &G.fHI, &G.fHeI, &G.fHeII, &G.temp, &G.Luv, &G.sfr, &G.dx, &G.gamma,
                  &G.lambda, &G.nu, &G.ngam, &G.fgam, &G.tau}) {
    if (skip_grids)
      in.skip_vec<float>();
    else
      in.vec(*v, static_cast<std::int64_t>(v->size()));
  }
  if (skip_grids) {
    in.skip_vec<std::int64_t>();
    in.skip_vec<float>();
    in.skip_vec<float>();
    in.skip_vec<float>();
  } else {
    in.vec(G.htoc, static_cast<std::int64_t>(G.htoc.size()));
    in.vec(s.gas.u, static_cast<std::int64_t>(s.gas.u.size()));
    in.vec(s.gas.w, static_cast<std::int64_t>(s.gas.w.size()));
    in.vec(hs.v, static_cast<std::int64_t>(hs.v.size()));
  }
  in.pod(hs.c_limit);
  in.pod(hs.dt_hy);
  in.pod(hs.vmax_last);
  in.pod(hs.counters);
  if (ver >= 2) {
    if (skip_grids) {
      in.skip_vec<float>();
      s.gas.e_on = true;
    } else {
      in.vec(s.gas.e);
      if (!s.gas.e.empty() && static_cast<std::int64_t>(s.gas.e.size()) != s.gas.ncell)
        throw std::runtime_error("checkpoint: internal-energy field of the wrong size: " + path);
    }
    in.pod(hs.ucounters);
  } else {
    s.gas.e.clear();
    hs.ucounters = UnsplitCounters{};
  }
  RayState& R = s.rays;
  // the bytes of a ray link in the file (version 14; int32 before)
  std::int32_t link = 4;
  if (ver >= kVersionLink) in.pod(link);
  if (link != 4 && link != 8) throw std::runtime_error("checkpoint: bad ray link width: " + path);
  if (link > static_cast<std::int32_t>(sizeof(RayLink)))
    throw std::runtime_error("checkpoint has int64 ray links (a RADRAY_RAY_LINK64 build wrote it); "
                             "this build has int32 links: " + path);
  const bool widen = link < static_cast<std::int32_t>(sizeof(RayLink));
  const std::int64_t ray_bytes = 80 + 2 * static_cast<std::int64_t>(link);
  in.pod(R.Nray);
  in.pod(R.Nrbuf);
  std::int64_t hwm = 0;
  in.pod(hwm);
  if (hwm > R.Nray_max) throw std::runtime_error("checkpoint: ray high-water mark > Nray_max");
  // rt_backend = amrex: only rank 0 needs the serial rays (they go to the
  // level through rank 0); the other ranks skip them
  const bool skip_rays = use_amrex(s.cfg) && !io_rank();
  if (hwm > 0 && skip_rays) {
    in.f.seekg(static_cast<std::streamoff>(hwm * ray_bytes), std::ios::cur);
    if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
  } else if (hwm > 0 && widen) {
    // int32 links in the file, int64 in this build: read in chunks and widen
    constexpr std::int64_t kChunk = std::int64_t(1) << 20;
    std::vector<char> buf(static_cast<std::size_t>(std::min(hwm, kChunk) * 88));
    for (std::int64_t done = 0; done < hwm;) {
      const std::int64_t m = std::min(kChunk, hwm - done);
      in.f.read(buf.data(), static_cast<std::streamsize>(m * 88));
      if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
      for (std::int64_t q = 0; q < m; ++q) {
        Ray& r = R.ray[1 + done + q];
        if (ver <= 4) {
          RayV4 o;
          std::memcpy(&o, buf.data() + q * 88, sizeof o);
          r.set_pix(o.nside, o.ipix);
          r.next = o.next;
          r.prev = o.prev;
          r.r = o.r;
          r.dr = o.dr;
          for (int d = 0; d < 3; ++d) {
            r.x[d] = o.x[d];
            r.dx[d] = o.dx[d];
          }
          for (int n = 0; n < kNfreq; ++n) {
            r.nu[n] = o.nu[n];
            r.ngam[n] = o.ngam[n];
          }
        } else {
          RayL32 o;
          std::memcpy(static_cast<void*>(&o), buf.data() + q * 88, sizeof o);
          static_cast<rrk::RayP&>(r) = o;
          r.next = o.next;
          r.prev = o.prev;
        }
      }
      done += m;
    }
  } else if (hwm > 0) {
    in.f.read(reinterpret_cast<char*>(&R.ray[1]), static_cast<std::streamsize>(hwm * sizeof(Ray)));
    if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
    if (ver <= 4) {
      // the links sat between ipix and r
      for (std::int64_t ir = 1; ir <= hwm; ++ir) {
        RayV4 o;
        std::memcpy(&o, &R.ray[ir], sizeof o);
        Ray& r = R.ray[ir];
        r.set_pix(o.nside, o.ipix);
        r.next = o.next;
        r.prev = o.prev;
        r.r = o.r;
        r.dr = o.dr;
        for (int d = 0; d < 3; ++d) {
          r.x[d] = o.x[d];
          r.dx[d] = o.dx[d];
        }
        for (int n = 0; n < kNfreq; ++n) {
          r.nu[n] = o.nu[n];
          r.ngam[n] = o.ngam[n];
        }
      }
    }
  }
  R.det_set_hwm(hwm);
  links_in(in, R.ray_index_, link);
  ray_stat_io(in, R.stat, link);
  ray_stat_io(in, R.save, link);
  in.pod(R.ngam_ray);
  in.pod(R.npool_limited);
  in.pod(R.npool_forced);
  links_in(in, R.pool_free, link);
  for (ThreadRays& t : R.tl) t.free.clear();
  in.pod(R.next_fresh);
  in.pod(s.rt_stat);
  in.pod(s.rt_save);
  in.pod(s.Nsource);
  if (ver >= 11) {  // the mass classes (every rank: the level's particles take their weights from them)
    ParticleClasses pcl;
    in.vec(pcl.first);
    in.vec(pcl.weight);
    if (ver >= 13) {  // the patch table of several zoom regions
      in.vec(pcl.pfirst);
      in.vec(pcl.plevel);
      in.vec(pcl.pparent);
    }
    // (version 12 holds the block without classes too: two empty vectors)
    if (pcl.weight.empty()) {
      if (s.cfg.zoom_levels) throw std::runtime_error("zoom_levels = 1, but the checkpoint has no mass classes: " + path);
    } else {
      if (!s.cfg.zoom_levels)
        throw std::runtime_error("checkpoint of a zoom_levels = 1 run (mass classes), this run has zoom_levels = 0: " + path);
      pm::set_particle_classes(pm, pcl);
    }
  } else if (s.cfg.zoom_levels) {
    throw std::runtime_error("zoom_levels = 1, but the checkpoint has no mass classes: " + path);
  }
  if (skip_parts)
    in.skip_vec<float>();  // the particles are rank 0's
  else
    in.vec(pm.xv, static_cast<std::int64_t>(pm.xv.size()));
  in.pod(pm.dm_cpu);
  in.pod(d);
  std::int32_t method = 0;
  if (ver >= 3) in.pod(method);
  if (method != static_cast<std::int32_t>(s.cfg.rt_method))
    throw std::runtime_error(std::string("checkpoint was written with rt_method = ") +
                             rt_method_name(static_cast<RTMethod>(method)) +
                             ", this run has rt_method = " + rt_method_name(s.cfg.rt_method));
  const bool level_moments = use_amrex(s.cfg) && use_moments(s.cfg) && ver >= 3;
  if (level_moments) {
    // the moment RT on the level: its blocks streamed onto the slabs (rank 0
    // reads, the other ranks skip the data)
    const bool io = io_rank();
    amrex_moment_ckpt_read(
        s,
        [&](void* p, std::size_t n) {
          if (p) {
            in.f.read(static_cast<char*>(p), static_cast<std::streamsize>(n));
          } else {
            in.f.seekg(static_cast<std::streamoff>(n), std::ios::cur);
          }
          if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
          (void)io;
        },
        ver);
    if (ver < 4 && s.cfg.recomb_rad) throw std::runtime_error("checkpoint has no recombination radiation state: " + path);
  } else if (ver >= 3) {
    std::vector<float> v[5];
    for (int q = 0; q < 5; ++q) in.vec(v[q]);
    double budget[3];
    in.pod(budget);
    // all five empty: written before the RT started (moment_init runs with
    // the first RT step), so the state stays unallocated as in a run that
    // never stopped
    const bool prert = v[0].empty() && v[1].empty() && v[2].empty() && v[3].empty() && v[4].empty();
    if (use_moments(s.cfg) && !prert) {
      moment_init(s);
      MomentState& M = *s.moments;
      const std::int64_t n = kNfreq * M.ncell;
      std::vector<float>* dst[5] = {&M.n, &M.fx, &M.fy, &M.fz, &M.e};
      for (int q = 0; q < 5; ++q) {
        if (static_cast<std::int64_t>(v[q].size()) != n)
          throw std::runtime_error("checkpoint: moment RT state of the wrong size: " + path);
        *dst[q] = std::move(v[q]);
      }
      M.injected = budget[0];
      M.absorbed = budget[1];
      M.lost = budget[2];
    }
  }
  if (level_moments) {
  } else if (ver >= 4) {
    std::vector<float> ng, eg, ots;
    std::vector<std::uint8_t> mode;
    in.vec(ng);
    in.vec(eg);
    in.vec(ots);
    in.vec(mode);
    double rbud[3];
    in.pod(rbud);
    if (!s.cfg.recomb_rad && !ng.empty())
      throw std::runtime_error("checkpoint and run differ in recomb_rad: " + path);
    // recomb_rad = 1 with empty buffers: written before the RT started
    // (prep_rt allocates them), so the state is left unallocated as in a
    // fresh run
    if (s.cfg.recomb_rad && !ng.empty()) {
      recomb_init(s);
      RecombState& Rc = *s.recomb;
      if (ng.size() != Rc.ngam.size() || eg.size() != Rc.egam.size() ||
          ots.size() != Rc.ots.size() || mode.size() != Rc.mode.size())
        throw std::runtime_error("checkpoint: recombination buffers of the wrong size: " + path);
      Rc.ngam = std::move(ng);
      Rc.egam = std::move(eg);
      Rc.ots = std::move(ots);
      Rc.mode = std::move(mode);
      Rc.launched = rbud[0];
      Rc.dropped = rbud[1];
      Rc.onspot = rbud[2];
    }
  } else if (s.cfg.recomb_rad) {
    throw std::runtime_error("checkpoint has no recombination radiation state: " + path);
  }
  std::int32_t backend = 0;
  std::vector<rrk::RayP> brays;
  // rt_backend = amrex: the rays go onto the level in chunks as rank 0
  // reads them (collective: the same number of scatters on every rank)
  constexpr std::int64_t kRayChunk = std::int64_t(1) << 25;  // 32 M rays, 2.7 GB
  bool scattered = false;
  if (ver >= 5) {
    in.pod(backend);
    if (use_amrex(s.cfg) && backend != 0) {
      std::int64_t n = 0;
      if (!skip_rays)
        in.pod(n);
      else
        in.skip_vec<rrk::RayP>();  // past the block; rank 0 streams it
      double nd = static_cast<double>(n);
      backend_bcast(&nd, 1);
      n = static_cast<std::int64_t>(nd);
      const std::int64_t nchunk = std::max<std::int64_t>(1, (n + kRayChunk - 1) / kRayChunk);
      for (std::int64_t c = 0; c < nchunk; ++c) {
        brays.clear();
        if (!skip_rays) {
          const std::int64_t m = std::min(kRayChunk, n - c * kRayChunk);
          brays.resize(static_cast<std::size_t>(std::max<std::int64_t>(m, 0)));
          if (m > 0) {
            in.f.read(reinterpret_cast<char*>(brays.data()), static_cast<std::streamsize>(m * sizeof(rrk::RayP)));
            if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
          }
        }
        amrex_rt_scatter_rays(s, brays, c == 0);
      }
      brays.clear();
      brays.shrink_to_fit();
      scattered = true;
    } else if (skip_rays) {
      in.skip_vec<rrk::RayP>();
    } else {
      in.vec(brays);
    }
    in.pod(s.ngam_total_backend);
  }
  if (backend == 0 && use_amrex(s.cfg)) {
    // A serial (legacy_rt = 0) checkpoint restarted on the backend: the
    // live rays of the serial chains go to the level (the timing and
    // scaling runs restart production checkpoints this way; the result is
    // the backend's, not the serial continuation). The serial pool is then
    // released.
    if (s.cfg.legacy_rt) throw std::runtime_error("rt_backend = amrex needs a legacy_rt = 0 checkpoint");
    // the live rays of the chains, streamed onto the level in chunks (rank
    // 0 holds the serial pool and one chunk, not a second copy of the pool)
    double tot = 0;
    std::int64_t nlive = 0;
    if (!skip_rays) {
      for (std::int64_t c = 0; c < G.ncell; ++c)
        for (std::int64_t ir = G.htoc_ray(3, c); ir > 0; ir = R.at(ir).next) ++nlive;
      tot = ngam_rays_total_serial(s);
    }
    double nd = static_cast<double>(nlive);
    backend_bcast(&nd, 1);
    nlive = static_cast<std::int64_t>(nd);
    const std::int64_t nchunk = std::max<std::int64_t>(1, (nlive + kRayChunk - 1) / kRayChunk);
    std::int64_t c = 0, ir = 0;  // the traversal state on rank 0
    if (!skip_rays && G.ncell > 0) ir = G.htoc_ray(3, 0);
    for (std::int64_t k = 0; k < nchunk; ++k) {
      brays.clear();
      if (!skip_rays) {
        while (static_cast<std::int64_t>(brays.size()) < kRayChunk && c < G.ncell) {
          if (ir > 0) {
            brays.push_back(R.at(ir));
            ir = R.at(ir).next;
          } else if (++c < G.ncell) {
            ir = G.htoc_ray(3, c);
          }
        }
      }
      amrex_rt_scatter_rays(s, brays, k == 0);
    }
    brays.clear();
    brays.shrink_to_fit();
    scattered = true;
    // (rank 0 writes the outputs and checkpoints; the other ranks keep 0
    // until the next post_rt sets the reduced total on every rank)
    s.ngam_total_backend = tot;
    R.init(R.Nray_max, R.Nfree_max);
    std::fill(G.htoc.begin(), G.htoc.end(), 0);
    R.Nray = nlive;
  } else if (backend != static_cast<std::int32_t>(s.cfg.rt_backend)) {
    throw std::runtime_error("checkpoint was written with rt_backend = " +
                             std::string(backend ? "amrex" : "serial") + ", this run has " +
                             rt_backend_summary(s.cfg));
  }
  if (use_amrex(s.cfg) && !scattered) amrex_rt_scatter_rays(s, brays, true);
  std::int32_t cells = 1;
  if (ver >= 6) in.pod(cells);
  if (cells < 1) throw std::runtime_error("checkpoint: bad rt_cells_per_substep: " + path);
  if (cells != s.cfg.rt_cells_per_substep) {
    // rt_carry counts light substeps of `cells` RT cells; this run's
    // substeps cross rt_cells_per_substep cells
    s.clk.rt_carry = s.clk.rt_carry * cells / s.cfg.rt_cells_per_substep;
    if (io_rank())
      std::fprintf(stderr,
                   " read_checkpoint: rt_cells_per_substep changes from %d to %d at this restart "
                   "(substep carry converted)\n",
                   static_cast<int>(cells), s.cfg.rt_cells_per_substep);
  }
  s.fof = FofCache{};
  if (ver >= 7) {
    std::int32_t fvalid = 0;
    double fd[3];
    std::int64_t fn[2];
    in.pod(fvalid);
    in.pod(fd);
    in.pod(fn);
    in.vec(s.fof.halos);
    s.fof.valid = fvalid != 0;
    s.fof.year = fd[0];
    s.fof.vel_unit = fd[1];
    s.fof.dtau = fd[2];
    s.fof.nfof = fn[0];
    s.fof.nreuse = fn[1];
  }
  pm.stars.clear();
  pm.nstar = 0;
  if (ver >= 8) {  // every rank reads the (small) star list; amrex_pm_load_stars keeps its own
    in.pod(pm.nstar);
    in.vec(pm.stars);
  }
  if (ver >= 10) {
    // the ga01 background; empty when the writer had none (off, or the RT
    // not started): then a fresh, empty background
    std::vector<float> b[5];
    for (int q = 0; q < 5; ++q) in.vec(b[q]);
    double moved = 0;
    in.pod(moved);
    if (!b[0].empty() && !s.cfg.otvet_background)
      throw std::runtime_error("checkpoint has an otvet_background field, this run has none: " + path);
    if (!b[0].empty() && s.moments) {
      MomentState& M = *s.moments;
      const std::int64_t n = kNfreq * M.ncell;
      std::vector<float>* dst[5] = {&M.bn, &M.bfx, &M.bfy, &M.bfz, &M.be};
      for (int q = 0; q < 5; ++q) {
        if (static_cast<std::int64_t>(b[q].size()) != n)
          throw std::runtime_error("checkpoint: otvet_background field of the wrong size: " + path);
        *dst[q] = std::move(b[q]);
      }
      M.bg_moved = moved;
    }
  }
  if (ver >= 12) {
    std::int32_t lmax = 0;
    in.pod(lmax);
    if (lmax > s.cfg.ray_lside_max)
      throw std::runtime_error("checkpoint was written with ray_lside_max = " + std::to_string(lmax) +
                               " (its rays may have nside up to 2^" + std::to_string(lmax) +
                               "); this run has ray_lside_max = " + std::to_string(s.cfg.ray_lside_max) + ": " + path);
  }
  in.f.read(m, 8);
  if (!in.f || std::memcmp(m, kMagic, 8) != 0)
    throw std::runtime_error("checkpoint trailer missing: " + path);
  return ver;
}

}  // namespace radray

namespace radray {

// amrex_state = 1 (docs/rank0_streaming.md): the grid blocks of a
// checkpoint from the file onto the levels. Rank 0 finds where each block
// starts (the layout of write_checkpoint) and reads it slab by slab as the
// slabs are copied onto the levels; the other ranks take part in the
// copies only.
void read_checkpoint_grids(const std::string& path, Simulation& s) {
  if (!use_amrex_state(s.cfg)) return;
  constexpr int kNfld = 14;
  static const int nc_rt[kNfld] = {1, 1, 1, 1, 1, 1, 1, 3, 3, 3, kNfreq, kNfreq, kNfreq, kNfreq};
  std::int64_t pos_rt[kNfld] = {}, pos_u = 0, pos_w = 0, pos_e = 0;
  In in;
  const bool io = io_rank();
  if (io) {
    in.path = path;
    in.f.open(path, std::ios::binary);
    if (!in.f) throw std::runtime_error("cannot open checkpoint " + path);
    char m[8];
    in.f.read(m, 8);
    std::int32_t ver = 0, Ngas = 0, Ndm = 0;
    std::int64_t nrmax = 0;
    in.pod(ver);
    in.pod(Ngas);
    in.pod(Ndm);
    in.pod(nrmax);
    if (ver < 2) throw std::runtime_error("amrex_state = 1: a checkpoint of version >= 2 is needed: " + path);
    SimClock clk;
    in.pod(clk);
    // a block's data position, its size checked
    auto block = [&](std::int64_t expect, std::size_t elem) {
      std::int64_t n = 0;
      in.pod(n);
      if (n != expect)
        throw std::runtime_error("checkpoint does not match this run (array size " + std::to_string(n) + " != " +
                                 std::to_string(expect) + "): " + path);
      const std::int64_t p = static_cast<std::int64_t>(in.f.tellg());
      in.f.seekg(static_cast<std::streamoff>(n * static_cast<std::int64_t>(elem)), std::ios::cur);
      if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
      return p;
    };
    const std::int64_t nrt = s.cfg.Nrtc, ng = s.cfg.Ncell;
    for (int q = 0; q < kNfld; ++q) pos_rt[q] = block(nrt * nc_rt[q], sizeof(float));
    block(4 * nrt, sizeof(std::int64_t));  // htoc
    pos_u = block(5 * ng, sizeof(float));
    pos_w = block(4 * ng, sizeof(float));
    block(3 * ng, sizeof(float));  // hs.v
    HydroState hs;
    in.pod(hs.c_limit);
    in.pod(hs.dt_hy);
    in.pod(hs.vmax_last);
    in.pod(hs.counters);
    pos_e = block(ng, sizeof(float));
  }
  // rank 0: n floats at byte position p + 4 * first
  auto read_at = [&](std::int64_t p, std::int64_t first, std::int64_t n, float* out) {
    in.f.seekg(static_cast<std::streamoff>(p + first * static_cast<std::int64_t>(sizeof(float))));
    in.f.read(reinterpret_cast<char*>(out), static_cast<std::streamsize>(n * sizeof(float)));
    if (!in.f) throw std::runtime_error("checkpoint truncated: " + path);
  };
  std::vector<float> t;
  // the gas: u(5), e, w(4) (gas_state.hpp)
  amrex_state_fill_gas(s, 0, 10, [&](const StreamSlab& sl, float* d) {
    const std::int64_t n = sl.ncell(), c0 = sl.c0();
    t.resize(static_cast<std::size_t>(5 * n));
    read_at(pos_u, 5 * c0, 5 * n, t.data());
    for (std::int64_t c = 0; c < n; ++c)
      for (int m = 0; m < 5; ++m) d[10 * c + kStreamGasU + m] = t[static_cast<std::size_t>(5 * c + m)];
    read_at(pos_e, c0, n, t.data());
    for (std::int64_t c = 0; c < n; ++c) d[10 * c + kStreamGasE] = t[static_cast<std::size_t>(c)];
    read_at(pos_w, 4 * c0, 4 * n, t.data());
    for (std::int64_t c = 0; c < n; ++c)
      for (int m = 0; m < 4; ++m) d[10 * c + kStreamGasW + m] = t[static_cast<std::size_t>(4 * c + m)];
  });
  // the RT grid: the first 36 floats of the cells (rrk::CellData), one block per field
  std::vector<int> comps(36);
  for (int m = 0; m < 36; ++m) comps[static_cast<std::size_t>(m)] = m;
  amrex_state_fill_rt(s, comps, [&](const StreamSlab& sl, float* d) {
    const std::int64_t n = sl.ncell(), c0 = sl.c0();
    int off = 0;
    for (int q = 0; q < kNfld; ++q) {
      const int nc = nc_rt[q];
      t.resize(static_cast<std::size_t>(nc * n));
      read_at(pos_rt[q], nc * c0, nc * n, t.data());
      for (std::int64_t c = 0; c < n; ++c)
        for (int m = 0; m < nc; ++m) d[36 * c + off + m] = t[static_cast<std::size_t>(nc * c + m)];
      off += nc;
    }
  });
}

}  // namespace radray
