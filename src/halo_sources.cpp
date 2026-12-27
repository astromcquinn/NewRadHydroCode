// Source model, legacy halo catalogs and link_halo/add_halo_to_rt
// (see include/radray/halo_sources.hpp and docs/halos_and_sources.md).
//
// Four parts:
//  * the legacy input of the original (io_tools.f90 read_halo: Halo/sfr.txt,
//    the binary halo.<tag> catalogs and the redshift tag), reproduced with
//    its quirks (docs/halos_and_sources.md section 4) for source_mode =
//    legacy and for the catalogs that write_catalogs dumps;
//  * the source model (assign_sources): SFR, L, mstar and fgas per halo for
//    sfr_model = global | dynamical | abundance (docs/abundance_matching.md;
//    the f_esc(z) of docs/fesc_evolution.md), new code;
//  * link_halo / add_halo_metals: the halo_tools.f90 binning of the sources
//    onto the RT and gas grids, in the original's order and precision;
//  * the per-step driver (update_sources, its two halves for amrex_state = 1,
//    the FoF cache of fof_dt_myr, docs/pm_refine.md section 5) and the
//    params.txt keys (set_halo_param).
#include "radray/halo_sources.hpp"
#include "radray/io.hpp"
#include "radray/params.hpp"

#include "radray/amrex_state.hpp"
#include "radray/rt_backend.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include "radray/constants.hpp"
#include "radray/fortran.hpp"

namespace radray {

using namespace pc;
using namespace cp;

// ---------------------------------------------------------------------------
// sfr.txt
// ---------------------------------------------------------------------------

namespace {

// Split one line into list-directed value tokens (blanks and commas
// separate; a '/' ends the read; Fortran 'd' exponents accepted).
std::vector<std::string> list_tokens(const std::string& line) {
  std::vector<std::string> t;
  std::string cur;
  auto flush = [&] {
    if (!cur.empty()) t.push_back(cur);
    cur.clear();
  };
  for (char c : line) {
    if (c == '/') break;
    if (c == ' ' || c == '\t' || c == ',' || c == '\r') {
      flush();
    } else {
      cur.push_back((c == 'd' || c == 'D') ? 'e' : c);
    }
  }
  flush();
  return t;
}

// strict conversion of one token (after the d -> e substitution)
double to_double(const std::string& s, const std::string& path) {
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (end == s.c_str() || *end != '\0')
    throw std::runtime_error(path + ": cannot parse value '" + s + "'");
  return v;
}

}  // namespace

std::vector<SfrHistoryRow> read_sfr_history(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::vector<SfrHistoryRow> rows;
  std::string line;
  // Each READ consumes whole records until it has 10 values; values left on
  // its last record are discarded. A READ hitting EOF part way is an
  // end-of-file condition (the row is dropped), as with end=1.
  for (;;) {
    std::vector<double> v;
    bool eof = false;
    while (v.size() < 10) {
      if (!std::getline(in, line)) {
        eof = true;
        break;
      }
      for (const auto& tok : list_tokens(line)) {
        if (v.size() < 10) v.push_back(to_double(tok, path));
      }
    }
    if (eof) break;
    SfrHistoryRow r;
    r.z = v[0];
    for (int i = 0; i < 8; ++i) r.dummy[i] = v[1 + i];
    r.sfr = v[9];
    rows.push_back(r);
  }
  return rows;
}

// ---------------------------------------------------------------------------
// Redshift tag (Fortran F editing)
// ---------------------------------------------------------------------------

namespace {

// Fortran Fw.d of a non-negative value, right-justified in width w. gfortran
// rounds the exact binary value to nearest with ties to even, exactly like
// glibc printf (checked against gfortran in tests/test_halo_catalog.cpp).
std::string fortran_f(double x, int w, int d) {
  char buf[512];
  std::snprintf(buf, sizeof buf, "%.*f", d, x);
  std::string out(buf);
  // The leading zero of 0.xxxx is optional: dropped if the field is narrow
  if (static_cast<int>(out.size()) > w && out[0] == '0') out = out.substr(1);
  if (static_cast<int>(out.size()) > w) return std::string(w, '*');
  return std::string(w - out.size(), ' ') + out;
}

}  // namespace

std::string redshift_tag(double z) {
  if (!(z >= 0)) throw std::invalid_argument("redshift_tag: negative redshift");
  if (z < 10) return "z=0" + fortran_f(z, 6, 4);
  if (z < 100) return "z=" + fortran_f(z, 7, 4);
  throw std::invalid_argument("redshift_tag: z >= 100 (tag undefined in read_halo)");
}

// ---------------------------------------------------------------------------
// read_halo
// ---------------------------------------------------------------------------

// The scan of read_halo (docs section 4): stop at the first row with
// z <= redshift; the catalog is the row before it (z2), even on an exact
// match; if the file ends first the last two rows extrapolate the SFR.
CatalogSelection select_halo_catalog(const std::vector<SfrHistoryRow>& hist, double redshift) {
  CatalogSelection c;
  double z1 = 0, z2 = 0, sfr1 = 0, sfr2 = 0;
  for (const auto& r : hist) {
    z2 = z1;
    sfr2 = sfr1;
    z1 = r.z;
    sfr1 = r.sfr;
    if (r.z <= redshift) break;
  }
  c.z1 = z1;
  c.z2 = z2;
  c.sfr1 = sfr1;
  c.sfr2 = sfr2;
  if (z2 > 0 && sfr2 > 0) {
    c.found = true;
    c.tag = redshift_tag(z2);
    c.sfr = sfr2 + (sfr1 - sfr2) * (redshift - z2) / (z1 - z2);
    c.sfr_scale = c.sfr / sfr2;
  }
  return c;
}

// Nhalo as integer(8), then the 56-byte records; Sequential adds the 4-byte
// record markers gfortran's form='unformatted' writes
void write_halo_catalog(const std::string& path, const std::vector<SourceRecord>& halo,
                        CatalogFormat fmt) {
  std::ofstream out(path, std::ios::binary);
  if (!out) throw std::runtime_error("cannot write " + path);
  const std::int64_t n = static_cast<std::int64_t>(halo.size());
  const bool seq = fmt == CatalogFormat::Sequential;
  auto marker = [&](std::int32_t m) {
    if (seq) out.write(reinterpret_cast<const char*>(&m), 4);
  };
  marker(8);
  out.write(reinterpret_cast<const char*>(&n), 8);
  marker(8);
  for (const auto& r : halo) {
    marker(56);
    out.write(reinterpret_cast<const char*>(&r), sizeof r);
    marker(56);
  }
  out.close();  // the buffered tail: a full disk can show only here
  if (!out) throw std::runtime_error("write failed: " + path);
}

namespace {
// A catalogue written during a run (write_catalogs): a diagnostic output, so
// a failed write is reported and counted and the run goes on (io.hpp,
// docs/production_run.md section 12); the incomplete file is removed.
void write_run_catalog(const std::string& dir, const std::string& tag, const std::vector<SourceRecord>& halo) {
  const std::string path = dir + "/halo." + tag;
  bool ok = true;
  try {
    std::filesystem::create_directories(dir);
    write_halo_catalog(path, halo);
  } catch (const std::exception&) {
    ok = false;
  }
  if (ok) return;
  std::error_code ec;
  if (std::filesystem::is_regular_file(std::filesystem::symlink_status(path, ec))) std::filesystem::remove(path, ec);
  report_output_write_failure(path);
}
}  // namespace

// Auto: a stream file is exactly 8 + 56 Nhalo bytes, a sequential one
// 16 + 64 Nhalo (the markers around the count and each record)
std::vector<SourceRecord> read_halo_catalog(const std::string& path, CatalogFormat fmt) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  in.seekg(0, std::ios::end);
  const std::int64_t size = static_cast<std::int64_t>(in.tellg());
  in.seekg(0);
  std::int64_t n = 0;
  if (fmt == CatalogFormat::Auto) {
    std::int64_t first = 0;
    in.read(reinterpret_cast<char*>(&first), 8);
    in.seekg(0);
    if (in && first >= 0 && size == 8 + 56 * first) {
      fmt = CatalogFormat::Stream;
    } else {
      std::int32_t m = 0;
      in.read(reinterpret_cast<char*>(&m), 4);
      std::int64_t nn = -1;
      in.read(reinterpret_cast<char*>(&nn), 8);
      in.seekg(0);
      if (m == 8 && nn >= 0 && size == 16 + 64 * nn)
        fmt = CatalogFormat::Sequential;
      else
        throw std::runtime_error(path + ": not a halo catalog (size does not match)");
    }
  }
  const bool seq = fmt == CatalogFormat::Sequential;
  auto marker = [&](std::int32_t expect) {
    if (!seq) return;
    std::int32_t m = 0;
    in.read(reinterpret_cast<char*>(&m), 4);
    if (m != expect) throw std::runtime_error(path + ": bad record marker");
  };
  marker(8);
  in.read(reinterpret_cast<char*>(&n), 8);
  marker(8);
  if (!in || n < 0) throw std::runtime_error(path + ": cannot read Nhalo");
  std::vector<SourceRecord> h(static_cast<std::size_t>(n));
  for (auto& r : h) {
    marker(56);
    in.read(reinterpret_cast<char*>(&r), sizeof r);
    marker(56);
  }
  if (!in) throw std::runtime_error(path + ": truncated");
  return h;
}

// L and sfr of the leading L > 0 records are rescaled in real(8) and stored
// in real(4); the first record with L <= 0 ends the sources (the leading-
// sources contract of the catalogs)
SourceCatalog read_halo(const std::string& dir_halo, double redshift, std::ostream* log) {
  SourceCatalog cat;
  const auto hist = read_sfr_history(dir_halo + "sfr.txt");
  const CatalogSelection sel = select_halo_catalog(hist, redshift);
  if (!sel.found) return cat;  // Nhalo = Nsource = 0
  cat.redshift = sel.z2;
  cat.sfr_scale = sel.sfr_scale;
  cat.tag = sel.tag;
  const std::string fn = dir_halo + "halo." + sel.tag;
  if (log) *log << " Reading " << fn << "\n";
  cat.halo = read_halo_catalog(fn);
  for (auto& r : cat.halo) {
    if (r.L > 0) {
      ++cat.Nsource;
      r.L = static_cast<float>(static_cast<double>(r.L) * sel.sfr_scale);
      r.sfr = static_cast<float>(static_cast<double>(r.sfr) * sel.sfr_scale);
    } else {
      break;
    }
  }
  if (log) *log << " " << cat.halo.size() << " " << cat.Nsource << "\n";
  return cat;
}

// ---------------------------------------------------------------------------
// Source model
// ---------------------------------------------------------------------------

namespace {

// H(z)/H0 for the runtime cosmology (cosmo_parameters.f90 by default;
// flat, w=-1)
double E_of_z(const Cosmology& c, double z) {
  const double a = 1 / (1 + z);
  return std::sqrt(c.omegam / (a * a * a) + c.omegal + c.omegar / (a * a * a * a));
}

// dt/dz in years (absolute value): 1/((1+z) H(z))
double dtdz_yr(const Cosmology& c, double z) {
  const double H = H0_cgs * c.hubble0 * E_of_z(c, z);
  return sec2yr / ((1 + z) * H);
}

double table_sfr(double z, const std::vector<SfrHistoryRow>& t) {
  if (t.empty()) return 0;
  // Linear interpolation in z between neighbouring rows (any ordering);
  // zero outside the tabulated range.
  for (std::size_t i = 0; i + 1 < t.size(); ++i) {
    const double za = t[i].z, zb = t[i + 1].z;
    if ((z - za) * (z - zb) <= 0 && za != zb)
      return t[i].sfr + (t[i + 1].sfr - t[i].sfr) * (z - za) / (zb - za);
  }
  for (const auto& r : t)
    if (r.z == z) return r.sfr;
  return 0;
}

}  // namespace

// the table if given, else the Hernquist & Springel (2003) fit of the
// header (constants from memory, docs section 3)
double global_sfr_density(double z, const SourceModelParams& p,
                          const std::vector<SfrHistoryRow>* table, const Cosmology& c) {
  if (table) return table_sfr(z, *table);
  const double chi = std::pow(E_of_z(c, z), 2.0 / 3.0);
  return p.hs_rho_m * chi * chi /
         (1 + p.hs_alpha * std::pow(chi - 1, 3) * std::exp(p.hs_beta * std::pow(chi, 1.75)));
}

// rho_*(z) = int_z^zmax rho_SFR dt/dz dz, with dz = (1+z) du for u = ln(1+z)
double global_stellar_density(double z, const SourceModelParams& p,
                              const std::vector<SfrHistoryRow>* table, const Cosmology& c) {
  if (z >= p.z_max) return 0;
  // Trapezoid in ln(1+z), 2000 steps
  const int n = 2000;
  const double u0 = std::log(1 + z), u1 = std::log(1 + p.z_max);
  const double du = (u1 - u0) / n;
  double s = 0;
  for (int i = 0; i <= n; ++i) {
    const double zz = std::exp(u0 + i * du) - 1;
    const double f = global_sfr_density(zz, p, table, c) * dtdz_yr(c, zz) * (1 + zz);
    s += (i == 0 || i == n) ? 0.5 * f : f;
  }
  return s * du;
}

// the same quadrature of dt alone
double cosmic_time_yr(double z, double z_max, const Cosmology& c) {
  if (z >= z_max) return 0;
  const int n = 2000;
  const double u0 = std::log(1 + z), u1 = std::log(1 + z_max);
  const double du = (u1 - u0) / n;
  double s = 0;
  for (int i = 0; i <= n; ++i) {
    const double zz = std::exp(u0 + i * du) - 1;
    const double f = dtdz_yr(c, zz) * (1 + zz);
    s += (i == 0 || i == n) ? 0.5 * f : f;
  }
  return s * du;
}

// docs/fesc_evolution.md section 2: f_esc at the pivot f_esc_z0, a power law
// in (1+z) capped at f_esc_max; f_esc_beta = 0 is the constant exactly
double f_esc_at(const SourceModelParams& p, double z) {
  if (p.f_esc_beta == 0) return p.f_esc;
  return std::min(p.f_esc_max, p.f_esc * std::pow((1 + z) / (1 + p.f_esc_z0), p.f_esc_beta));
}

// The source model (docs/halos_and_sources.md section 3, "Implemented
// models"). Active halos pass the T_vir and M cuts. global: SFR
// proportional to M, normalised to the global SFR density times the box
// volume, mstar from the global stellar density the same way. abundance:
// L_UV(M, z) from the fitted LuvModel, sfr = L_UV / L_per_sfr, and the
// record's L scaled so that the RT's fixed fResc * pop2_init emits
// f_esc(z) xi_ion L_UV photons (header). dynamical: SFR = eSF fb M / t_dyn.
// mstar is capped at fb M in every model; fgas = max(fb - mstar/M, 0).
SourceCatalog assign_sources(const std::vector<Halo>& halos, const HaloUnits& hu,
                             const SourceModelParams& p,
                             const std::vector<SfrHistoryRow>* table) {
  const Cosmology& co = hu.cosmo;
  const double fb = co.omegab / co.omegam;
  const double z = hu.redshift;
  const std::size_t n = halos.size();
  std::vector<double> sfr(n, 0), mstar(n, 0), Lrt(n, 0);
  std::vector<char> active(n, 0);
  for (std::size_t i = 0; i < n; ++i)
    active[i] = halos[i].T >= p.Tvir_min && halos[i].M >= p.M_min && halos[i].M > 0;

  if (p.model == SfrModel::GlobalMassProportional) {
    double Msum = 0;
    for (std::size_t i = 0; i < n; ++i)
      if (active[i]) Msum += halos[i].M;
    const double vbox = std::pow(hu.box / co.hubble0, 3);  // comoving Mpc^3
    const double sfr_tot = global_sfr_density(z, p, table, co) * vbox;
    const double mstar_tot = global_stellar_density(z, p, table, co) * vbox;
    for (std::size_t i = 0; i < n; ++i) {
      if (!active[i] || Msum <= 0) continue;
      const double w = halos[i].M / Msum;
      sfr[i] = w * sfr_tot;
      mstar[i] = std::min(w * mstar_tot, fb * halos[i].M);
    }
  } else if (p.model == SfrModel::AbundanceMatched) {
    double xi_pop2 = 0;
    for (double v : pop2_init) xi_pop2 += v;
    const double rt_scale = std::pow(10.0, p.log_xi_ion) / xi_pop2 * (f_esc_at(p, z) / fResc);
    const double tage = cosmic_time_yr(z, p.z_max, co);
    for (std::size_t i = 0; i < n; ++i) {
      if (!active[i]) continue;
      const double Luv = p.am.luv(halos[i].M, z);
      sfr[i] = Luv / p.L_per_sfr;
      Lrt[i] = Luv * rt_scale;
      mstar[i] = std::min(sfr[i] * tage, fb * halos[i].M);
    }
  } else {
    const double dvir = delta_vir_bryan_norman(hu.omegam_z);
    const double rho_vir = dvir * hu.rho_crit;
    const double tdyn_yr = std::sqrt(3 * pi / (32 * G_cgs * rho_vir)) * sec2yr;
    const double tage = cosmic_time_yr(z, p.z_max, co);
    for (std::size_t i = 0; i < n; ++i) {
      if (!active[i]) continue;
      sfr[i] = p.eSF * fb * halos[i].M / tdyn_yr;
      mstar[i] = std::min(sfr[i] * tage, fb * halos[i].M);
    }
  }

  SourceCatalog cat;
  cat.redshift = z;
  cat.tag = z < 100 ? redshift_tag(z) : "";
  cat.halo.reserve(n);
  // the records in the legacy order: the star-forming halos first (in the
  // input, i.e. mass, order), then the rest
  auto make = [&](std::size_t i) {
    const Halo& h = halos[i];
    SourceRecord r;
    for (int d = 0; d < 3; ++d) {
      r.x[d] = static_cast<float>(h.x[d]);
      r.v[d] = static_cast<float>(h.v[d]);
    }
    r.N = static_cast<std::int32_t>(std::min<std::int64_t>(h.N, INT32_MAX));
    r.M = static_cast<float>(h.M);
    r.R = static_cast<float>(h.R);
    r.T = static_cast<float>(h.T);
    r.sfr = static_cast<float>(sfr[i]);
    r.L = static_cast<float>(p.model == SfrModel::AbundanceMatched ? Lrt[i]
                                                                   : p.L_per_sfr * sfr[i]);
    r.mstar = static_cast<float>(mstar[i]);
    r.fgas = h.M > 0 ? static_cast<float>(std::max(0.0, fb - mstar[i] / h.M)) : 0.0f;
    return r;
  };
  for (std::size_t i = 0; i < n; ++i)
    if (sfr[i] > 0) cat.halo.push_back(make(i));
  for (auto& r : cat.halo)
    if (r.L > 0) ++cat.Nsource;
  // Records whose L underflowed to 0 in real(4) are not sources either
  std::stable_partition(cat.halo.begin(), cat.halo.end(),
                        [](const SourceRecord& r) { return r.L > 0; });
  for (std::size_t i = 0; i < n; ++i)
    if (!(sfr[i] > 0)) cat.halo.push_back(make(i));
  return cat;
}

// ---------------------------------------------------------------------------
// link_halo / add_halo_to_rt
// ---------------------------------------------------------------------------

namespace {
int grid_index(float x, double cellsize, int N) {
  // 1 + mod(int(x/cellsize), N)   (real(4)/real(8) -> real(8); int truncates)
  const std::int32_t c = f::int4(static_cast<double>(x) / cellsize);
  const std::int32_t m = c % N;
  if (m < 0) throw std::runtime_error("source at negative position (out of bounds in the original)");
  return 1 + m;
}
}  // namespace

std::vector<Source> link_halo(const std::vector<SourceRecord>& src, std::int64_t Nsource,
                              const Config& cfg) {
  std::vector<Source> out;
  out.reserve(static_cast<std::size_t>(Nsource));
  for (std::int64_t ih = 0; ih < Nsource; ++ih) {
    const SourceRecord& r = src[ih];
    Source s;
    s.i = grid_index(r.x[0], cfg.x_rt_box, cfg.Nrt);
    s.j = grid_index(r.x[1], cfg.x_rt_box, cfg.Nrt);
    s.k = grid_index(r.x[2], cfg.x_rt_box, cfg.Nrt);
    s.Luv = r.L;
    s.sfr = r.sfr;
    out.push_back(s);
  }
  return out;
}

void add_halo_metals(Simulation& s, const std::vector<SourceRecord>& src, std::int64_t Nsource) {
  const Config& cfg = s.cfg;
  // fZesc2 = 0.10, Zyield2 = 0.02: real(8) parameters from real(4) literals
  const double fZesc2 = static_cast<double>(0.10f);
  const double Zyield2 = static_cast<double>(0.02f);
  const std::vector<Source> cells = link_halo(src, Nsource, cfg);
  // Visit order of add_halo_to_rt: RT cell (k slowest, i fastest), then the
  // cell's chain, which is in record order.
  std::vector<std::int64_t> order(cells.size());
  for (std::size_t n = 0; n < order.size(); ++n) order[n] = static_cast<std::int64_t>(n);
  auto key = [&](std::int64_t n) {
    const Source& c = cells[n];
    return (c.i - 1) + static_cast<std::int64_t>(cfg.Nrt) *
                           ((c.j - 1) + static_cast<std::int64_t>(cfg.Nrt) * (c.k - 1));
  };
  std::stable_sort(order.begin(), order.end(),
                   [&](std::int64_t a, std::int64_t b) { return key(a) < key(b); });
  // amrex_state = 1: the gas is on the level; the same additions, in the
  // same order, applied there by the owning rank (amrex_state.hpp)
  const bool on_level = use_amrex_state(cfg);
  std::vector<std::int64_t> lcell;
  std::vector<double> ldz;
  for (std::int64_t n : order) {
    const SourceRecord& r = src[n];
    const int i = grid_index(r.x[0], cfg.x_gas_box, cfg.Ngas);
    const int j = grid_index(r.x[1], cfg.x_gas_box, cfg.Ngas);
    const int k = grid_index(r.x[2], cfg.x_gas_box, cfg.Ngas);
    const double dmstar = static_cast<double>(r.sfr) * s.clk.dt_yr * Msun_cgs;
    const double rhoZ = fZesc2 * Zyield2 * dmstar / s.units.vol_gas;
    const std::int64_t c = s.gas.cell(i, j, k);
    if (on_level) {
      lcell.push_back(c);
      ldz.push_back(rhoZ / s.units.rho_unit);
      continue;
    }
    float* w = s.gas.w_p(c);
    w[3] = static_cast<float>(static_cast<double>(w[3]) + rhoZ / s.units.rho_unit);
  }
  if (on_level) amrex_state_add_metals(s, lcell, ldz);
}

void calc_halo_records(Simulation& s, const std::vector<SourceRecord>& src,
                       std::int64_t Nsource, bool add_metals) {
  calc_halo(s, link_halo(src, Nsource, s.cfg));
  if (add_metals && (!s.gas.w.empty() || use_amrex_state(s.cfg))) add_halo_metals(s, src, Nsource);
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

SourceCatalog onthefly_catalog(const Config& cfg, const SimClock& clk, const Units& u,
                               const float* xv_dm, std::int64_t npart,
                               const HaloSourceParams& p) {
  if (!xv_dm && npart > 0) throw std::invalid_argument("onthefly_catalog: xv_dm is null");
  const HaloUnits hu = make_halo_units(cfg, clk, u);
  const auto halos = find_halos(xv_dm, npart, hu, p.finder);
  std::vector<SfrHistoryRow> table;
  if (!p.model.sfr_history_path.empty()) table = read_sfr_history(p.model.sfr_history_path);
  SourceCatalog cat = assign_sources(halos, hu, p.model,
                                     p.model.sfr_history_path.empty() ? nullptr : &table);
  if (!p.write_catalog_dir.empty() && !cat.tag.empty()) write_run_catalog(p.write_catalog_dir, cat.tag, cat.halo);
  return cat;
}

// fof_dt_myr > 0: FoF when due, else the cached halos drifted to now and
// re-assigned at the current redshift (FofCache, halos.hpp)
SourceCatalog cached_catalog(Simulation& s, const float* xv_dm, std::int64_t npart,
                             const HaloSourceParams& p, bool& ran_fof) {
  FofCache& c = s.fof;
  const HaloUnits hu = make_halo_units(s.cfg, s.clk, s.units);
  ran_fof = !c.valid || (s.clk.year - c.year) >= p.fof_dt_myr * 1e6;
  std::vector<Halo> halos;
  if (ran_fof) {
    if (!xv_dm && npart > 0) throw std::invalid_argument("update_sources: xv_dm is null");
    c.halos = find_halos(xv_dm, npart, hu, p.finder);
    c.valid = true;
    c.year = s.clk.year;
    c.vel_unit = s.units.vel_unit;
    c.dtau = 0;
    ++c.nfof;
    halos = c.halos;
  } else {
    // dx [gas cells] = v [km/s] 1e5 / vel_unit(FoF) * dtau, to comoving Mpc/h
    c.dtau = c.dtau + s.clk.dt_sim;
    ++c.nreuse;
    const double cell = s.cfg.box / s.cfg.ngasr;
    halos = c.halos;
    for (Halo& h : halos)
      for (int d = 0; d < 3; ++d) {
        double x = h.x[d] + h.v[d] * 1e5 / c.vel_unit * c.dtau * cell;
        x = std::fmod(x, s.cfg.box);
        if (x < 0) x += s.cfg.box;
        h.x[d] = x;
      }
  }
  std::vector<SfrHistoryRow> table;
  if (!p.model.sfr_history_path.empty()) table = read_sfr_history(p.model.sfr_history_path);
  SourceCatalog cat = assign_sources(halos, hu, p.model,
                                     p.model.sfr_history_path.empty() ? nullptr : &table);
  if (ran_fof && !p.write_catalog_dir.empty() && !cat.tag.empty())
    write_run_catalog(p.write_catalog_dir, cat.tag, cat.halo);
  return cat;
}

// the three ways to a catalog: the legacy files, the FoF cache, a fresh FoF
SourceCatalog source_catalog(Simulation& s, const float* xv_dm, std::int64_t npart,
                             const HaloSourceParams& p, std::ostream* log) {
  SourceCatalog cat;
  if (p.mode == HaloSourceParams::Mode::Legacy) {
    cat = read_halo(p.dir_halo, s.clk.redshift, log);
  } else if (p.fof_dt_myr > 0) {
    bool ran = false;
    cat = cached_catalog(s, xv_dm, npart, p, ran);
    if (log)
      *log << " Halos " << cat.halo.size() << " " << cat.Nsource
           << (ran ? " (FoF)" : " (reused, FoF " +
                                    std::to_string((s.clk.year - s.fof.year) / 1e6) +
                                    " Myr ago)")
           << "\n";
  } else {
    cat = onthefly_catalog(s.cfg, s.clk, s.units, xv_dm, npart, p);
    if (log) *log << " Halos " << cat.halo.size() << " " << cat.Nsource << "\n";
  }
  return cat;
}

void apply_sources(Simulation& s, const SourceCatalog& cat, const HaloSourceParams& p) {
  s.Nsource = cat.Nsource;
  // rt_without_sources = 1: an empty catalogue too, which clears the
  // luminosities of the step before (the RT would emit them otherwise)
  if (cat.Nsource > 0 || s.cfg.rt_without_sources) calc_halo_records(s, cat.halo, cat.Nsource, p.add_metals);
  // the sources for the RT hierarchy (simulation.hpp): position in RT cells
  // (the same quotient grid_index truncates), L and sfr, in record order
  s.rt_sources.clear();
  s.rt_sources.reserve(static_cast<std::size_t>(cat.Nsource));
  for (std::int64_t n = 0; n < cat.Nsource; ++n) {
    const SourceRecord& r = cat.halo[static_cast<std::size_t>(n)];
    Simulation::RTSource q;
    for (int d = 0; d < 3; ++d) q.x[d] = static_cast<double>(r.x[d]) / s.cfg.x_rt_box;
    q.L = r.L;
    q.sfr = r.sfr;
    s.rt_sources.push_back(q);
  }
}

SourceCatalog update_sources(Simulation& s, const float* xv_dm, std::int64_t npart,
                             const HaloSourceParams& p, std::ostream* log) {
  SourceCatalog cat = source_catalog(s, xv_dm, npart, p, log);
  apply_sources(s, cat, p);
  return cat;
}

void bcast_catalog(SourceCatalog& cat) {
  if (backend_nranks() == 1) return;
  // the sizes and scalars, then the records and the tag
  double hdr[4] = {static_cast<double>(cat.halo.size()), static_cast<double>(cat.Nsource), cat.redshift,
                   cat.sfr_scale};
  double ntag = static_cast<double>(cat.tag.size());
  backend_bcast(hdr, 4);
  backend_bcast(&ntag, 1);
  cat.halo.resize(static_cast<std::size_t>(hdr[0]));
  cat.Nsource = static_cast<std::int64_t>(hdr[1]);
  cat.redshift = hdr[2];
  cat.sfr_scale = hdr[3];
  cat.tag.resize(static_cast<std::size_t>(ntag));
  if (!cat.halo.empty()) backend_bcast_bytes(cat.halo.data(), cat.halo.size() * sizeof(SourceRecord));
  if (!cat.tag.empty()) backend_bcast_bytes(&cat.tag[0], cat.tag.size());
}

}  // namespace radray

namespace radray {

// params.txt keys (header; also fof_dt_myr, docs/pm_refine.md section 5).
// Numbers accept Fortran 'd' exponents. The am_l0 .. am_b parameters go to
// the LuvModel by name (LuvModel::name).
bool set_halo_param(HaloSourceParams& p, const std::string& key, const std::string& val) {
  // one finite number, the whole value (params.hpp)
  auto num = [&]() { return param_double(key, val); };
  if (key == "source_mode") {
    if (val == "legacy")
      p.mode = HaloSourceParams::Mode::Legacy;
    else if (val == "onthefly")
      p.mode = HaloSourceParams::Mode::OnTheFly;
    else
      throw std::runtime_error("source_mode must be legacy or onthefly: " + val);
  } else if (key == "dir_halo") {
    p.dir_halo = val;
    if (!p.dir_halo.empty() && p.dir_halo.back() != '/') p.dir_halo += '/';
  } else if (key == "fof_b") {
    p.finder.b = num();
  } else if (key == "fof_min_npart") {
    const double v = num();  // 20, 2e1 or 2d1
    if (v != std::floor(v)) throw std::runtime_error("fof_min_npart must be an integer: " + val);
    p.finder.min_npart = static_cast<std::int64_t>(v);
  } else if (key == "fof_min_mass") {
    p.finder.min_mass = num();
    if (p.finder.min_mass < 0) throw std::runtime_error("fof_min_mass must be >= 0 (Msun)");
  } else if (key == "fof_so") {
    p.finder.so_refine = num() != 0;
  } else if (key == "sfr_model") {
    if (val == "global")
      p.model.model = SfrModel::GlobalMassProportional;
    else if (val == "dynamical")
      p.model.model = SfrModel::Dynamical;
    else if (val == "abundance")
      p.model.model = SfrModel::AbundanceMatched;
    else
      throw std::runtime_error("sfr_model must be global, dynamical or abundance: " + val);
  } else if (key == "tvir_min") {
    p.model.Tvir_min = num();
  } else if (key == "m_min") {
    p.model.M_min = num();
  } else if (key == "l_per_sfr") {
    p.model.L_per_sfr = num();
  } else if (key == "sfr_history") {
    p.model.sfr_history_path = val;
  } else if (key == "fof_dt_myr") {
    p.fof_dt_myr = num();
    if (p.fof_dt_myr < 0) throw std::runtime_error("fof_dt_myr must be >= 0");
  } else if (key == "write_catalogs") {
    p.write_catalog_dir = val;
  } else if (key == "add_metals") {
    p.add_metals = num() != 0;
  } else if (key == "am_z0") {
    p.model.am.z0 = num();
  } else if (key == "am_zlo") {
    p.model.am.z_lo = num();
  } else if (key == "am_zhi") {
    p.model.am.z_hi = num();
  } else if (key == "xi_ion") {
    p.model.log_xi_ion = num();
  } else if (key == "f_esc") {
    p.model.f_esc = num();
  } else if (key == "f_esc_beta") {
    p.model.f_esc_beta = num();
  } else if (key == "f_esc_z0") {
    p.model.f_esc_z0 = num();
  } else if (key == "f_esc_max") {
    p.model.f_esc_max = num();
  } else if (key == "am_norm_z" || key == "am_norm_dl") {
    std::vector<double> v;
    std::stringstream ss(val);
    std::string t;
    while (std::getline(ss, t, ','))
      if (t.find_first_not_of(" \t") != std::string::npos) v.push_back(param_double(key, t));
    (key == "am_norm_z" ? p.model.am.norm_z : p.model.am.norm_dlogL) = v;
  } else if (key.rfind("am_", 0) == 0) {
    for (int i = 0; i < LuvModel::kNpar; ++i) {
      if (key == LuvModel::name(i)) {
        p.model.am.p[i] = num();
        return true;
      }
    }
    return false;
  } else {
    return false;
  }
  return true;
}

}  // namespace radray
