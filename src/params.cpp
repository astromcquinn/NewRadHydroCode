// Strict parameter numbers, the unknown-key message and the record of the
// effective parameters (include/radray/params.hpp, docs/production_run.md
// section 11).
#include "radray/params.hpp"

#include <algorithm>
#include <cerrno>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>

#include "radray/provenance.hpp"
#include "radray/rt_moments.hpp"

namespace radray {

namespace {

std::string trim(const std::string& s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos) return "";
  const auto b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

[[noreturn]] void bad_value(const std::string& key, const std::string& val, const char* what) {
  throw std::runtime_error("parameter " + key + ": " + what + " (got '" + val + "')");
}

// strtod over the whole string; false if it stops early or reads nothing
bool whole_double(const std::string& s, double& x, bool& range) {
  char* end = nullptr;
  errno = 0;
  x = std::strtod(s.c_str(), &end);
  range = errno == ERANGE;
  return end != s.c_str() && *end == '\0';
}

// Levenshtein distance
std::size_t edit_distance(const std::string& a, const std::string& b) {
  std::vector<std::size_t> row(b.size() + 1);
  for (std::size_t j = 0; j <= b.size(); ++j) row[j] = j;
  for (std::size_t i = 1; i <= a.size(); ++i) {
    std::size_t diag = row[0];
    row[0] = i;
    for (std::size_t j = 1; j <= b.size(); ++j) {
      const std::size_t up = row[j];
      row[j] = std::min({row[j] + 1, row[j - 1] + 1, diag + (a[i - 1] == b[j - 1] ? 0 : 1)});
      diag = up;
    }
  }
  return row[b.size()];
}

}  // namespace

bool split_key_value(const std::string& kv, std::string& key, std::string& val) {
  const auto eq = kv.find('=');
  if (eq == std::string::npos) return false;
  key = trim(kv.substr(0, eq));
  val = trim(kv.substr(eq + 1));
  return !key.empty();
}

long long param_ll(const std::string& key, const std::string& val_in) {
  const std::string val = trim(val_in);
  if (val.empty()) bad_value(key, val_in, "empty value, an integer is needed");
  char* end = nullptr;
  errno = 0;
  const long long v = std::strtoll(val.c_str(), &end, 10);
  if (end == val.c_str() || *end != '\0') bad_value(key, val_in, "not an integer");
  if (errno == ERANGE) bad_value(key, val_in, "integer out of range");
  return v;
}

int param_int(const std::string& key, const std::string& val) {
  const long long v = param_ll(key, val);
  if (v < INT_MIN || v > INT_MAX) bad_value(key, val, "integer out of range");
  return static_cast<int>(v);
}

double param_double(const std::string& key, const std::string& val_in) {
  const std::string val = trim(val_in);
  if (val.empty()) bad_value(key, val_in, "empty value, a number is needed");
  double x = 0;
  bool range = false;
  if (!whole_double(val, x, range)) {
    // Fortran exponents: 1d-3, 1D-3
    std::string f = val;
    for (char& ch : f)
      if (ch == 'd' || ch == 'D') ch = 'e';
    if (f == val || !whole_double(f, x, range)) bad_value(key, val_in, "not a number");
  }
  if (std::isnan(x)) bad_value(key, val_in, "NaN is not accepted");
  if (std::isinf(x)) bad_value(key, val_in, range ? "number out of range" : "an infinity is not accepted");
  if (range) bad_value(key, val_in, "number out of range");
  return x;
}

std::string unknown_param_message(const std::string& key, const std::vector<std::string>& known) {
  // close: up to a third of the key's letters (at least 2) inserted,
  // deleted or changed; the three closest
  const std::size_t limit = std::max<std::size_t>(2, key.size() / 3);
  std::vector<std::pair<std::size_t, std::string>> near;
  for (const std::string& k : known) {
    const std::size_t d = edit_distance(key, k);
    if (d <= limit) near.emplace_back(d, k);
  }
  std::stable_sort(near.begin(), near.end(),
                   [](const auto& a, const auto& b) { return a.first < b.first; });
  std::string m = "unknown parameter '" + key + "'";
  if (!near.empty()) {
    m += " (did you mean ";
    for (std::size_t i = 0; i < near.size() && i < 3; ++i) m += (i ? ", " : "") + near[i].second;
    m += "?)";
  }
  return m;
}

void report_unknown_file_keys(const std::string& driver, const std::string& path, const ParamOrigins& o,
                              const std::vector<std::string>& known, bool strict) {
  if (o.unknown_file.empty()) return;
  std::string list;
  for (const std::string& k : o.unknown_file) {
    const std::string m = unknown_param_message(k, known);  // "unknown parameter 'k' (did you mean ..?)"
    list += (list.empty() ? "" : ", ") + m.substr(std::string("unknown parameter ").size());
  }
  if (strict)
    throw std::runtime_error(path + ": unknown parameter(s) " + list + " (--strict-params)");
  std::fprintf(stderr, "%s: warning: %s: ignoring unknown parameter(s) %s (an error with --strict-params)\n",
               driver.c_str(), path.c_str(), list.c_str());
}

// ---------------------------------------------------------------------------
// The record
// ---------------------------------------------------------------------------

std::string param_format(double x) {
  char buf[64];
  const auto r = std::to_chars(buf, buf + sizeof buf, x);  // shortest round-trip
  return std::string(buf, r.ptr);
}

std::string param_format(const std::vector<double>& v) {
  std::string s;
  for (double x : v) s += (s.empty() ? "" : " ") + param_format(x);
  return s;
}

void ParamRecord::put(const std::string& key, const std::string& value, const std::string& note) {
  for (Entry& e : e_)
    if (e.key == key) {
      e.value = value;
      e.note = note;
      return;
    }
  e_.push_back({key, value, note});
}
void ParamRecord::put(const std::string& key, const char* value, const std::string& note) {
  put(key, std::string(value), note);
}
void ParamRecord::put(const std::string& key, double value, const std::string& note) {
  put(key, param_format(value), note);
}
void ParamRecord::put(const std::string& key, int value, const std::string& note) {
  put(key, std::to_string(value), note);
}
void ParamRecord::put(const std::string& key, long long value, const std::string& note) {
  put(key, std::to_string(value), note);
}
void ParamRecord::put(const std::string& key, bool value, const std::string& note) {
  put(key, std::string(value ? "1" : "0"), note);
}

std::vector<std::string> ParamRecord::keys() const {
  std::vector<std::string> k;
  for (const Entry& e : e_)
    if (e.key.rfind("derived.", 0) != 0) k.push_back(e.key);
  return k;
}

// the Config field of the same name as the key
#define RADRAY_REC(field) r.put(#field, c.field)

void record_rt_method_params(ParamRecord& r, const Config& c) {
  r.put("rt_method", rt_method_name(c.rt_method));
  RADRAY_REC(moment_nsub);
  RADRAY_REC(moment_order);
  RADRAY_REC(moment_inject);
  r.put("otvet_tensor", c.otvet_tensor == 0 ? "auto" : c.otvet_tensor == 1 ? "direct" : "fft");
  // recomb_rad.cpp
  r.put("recomb_case", c.recomb_case_A ? "A" : "B");
  RADRAY_REC(recomb_rad);
  RADRAY_REC(recomb_rad_lines);
  RADRAY_REC(recomb_rad_nside);
  RADRAY_REC(recomb_rad_block);
  RADRAY_REC(recomb_rad_cell_onspot);
  RADRAY_REC(recomb_rad_pool);
  // otvet_closure.cpp
  r.put("otvet_closure", c.otvet_closure == 0 ? "thin" : c.otvet_closure == 1 ? "screen" : "cone");
  RADRAY_REC(otvet_split);
  RADRAY_REC(otvet_screen_lambda);
  RADRAY_REC(otvet_cone_nside);
  RADRAY_REC(otvet_cone_coarse);
  RADRAY_REC(otvet_cone_rc);
  RADRAY_REC(otvet_cone_taucap);
  RADRAY_REC(otvet_cone_smax);
  RADRAY_REC(otvet_cone_budget);
  RADRAY_REC(otvet_cone_blend);
  r.put("otvet_background", c.otvet_background == 0 ? "none" : "ga01");
  RADRAY_REC(otvet_background_fix);
}

void record_rt_backend_params(ParamRecord& r, const Config& c) {
  r.put("rt_backend", c.rt_backend == RTBackend::AMReX ? "amrex" : "serial");
  r.put("ray_encoding", c.ray_encoding == RayEncoding::RStruct ? "rstruct" : "float");
  RADRAY_REC(ray_lside_max);
  RADRAY_REC(ray_cap_keep);
  RADRAY_REC(amrex_max_grid_size);
  RADRAY_REC(amrex_ghosts);
  RADRAY_REC(amrex_slab);
  r.put("amrex_moment_stats", c.amrex_moment_stats == 0 ? "exact" : "fixed");
  RADRAY_REC(amrex_moment_fft_threads);
  RADRAY_REC(amrex_slab_planes);
  RADRAY_REC(amrex_split_on_entry);
  RADRAY_REC(rt_level_cells_max);
  static const char* const rule[4] = {"sqrt", "parent", "half", "conserve"};
  r.put("amrex_ghost_rule", rule[c.amrex_ghost_rule & 3]);
  RADRAY_REC(amrex_redist_local);
}

void record_plane_params(ParamRecord& r, const Config& c) {
  RADRAY_REC(plane_parallel);
  r.put("plane_transport", c.plane_transport == 0 ? "rays" : "sweep");
  RADRAY_REC(plane_ndom);
  std::string faces;
  for (int f = 0; f < 6; ++f)
    if ((c.plane_faces >> f) & 1) {
      if (!faces.empty()) faces += ' ';
      faces += (f & 1) ? '-' : '+';
      faces += static_cast<char>('x' + f / 2);
    }
  r.put("plane_faces", faces);
  RADRAY_REC(plane_gamma12);
  RADRAY_REC(plane_z_re);
  RADRAY_REC(plane_alpha);
  RADRAY_REC(plane_nu_max_ry);
  RADRAY_REC(dt_max_myr);
  RADRAY_REC(rt_substeps_max);
  RADRAY_REC(plane_turnon_cfl);
  RADRAY_REC(plane_turnon_temp);
  RADRAY_REC(plane_turnon_courant);
  RADRAY_REC(plane_xray_substeps);
  RADRAY_REC(plane_couple_courant);
  RADRAY_REC(plane_packet_rescale);
  RADRAY_REC(land_outputs);
}

void record_cosmology_params(ParamRecord& r, const Config& c) {
  // real(4)-rounded values (cosmo_params.cpp): the float's shortest form
  // reads back as the same float
  const auto f4 = [](double x) {
    char buf[64];
    const auto t = std::to_chars(buf, buf + sizeof buf, static_cast<float>(x));
    return std::string(buf, t.ptr);
  };
  r.put("omegam", f4(c.cosmo.omegam));
  r.put("omegab", f4(c.cosmo.omegab));
  r.put("hubble0", f4(c.cosmo.hubble0));
  r.put("sigma8", f4(c.cosmo.sigma8));
  r.put("ns", f4(c.cosmo.ns));
  RADRAY_REC(T_max);
  RADRAY_REC(T_max_low_z);
  RADRAY_REC(T_min);
  RADRAY_REC(z_floor);
  RADRAY_REC(rt_carry_debt_max);
  RADRAY_REC(rt_light_diag);
}

void record_pm_backend_params(ParamRecord& r, const Config& c) {
  r.put("pm_backend", c.pm_backend == PMBackend::AMReX ? "amrex" : "serial");
  RADRAY_REC(amrex_pm_max_grid_size);
  r.put("amrex_pm_fft", c.amrex_pm_fft == 0 ? "pencil" : "amrex");
  r.put("amrex_pk", c.amrex_pk == 0 ? "host" : "level");
  RADRAY_REC(pm_gas_levels);
  RADRAY_REC(pm_level_solve);
  RADRAY_REC(pm_mlmg_iters);
  RADRAY_REC(pm_mlmg_tol);
  RADRAY_REC(pm_mlmg_bottom_sweeps);
  RADRAY_REC(pm_mlmg_bottom_scale);
  RADRAY_REC(pm_level_subcycle);
  RADRAY_REC(pm_level_regions);
  RADRAY_REC(pm_mlmg_verbose);
  RADRAY_REC(zoom_levels);
  RADRAY_REC(zoom_tag);
  RADRAY_REC(zoom_density_tag);
  RADRAY_REC(zoom_gas_ics);
  RADRAY_REC(zoom_density_level);
  RADRAY_REC(zoom_tag_trim);
}

void record_amrex_state_params(ParamRecord& r, const Config& c) {
  RADRAY_REC(amrex_state);
  RADRAY_REC(amrex_balance);
  RADRAY_REC(amrex_balance_ray_weight);
  RADRAY_REC(amrex_balance_min_gain);
  r.put("amrex_balance_method", c.amrex_balance_method == 0 ? "sfc" : "knapsack");
}

void record_hydro_scheme_params(ParamRecord& r, const Config& c) {
  r.put("hydro_scheme", c.hydro_scheme == HydroScheme::Unsplit ? "unsplit" : "legacy");
  r.put("hydro_recon", c.hydro_ppm ? "ppm" : "plm");
  RADRAY_REC(unsplit_cfl);
  RADRAY_REC(dual_energy);
  RADRAY_REC(dual_eta1);
  RADRAY_REC(dual_eta2);
  RADRAY_REC(dual_nb_radius);
  RADRAY_REC(dual_reset_rule);
  RADRAY_REC(floor_rho_reset);
  RADRAY_REC(dual_eta2_local);
  RADRAY_REC(dual_p_old);
  RADRAY_REC(dual_e_self);
  RADRAY_REC(dual_eta1_local);
}

void record_hydro_backend_params(ParamRecord& r, const Config& c) {
  r.put("hydro_backend", c.hydro_backend == HydroBackend::AMReX ? "amrex" : "serial");
  RADRAY_REC(amrex_hydro_max_grid_size);
  RADRAY_REC(amrex_max_level);
  RADRAY_REC(amrex_refine_mass);
  RADRAY_REC(amrex_regrid_every);
  RADRAY_REC(amrex_fine_max_grid_size);
  RADRAY_REC(amrex_blocking_factor);
  RADRAY_REC(amrex_n_error_buf);
  RADRAY_REC(amrex_grid_eff);
  // the one list of boxes, under the key that gave it (empty: no box)
  std::string boxes;
  for (int q = 0; q < c.amrex_refine_nchain; ++q) {
    if (q) boxes += ';';
    for (int m = 0; m < 6 * c.amrex_refine_nbox; ++m)
      boxes += (m ? "," : "") + std::to_string(c.amrex_refine_box[q * 6 * c.amrex_refine_nbox + m]);
  }
  if (c.amrex_refine_nbox == 0) boxes.clear();
  r.put("amrex_refine_box", c.amrex_refine_box_fine ? std::string() : boxes);
  r.put("amrex_refine_box_fine", c.amrex_refine_box_fine ? boxes : std::string());
  RADRAY_REC(sf_overdensity);
  RADRAY_REC(sf_efficiency);
  RADRAY_REC(sf_max_fraction);
}

#undef RADRAY_REC

bool write_effective_params(const std::string& path, const std::vector<std::string>& header,
                            const ParamRecord& r, const ParamOrigins& o) {
  std::ofstream f(path);
  if (!f) return false;
  for (const std::string& h : header) f << "# " << h << "\n";
  f << "# key = value  # origin: default, params.txt, --set, or a note (derived: resolved from other keys)\n";
  bool derived = false;
  for (const ParamRecord::Entry& e : r.entries()) {
    const bool d = e.key.rfind("derived.", 0) == 0;
    if (d && !derived) f << "# derived quantities (not parameters)\n";
    derived = derived || d;
    const auto it = o.origin.find(e.key);
    const std::string origin = d ? std::string() : it != o.origin.end() ? it->second : e.note.empty() ? "default" : e.note;
    f << e.key << " = " << e.value;
    if (!origin.empty()) f << "  # " << origin;
    f << "\n";
  }
  if (!derived) f << "# derived quantities (not parameters)\n";
  for (const auto& b : build_info()) f << "derived." << b.first << " = " << b.second << "\n";
  f.flush();
  f.close();
  return !f.fail();
}

}  // namespace radray
