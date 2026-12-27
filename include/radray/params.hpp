// Parameter handling shared by the drivers (docs/production_run.md
// section 11): strict parsing of the numbers of params.txt and of
// `--set key=value`, the message for a key that no parser knows, and the
// record of a run's effective parameters (params_effective.txt).
//
// The parsers themselves stay where they are: set_param (io.hpp, rt_driver),
// set_run_param (apps/radhydro.cpp) and the group functions set_*_param of
// the modules, each of which says whether it recognised the key.
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "radray/config.hpp"

namespace radray {

// ---------------------------------------------------------------------------
// Numbers
// ---------------------------------------------------------------------------
// One number that is the whole value. A std::runtime_error naming the key
// for an empty value, trailing characters ("0.3extra", "1 2"), a NaN, an
// infinity or a value out of range. Leading and trailing blanks are allowed.
//   param_int, param_ll: a decimal integer; no fraction and no exponent
//                        ("3.7", "1e3" and "2d0" are errors, not 3, 1 and 2)
//   param_double:        what strtod reads, and Fortran exponents as well
//                        (1d-3, 1D-3, as 1e-3)
int param_int(const std::string& key, const std::string& val);
long long param_ll(const std::string& key, const std::string& val);
double param_double(const std::string& key, const std::string& val);

// "key = value" (a --set argument, a params.txt line without its comment)
// into the trimmed key and value; false without '=' or with an empty key.
bool split_key_value(const std::string& kv, std::string& key, std::string& val);

// ---------------------------------------------------------------------------
// Unknown keys
// ---------------------------------------------------------------------------
// "<driver>: unknown parameter 'legacy_phyics' (did you mean legacy_physics?)":
// the known keys closest to `key` by edit distance, if any is close.
std::string unknown_param_message(const std::string& key, const std::vector<std::string>& known);

// What a driver was given: for each key the origin of its last value
// ("params.txt" or "--set"), and the params.txt keys that no parser of the
// driver recognised. An unknown --set key is an error at once; an unknown
// params.txt key is a warning (report_unknown_file_keys), or an error with
// --strict-params.
struct ParamOrigins {
  std::map<std::string, std::string> origin;
  std::vector<std::string> unknown_file;
};

// The unknown params.txt keys: one warning on stderr listing them all, or,
// with strict, a std::runtime_error. Nothing if there are none.
void report_unknown_file_keys(const std::string& driver, const std::string& path, const ParamOrigins& o,
                              const std::vector<std::string>& known, bool strict);

// ---------------------------------------------------------------------------
// The effective parameters of a run
// ---------------------------------------------------------------------------
// An ordered list of `key = value` entries: every key of a driver with the
// value the run uses (the default, the value given, or the value resolved
// from another key), then derived quantities that are not parameters
// (`derived.<name>`). The keys of a record made from default-constructed
// parameters are also the driver's list of known keys.
class ParamRecord {
 public:
  struct Entry {
    std::string key, value;
    // "" (the origin is "default" unless the user gave the key) or a note
    // such as "derived" for a value resolved from other keys
    std::string note;
  };
  void put(const std::string& key, const std::string& value, const std::string& note = "");
  void put(const std::string& key, const char* value, const std::string& note = "");
  void put(const std::string& key, double value, const std::string& note = "");
  void put(const std::string& key, int value, const std::string& note = "");
  void put(const std::string& key, long long value, const std::string& note = "");
  void put(const std::string& key, bool value, const std::string& note = "");
  const std::vector<Entry>& entries() const { return e_; }
  // the parameter keys (without the derived.* entries)
  std::vector<std::string> keys() const;

 private:
  std::vector<Entry> e_;
};

// The shortest decimal string that reads back as exactly x.
std::string param_format(double x);
// A list as "a b c".
std::string param_format(const std::vector<double>& v);

// The keys of the parameter groups, in the order of their parsers, with the
// values of c: set_rt_method_param (rt_moments, recomb_rad, otvet_closure),
// set_rt_backend_param, set_plane_param, set_cosmology_param,
// set_pm_backend_param, set_amrex_state_param, set_hydro_scheme_param and
// set_hydro_backend_param. A key added to one of those parsers is added
// here too (the test params_effective checks it).
void record_rt_method_params(ParamRecord& r, const Config& c);
void record_rt_backend_params(ParamRecord& r, const Config& c);
void record_plane_params(ParamRecord& r, const Config& c);
void record_cosmology_params(ParamRecord& r, const Config& c);
void record_pm_backend_params(ParamRecord& r, const Config& c);
void record_amrex_state_params(ParamRecord& r, const Config& c);
void record_hydro_scheme_params(ParamRecord& r, const Config& c);
void record_hydro_backend_params(ParamRecord& r, const Config& c);

// Writes the record as `key = value  # origin` lines after the header lines
// (each written as a '#' comment); origin is default, params.txt, --set, or
// the entry's note when the user did not give the key. The file is a valid
// params.txt (the derived.* entries apart). False if the write failed.
bool write_effective_params(const std::string& path, const std::vector<std::string>& header,
                            const ParamRecord& r, const ParamOrigins& o);

}  // namespace radray
