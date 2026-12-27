// Strict parameter numbers, the unknown-key message and the record of the
// effective parameters (params.hpp, docs/production_run.md section 11); the
// RT driver's set_param / read_params (io.hpp) on top of them.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "radray/io.hpp"
#include "radray/params.hpp"

using namespace radray;

namespace {

template <class F>
bool throws(F f) {
  try {
    f();
  } catch (const std::runtime_error&) {
    return true;
  }
  return false;
}

bool bad_int(const char* v) {
  return throws([&] { param_int("k", v); });
}
bool bad_double(const char* v) {
  return throws([&] { param_double("k", v); });
}
bool has(const std::vector<std::string>& v, const std::string& k) {
  for (const std::string& x : v)
    if (x == k) return true;
  return false;
}

}  // namespace

int main() {
  // integers: the whole value, base 10, no fraction and no exponent
  CHECK(param_int("k", "32") == 32);
  CHECK(param_int("k", " -1 ") == -1);
  CHECK(param_int("k", "+7") == 7);
  CHECK(param_ll("k", "2200000000") == 2200000000LL);
  for (const char* v : {"", " ", "3.7", "3.0", "1e3", "2d0", "3x", "x3", "1 2", "0x10", "nan", "--1",
                        "99999999999999999999"})
    CHECK(bad_int(v));
  CHECK(bad_int("2200000000"));  // beyond int

  // reals: C and Fortran forms, the whole value, finite
  CHECK(param_double("k", "0.3") == 0.3);
  CHECK(param_double("k", " 3e-1 ") == 0.3);
  CHECK(param_double("k", "3d-1") == 0.3);
  CHECK(param_double("k", "3D-1") == 0.3);
  CHECK(param_double("k", "3.D-1") == 0.3);
  CHECK(param_double("k", "+.3") == 0.3);
  CHECK(param_double("k", "1d0") == 1.0);
  CHECK(param_double("k", "-1.5E+2") == -150.0);
  CHECK(param_double("k", "1D3") == 1000.0);
  CHECK(param_double("k", "7") == 7.0);
  for (const char* v : {"", " ", "0.3extra", "0.3 0.4", "1e", "1d", "d3", "abc", "nan", "NaN", "inf", "-inf",
                        "infinity", "1e999", "1d999", "0.3,", "1.2.3", "3d-1d"})
    CHECK(bad_double(v));
  // the message names the key and the value
  try {
    param_double("c_reduced", "0.3extra");
    CHECK(false);
  } catch (const std::runtime_error& e) {
    const std::string m = e.what();
    CHECK(m.find("c_reduced") != std::string::npos);
    CHECK(m.find("0.3extra") != std::string::npos);
  }

  // key = value
  std::string k, v;
  CHECK(split_key_value(" c_reduced = 0.3 ", k, v) && k == "c_reduced" && v == "0.3");
  CHECK(split_key_value("zdata1=30 20", k, v) && k == "zdata1" && v == "30 20");
  CHECK(split_key_value("ics=", k, v) && k == "ics" && v.empty());
  CHECK(!split_key_value("no equal sign", k, v));
  CHECK(!split_key_value(" = 3", k, v));

  // the shortest form reads back exactly
  for (double x : {0.3, 1e-4, 1.0 / 3.0, 200.0, static_cast<double>(0.1f), 8.0e27, -1.0, 0.0})
    CHECK(param_double("k", param_format(x)) == x);
  CHECK(param_format(0.3) == "0.3");
  CHECK(param_format(std::vector<double>{30, 20.5}) == "30 20.5");

  // set_param: recognised or not; nothing is set for an unknown key
  ProblemParams p;
  CHECK(set_param(p, "legacy_physics", "0") && p.legacy_physics == 0);
  CHECK(!set_param(p, "legacy_phyics", "1") && p.legacy_physics == 0);
  CHECK(set_param(p, " c_reduced ", " 3D-1 ") && p.c_reduced == 0.3);
  CHECK(set_param(p, "T_min", "1d2") && p.rtm.T_min == 100.0);       // a group's key (cosmology)
  CHECK(set_param(p, "moment_nsub", "5") && p.rtm.moment_nsub == 5);  // (the RT method)
  CHECK(set_param(p, "rt_method", "m1"));
  CHECK(set_param(p, "ray_dump_dir", "/some/dir") && p.ray_dump_dir == "/some/dir");
  CHECK(throws([&] { set_param(p, "c_reduced", "0.3extra"); }));
  CHECK(throws([&] { set_param(p, "c_reduced", ""); }));
  CHECK(throws([&] { set_param(p, "c_reduced", "nan"); }));
  CHECK(throws([&] { set_param(p, "c_reduced", "inf"); }));
  CHECK(throws([&] { set_param(p, "N", "16.9"); }));
  CHECK(throws([&] { set_param(p, "N", "0"); }));
  CHECK(throws([&] { set_param(p, "N", "32d0"); }));
  CHECK(throws([&] { set_param(p, "nsteps", "-1"); }));
  CHECK(throws([&] { set_param(p, "moment_nsub", "4.5"); }));
  CHECK(throws([&] { set_param(p, "T_min", "1e2K"); }));
  CHECK(throws([&] { set_param(p, "omegam", "nan"); }));
  CHECK(throws([&] { set_param(p, "omegam", "0.3x"); }));
  CHECK(throws([&] { set_param(p, "plane_gamma12", "inf"); }));
  CHECK(p.c_reduced == 0.3);  // a refused number sets nothing
  CHECK(throws([&] { set_param(p, "c_reduced", "0"); }));  // (a range check)

  // the known keys are those of the record of the defaults; each one is
  // recognised with its own default value (empty strings apart)
  const ParamRecord def = record_params(ProblemParams());
  const std::vector<std::string> known = def.keys();
  CHECK(has(known, "legacy_physics") && has(known, "rt_method") && has(known, "omegam") &&
        has(known, "plane_faces") && has(known, "amrex_max_grid_size") && has(known, "recomb_case"));
  for (const ParamRecord::Entry& e : def.entries()) {
    ProblemParams q;
    if (e.value.empty()) continue;
    bool ok = false;
    try {
      ok = set_param(q, e.key, e.value);
    } catch (const std::exception& ex) {
      std::fprintf(stderr, "default %s = %s is refused: %s\n", e.key.c_str(), e.value.c_str(), ex.what());
    }
    CHECK(ok);
    if (!ok) continue;
    // and gives the default record again
    const ParamRecord again = record_params(q);
    for (std::size_t i = 0; i < def.entries().size(); ++i) {
      const bool same = again.entries()[i].value == def.entries()[i].value;
      if (!same)
        std::fprintf(stderr, "%s = %s changed %s: %s -> %s\n", e.key.c_str(), e.value.c_str(),
                     def.entries()[i].key.c_str(), def.entries()[i].value.c_str(), again.entries()[i].value.c_str());
      CHECK(same);
    }
  }

  // the unknown-key message
  std::string m = unknown_param_message("legacy_phyics", known);
  CHECK(m.find("'legacy_phyics'") != std::string::npos);
  CHECK(m.find("did you mean legacy_physics") != std::string::npos);
  m = unknown_param_message("zzzzzzzzzzzz", known);
  CHECK(m.find("did you mean") == std::string::npos);

  // read_params: the origins and the unknown keys of the file
  const std::string dir = (std::filesystem::temp_directory_path() / "radray_test_params").string();
  std::filesystem::create_directories(dir);
  const std::string path = dir + "/params.txt";
  {
    std::ofstream f(path);
    f << "# a comment\nN = 16   # trailing comment\nc_reduced = 2.5d-1\nlegacy_phyics = 0\n\nnot a key line\n";
  }
  ParamOrigins o;
  const ProblemParams r = read_params(path, &o);
  CHECK(r.N == 16 && r.c_reduced == 0.25 && r.legacy_physics == 1);
  CHECK(o.origin.count("N") == 1 && o.origin.at("N") == "params.txt");
  CHECK(o.unknown_file.size() == 1 && o.unknown_file[0] == "legacy_phyics");
  CHECK(!throws([&] { report_unknown_file_keys("test", path, ParamOrigins(), known, true); }));
  CHECK(throws([&] { report_unknown_file_keys("test", path, o, known, true); }));
  CHECK(!throws([&] { report_unknown_file_keys("test (this warning is expected)", path, o, known, false); }));
  CHECK(read_params(path).N == 16);  // without the origins: as before, permissive
  {
    std::ofstream f(path);
    f << "N = 16 cells\n";
  }
  CHECK(throws([&] { read_params(path); }));

  // the record: put replaces, the derived entries are not keys, the file
  ParamRecord rec = record_params(r);
  rec.put("derived.Nray_max", 123LL);
  CHECK(!has(rec.keys(), "derived.Nray_max"));
  o.origin["c_reduced"] = "--set";
  const std::string pe = dir + "/params_effective.txt";
  CHECK(write_effective_params(pe, {"test"}, rec, o));
  {
    std::ifstream f(pe);
    std::string line, all;
    while (std::getline(f, line)) all += line + "\n";
    CHECK(all.find("\nN = 16  # params.txt\n") != std::string::npos);
    CHECK(all.find("\nc_reduced = 0.25  # --set\n") != std::string::npos);
    CHECK(all.find("\nlegacy_physics = 1  # default\n") != std::string::npos);
    CHECK(all.find("\nphoton_conserve = 0  # derived: follows legacy_physics\n") != std::string::npos);
    CHECK(all.find("\nderived.Nray_max = 123\n") != std::string::npos);
    CHECK(all.find("legacy_phyics") == std::string::npos);
  }
  // the record is itself a params.txt of known keys (empty values apart)
  {
    std::ifstream f(pe);
    std::string line;
    ProblemParams q;
    while (std::getline(f, line)) {
      const auto h = line.find('#');
      if (h != std::string::npos) line.resize(h);
      if (!split_key_value(line, k, v) || v.empty() || k.rfind("derived.", 0) == 0) continue;
      CHECK(set_param(q, k, v));
    }
    CHECK(q.N == 16 && q.c_reduced == 0.25);
  }
  CHECK(!write_effective_params(dir + "/no/such/dir/params_effective.txt", {}, rec, o));
  if (std::filesystem::exists("/dev/full")) CHECK(!write_effective_params("/dev/full", {}, rec, o));
  std::filesystem::remove_all(dir);
  TEST_MAIN_END();
}
