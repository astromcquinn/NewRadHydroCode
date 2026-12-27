// A failed output write (disk full, quota exceeded, a directory that is
// gone) is reported and counted, and the run goes on
// (report_output_write_failure, io.hpp; docs/production_run.md section 12).
// /dev/full opens but fails every write with ENOSPC, the quota-full case of
// 2026-11-11 (empty snapshot and movie files written without a word). A good
// write is not counted. Checked here: binary fields, text files whose small
// content only fails at the flush or the close, files that cannot be opened,
// a regular file that fails half-way (removed, so that no file that looks
// complete is left), the logs that stay open, the failure file, the summary
// and its count, the strict mode, and the lost outputs of an earlier leg.
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/resource.h>
#include <sys/wait.h>

#include "check.hpp"
#include "radray/io.hpp"

using namespace radray;
namespace fs = std::filesystem;

namespace {
std::vector<std::string> lines_of(const std::string& path) {
  std::vector<std::string> v;
  std::ifstream in(path);
  for (std::string l; std::getline(in, l);)
    if (!l.empty() && l[0] != '#') v.push_back(l);
  return v;
}
}  // namespace

int main(int argc, char** argv) {
  // the child of the earlier-leg check below: a leg that loses nothing in a
  // run directory whose failure file lists an earlier leg's lost outputs
  if (argc == 3 && std::string(argv[1]) == "--leg") {
    set_output_failure_file(argv[2]);
    return output_failure_summary("test_output_write") > 0 ? kExitOutputLost : 0;
  }

  const std::vector<float> v(1 << 20, 1.0f);  // 4 MB: more than any stream buffer
  const fs::path dir = fs::temp_directory_path() / ("radray_test_output_write." + std::to_string(::getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const std::string ffile = (dir / "OUTPUT_FAILURES.txt").string();
  set_output_failure_file(ffile);

  // a good write: not counted, no failure file
  const std::string tmp = (dir / "good.bin").string();
  write_raw_f32(tmp, v);
  CHECK(output_write_failures() == 0);
  CHECK(fs::file_size(tmp) == v.size() * sizeof(float));
  CHECK(output_failure_summary("test_output_write") == 0);
  CHECK(!fs::exists(ffile));
  long long nfail = 0;

  // a file that cannot be opened (its directory is a regular file): counted,
  // not thrown, and nothing is left; the same for a directory
  const std::string under = tmp + "/x.bin";
  bool threw = false;
  try {
    write_raw_f32(under, v);
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(!threw);
  CHECK(output_write_failures() == ++nfail);
  CHECK(!finish_output(static_cast<std::FILE*>(nullptr), under));  // a failed fopen
  CHECK(output_write_failures() == ++nfail);
  CHECK(!output_mkdir(tmp + "/sub"));
  CHECK(output_write_failures() == ++nfail);
  CHECK(output_mkdir((dir / "a" / "b").string()) && fs::is_directory(dir / "a" / "b"));
  CHECK(output_write_failures() == nfail);
  {
    const std::vector<std::string> want = {under, tmp + "/sub"};  // distinct paths, in order
    CHECK(output_failed_paths() == want);
    CHECK(lines_of(ffile) == want);  // written at once, not only at the end
  }

  // a regular file that fails half-way (the file size limit stands in for a
  // full disk): reported, and the incomplete file is removed
  {
    struct rlimit old {};
    ::getrlimit(RLIMIT_FSIZE, &old);
    std::signal(SIGXFSZ, SIG_IGN);
    struct rlimit lim = old;
    lim.rlim_cur = 1 << 20;  // 1 MB of the 4 MB
    const std::string half = (dir / "half.bin").string();
    if (::setrlimit(RLIMIT_FSIZE, &lim) == 0) {
      write_raw_f32(half, v);
      ::setrlimit(RLIMIT_FSIZE, &old);
      CHECK(output_write_failures() == ++nfail);
      CHECK(!fs::exists(half));
      // the text files too: stats.txt-like content larger than the limit
      lim.rlim_cur = 4096;
      ::setrlimit(RLIMIT_FSIZE, &lim);
      const std::string txt = (dir / "half.txt").string();
      std::FILE* fp = std::fopen(txt.c_str(), "w");
      CHECK(fp != nullptr);
      for (int i = 0; fp && i < 2000; ++i) std::fprintf(fp, "key_%d = %.17g\n", i, 1.0 / 3.0);
      const bool ok = finish_output(fp, txt);
      ::setrlimit(RLIMIT_FSIZE, &old);
      CHECK(!ok);
      CHECK(output_write_failures() == ++nfail);
      CHECK(!fs::exists(txt));
    } else {
      std::printf("setrlimit(RLIMIT_FSIZE) failed: the partial-file case is skipped\n");
    }
    std::signal(SIGXFSZ, SIG_DFL);
  }

  if (!fs::exists("/dev/full")) {
    std::printf("no /dev/full: the device cases are skipped\n");
    fs::remove_all(dir);
    TEST_MAIN_END();
  }

  // a binary field on a full device: counted, not thrown; the device stays
  threw = false;
  try {
    write_raw_f32("/dev/full", v);
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(!threw);
  CHECK(output_write_failures() == ++nfail);
  write_raw_f32("/dev/full", v);
  CHECK(output_write_failures() == ++nfail);
  CHECK(fs::exists("/dev/full"));
  // through a link, as the driver test does: the link is not removed
  const std::string link = (dir / "link.bin").string();
  fs::create_symlink("/dev/full", link);
  write_raw_f32(link, v);
  CHECK(output_write_failures() == ++nfail);
  CHECK(fs::is_symlink(link));

  // a small text file (stats.txt): every fprintf succeeds into the buffer,
  // the failure shows only at the flush or the close
  {
    std::FILE* fp = std::fopen("/dev/full", "w");
    CHECK(fp != nullptr);
    if (fp) {
      CHECK(std::fprintf(fp, "istep = %d\nredshift = %.17g\n", 1, 9.5) > 0);
      CHECK(std::ferror(fp) == 0);  // nothing has reached the device yet
      CHECK(!finish_output(fp, "/dev/full"));
      CHECK(output_write_failures() == ++nfail);
    }
    std::ofstream f("/dev/full");
    f << "nstar = 0\n";
    CHECK(!f.fail());
    CHECK(!finish_output(f, "/dev/full"));
    CHECK(output_write_failures() == ++nfail);
    // and the good case of both
    const std::string t1 = (dir / "ok1.txt").string(), t2 = (dir / "ok2.txt").string();
    fp = std::fopen(t1.c_str(), "w");
    std::fprintf(fp, "a = 1\n");
    CHECK(finish_output(fp, t1));
    std::ofstream g(t2);
    g << "a = 1\n";
    CHECK(finish_output(g, t2));
    CHECK(fs::file_size(t1) == 6 && fs::file_size(t2) == 6);
    CHECK(output_write_failures() == nfail);
  }

  // a log that stays open: a failed line is reported at the check, and the
  // stream is cleared, so that the next line is tried (and reported) again
  {
    std::ofstream log("/dev/full");
    check_output_log(log, "/dev/full");
    CHECK(output_write_failures() == nfail);  // nothing written yet
    for (int n = 0; n < 2; ++n) {
      log << "step " << n << "\n" << std::flush;
      CHECK(log.fail());
      check_output_log(log, "/dev/full");
      CHECK(!log.fail());
      CHECK(output_write_failures() == ++nfail);
    }
  }

  // the failure file: each distinct path once, in the order of the first
  // failure; the summary returns the count
  {
    const std::vector<std::string> want = {under, tmp + "/sub", (dir / "half.bin").string(),
                                           (dir / "half.txt").string(), "/dev/full", link};
    CHECK(output_failed_paths() == want);
    CHECK(lines_of(ffile) == want);
    CHECK(output_failure_summary("test_output_write") == nfail);
    CHECK(lines_of(ffile) == want);  // the summary adds nothing twice
  }

  // a file that cannot be opened is reported but not removed: it was not
  // touched (here the complete good.bin, "opened" as a failed stream)
  {
    std::ofstream closed;
    CHECK(!finish_output(closed, tmp));
    CHECK(!finish_output(static_cast<std::FILE*>(nullptr), tmp));
    nfail += 2;
    CHECK(output_write_failures() == nfail);
    CHECK(fs::file_size(tmp) == v.size() * sizeof(float));
  }

  // a later leg of the same run directory that loses nothing still ends
  // with the lost-output code, because the list of the earlier leg stands;
  // without a list it ends with 0
  {
    const std::string self = argv[0];
    int st = std::system(("'" + self + "' --leg '" + ffile + "' 2>/dev/null").c_str());
    CHECK(WIFEXITED(st) && WEXITSTATUS(st) == kExitOutputLost);
    st = std::system(("'" + self + "' --leg '" + (dir / "none.txt").string() + "'").c_str());
    CHECK(WIFEXITED(st) && WEXITSTATUS(st) == 0);
  }

  // strict mode: the first failed write throws (the drivers end with exit
  // code 1), after it was counted and listed
  set_strict_output(true);
  threw = false;
  try {
    write_raw_f32("/dev/full", v);
  } catch (const OutputWriteError&) {
    threw = true;
  }
  CHECK(threw);
  CHECK(output_write_failures() == ++nfail);
  threw = false;
  try {
    std::FILE* fp = std::fopen("/dev/full", "w");
    std::fprintf(fp, "x = 1\n");
    finish_output(fp, "/dev/full");
  } catch (const OutputWriteError&) {
    threw = true;
  }
  CHECK(threw);
  set_strict_output(false);
  write_raw_f32(tmp, v);  // and a good write still is one
  CHECK(fs::file_size(tmp) == v.size() * sizeof(float));

  fs::remove_all(dir);
  TEST_MAIN_END();
}
