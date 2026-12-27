// The files of a checkpoint (checkpoint.hpp, "Publication"): the numbered
// names and restart_keep's cleanup past step 9999, and the publication of a
// checkpoint file with its levels directory, interrupted at each point,
// with stand-in files (no simulation, no AMReX).
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include <unistd.h>

#include "radray/checkpoint.hpp"

namespace fs = std::filesystem;
using namespace radray;

static int nfail = 0;
#define CHECK(c)                                                    \
  do {                                                              \
    if (!(c)) {                                                     \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #c);      \
      ++nfail;                                                      \
    }                                                               \
  } while (0)

static void put(const std::string& fn, const std::string& text) {
  fs::create_directories(fs::path(fn).parent_path());
  std::ofstream(fn, std::ios::binary) << text;
}
static std::string get(const std::string& fn) {
  std::ifstream f(fn, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(f), {});
}
template <class F>
static bool throws(F&& f, const std::string& text) {
  try {
    f();
  } catch (const std::exception& e) {
    if (std::string(e.what()).find(text) != std::string::npos) return true;
    std::printf("  (threw \"%s\", expected \"%s\")\n", e.what(), text.c_str());
    return false;
  }
  return false;
}

// What a writer does up to the commit: <ck>.tmp and a committed <ck>.amr.tmp
static void stage(const std::string& ck, const std::string& gen) {
  put(ck + ".tmp", "main " + gen);
  checkpoint_levels_begin(ck);
  const std::string d = checkpoint_levels_tmp(ck);
  put(d + "/Header", "levels " + gen);
  put(d + "/Level_1_U_D_00000", std::string(100, 'x') + gen);
  checkpoint_sync_tree(d);
  checkpoint_levels_commit(ck);
}

int main() {
  const std::string root = (fs::temp_directory_path() / ("radray_ckfiles_" + std::to_string(::getpid()))).string();
  fs::remove_all(root);

  // ---- the numbered names ------------------------------------------------------
  CHECK(checkpoint_name_step("checkpoint_0000.bin") == 0);
  CHECK(checkpoint_name_step("checkpoint_0001.bin") == 1);
  CHECK(checkpoint_name_step("checkpoint_9999.bin") == 9999);
  CHECK(checkpoint_name_step("checkpoint_10000.bin") == 10000);
  CHECK(checkpoint_name_step("checkpoint_10001.bin") == 10001);
  CHECK(checkpoint_name_step("checkpoint_123456789.bin") == 123456789);
  for (const char* no : {"checkpoint.bin", "checkpoint_.bin", "checkpoint_001.bin", "checkpoint_00001.bin",
                         "checkpoint_010000.bin", "checkpoint_0001.bin.tmp", "checkpoint_0001.bin.amr",
                         "checkpoint_0001.bak", "checkpoint_abcd.bin", "checkpoint_-001.bin", "checkpoint_ 001.bin",
                         "checkpoint_1e03.bin", "xcheckpoint_0001.bin", "checkpoint_0001.binx", "",
                         "checkpoint_99999999999999999999999.bin"})
    CHECK(checkpoint_name_step(no) == -1);

  // ---- restart_keep's cleanup --------------------------------------------------
  {
    const std::string d = root + "/keep";
    for (int n : {9998, 9999, 10000, 10001, 7}) {
      char name[64];
      std::snprintf(name, sizeof name, "/checkpoint_%04d.bin", n);
      put(d + name, "ck");
      put(d + name + ".amr/Header", "lev");
    }
    put(d + "/checkpoint_9998.bin.tmp", "half");                 // an interrupted rewrite
    put(d + "/checkpoint_9998.bin.amr.tmp/Header", "half");
    // not numbered checkpoints
    for (const char* o : {"/checkpoint.bin", "/checkpoint.bin.amr/Header", "/notes.txt", "/checkpoint_00012.bin",
                          "/checkpoint_123.bin", "/checkpoint_abcd.bin", "/checkpoint_10000.bin.bak",
                          "/checkpoint_0003.bin/inside"})         // (a directory of that name)
      put(d + o, "other");
    const auto gone = prune_checkpoints(d, 2);
    CHECK(gone.size() == 3);  // 7, 9998, 9999: by number, not by name
    for (const char* x : {"/checkpoint_0007.bin", "/checkpoint_0007.bin.amr", "/checkpoint_9998.bin",
                          "/checkpoint_9998.bin.amr", "/checkpoint_9998.bin.tmp", "/checkpoint_9998.bin.amr.tmp",
                          "/checkpoint_9999.bin", "/checkpoint_9999.bin.amr"})
      CHECK(!fs::exists(d + x));
    for (const char* x : {"/checkpoint_10000.bin", "/checkpoint_10000.bin.amr/Header", "/checkpoint_10001.bin",
                          "/checkpoint_10001.bin.amr/Header"})
      CHECK(fs::exists(d + x));
    for (const char* o : {"/checkpoint.bin", "/checkpoint.bin.amr/Header", "/notes.txt", "/checkpoint_00012.bin",
                          "/checkpoint_123.bin", "/checkpoint_abcd.bin", "/checkpoint_10000.bin.bak",
                          "/checkpoint_0003.bin/inside"})
      CHECK(get(d + o) == "other");
    CHECK(prune_checkpoints(d, 2).empty());
    CHECK(prune_checkpoints(d, 5).empty());
    CHECK(prune_checkpoints(d, 1).size() == 1 && !fs::exists(d + "/checkpoint_10000.bin") &&
          !fs::exists(d + "/checkpoint_10000.bin.amr") && fs::exists(d + "/checkpoint_10001.bin"));
  }

  // ---- publication ---------------------------------------------------------------
  {
    const std::string ck = root + "/pub/checkpoint.bin", amr = ck + ".amr", tmp = ck + ".amr.tmp";
    std::string note;
    // no levels: the file alone; a checkpoint without a directory has none
    put(ck + ".tmp", "main 0");
    publish_checkpoint(ck, false);
    CHECK(get(ck) == "main 0" && !fs::exists(ck + ".tmp"));
    CHECK(checkpoint_levels_dir(ck, &note).empty() && note.empty());

    // generation 1, complete
    stage(ck, "1");
    CHECK(get(ck) == "main 0");                         // nothing published yet
    CHECK(checkpoint_levels_dir(ck, &note).empty());    // (the staged directory is another file's)
    CHECK(note.find("ignoring") != std::string::npos);
    publish_checkpoint(ck, true);
    CHECK(get(ck) == "main 1" && get(amr + "/Header") == "levels 1" && !fs::exists(tmp) && !fs::exists(ck + ".tmp"));
    CHECK(checkpoint_levels_dir(ck, &note) == amr && note.empty());

    // generation 2 interrupted before the rename: generation 1 is whole
    stage(ck, "2");
    CHECK(get(ck) == "main 1" && checkpoint_levels_dir(ck) == amr && get(amr + "/Header") == "levels 1");
    // ... and the next write starts over (the staged directory is dropped)
    stage(ck, "2");
    // interrupted right after the rename of the file: the levels are still
    // called .amr.tmp, the old directory is still there
    fs::rename(ck + ".tmp", ck);
    CHECK(checkpoint_levels_dir(ck, &note) == tmp && note.find("interrupted") != std::string::npos);
    // the same after the old directory is gone
    fs::remove_all(amr);
    CHECK(checkpoint_levels_dir(ck) == tmp);
    // the next write first completes that publication: the directory of the
    // newest complete checkpoint must not be lost while the next is written
    put(ck + ".tmp", "main 3");
    checkpoint_levels_begin(ck);
    CHECK(get(amr + "/Header") == "levels 2" && !fs::exists(tmp) && checkpoint_levels_dir(ck, &note) == amr &&
          note.empty());
    stage(ck, "3");
    CHECK(get(ck) == "main 2" && checkpoint_levels_dir(ck) == amr);
    publish_checkpoint(ck, true);
    CHECK(get(ck) == "main 3" && get(amr + "/Header") == "levels 3" && checkpoint_levels_dir(ck) == amr);

    // the same for another checkpoint of the directory (a numbered one,
    // which is not written again): its levels get their name
    {
      const std::string other = root + "/pub/checkpoint_0007.bin";
      stage(other, "7");
      fs::rename(other + ".tmp", other);
      CHECK(checkpoint_levels_dir(other) == other + ".amr.tmp");
      const std::string half = root + "/pub/checkpoint_0008.bin";  // one that did not reach its rename
      stage(half, "8");  // (the next write in the directory, of any name)
      CHECK(checkpoint_levels_dir(other) == other + ".amr");
      stage(ck, "3b");
      CHECK(checkpoint_levels_dir(other) == other + ".amr" && !fs::exists(other + ".amr.tmp") &&
            get(other + ".amr/Header") == "levels 7");
      CHECK(fs::exists(half + ".amr.tmp") && fs::exists(half + ".tmp"));  // not this write's to remove
      CHECK(get(ck) == "main 3" && checkpoint_levels_dir(ck) == amr);
      fs::remove(ck + ".tmp");
      fs::remove_all(tmp);
    }

    // a file with the directory of another generation: refused
    put(ck, "main 4");  // (what a writer that renamed the file first, and was then interrupted, left)
    CHECK(throws([&] { checkpoint_levels_dir(ck); }, "belongs to another checkpoint file"));
    put(ck, "main 3");
    CHECK(checkpoint_levels_dir(ck) == amr);
    // same size, other content
    put(ck, "main 5");
    CHECK(throws([&] { checkpoint_levels_dir(ck); }, "belongs to another checkpoint file"));
    put(ck, "main 3");

    // a directory that lacks a file or holds a shortened one: refused
    const std::string data = amr + "/Level_1_U_D_00000", saved = get(data);
    fs::resize_file(data, 50);
    CHECK(throws([&] { checkpoint_levels_dir(ck); }, "is incomplete"));
    fs::remove(data);
    CHECK(throws([&] { checkpoint_levels_dir(ck); }, "is missing"));
    put(data, saved);
    CHECK(checkpoint_levels_dir(ck) == amr);
    // a Commit record cut short matches nothing
    const std::string commit = get(amr + "/Commit");
    put(amr + "/Commit", commit.substr(0, commit.size() / 2));
    CHECK(throws([&] { checkpoint_levels_dir(ck); }, "belongs to another checkpoint file"));
    // no Commit record: a directory written before the record existed
    fs::remove(amr + "/Commit");
    CHECK(checkpoint_levels_dir(ck, &note) == amr && note.find("no Commit record") != std::string::npos);
    put(amr + "/Commit", commit);

    // publishing without a commit of this file is refused, and nothing changes
    put(ck + ".tmp", "main 6");
    put(tmp + "/Header", "levels 6");
    CHECK(throws([&] { publish_checkpoint(ck, true); }, "no Commit record"));
    CHECK(get(ck) == "main 3" && checkpoint_levels_dir(ck) == amr);
    // a later checkpoint without levels drops the stale directories
    publish_checkpoint(ck, false);
    CHECK(get(ck) == "main 6" && !fs::exists(amr) && !fs::exists(tmp) && checkpoint_levels_dir(ck).empty());
    // a missing temporary file: the rename fails loudly
    CHECK(throws([&] { publish_checkpoint(ck, false); }, "cannot rename"));

    // a large file: the identity covers the head, the tail and the size
    {
      std::string big(300000, 'a');
      put(ck, big);
      put(ck + ".tmp", big);
      checkpoint_levels_begin(ck);
      put(tmp + "/Header", "levels big");
      checkpoint_levels_commit(ck);
      publish_checkpoint(ck, true);
      CHECK(checkpoint_levels_dir(ck) == amr);
      big[299999] = 'b';  // the last byte
      put(ck, big);
      CHECK(throws([&] { checkpoint_levels_dir(ck); }, "belongs to another"));
      big[299999] = 'a';
      big[10] = 'b';      // in the head
      put(ck, big);
      CHECK(throws([&] { checkpoint_levels_dir(ck); }, "belongs to another"));
      big[10] = 'a';
      put(ck, big + "a");  // one byte longer
      CHECK(throws([&] { checkpoint_levels_dir(ck); }, "belongs to another"));
      put(ck, big);
      CHECK(checkpoint_levels_dir(ck) == amr);
    }
  }

  fs::remove_all(root);
  std::printf(nfail ? "%d checks FAILED\n" : "checkpoint files: all checks passed\n", nfail);
  return nfail ? 1 : 0;
}
