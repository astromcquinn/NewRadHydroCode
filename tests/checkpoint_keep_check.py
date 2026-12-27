#!/usr/bin/env python3
"""restart_keep across steps 9999, 10000 and 10001.

usage: checkpoint_keep_check.py RADHYDRO PROBLEM WORKDIR [--set key=value ...]

checkpoint_%04d.bin has five digits from step 10000 on. The cleanup of
restart_keep took only the names of 19 characters for checkpoints and
sorted them as strings, so from step 10000 on nothing more was removed
(checkpoint_9998.bin and checkpoint_9999.bin stayed for good, and every
later checkpoint with them).

A short run supplies a checkpoint; its step number (the clock's istep, the
int32 at byte 28 of the file) is set to 9997, and a run with restart_keep = 2
is continued from it for four steps: 9998, 9999, 10000, 10001. After it,
restart/ must hold exactly the checkpoints of steps 10000 and 10001 (with
their levels directories, if the run has refined levels), and every file
that is not a numbered checkpoint must still be there. Exit 0 on success.
"""
import os
import shutil
import struct
import subprocess
import sys


def run(cmd, log):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(open(log).read()[-3000:])
        sys.exit(f"failed: {' '.join(cmd)}")


def main():
    exe, prob, work = sys.argv[1:4]
    sets = sys.argv[4:]
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    a, b = os.path.join(work, "A"), os.path.join(work, "B")
    run([exe, prob, a, "--quiet", "--set", "restart_every=1", "--set", "restart_keep_latest=0",
         "--set", "run_steps=3"] + sets, a + ".log")
    src = os.path.join(a, "restart", "checkpoint_0003.bin")
    rdir = os.path.join(b, "restart")
    os.makedirs(rdir)
    ck = os.path.join(rdir, "checkpoint_9997.bin")
    blob = bytearray(open(src, "rb").read())
    if blob[:8] != b"RADRAYCK" or struct.unpack_from("<i", blob, 28)[0] != 3:
        sys.exit("the checkpoint's step is not the int32 at byte 28")
    struct.pack_into("<i", blob, 28, 9997)
    open(ck, "wb").write(blob)
    levels = os.path.isdir(src + ".amr")
    if levels:
        # (without its Commit record, which names the unpatched file: read
        # as a levels directory written before the record existed)
        shutil.copytree(src + ".amr", ck + ".amr", ignore=shutil.ignore_patterns("Commit"))
    # files that are not numbered checkpoints: they must survive the cleanup
    other = ["notes.txt", "checkpoint.bin", "checkpoint_00012.bin", "checkpoint_123.bin",
             "checkpoint_9997.bin.bak", "checkpoint_abcd.bin", "old_checkpoint_0001.bin"]
    for fn in other:
        open(os.path.join(rdir, fn), "w").write("keep me\n")
    os.makedirs(os.path.join(rdir, "checkpoint.bin.amr"))
    open(os.path.join(rdir, "checkpoint.bin.amr", "Header"), "w").write("keep me\n")
    os.makedirs(os.path.join(rdir, "checkpoint_0007.bin"))  # a directory, not a checkpoint file
    other += ["checkpoint.bin.amr", "checkpoint_0007.bin"]

    run([exe, prob, b, "--quiet", "--restart", ck, "--set", "max_steps=100000", "--set", "restart_every=1",
         "--set", "restart_keep=2", "--set", "run_steps=4"] + sets, b + ".log")

    bad = []
    steps = sorted(x for x in os.listdir(b) if x.startswith("step_"))
    if steps != ["step_10000", "step_10001", "step_9998", "step_9999"]:
        bad.append(f"steps written: {steps}")
    have = sorted(os.listdir(rdir))
    want = sorted(other + [f"checkpoint_{n}.bin{e}" for n in (10000, 10001) for e in (("", ".amr") if levels else ("",))])
    for x in sorted(set(have) - set(want)):
        bad.append(f"restart/{x}: should have been removed")
    for x in sorted(set(want) - set(have)):
        bad.append(f"restart/{x}: missing")
    for fn in other:
        p = os.path.join(rdir, fn)
        if os.path.isfile(p) and open(p).read() != "keep me\n":
            bad.append(f"restart/{fn}: changed")
    if not os.path.isfile(os.path.join(rdir, "checkpoint.bin.amr", "Header")):
        bad.append("restart/checkpoint.bin.amr/Header: removed")
    print(f"restart_keep = 2 over steps 9998-10001{' (with refined levels)' if levels else ''}: restart/ holds {have}")
    for x in bad:
        print("  FAIL", x)
    print("OK" if not bad else f"FAILED ({len(bad)} items)")
    sys.exit(0 if not bad else 1)


if __name__ == "__main__":
    main()
