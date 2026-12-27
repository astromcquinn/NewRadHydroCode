#!/usr/bin/env python3
"""A checkpoint write interrupted at every point of its publication.

usage: checkpoint_crash_check.py [--launch LAUNCHER FLAGS NPFLAG NP]
                                 RADHYDRO PROBLEM WORKDIR STEP [--points P1,P2,...] [--set key=value ...]

(--launch: every run under the MPI launcher; FLAGS a ;-separated list, as
CMake passes it.)

Run A is uninterrupted and keeps the checkpoint of every step. For each
point of the publication (checkpoint.hpp, "Publication"; default: all of
main_tmp, levels_tmp, committed, main_renamed, old_removed; a run without
refined levels has only main_tmp) a run that overwrites restart/checkpoint.bin
is continued from A's checkpoint of step STEP - 1 and killed, by
RADRAY_CKPT_CRASH, at that point of its checkpoint of step STEP. Then:

  - restart/checkpoint.bin must be a complete checkpoint: of step STEP - 1
    if the kill came before the rename of the file, else of step STEP;
  - the run continued in place from it must finish, and every step
    directory it holds must be byte-identical to A's, to A's last step;
  - at the end restart/ holds the final checkpoint, byte-identical to A's,
    its levels directory with a Commit record of that file, and no
    leftovers (*.tmp).

With refined levels also:
  - the same for numbered checkpoints (restart_keep = 2), killed at
    levels_tmp and at main_renamed: the newest checkpoint_NNNN.bin restarts;
  - a checkpoint file with the levels directory of the step before (what an
    interrupted write left before 2026-12-27) is refused;
  - a levels directory that lacks a file, or holds a shortened one, is refused;
  - a levels directory without a Commit record (written before 2026-12-27)
    restarts as before, with a note in the log.
Exit 0 on success.
"""
import glob
import os
import re
import shutil
import subprocess
import sys

POINTS = ["main_tmp", "levels_tmp", "committed", "main_renamed", "old_removed"]
BEFORE_RENAME = ("main_tmp", "levels_tmp", "committed")
bad = []


def run(cmd, log, crash=None):
    env = dict(os.environ)
    if crash:
        env["RADRAY_CKPT_CRASH"] = crash
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env)
    return r.returncode, open(log, errors="replace").read()


def must_run(cmd, log):
    rc, out = run(cmd, log)
    if rc != 0:
        print(out[-3000:])
        sys.exit(f"failed: {' '.join(cmd)}")
    return out


def steps(d):
    return {int(m.group(1)): m.group(0) for m in (re.fullmatch(r"step_(\d+)", x) for x in os.listdir(d)) if m}


def same_steps(tag, a, d, first):
    """Every step directory of d byte-identical to a's, from `first` to a's last."""
    sa, sd = steps(a), steps(d)
    want = sorted(k for k in sa if k >= first)
    if sorted(sd) != want:
        bad.append(f"{tag}: steps {sorted(sd)}, expected {want}")
    n = 0
    for k in sorted(set(sd) & set(sa)):
        fa, fd = sorted(os.listdir(os.path.join(a, sa[k]))), sorted(os.listdir(os.path.join(d, sd[k])))
        if fa != fd:
            bad.append(f"{tag}: {sd[k]} holds {fd}, expected {fa}")
        for fn in set(fa) & set(fd):
            n += 1
            if open(os.path.join(a, sa[k], fn), "rb").read() != open(os.path.join(d, sd[k], fn), "rb").read():
                bad.append(f"{tag}: {sd[k]}/{fn} differs from the uninterrupted run")
    return n


def commit_ok(tag, ck):
    """<ck>.amr/Commit names ck (its size) and every file of the directory with its size."""
    fn = os.path.join(ck + ".amr", "Commit")
    if not os.path.exists(fn):
        bad.append(f"{tag}: no {os.path.relpath(fn, os.path.dirname(os.path.dirname(ck)))}")
        return
    lines = open(fn).read().splitlines()
    if not lines or lines[0] != "radray checkpoint levels 1" or lines[-1] != "end":
        bad.append(f"{tag}: Commit record malformed")
        return
    if int(lines[1].split()[1]) != os.path.getsize(ck):
        bad.append(f"{tag}: Commit record names a file of {lines[1].split()[1]} bytes, checkpoint has {os.path.getsize(ck)}")
    listed = {}
    for x in lines[3:-1]:
        size, name = x.split(None, 1)
        listed[name] = int(size)
    have = {f: os.path.getsize(os.path.join(ck + ".amr", f)) for f in os.listdir(ck + ".amr") if f != "Commit"}
    if listed != have:
        bad.append(f"{tag}: Commit record lists {sorted(listed.items())}, the directory holds {sorted(have.items())}")


def main():
    args = sys.argv[1:]
    launch = []
    if args and args[0] == "--launch":
        launcher, flags, npflag, np = args[1:5]
        launch = [launcher] + [f for f in flags.split(";") if f] + [npflag, np]
        args = args[5:]
    exe, prob, work, step = args[0], args[1], args[2], int(args[3])
    rest = args[4:]
    points = POINTS
    if rest and rest[0] == "--points":
        points = rest[1].split(",")
        rest = rest[2:]
    sets = rest + ["--set", "fields_every=1", "--set", "restart_every=1"]
    latest = ["--set", "restart_keep_latest=1", "--set", "restart_keep=0"]
    numbered = ["--set", "restart_keep_latest=0", "--set", "restart_keep=2"]
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    a = os.path.join(work, "A")
    must_run(launch + [exe, prob, a, "--quiet", "--set", "restart_keep_latest=0"] + sets, a + ".log")
    last = max(steps(a))
    if not step - 1 >= 1 or not step < last:
        sys.exit(f"STEP = {step}: need 2 <= STEP < {last}, the last step")

    def ck_a(n):
        return os.path.join(a, "restart", f"checkpoint_{n:04d}.bin")

    levels = os.path.isdir(ck_a(step - 1) + ".amr")
    if not levels and points != ["main_tmp"]:
        sys.exit("this run has no refined levels: only --points main_tmp applies")
    final = open(ck_a(last), "rb").read()

    def prepared(name, ckname):
        """A run directory that holds A's checkpoint of step STEP - 1 as ckname."""
        d = os.path.join(work, name)
        os.makedirs(os.path.join(d, "restart"))
        ck = os.path.join(d, "restart", ckname)
        shutil.copy(ck_a(step - 1), ck)
        if levels:
            shutil.copytree(ck_a(step - 1) + ".amr", ck + ".amr")
        return d, ck

    def crash(tag, d, ck, mode, point):
        rc, out = run(launch + [exe, prob, d, "--quiet", "--restart", ck] + sets + mode, d + ".crash.log", f"{point}@1")
        if rc == 0 or "RADRAY_CKPT_CRASH: stopping at " + point not in out:
            bad.append(f"{tag}: the run was not stopped at {point} (exit {rc})")
            return False
        return True

    def step_of(ck):
        # (the clock's istep follows the 8-byte tag and three size fields; simpler: by content)
        for n in (step - 1, step):
            if open(ck, "rb").read() == open(ck_a(n), "rb").read():
                return n
        return None

    def finish(tag, d, ck, mode, first, final_name):
        """Continue d in place from ck; compare with A."""
        rc, out = run(launch + [exe, prob, d, "--quiet", "--restart", ck] + sets + mode, d + ".log")
        if rc != 0:
            bad.append(f"{tag}: the continued run failed (exit {rc}): {out.strip().splitlines()[-1] if out.strip() else ''}")
            return 0, out
        n = same_steps(tag, a, d, first)
        fck = os.path.join(d, "restart", final_name)
        if not os.path.exists(fck) or open(fck, "rb").read() != final:
            bad.append(f"{tag}: the final checkpoint {final_name} is not the uninterrupted run's")
        elif levels:
            commit_ok(tag, fck)
        left = [os.path.basename(x) for x in glob.glob(os.path.join(d, "restart", "*.tmp"))]
        if left:
            bad.append(f"{tag}: leftovers in restart/: {left}")
        return n, out

    nfiles = nruns = 0
    states = {}
    # ---- restart/checkpoint.bin, rewritten every step --------------------------
    for point in points:
        tag = f"latest/{point}"
        d, ck = prepared("latest_" + point, "checkpoint.bin")
        if not crash(tag, d, ck, latest, point):
            continue
        got, want = step_of(ck), step - 1 if point in BEFORE_RENAME else step
        if got != want:
            bad.append(f"{tag}: restart/checkpoint.bin is the checkpoint of step {got}, expected {want}")
            continue
        states[point] = d + ".state"
        shutil.copytree(d, states[point])  # the state the kill left, for the cases below
        n, _ = finish(tag, d, ck, latest, step, "checkpoint.bin")
        nfiles += n
        nruns += 1
    # ---- numbered checkpoints ----------------------------------------------------
    for point in [p for p in ("levels_tmp", "main_renamed") if p in points and levels]:
        tag = f"numbered/{point}"
        d, ck = prepared("numbered_" + point, f"checkpoint_{step - 1:04d}.bin")
        if not crash(tag, d, ck, numbered, point):
            continue
        # the newest published checkpoint, as tools/hyak/reion_production.slurm picks it
        cks = sorted(glob.glob(os.path.join(d, "restart", "checkpoint_*.bin")),
                     key=lambda x: int(re.search(r"_(\d+)\.bin$", x).group(1)))
        got, want = step_of(cks[-1]), step - 1 if point in BEFORE_RENAME else step
        if got != want:
            bad.append(f"{tag}: the newest checkpoint is of step {got}, expected {want}")
            continue
        n, _ = finish(tag, d, cks[-1], numbered, step, f"checkpoint_{last:04d}.bin")
        nfiles += n
        nruns += 1
        kept = sorted(os.path.basename(x) for x in glob.glob(os.path.join(d, "restart", "checkpoint_*")))
        want_kept = sorted(f"checkpoint_{k:04d}.bin{e}" for k in (last - 1, last) for e in ("", ".amr"))
        if kept != want_kept:
            bad.append(f"{tag}: restart/ holds {kept}, expected {want_kept}")

    def refused(tag, d, ck, text):
        rc, out = run(launch + [exe, prob, d, "--quiet", "--restart", ck] + sets + latest, d + ".log")
        if rc == 0:
            bad.append(f"{tag}: the restart was not refused")
        elif text not in out:
            bad.append(f"{tag}: refused, but without '{text}' in the log")
        if steps(d):
            bad.append(f"{tag}: the refused restart wrote steps {sorted(steps(d))}")

    # ---- damaged and old levels directories --------------------------------------
    if levels and "main_renamed" in states:
        # the file of step STEP with the directory of step STEP - 1 only
        d = os.path.join(work, "mismatch")
        shutil.copytree(states["main_renamed"], d)
        ck = os.path.join(d, "restart", "checkpoint.bin")
        shutil.rmtree(ck + ".amr.tmp")
        for x in steps(d).values():
            shutil.rmtree(os.path.join(d, x))
        refused("mismatch", d, ck, "belongs to another checkpoint file")
        nruns += 1
    if levels and "old_removed" in states:
        src = states["old_removed"]  # checkpoint.bin of step STEP, its levels in checkpoint.bin.amr.tmp
        for kind in ("missing", "short"):
            d = os.path.join(work, kind)
            shutil.copytree(src, d)
            ck = os.path.join(d, "restart", "checkpoint.bin")
            data = sorted(glob.glob(os.path.join(ck + ".amr.tmp", "*_D_*")))[0]
            if kind == "missing":
                os.remove(data)
            else:
                os.truncate(data, os.path.getsize(data) // 2)
            for x in steps(d).values():
                shutil.rmtree(os.path.join(d, x))
            refused(kind, d, ck, "is incomplete")
            nruns += 1
        # a directory as the writers before 2026-12-27 left it: .amr, no Commit
        d = os.path.join(work, "no_commit")
        shutil.copytree(src, d)
        ck = os.path.join(d, "restart", "checkpoint.bin")
        os.rename(ck + ".amr.tmp", ck + ".amr")
        os.remove(os.path.join(ck + ".amr", "Commit"))
        n, out = finish("no_commit", d, ck, latest, step, "checkpoint.bin")
        if "has no Commit record" not in out:
            bad.append("no_commit: no note about the missing Commit record in the log")
        nfiles += n
        nruns += 1

    print(f"checkpoint of step {step} interrupted at {','.join(points)}"
          f"{' (with refined levels)' if levels else ''}: {nruns} cases, {nfiles} files compared")
    for x in bad[:30]:
        print("  FAIL", x)
    print("OK" if not bad else f"FAILED ({len(bad)} items)")
    sys.exit(0 if not bad else 1)


if __name__ == "__main__":
    main()
