#!/usr/bin/env python3
"""Self-test of tests/restart_check.py with a mock driver (mock_radhydro.py).

A restarted run that exits 0 but did not write everything the uninterrupted
run wrote after the checkpoint (a step, a file of a step, a movie frame, a
snapshot, its log) must be reported as DIFFERENT. Before 2026-12-27 the
check looked only at the files the restarted run had written, and such a
run passed as IDENTICAL.

Run:  python3 tests/restart_selftest/test_restart_check.py
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
CHECK = os.path.join(os.path.dirname(HERE), "restart_check.py")
MOCK = os.path.join(HERE, "mock_radhydro.py")


class RestartCheckTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="restart_selftest_")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def check(self, step, *sets):
        cmd = [sys.executable, CHECK, MOCK, "problem", os.path.join(self.tmp, "w"), str(step)]
        for s in sets:
            cmd += ["--set", s]
        r = subprocess.run(cmd, capture_output=True, text=True)
        return r.returncode, r.stdout + r.stderr

    def test_complete_restart_passes(self):
        for step in (1, 2, 3):
            rc, out = self.check(step)
            self.assertEqual(rc, 0, out)
            self.assertIn("IDENTICAL", out)
            self.assertIn(f"{4 - step} steps", out)

    def test_restart_from_the_last_step_fails(self):
        rc, out = self.check(4)
        self.assertEqual(rc, 1, out)
        self.assertIn("wrote no steps", out)

    def faulty(self, fault, step=1):
        rc, out = self.check(step, f"mock_fault={fault}")
        self.assertEqual(rc, 1, f"{fault}:\n{out}")
        self.assertIn("DIFFERENT", out)
        self.assertNotIn("IDENTICAL", out)
        return out

    def test_stops_a_step_early(self):
        # the audit's case: steps 1-3, restarted from 1, only step 2 written
        rc, out = self.check(1, "mock_nsteps=3", "mock_fault=stop_early")
        self.assertEqual(rc, 1, out)
        self.assertIn("step_0003", out)
        self.assertIn("step_0004", self.faulty("stop_early"))

    def test_skips_the_first_step(self):
        self.assertIn("step_0002", self.faulty("skip_first"))

    def test_missing_file_of_a_step(self):
        self.assertIn("step_0004/temp.bin", self.faulty("drop_file"))

    def test_missing_frame(self):
        self.assertIn("frames.txt", self.faulty("drop_frame"))
        self.assertIn("frame_00003_temp.bin", self.faulty("drop_frame_file"))

    def test_missing_snapshot(self):
        self.assertIn("DM/xv_dm.z=26.0000", self.faulty("drop_snapshot"))

    def test_log(self):
        self.assertIn("Log/hydro.log", self.faulty("no_log"))
        self.assertIn("Log/hydro.log", self.faulty("short_log"))

    def test_different_bytes(self):
        self.assertIn("step_0004/fHI.bin: differs", self.faulty("wrong_bytes"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
