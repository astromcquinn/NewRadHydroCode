#!/usr/bin/env python3
"""Self-test of tests/compare_reference.py: the stat values of stats.txt.

A NaN or an infinity in the new run against a finite reference value must
fail (it used to pass: the relative difference came out NaN, and NaN > rtol
is false), as must infinities of opposite sign; a NaN against a NaN and an
infinity against the same infinity agree. Also the binary files and the
missing-file exit code.

Run:  python3 tests/test_compare_reference.py
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "compare_reference.py")


class CompareReferenceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="cmpref_test_")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write(self, name, value, blob=b"\x00\x01\x02\x03", extra=""):
        d = os.path.join(self.tmp, name, "step_0001")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "stats.txt"), "w") as f:
            f.write(f"istep = 1\nx = {value}\nmomentum = 1.0 {value} 3.0\n{extra}")
        with open(os.path.join(d, "fHI.bin"), "wb") as f:
            f.write(blob)
        return os.path.join(self.tmp, name)

    def run_cmp(self, vref, vnew, *rtol, **kw):
        for n in ("ref", "new"):
            shutil.rmtree(os.path.join(self.tmp, n), ignore_errors=True)
        ref = self.write("ref", vref)
        new = self.write("new", vnew, **kw)
        r = subprocess.run([sys.executable, SCRIPT, ref, new, *rtol], capture_output=True, text=True)
        return r.returncode, r.stdout + r.stderr

    def test_identical(self):
        rc, out = self.run_cmp("1.0000000000000000E+04", "10000.0")
        self.assertEqual(rc, 0, out)
        self.assertIn("IDENTICAL", out)

    def test_finite_against_nonfinite_fails(self):
        for vref, vnew in (("10000.0", "nan"), ("10000.0", "inf"), ("10000.0", "-inf"),
                           ("10000.0", "NaN"), ("10000.0", "Infinity"), ("10000.0", "-Infinity"),
                           ("nan", "10000.0"), ("inf", "10000.0"), ("-inf", "10000.0"),
                           ("0.0", "nan"), ("0.0", "inf"), ("inf", "nan"), ("nan", "inf")):
            for rtol in ((), ("0",), ("1e-3",), ("1e30",)):
                rc, out = self.run_cmp(vref, vnew, *rtol)
                self.assertEqual(rc, 1, f"ref {vref} new {vnew} rtol {rtol}\n{out}")
                self.assertIn("MISMATCH", out)
                self.assertNotIn("IDENTICAL", out)

    def test_opposite_infinities_fail(self):
        for vref, vnew in (("inf", "-inf"), ("-inf", "inf")):
            for rtol in ((), ("1e30",)):
                rc, out = self.run_cmp(vref, vnew, *rtol)
                self.assertEqual(rc, 1, f"ref {vref} new {vnew} rtol {rtol}\n{out}")

    def test_matching_nonfinite_pass(self):
        for vref, vnew in (("nan", "nan"), ("NaN", "nan"), ("inf", "inf"), ("-inf", "-inf"),
                           ("Infinity", "inf"), ("-Infinity", "-inf")):
            rc, out = self.run_cmp(vref, vnew)
            self.assertEqual(rc, 0, f"ref {vref} new {vnew}\n{out}")
            self.assertIn("IDENTICAL", out)

    def test_zeros(self):
        for vref, vnew in (("0.0", "0.0"), ("0.0", "-0.0"), ("0.0000000000000000E+00", "0")):
            rc, out = self.run_cmp(vref, vnew)
            self.assertEqual(rc, 0, f"ref {vref} new {vnew}\n{out}")
        # a zero against anything else is a relative difference of 1
        for vref, vnew in (("0.0", "1e-300"), ("1e-300", "0.0"), ("0.0", "5e-324")):
            rc, out = self.run_cmp(vref, vnew)
            self.assertEqual(rc, 1, f"ref {vref} new {vnew}\n{out}")
            rc, out = self.run_cmp(vref, vnew, "0.5")
            self.assertEqual(rc, 1, f"ref {vref} new {vnew}\n{out}")

    def test_tolerance(self):
        rc, out = self.run_cmp("1.0", "1.0000001")
        self.assertEqual(rc, 1, out)
        rc, out = self.run_cmp("1.0", "1.0000001", "1e-6")
        self.assertEqual(rc, 0, out)
        self.assertIn("OK (within rtol)", out)
        rc, out = self.run_cmp("1.0", "1.0000001", "nan")   # a NaN tolerance forgives nothing
        self.assertNotEqual(rc, 0, out)

    def test_binary_and_missing(self):
        rc, out = self.run_cmp("1.0", "1.0", blob=b"\x00\x01\x02\x04")
        self.assertEqual(rc, 1, out)
        self.assertIn("not byte-identical", out)
        rc, out = self.run_cmp("1.0", "1.0")
        os.remove(os.path.join(self.tmp, "new", "step_0001", "fHI.bin"))
        r = subprocess.run([sys.executable, SCRIPT, os.path.join(self.tmp, "ref"), os.path.join(self.tmp, "new")],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 2, r.stdout)

    def test_unparsable_value_fails(self):
        rc, out = self.run_cmp("1.0", "********")   # a Fortran field overflow
        self.assertNotEqual(rc, 0, out)


if __name__ == "__main__":
    unittest.main(verbosity=2)
