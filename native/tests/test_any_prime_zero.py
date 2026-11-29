"""Ensure certified zero search works for ordinary and bad characteristics."""
from pathlib import Path
import csv
import json
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "build" / "hurwitz-zero-wide"


class GenericPrimeZeroTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = subprocess.run(["make", "build/hurwitz-zero-wide"], cwd=ROOT,
                           capture_output=True, text=True, timeout=240)
        if p.returncode:
            raise AssertionError(p.stdout + p.stderr)

    def test_prime_field_values_and_fallback(self):
        for prime in (2, 7, 101, 1009):
            with self.subTest(prime=prime), tempfile.TemporaryDirectory() as folder:
                p = subprocess.run([str(EXE), "--instance", "S3", "--prime", str(prime),
                                    "--k", "0", "--zero-target", "2", "--no-xlsx",
                                    "--no-combined", "--memory-gb", "2", "--workers", "2",
                                    "--checkpoint-dir", folder], cwd=ROOT,
                                   capture_output=True, text=True, timeout=120)
                self.assertEqual(p.returncode, 2, p.stdout + p.stderr)
                if prime == 2:
                    self.assertIn("ZERO_BACKEND exact_legacy_prime_fallback", p.stdout)
                    with (Path(folder) / "results_S3_k0_p2_both" / "betti.csv").open() as f:
                        self.assertEqual(list(csv.DictReader(f))[-1]["full_b0"], "2")
                else:
                    self.assertIn(f"FIELD_VALUES field=F{prime} space=full n=2 b0=2", p.stdout)

    def test_bad_characteristic_can_certify_zero(self):
        with tempfile.TemporaryDirectory() as folder:
            p = subprocess.run([str(EXE), "--instance", "S3", "--prime", "2",
                                "--k", "0", "--zero-target", "1", "--no-xlsx",
                                "--no-combined", "--memory-gb", "2", "--workers", "2",
                                "--checkpoint-dir", folder], cwd=ROOT,
                               capture_output=True, text=True, timeout=120)
            self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
            cert = json.loads((Path(folder) / "zero_S3_k0_n1_p2.json").read_text())
            self.assertEqual(cert["prime"], 2)
            self.assertEqual(cert["full_upper_bound"], 0)
            self.assertTrue(cert["rational_zero"])


if __name__ == "__main__":
    unittest.main()
