"""Local checks. No participant file is opened. Run python -m unittest -v test_release."""

import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from statistics import mean, median

from analysis import bh
from input_data import load

ROOT = Path(__file__).resolve().parent


def call(tmp, script, *args, check=True):
    return subprocess.run(
        [sys.executable, str(ROOT / script), *args],
        check=check,
        cwd=tmp,
        capture_output=True,
        text=True,
    )


class InputTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        call(self.tmp, "demo.py")
        self.src = self.tmp / "synthetic.csv"
        with self.src.open(newline="", encoding="utf-8") as f:
            self.rows = list(csv.DictReader(f))

    def dump(self):
        with self.src.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(self.rows[0]))
            writer.writeheader()
            writer.writerows(self.rows)

    def test_rejects_bad_inputs_without_mutating_source(self):
        for key, bad in [
            ("AGE", "39"),
            ("AGE", "66"),
            ("FOG DEGREE", "39"),
            ("FOG DEGREE", "-1"),
            ("FOG DEGREE", "2.5"),
            ("FOG DEGREE", ""),
            ("AsymetryCEREBELLUMWM", ""),
            ("AsymetryCEREBELLUMWM", "nan"),
            ("ICV", "0"),
            ("TOTALGM", "inf"),
        ]:
            with self.subTest(field=key, value=bad):
                old = self.rows[0][key]
                self.rows[0][key] = bad
                self.dump()
                before = self.src.read_bytes()
                with self.assertRaises(ValueError):
                    load(self.src)
                self.assertEqual(before, self.src.read_bytes())
                self.rows[0][key] = old

    def test_boundary_scores_and_observed_classification(self):
        self.rows[0]["FOG DEGREE"] = "36"
        self.rows[39]["FOG DEGREE"] = "1"
        self.dump()
        records, _ = load(self.src)
        self.assertEqual(records[0]["FOG DEGREE"], 36)
        self.assertEqual(records[39]["GROUP"], 2)
        self.assertEqual(records[39]["FOG DEGREE"], 1)
        self.assertNotIn("FOG DEGREE", records[-1])
        self.assertTrue(records[0]["synthetic_demo"])

    def test_repeated_profiles_and_counts(self):
        self.rows[1] = self.rows[0].copy()
        self.dump()
        with self.assertRaisesRegex(ValueError, "repeated imaging"):
            load(self.src)
        self.rows.pop(1)
        self.dump()
        with self.assertRaisesRegex(ValueError, "counts"):
            load(self.src)

    def test_optional_identifier_and_derived_outcomes(self):
        for i, row in enumerate(self.rows):
            row["STUDY_ID"] = str(i)
        self.dump()
        first = load(self.src)[0][0]
        L = first["CEREBRUMGM_L"] + first["CEREBRUMWM_L"]
        R = first["CEREBRUMGM_R"] + first["CEREBRUMWM_R"]
        self.assertAlmostEqual(first["LI"], (L - R) / (L + R))
        self.assertAlmostEqual(first["TOTALWM_DERIVED"], first["BRAIN"] - first["TOTALGM"])
        self.rows[1]["STUDY_ID"] = "0"
        self.dump()
        with self.assertRaisesRegex(ValueError, "identifier"):
            load(self.src)

    def test_bh(self):
        for a, b in zip(bh([0.01, 0.20, 0.03, 0.04]), [0.04, 0.20, 0.16 / 3, 0.16 / 3]):
            self.assertAlmostEqual(a, b)

    @unittest.skipUnless(
        os.environ.get("FULL_DEMO") == "1", "Set FULL_DEMO=1 for a full synthetic run"
    )
    def test_full_demo(self):
        call(self.tmp, "analysis.py", "synthetic.csv")
        report = json.loads((self.tmp / "models.json").read_text())
        self.assertTrue(report["synthetic_demo"])
        self.assertEqual(report["icv_check"]["df"], [2, 114])
        for key, n, df in [("volumes", 19, 111), ("asymmetry", 13, 112)]:
            results = report[key]["results"]
            self.assertEqual(len(results), n)
            for item in results:
                self.assertEqual(item["df_error"], df)
                self.assertEqual(len(item["contrasts"]), 3)
                self.assertAlmostEqual(item["p_omnibus"], (1 + 2 * item["F"] / df) ** (-df / 2))
                self.assertTrue(item["p_omnibus"] <= item["q_bh"] + 1e-14)
        corr = report["correlation"]["results"]
        self.assertEqual(len(corr), 20)
        for r in corr:
            self.assertEqual((r["n"], r["df"], r["valid_B"]), (39, 35, 10000))
            self.assertTrue(0 <= r["kendall_q"] <= 1 and 0 <= r["q"] <= 1)
        for arg, folder in [([], "plots"), (["--all-points"], "plots_all_points")]:
            call(self.tmp, "figures.py", "synthetic.csv", *arg)
            path = self.tmp / folder
            self.assertEqual(len(list(path.glob("Figure_*.pdf"))), 3)
            audit = json.loads((path / "plot_checks.json").read_text())["summaries"]
            self.assertEqual(len(audit), 33)
            self.assertEqual([a["line"] for a in audit], ["mean"] * 24 + ["median"] * 9)
            for a in audit:
                self.assertTrue(0 < a["shown"] <= a["n"] == 39)
                self.assertAlmostEqual(a["line_value"], a[a["line"]])
                if arg:
                    self.assertEqual(a["shown"], 39)
            first = [float(r["NS_T"]) for r in self.rows if r["GROUP"] == "1"]
            self.assertAlmostEqual(audit[0]["mean"], mean(first))
            self.assertAlmostEqual(audit[0]["median"], median(first))
        self.rows[0]["AGE"] = "42.6"
        self.dump()
        result = call(self.tmp, "figures.py", "synthetic.csv", check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mismatch", result.stderr)


if __name__ == "__main__":
    unittest.main()
