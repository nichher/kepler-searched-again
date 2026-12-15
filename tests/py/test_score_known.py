#!/usr/bin/env python3
"""Test for tools/analysis/score_known.py (Task 16).

Builds a temp dir with 3 synthetic star files and a 4-row known csv:
  KIC 111: exact match (alias m = 1)
  KIC 222: 2x alias match (detected period = 2 * known period)
  KIC 333: known row missed (only a det == 0 line matches it), plus
           one unmatched USP TCE that must land in PREFIX_new.csv
  KIC 444: known row with no star file (not searched, not missed)

Runs the script with subprocess and checks the stdout counts and both
csv files. No network, runs in well under 10 s.

Run directly (python3 tests/py/test_score_known.py) or under pytest /
unittest discovery.
"""

import csv
import os
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.abspath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SCRIPT = os.path.join(REPO_ROOT, "tools", "analysis", "score_known.py")

BKJD_TO_MJD = 54832.5


def tce_line(kic, pass_name, dur_h, mes, period, epoch_mjd, det):
    """Build a tce line with det at field index 11 (zero-based).

    Fields: tce kic pass dur_h mes P_days epoch_mjd nev sesmax
    mes_wo X det, where X is the one unnamed field before det.
    """
    fields = ["tce", str(kic), pass_name, str(dur_h), str(mes),
              str(period), str(epoch_mjd), "100", "9.0", str(mes),
              "0", str(det)]
    assert fields[11] == str(det)
    return " ".join(fields) + "\n"


class TestScoreKnown(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        root = self.tmp.name
        stars = os.path.join(root, "run1", "stars")
        os.makedirs(stars)

        # Known epochs are BKJD 100.0, i.e. MJD 54932.5.
        epoch_mjd = 100.0 + BKJD_TO_MJD

        # KIC 111: exact match, P = 0.5 d, epoch 10 periods later.
        with open(os.path.join(stars, "111.txt"), "w") as handle:
            handle.write("status 111 ok 10.6 19 65\n")
            handle.write(tce_line(111, "main", 1.5, 20.0, 0.5,
                                  epoch_mjd + 10 * 0.5, 1))

        # KIC 222: 2x alias, known P = 0.4 d, detected P = 0.8 d,
        # epoch on the known transit grid.
        with open(os.path.join(stars, "222.txt"), "w") as handle:
            handle.write("status 222 ok 10.6 19 65\n")
            handle.write(tce_line(222, "main", 1.0, 15.0, 0.8,
                                  epoch_mjd + 5 * 0.4, 1))

        # KIC 333: known P = 0.6 d missed. A det == 0 line matches it
        # exactly and must be ignored; a det == 1 USP TCE at P = 0.25 d
        # matches no known row (0.25 is not within 0.1% of m * 0.6 for
        # m in {1, 1/2, 2, 1/3, 3}) and must appear in _new.csv.
        with open(os.path.join(stars, "333.txt"), "w") as handle:
            handle.write("status 333 ok 10.6 19 65\n")
            handle.write(tce_line(333, "main", 1.2, 30.0, 0.6,
                                  epoch_mjd, 0))
            handle.write(tce_line(333, "usp", 0.75, 12.0, 0.25,
                                  epoch_mjd + 0.1, 1))

        # 4-row known csv; KIC 444 has no star file.
        self.known = os.path.join(root, "usp_known.csv")
        with open(self.known, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["kic", "koi", "kepler_name", "period_d",
                             "epoch_bkjd", "depth_ppm", "duration_h",
                             "disposition", "source_url", "notes"])
            writer.writerow([111, "K00001.01", "", 0.5, 100.0, 500,
                             1.2, "confirmed", "", ""])
            writer.writerow([222, "K00002.01", "", 0.4, 100.0, 300,
                             1.0, "candidate", "", ""])
            writer.writerow([333, "K00003.01", "", 0.6, 100.0, 900,
                             1.4, "false positive", "", ""])
            writer.writerow([444, "K00004.01", "", 0.25, 100.0, 200,
                             0.8, "confirmed", "", ""])

        self.stardir = os.path.join(root, "run1")
        self.out_prefix = os.path.join(root, "uspscore")

    def run_script(self):
        result = subprocess.run(
            [sys.executable, SCRIPT, self.stardir,
             "--known", self.known, "--out", self.out_prefix],
            capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def read_csv(self, suffix):
        with open(self.out_prefix + suffix, newline="") as handle:
            return list(csv.DictReader(handle))

    def test_counts_and_csv_files(self):
        stdout = self.run_script()

        # Summary counts: 3 searched, 2 recovered, 1 missed,
        # 1 not searched, 1 new USP TCE.
        self.assertIn("searched known rows: 3", stdout)
        self.assertIn("recovered: 2", stdout)
        self.assertIn("missed: 1", stdout)
        self.assertIn("not searched: 1", stdout)
        self.assertIn("confirmed: 1 / 1 / 0", stdout)
        self.assertIn("candidate: 1 / 1 / 0", stdout)
        self.assertIn("false positive: 1 / 0 / 1", stdout)
        self.assertIn("0.3-0.5: 1 / 1 / 0", stdout)
        self.assertIn("0.5-0.75: 2 / 1 / 1", stdout)
        self.assertIn("new USP TCEs (P < 1 d, no known match): 1",
                      stdout)

        # _rows.csv: one row per searched known row, KIC 444 absent.
        rows = self.read_csv("_rows.csv")
        self.assertEqual([r["kic"] for r in rows],
                         ["111", "222", "333"])
        self.assertEqual([r["recovered"] for r in rows],
                         ["1", "1", "0"])
        # Exact match records alias 1; alias match records alias 2.
        self.assertEqual(rows[0]["alias_m"], "1")
        self.assertEqual(float(rows[0]["det_P"]), 0.5)
        self.assertEqual(float(rows[0]["det_mes"]), 20.0)
        self.assertEqual(rows[0]["det_pass"], "main")
        self.assertEqual(rows[1]["alias_m"], "2")
        self.assertEqual(float(rows[1]["det_P"]), 0.8)
        # Missed row has empty detection fields.
        self.assertEqual(rows[2]["det_P"], "")
        self.assertEqual(rows[2]["alias_m"], "")

        # _new.csv: only the unmatched USP TCE on KIC 333. The exact
        # and 2x-alias detections match known rows, so neither appears.
        new = self.read_csv("_new.csv")
        self.assertEqual(len(new), 1)
        self.assertEqual(new[0]["kic"], "333")
        self.assertEqual(new[0]["pass"], "usp")
        self.assertEqual(float(new[0]["P"]), 0.25)
        self.assertEqual(float(new[0]["mes"]), 12.0)
        self.assertEqual(float(new[0]["dur_h"]), 0.75)


if __name__ == "__main__":
    unittest.main()
