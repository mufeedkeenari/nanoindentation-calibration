"""Physical limits, material separation and checks on the published results."""

import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from calibration import (DATA, ELASTIC, calibrate, compare, grid, predict, read_curves,
                         reduced_modulus, rmse)
from prepare import HEADINGS, UNITS, loading_branch, verified_file


class ContactMechanics(unittest.TestCase):
    def test_hertz_sphere_in_si_units(self):
        force = grid(15)
        radius_m = 6.2e-6
        compliance_m_per_N = 0.8e-6
        load_N = force * 1e-3
        curves = {}
        for material in ELASTIC:
            modulus_Pa = reduced_modulus(material) * 1e9
            depth_m = (3 * load_N / (4 * modulus_Pa * np.sqrt(radius_m))) ** (2 / 3)
            measured_m = depth_m + compliance_m_per_N * load_N
            curves[material] = (measured_m - measured_m[0]) * 1e9
        for target in ELASTIC:
            with self.subTest(target=target):
                refs = {m: y for m, y in curves.items() if m != target}
                fit = predict(force, refs, target)
                self.assertAlmostEqual(fit.radius_um, 6.2)
                self.assertAlmostEqual(fit.compliance_nm_per_mN, 0.8)
                np.testing.assert_allclose(fit.constant, curves[target], atol=1e-10)
                np.testing.assert_allclose(fit.paired, curves[target], atol=1e-10)

    def test_target_cannot_be_a_reference(self):
        with self.assertRaisesRegex(ValueError, "other two"):
            predict(grid(5), {"FS": grid(5), "Si": grid(5)}, "Si")


class MeasuredTransfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = read_curves()
        cls.cases = compare(cls.curves)

    def test_material_exclusion_including_matched_peaks(self):
        for target in ELASTIC:
            reduced = {key: c for key, c in self.curves.items() if key[0] != target}
            for peaks in ((30, 40), (10,), (20,), (30,), (40,)):
                with self.subTest(target=target, peaks=peaks):
                    full = calibrate(self.curves, target, peaks, grid(5))
                    blind = calibrate(reduced, target, peaks, grid(5))
                    for model in ("nominal", "constant", "paired"):
                        np.testing.assert_array_equal(getattr(full, model), getattr(blind, model))

    def test_independent_slope_intercept_solution(self):
        for case in self.cases:
            refs = case.main.references
            x = [reduced_modulus(m) ** (-2 / 3) for m in refs]
            medians = [np.median(np.concatenate([self.curves[m, p] for p in (30, 40)]),
                                 axis=0)[:len(case.force)] for m in refs]
            a, b = np.linalg.solve(np.column_stack([x, np.ones(2)]), medians)
            depth = a * reduced_modulus(case.target) ** (-2 / 3) + b
            np.testing.assert_allclose(case.main.paired, depth, atol=1e-10)
            self.assertAlmostEqual(sum(case.main.weights), 1)
            self.assertEqual(bool(min(case.main.weights) > 0), case.target == "Si")

    def test_repeats_and_windows(self):
        self.assertEqual(len(self.curves), 12)
        self.assertEqual(sum(map(len, self.curves.values())), 224)
        wanted = {(m, p, u) for m in ELASTIC for p, u in [(10, 5), (20, 5), (20, 15)]}
        self.assertEqual({(c.target, c.peak, c.force[-1]) for c in self.cases}, wanted)
        self.assertEqual(len(self.cases), 9)
        for case in self.cases:
            self.assertEqual(len(case.force), 17 if case.force[-1] == 5 else 57)
            self.assertEqual(case.main.paired[0], 0)
            self.assertEqual(case.main.constant[0], 0)

    def test_results_match_saved_tables(self):
        results = DATA.parent / "results"
        summary = json.loads((results / "summary.json").read_text(encoding="utf-8"))
        with (results / "traces.csv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), sum(len(c.force) for c in self.cases))
        for case, row in zip(self.cases, summary["comparisons"], strict=True):
            self.assertEqual((case.target, case.peak, case.force[-1]),
                             (row["target"], row["test_peak_mN"], row["force_interval_mN"][1]))
            for model, error in case.errors().items():
                self.assertAlmostEqual(error, row["rmse_nm"][model], places=8)
            for peak, error in case.single_peak_errors.items():
                saved = row["single_calibration_peak_mN_to_paired_rmse_nm"][str(peak)]
                self.assertAlmostEqual(error, saved, places=8)
            subset = [r for r in rows if r["target"] == case.target
                      and int(r["test_peak_mN"]) == case.peak
                      and int(r["upper_mN"]) == case.force[-1]]
            np.testing.assert_array_equal([float(r["force_mN"]) for r in subset], case.force)
            for method in ("nominal", "constant", "paired", "matched_peak_paired"):
                delta = [float(r[method + "_nm"]) - float(r["measured_median_nm"]) for r in subset]
                self.assertAlmostEqual(rmse(delta), case.errors()[method], places=8)

    def test_repeat_comparison(self):
        close = []
        for c in self.cases:
            scores = c.errors()
            self.assertLess(scores["paired"], min(scores["constant"], scores["nominal"]))
            if scores["paired"] <= scores["repeat"]:
                close.append((c.target, c.peak, c.force[-1]))
        self.assertEqual(close, [("Si", 10, 5), ("Si", 20, 5)])


class DataPreparation(unittest.TestCase):
    rows = [HEADINGS, UNITS, ("Load Segment Type", 2, 0, 0), (None, 8, 2, 1),
            (None, 4, 1, 2), (None, 6, 1, 3), ("Hold Segment Type", 99, 2, 4)]

    def test_loading_only_with_ties_and_nonzero_offset(self):
        h = loading_branch(self.rows, np.array([1.0, 1.5, 2.0]))
        np.testing.assert_allclose(h, [0, 1.5, 3])

    def test_no_force_extrapolation_or_unit_guessing(self):
        with self.assertRaisesRegex(ValueError, "span"):
            loading_branch(self.rows, grid(5))
        with self.assertRaisesRegex(ValueError, "units"):
            loading_branch([HEADINGS, (None, "um", "N", "s")], grid(5))

    def test_corrupt_cache_is_rejected_and_preserved(self):
        item = {"url": "https://data.nist.gov/example.xlsx", "bytes": 3,
                "sha256": hashlib.sha256(b"abc").hexdigest()}
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            path = folder / "example.xlsx"
            path.write_bytes(b"bad")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                verified_file(folder, item, offline=True)
            self.assertEqual(path.read_bytes(), b"bad")


if __name__ == "__main__":
    unittest.main()
