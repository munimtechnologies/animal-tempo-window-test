# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name. Standard library only.
import io
import math
import random
import unittest
import zipfile

import tempo_window as tw


class TestParsing(unittest.TestCase):
    def test_parse_times_sorts_and_skips_text(self):
        self.assertEqual(tw.parse_times("0.5,30\n0.0,31\nheader,x\n\n1.0,32\n"), [0.0, 0.5, 1.0])

    def test_ioi_stats_regular_train(self):
        st = tw.ioi_stats([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
        self.assertEqual(st["n_intervals"], 5)
        self.assertAlmostEqual(st["tempo_hz"], 2.0)
        self.assertAlmostEqual(st["cv"], 0.0)
        self.assertTrue(tw.is_isochronous(st))

    def test_too_few_intervals(self):
        st = tw.ioi_stats([0.0, 0.5, 1.0, 1.5, 2.0])
        self.assertEqual(st["n_intervals"], 4)
        self.assertFalse(tw.is_isochronous(st))

    def test_irregular_train_fails_cv(self):
        st = tw.ioi_stats([0.0, 0.1, 1.0, 1.1, 2.0, 2.1])
        self.assertGreater(st["cv"], 0.25)
        self.assertFalse(tw.is_isochronous(st))

    def test_table_column(self):
        self.assertEqual(tw.table_column("name,freq_hz\na,2.5\nb,3\nc,x\n"), [2.5, 3.0])
        self.assertIsNone(tw.table_column("0.1,35\n0.2,36\n"))
        self.assertIsNone(tw.table_column("time,frequency\n0.1,35\n"))

    def test_ids_and_groups(self):
        self.assertEqual(tw.xc_id("xenocanto/XC966674-large.csv"), "966674")
        self.assertIsNone(tw.xc_id("xenocanto/notes.csv"))
        self.assertEqual(tw.group_from_path("xenocanto/Birds/XC1-large.csv"), "birds")
        self.assertEqual(tw.group_from_path("xenocanto/land mammals/XC2.csv"), "land mammals")
        self.assertIsNone(tw.group_from_path("xenocanto/XC3.csv"))

    def test_load_zip(self):
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w") as z:
            z.writestr("xenocanto/Frogs/XC10-large.csv", "\n".join("%.1f,2" % (0.5 * i) for i in range(7)))
            z.writestr("xenocanto/Frogs/XC10-zcopy.csv", "0,1\n1,1\n")
            z.writestr("__MACOSX/._XC11.csv", "junk")
            z.writestr("xenocanto/XC12-large.csv", "0,1\n0.1,1\n")
        report, clicks, table = tw.load_zip(buf.getvalue())
        self.assertIsNone(table)
        self.assertEqual(report["n_click_files"], 2)
        self.assertEqual(report["n_duplicate_ids"], 1)
        self.assertEqual(report["n_click_isochronous"], 1)
        iso = [c for c in clicks if c["isochronous"]][0]
        self.assertEqual(iso["group"], "frogs")
        self.assertAlmostEqual(iso["tempo_hz"], 2.0)
        self.assertEqual(tw.window_from_clicks(clicks), 10.0)


class TestWindowNull(unittest.TestCase):
    def test_cdf_edges_and_continuity(self):
        W, U = 10.0, 20.0
        self.assertEqual(tw.null_cdf(0.5, U, W), 0.0)
        self.assertEqual(tw.null_cdf(U, U, W), 1.0)
        self.assertAlmostEqual(tw.null_cdf(U * 0.999999, U, W), 1.0, places=5)
        b = 0.6
        left = (W * (b - 0.5) - 5 * math.log(b / 0.5)) / (tw.C0 + math.log(U / b))
        self.assertAlmostEqual(tw.null_cdf(b, U, W), left)
        self.assertAlmostEqual(tw.null_cdf(b * 1.0000001, U, W), left, places=6)
        prev = 0.0
        for i in range(1, 400):
            g = tw.null_cdf(0.5 + i * 0.05, U, W)
            self.assertGreaterEqual(g, prev)
            prev = g

    def test_band_prob_hand_values(self):
        self.assertAlmostEqual(tw.C0, 0.0883922, places=6)
        self.assertAlmostEqual(tw.band_prob(20.0, 10.0), 0.55231, places=4)
        self.assertAlmostEqual(tw.band_prob(10.0, 10.0), 0.68423, places=4)

    def test_band_prob_matches_simulation(self):
        rng = random.Random(1)
        n = 20000
        k = sum(1 for _ in range(n) if 0.5 <= tw.null_draw(rng, 20.0, 10.0) <= 4.0)
        self.assertLess(abs(k / n - tw.band_prob(20.0, 10.0)), 0.02)

    def test_band_excess(self):
        D, k, p0 = tw.band_excess([1.0, 2.0, 3.0, 10.0], 10.0)
        self.assertEqual(k, 3)
        self.assertAlmostEqual(p0, 0.68423, places=4)
        self.assertAlmostEqual(D, 3 - 4 * p0)

    def test_ks_at_least_one_over_n(self):
        fs = [0.7, 1.5, 3.0, 8.0]
        self.assertGreaterEqual(tw.ks_stat(fs, 10.0), 0.25 - 1e-12)

    def test_lognormal_window_draw_respects_window(self):
        rng = random.Random(2)
        for _ in range(500):
            f = tw.lognormal_window_draw(rng, 1.1, 0.9, 12.0, 10.0)
            self.assertTrue(0.5 < f <= 12.0)


class TestStats(unittest.TestCase):
    def test_binom_upper(self):
        self.assertAlmostEqual(tw.binom_upper(4, 0, 0.3), 1.0)
        self.assertAlmostEqual(tw.binom_upper(2, 2, 0.5), 0.25)

    def test_p_values(self):
        null = sorted([0.0, 1.0, 2.0, 3.0])
        self.assertAlmostEqual(tw.upper_p(null, 2.0), 3 / 5)
        self.assertAlmostEqual(tw.upper_p(null, 5.0), 1 / 5)
        self.assertAlmostEqual(tw.lower_p(null, 0.0), 2 / 5)

    def test_kruskal_wallis(self):
        self.assertAlmostEqual(tw.kw_h([1, 2, 3, 4, 5, 6], list("aaabbb")), 27 / 7)

    def test_avg_ranks_ties(self):
        self.assertEqual(tw.avg_ranks([5, 1, 5, 2]), [3.5, 1.0, 3.5, 2.0])

    def test_analyse_small_run(self):
        rng = random.Random(3)
        fs = [tw.null_draw(rng, 15.0, 10.0) for _ in range(40)]
        groups = (["birds"] * 20) + (["bats"] * 20)
        res = tw.analyse(fs, 10.0, groups, boot=200, power_sims=50, perm=99, seed=5)
        self.assertIn(res["headline"].split("_UNDERPOWERED")[0],
                      ("WINDOW_EXPLAINS", "PREFERRED_TEMPO_BEYOND_WINDOW", "NOT_FLAT_BUT_NO_DELTA_EXCESS"))
        self.assertTrue(res["T3"]["available"])
        self.assertTrue(0 < res["T1"]["p_upper"] <= 1)
        fc = tw.forecast_outcomes(res, True, 10.0, "clicks")
        self.assertEqual(fc["n_scored"], 12)


if __name__ == "__main__":
    unittest.main()
