import unittest
from fractions import Fraction

from k3sparselab.core import (
    alpha_in_range, bound, c5_blowup_opt, census, greedy_sparse,
    is_triangle_free, kab_opt, kab_violations, mycielski_m4,
    opt_lp, opt_sparse, opt_unbalanced, petersen,
)


class TestBound(unittest.TestCase):
    def test_balanced_bound_formula(self):
        # alpha = 1/k gives n^2 / (k (k+1)^2)
        for k in range(1, 7):
            n = k * (k + 1) * 3
            self.assertEqual(bound(n, k, n // k),
                             Fraction(n * n, k * (k + 1) ** 2))

    def test_alpha_range(self):
        self.assertTrue(alpha_in_range(7, 2, 3))    # 3/7 in [7/18, 1/2]
        self.assertTrue(alpha_in_range(12, 6, 2))   # alpha = 1/6 = 1/k
        self.assertFalse(alpha_in_range(7, 2, 2))   # 2/7 < 7/18
        self.assertFalse(alpha_in_range(6, 2, 4))   # alpha > 1/k


class TestCensus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r6 = census(6, [(2, 3), (1, 4), (3, 2)])

    def test_counts(self):
        self.assertEqual(self.r6["total"], 5789)

    def test_balanced_k2(self):
        d = self.r6[(2, 3)]
        self.assertEqual(sorted(d["dist"].items()),
                         [(0, 4106), (1, 1662), (2, 21)])
        self.assertEqual(d["worst"], 2)
        self.assertEqual(Fraction(d["worst"]), bound(6, 2, 3))
        # extremal: K_{2,4} (15 labelled) and K_{1,5} (6 labelled)
        self.assertEqual(d["worst_degseq"][(8, (2, 2, 2, 2, 4, 4))], 15)
        self.assertEqual(d["worst_degseq"][(5, (1, 1, 1, 1, 1, 5))], 6)

    def test_k1_s4_tight_k33(self):
        d = self.r6[(1, 4)]
        self.assertEqual(d["worst"], 3)
        self.assertEqual(Fraction(3), bound(6, 1, 4))
        self.assertEqual(d["worst_degseq"][(9, (3,) * 6)], 10)

    def test_k3_s2_breaks_literal_bound(self):
        d = self.r6[(3, 2)]
        self.assertEqual(d["worst"], 1)
        self.assertGreater(Fraction(1), bound(6, 3, 2))  # bound = 3/4

    def test_greedy_gap(self):
        self.assertEqual(sorted(self.r6[(2, 3)]["greedy_gap"].items()),
                         [(0, 3691), (1, 1477), (2, 621)])


class TestCompleteBipartite(unittest.TestCase):
    def test_k25_counterexample(self):
        self.assertEqual(kab_opt(2, 5, 2, 3), 2)
        self.assertEqual(bound(7, 2, 3), Fraction(14, 9))
        self.assertGreater(kab_opt(2, 5, 2, 3), bound(7, 2, 3))

    def test_tight_family_all_k(self):
        for k in range(1, 7):
            for mult in (1, 2, 3, 5):
                n = k * (k + 1) * mult
                a = n // (k + 1)
                self.assertEqual(Fraction(kab_opt(a, n - a, k, n // k)),
                                 bound(n, k, n // k))

    def test_tight_family_alpha_sweep(self):
        n, k, a = 60, 2, 20
        for s in range(20, 31):
            self.assertEqual(Fraction(kab_opt(a, n - a, k, s)),
                             bound(n, k, s))

    def test_peak_at_n_over_k_plus_1(self):
        n, k, s = 60, 2, 30
        vals = {a: kab_opt(a, n - a, k, s) for a in range(1, n)}
        peak = max(vals.values())
        self.assertEqual(peak, 200)
        self.assertEqual([a for a, v in vals.items() if v == peak],
                         [19, 20, 40, 41])
        self.assertEqual(vals[30], 0)  # K_{30,30}: take each side

    def test_violations_exist_and_are_small_n(self):
        v = kab_violations(16)
        self.assertEqual(len(v), 77)
        self.assertIn((7, 2, 3, 2, 2, Fraction(14, 9)), v)

    def test_kab_matches_brute_force(self):
        for a, b in [(2, 4), (3, 3), (1, 5), (2, 5)]:
            n = a + b
            e = [(i, a + j) for i in range(a) for j in range(b)]
            self.assertTrue(is_triangle_free(n, e))
            for k, s in [(1, 3), (2, n // 2)]:
                if k * s <= n:
                    self.assertEqual(kab_opt(a, b, k, s),
                                     opt_sparse(n, e, k, s))


class TestC5Blowup(unittest.TestCase):
    def test_ratio_four_fifths(self):
        for m in (2, 4, 6, 10):
            n = 5 * m
            for s in (3 * n // 5, 3 * n // 4, n - 1):
                o, _ = c5_blowup_opt(m, s)
                self.assertEqual(Fraction(o, 1) / bound(n, 1, s),
                                 Fraction(4, 5))


class TestNamedGraphs(unittest.TestCase):
    def test_petersen(self):
        n, e = petersen()
        self.assertTrue(is_triangle_free(n, e))
        self.assertEqual(opt_sparse(n, e, 2, 5), 2)
        self.assertEqual(opt_sparse(n, e, 1, 8), 9)

    def test_mycielski_m4(self):
        n, e = mycielski_m4()
        self.assertEqual((n, len(e)), (11, 20))
        self.assertTrue(is_triangle_free(n, e))
        self.assertEqual(opt_sparse(n, e, 2, 5), 2)
        self.assertEqual(greedy_sparse(n, e, 2, 5), 3)  # greedy fails


class TestAblations(unittest.TestCase):
    def test_unbalanced_kills_optimum(self):
        for a, b in [(2, 4), (1, 5), (2, 5)]:
            n = a + b
            e = [(i, a + j) for i in range(a) for j in range(b)]
            self.assertEqual(opt_unbalanced(n, e, 2), 0)
            self.assertEqual(kab_opt(a, b, 2, n // 2), 2)

    def test_lp_objective_values(self):
        n, e = petersen()
        # max-optimal pair spans (2,2) up to order in the best case
        self.assertLessEqual(opt_lp(n, e, 2, 5, 1), 4)
        self.assertLessEqual(opt_lp(n, e, 2, 5, 2), 8)


if __name__ == "__main__":
    unittest.main()
