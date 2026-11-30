"""Regression tests for enclosed fractional tetration and its inverse."""

import importlib.util
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction

from bignum_plus import RegularTetration


@unittest.skipUnless(importlib.util.find_spec("flint"), "python-flint is optional")
class RegularTetrationTests(unittest.TestCase):
    def setUp(self):
        self.tower = RegularTetration("1.4")

    def test_integer_recurrence_and_fractional_round_trip(self):
        self.assertEqual(self.tower.tetrate(0.5), self.tower.tetrate("0.5"))
        for height, expected in ((-1, 0), (0, 1), (1, Fraction(7, 5))):
            self.assertEqual(self.tower.tetrate_bounds(height), (expected, expected))
            self.assertEqual(self.tower.slog_bounds(expected), (height, height))

        with localcontext() as context:
            context.prec = 80
            base = Decimal("1.4")
            for text in ("-1.99999", "-1.6", "-0.7", "0.5", "3.75"):
                with self.subTest(height=text):
                    height = Fraction(text)
                    lo, hi = self.tower.tetrate_bounds(height)
                    self.assertLessEqual(hi - lo, Fraction("1e-30"))
                    self.assertLessEqual(self.tower.slog_bounds(lo)[0], height)
                    self.assertGreaterEqual(self.tower.slog_bounds(hi)[1], height)
                    values = [(base.ln() * (Decimal(x.numerator) / x.denominator)).exp()
                              for x in (lo, hi)]
                    next_lo, next_hi = self.tower.tetrate_bounds(height + 1)
                    self.assertLessEqual(next_lo, Fraction(values[1]))
                    self.assertGreaterEqual(next_hi, Fraction(values[0]))

    def test_direct_slog_agrees_with_long_orbit(self):
        from flint import arb, ctx
        from research.verify_subcritical import koenigs_height

        lo, hi = self.tower.slog_bounds("1.2")
        with ctx.workprec(256):
            log_base = arb("1.4").log()
            multiplier = -(-log_base).lambertw()
            reference = koenigs_height(-multiplier.log(), multiplier - log_base * arb("1.2"), 320)
            self.assertLess(arb(lo.numerator) / lo.denominator, reference)
            self.assertGreater(arb(hi.numerator) / hi.denominator, reference)

    def test_certified_table_uses_the_same_branch(self):
        options = dict(height_tolerance="0.025", value_tolerance="0.015")
        segment = self.tower.tabulate(**options, max_samples=127)
        self.assertIsNotNone(segment)
        self.assertIsNone(self.tower.tabulate(**options, max_samples=0))
        for i in range(1, 10):
            h = Fraction(i, 10)
            y = 1 + (self.tower.base - 1) * h
            for bound in self.tower.tetrate_bounds(h):
                self.assertLessEqual(abs(segment.tetrate(h) - bound), Fraction("0.015"))
            for bound in self.tower.slog_bounds(y):
                self.assertLessEqual(abs(segment.slog(y) - bound), Fraction("0.025"))

    def test_domain_and_huge_height(self):
        with self.assertRaises(ValueError):
            self.tower.tetrate(-2)
        with self.assertRaises(ValueError):
            self.tower.slog("1.9")
        with self.assertRaises(ValueError):
            RegularTetration(2).tetrate(0)
        lo, hi = self.tower.tetrate_bounds("1e100")
        self.assertLessEqual(hi - lo, Fraction("1e-30"))
        self.assertGreater(lo, Fraction("1.88"))
        self.assertLess(hi, Fraction("1.89"))


if __name__ == "__main__":
    unittest.main()
