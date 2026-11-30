"""Tests for the real base-e tetration and super-logarithm backend."""

import unittest
from decimal import Decimal, Inexact, ROUND_UP, localcontext

from bignum_plus import slog_e, tetrate_e
from bignum_plus._natural import _CENTRAL_DELTA, _WORK_CONTEXT, _horner


class NaturalTetrationTests(unittest.TestCase):
    def test_integer_heights_match_repeated_exponentiation(self):
        self.assertEqual(tetrate_e(-1), 0)
        self.assertEqual(tetrate_e(0), 1)
        with localcontext() as context:
            context.prec = 60
            expected = Decimal(1)
            for height in range(1, 4):
                expected = expected.exp()
                with self.subTest(height=height):
                    self.assertLess(abs(tetrate_e(height) / expected - 1), Decimal("1e-29"))
                    self.assertLess(abs(slog_e(expected) - height), Decimal("1e-29"))

    def test_central_interval_matches_exponential_value_and_slope(self):
        with localcontext(_WORK_CONTEXT):
            polynomial = (Decimal(1), *_CENTRAL_DELTA)
            derivative = tuple(index * coefficient for index, coefficient in enumerate(polynomial) if index)
            left, right = Decimal("-0.5"), Decimal("0.5")
            expected = _horner(polynomial, left).exp()
            self.assertLess(abs(_horner(polynomial, right) - expected), Decimal("1e-57"))
            self.assertLess(
                abs(_horner(derivative, right) - expected * _horner(derivative, left)),
                Decimal("1e-57"),
            )
            derivative_lower_bound = derivative[0] - sum(
                abs(coefficient) * right**index
                for index, coefficient in enumerate(derivative)
                if index
            )
            self.assertGreater(derivative_lower_bound, right)

    def test_round_trip_across_seams_and_high_tower(self):
        with localcontext() as context:
            context.prec = 60
            for text in (
                "-1.9999", "-1.500000001", "-1.5", "-0.500000001",
                "-0.5", "-0.499999999", "0.499999999", "0.5",
                "0.500000001", "1.5", "2.8125", "3.5", "4",
            ):
                with self.subTest(height=text):
                    height = Decimal(text)
                    self.assertLess(abs(slog_e(tetrate_e(height)) - height), Decimal("1e-28"))

    def test_small_perturbations_survive_cancellation(self):
        above_minus_one = "-0." + "9" * 60
        below_minus_one = "-1." + "0" * 59 + "1"
        above_one = "1." + "0" * 99 + "1"
        self.assertGreater(tetrate_e(above_minus_one), Decimal("1e-60"))
        self.assertLess(tetrate_e(below_minus_one), Decimal("-1e-60"))
        self.assertGreater(slog_e(above_one), Decimal("9e-101"))
        self.assertLess(tetrate_e("-1." + "9" * 90), -207)
        self.assertEqual(slog_e("-1000"), -2)

    def test_domain_and_decimal_overflow(self):
        for invalid in ("bad", "NaN", "sNaN", "Infinity", "-Infinity"):
            with self.subTest(invalid=invalid):
                with self.assertRaises(ValueError):
                    tetrate_e(invalid)
                with self.assertRaises(ValueError):
                    slog_e(invalid)
        with self.assertRaises(ValueError):
            tetrate_e(-2)
        for height in ("4.49", 5, "1e1000"):
            with self.subTest(height=height):
                with self.assertRaises(OverflowError):
                    tetrate_e(height)
        with self.assertRaises(TypeError):
            tetrate_e(0.5)
        with self.assertRaises(TypeError):
            slog_e(True)

    def test_working_context_is_independent_of_the_caller(self):
        expected = tetrate_e("0.3125")
        expected_height = slog_e("2.25")
        with localcontext() as context:
            context.prec = 2
            context.Emax = 9
            context.rounding = ROUND_UP
            context.traps[Inexact] = True
            context.clear_flags()
            self.assertEqual(tetrate_e("0.3125"), expected)
            self.assertEqual(slog_e("2.25"), expected_height)
            self.assertEqual(context.prec, 2)
            self.assertEqual(context.rounding, ROUND_UP)
            self.assertFalse(context.flags[Inexact])
        self.assertEqual(len(expected.as_tuple().digits), 30)
        self.assertEqual(len(expected_height.as_tuple().digits), 30)


if __name__ == "__main__":
    unittest.main()
