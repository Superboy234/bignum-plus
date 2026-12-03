"""Deterministic boundary and property checks for the public numeric APIs."""

import itertools
import json
import math
import operator
import random
import sys
import unittest
from fractions import Fraction

from bignum_plus import BigNum, TetrationSegment, recover_tetration_segment_intervals
from bignum_plus._constants import MAX_FLOAT_LOG, MAX_SIG


class NumericEdgeTests(unittest.TestCase):
    def test_normalization_at_adjacent_binary64_boundaries(self):
        boundaries = (0., MAX_SIG, -MAX_SIG, MAX_FLOAT_LOG, -MAX_FLOAT_LOG,
                      math.log10(MAX_FLOAT_LOG), -math.log10(MAX_FLOAT_LOG))
        for boundary, layers, sign in itertools.product(boundaries, range(5), (-1, 1)):
            for top in (math.nextafter(boundary, -math.inf), boundary,
                        math.nextafter(boundary, math.inf)):
                number = BigNum.from_layers(top, layers, sign)
                with self.subTest(top=top, layers=layers, sign=sign):
                    self.assertTrue(number.isfinite())
                    self.assertEqual(number.copy().update_self(), number)
                    decoded = BigNum.from_json(json.loads(json.dumps(number.to_json(), allow_nan=False)))
                    self.assertEqual(decoded, number)

    def test_seeded_arithmetic_against_binary64(self):
        rng = random.Random(20261203)
        for _ in range(2000):
            x, y = (rng.choice((-1, 1)) * 10 ** rng.uniform(-300, 300) for _ in range(2))
            a, b = BigNum.from_float(x), BigNum.from_float(y)
            for operation in (operator.add, operator.sub, operator.mul, operator.truediv):
                expected = operation(x, y)
                if not math.isfinite(expected):
                    continue
                actual = operation(a, b).to_float(percision=False)
                with self.subTest(x=x, y=y, operation=operation.__name__):
                    self.assertIsNotNone(actual)
                    self.assertTrue(math.isclose(actual, expected, rel_tol=2e-12,
                                                 abs_tol=8 * math.ulp(0.)))

    def test_special_arithmetic_and_negative_base_parity(self):
        zero, one, inf, nan = map(BigNum.from_float, (0., 1., math.inf, math.nan))
        for value in (inf - inf, inf * zero, inf / inf, zero / zero, zero ** zero,
                      nan + one, one * nan, BigNum.from_int(-2) ** .5):
            self.assertTrue(value.isnan())
        self.assertEqual(one / zero, inf)
        self.assertEqual(one / inf, zero)
        self.assertEqual(inf.reciprocal(), zero)
        for exponent in (2**60, 2**60 + 1, -2**60, -2**60 - 1):
            self.assertEqual(BigNum.from_int(-1) ** exponent, -1 if exponent & 1 else 1)
        for degree in (-3, 3):
            result = BigNum.from_int(-8).root(degree)
            self.assertTrue(math.isclose(float(result), -.5 if degree < 0 else -2))
        self.assertTrue(BigNum.from_int(-8).root(2).isnan())
        self.assertTrue(one.root(0).isnan())

    def test_zero_power_iterations_are_identity(self):
        original = BigNum.from_int(3)
        result = original.iterated_pow(2, 0)
        self.assertEqual(result, original)
        self.assertIsNot(result, original)
        self.assertEqual(original.iterated_pow(2, 2), 81)
        for count in (-1, 1.5):
            with self.assertRaises(ValueError):
                original.iterated_pow(2, count)

    def test_extended_float_functions(self):
        for sign in (-1, 1):
            for text in ("inf", "1e1000"):
                value = BigNum.from_str(text) * sign
                self.assertEqual(value.arctan(), sign * math.pi / 2)
                self.assertEqual(value.tanh(), sign)
                self.assertEqual(value.sinh(), sign * math.inf)
                self.assertEqual(value.cosh(), math.inf)
                self.assertTrue(math.isnan(value.sin()))
                self.assertTrue(math.isnan(value.arcsin()))
            inf = BigNum.from_float(sign * math.inf)
            self.assertEqual(inf.asinh(), sign * math.inf)
            huge = BigNum.from_str("1e1000") * sign
            self.assertAlmostEqual(huge.asinh(), sign * (1000 * math.log(10) + math.log(2)), places=11)
        self.assertTrue(math.isnan(BigNum.from_str("-inf").acosh()))
        self.assertAlmostEqual(BigNum.from_str("1e1000").acosh(),
                               1000 * math.log(10) + math.log(2), places=11)

    def test_minimum_subnormal_rounding_and_conversion(self):
        for sign in (-1, 1):
            value = BigNum.from_float(sign * math.ulp(0.))
            self.assertNotEqual(value, 0)
            self.assertEqual(float(value), sign * math.ulp(0.))
            self.assertEqual(math.floor(value), -1 if sign < 0 else 0)
            self.assertEqual(math.ceil(value), 0 if sign < 0 else 1)
            self.assertEqual(math.trunc(value), 0)
            self.assertEqual(round(value), 0)
        for text in ("", "0", "-0", "1e-100000", "-1e100000", "4.25F-1000"):
            value = BigNum.from_str(text)
            self.assertEqual(BigNum.from_str(value.f_notation()), value)
        for text in ("--1", "++1", "1e", "10^()", "2^^;1", "2^^1;", "1F1.5"):
            self.assertTrue(BigNum.from_str(text).isnan(), text)

    def test_special_and_layered_operation_matrix_does_not_raise(self):
        values = [BigNum.from_float(x) for x in (0, 1, -1, math.inf, -math.inf, math.nan,
                                                 math.ulp(0.), sys.float_info.max)]
        values += [BigNum.from_layers(top, layer, sign) for top, layer, sign in
                   itertools.product((-100., 100.), (1, 2, 10), (-1, 1))]
        for a, b in itertools.product(values, repeat=2):
            for operation in (operator.add, operator.sub, operator.mul, operator.truediv, operator.pow):
                result = operation(a, b)
                self.assertIsInstance(result, BigNum)
                if result.isfinite():
                    self.assertEqual(result.copy().update_self(), result)


class HyperEdgeTests(unittest.TestCase):
    def test_negative_near_zero_height_stays_below_one(self):
        for text in ("1.001", "1.1", "1.4", "1.45", "1.7", "2", "10", "20", "100", "1e1000"):
            base = BigNum.from_str(text)
            for analytic in (False, True):
                for h in (-math.ulp(0.), -1e-17, -1e-16):
                    result = base.tetrate(h, analytic=analytic)
                    self.assertTrue(0 < result <= 1, (text, h, repr(result)))

    def test_adjacent_heights_at_minus_one_and_domain_boundary(self):
        for text in ("1.001", "1.4", "1.7", "2", "10", "20", "100", "1e1000"):
            base = BigNum.from_str(text)
            self.assertGreater(base.tetrate(math.nextafter(-1., 0.)), 0)
            self.assertLess(base.tetrate(math.nextafter(-1., -2.)), 0)
            self.assertEqual(base.tetrate(-1), 0)
            self.assertTrue(base.tetrate(-2).isnan())
            self.assertTrue(base.tetrate(math.nextafter(-2., -3.)).isnan())
            self.assertTrue(base.tetrate(math.nextafter(-2., 0.)).isfinite())

    def test_lambertw_immediately_above_branch_point(self):
        # Independent 80-digit mpmath references for the exact binary64 x.
        x = math.nextafter(-1 / math.e, 0.)
        for branch, expected in ((0, -.9999999846957458715), (-1, -1.0000000153042542846)):
            self.assertAlmostEqual(BigNum.lambertw_float(x, branch), expected, places=14)

    def test_fractional_recurrence_and_inverse_on_seeded_heights(self):
        rng = random.Random(39202612)
        for text in ("1.1", "1.4", "1.45", "1.7", "2", "10", "20", "100", "1e1000"):
            base = BigNum.from_str(text)
            for _ in range(40):
                h = rng.uniform(-1.99, 3.)
                result = base.tetrate(h)
                self.assertTrue(result.isfinite())
                self.assertAlmostEqual(result.slog(base), h, places=7)
                self.assertTrue(base.tetrate(h + 1).isclose(base ** result, eps=2e-10))

    def test_iteration_budget_and_height_zero(self):
        for base in (2, 20, 100):
            number = BigNum.from_int(base)
            self.assertTrue(number.tetrate(1, max_iters=0).isnan())
            self.assertTrue(number.tetrate(-1, max_iters=0).isnan())
            self.assertEqual(number.tetrate(0, payload=7, max_iters=0), 7)

    def test_fractional_super_roots_at_tables_and_large_bases(self):
        for text in ("1.4", "1.7", "2", "10", "20", "30", "100", "1000", "1e1000"):
            base = BigNum.from_str(text)
            for h in (.1, .5, 1.5, 2.):
                value = base.tetrate(h)
                recovered = value.sroot(h)
                self.assertFalse(recovered.isnan(), (text, h))
                self.assertAlmostEqual(float(recovered.logn(base)), 1., places=7)
                self.assertTrue(recovered.tetrate(h).isclose(value, eps=1e-9))
        # These formerly bracketed an isolated table point and missed a
        # fallback root outside that artificial bracket.
        for b, h in ((304.64904866039296, .08636416807595781),
                     (128.1930775009979, .09818070209750253),
                     (93.96052658639323, 1.7952451513441887)):
            base = BigNum.from_float(b)
            value = base.tetrate(h)
            recovered = value.sroot(h)
            self.assertFalse(recovered.isnan())
            self.assertAlmostEqual(float(recovered.logn(base)), 1., places=7)

    def test_higher_layer_fallback_and_custom_segment_seams(self):
        for text in ("1e1e300", "1e1e1000"):
            base = BigNum.from_str(text)
            for h in (-1.9999, -1.75, -1.5, -1.4, -.4, .5):
                self.assertTrue(base.tetrate(h).isfinite(), (text, h))
        for text in ("1.0001", "1.4", "2", "1e300"):
            b = Fraction(text)
            segment = TetrationSegment(
                (Fraction(0), Fraction(3, 4), Fraction(1)),
                (Fraction(1), 1 + (b - 1) / 100, b))
            base = BigNum.from_str(text)
            for h in (math.nextafter(-2., 0), math.nextafter(-1., -2.), math.nextafter(-1., 0.)):
                value = base.tetrate(h, segment=segment)
                self.assertTrue(value.isfinite())
                self.assertAlmostEqual(value.slog(base, segment=segment), h, places=14)


class SamplingEdgeTests(unittest.TestCase):
    def test_interval_certificates_against_seeded_rational_truths(self):
        rng = random.Random(20260312)
        accepted = 0
        for _ in range(60):
            xs = (Fraction(0), *(Fraction(i, 6) for i in range(1, 6)), Fraction(1))
            ys = (Fraction(1), *(1 + Fraction(i, 1000) for i in sorted(rng.sample(range(1, 1000), 5))), Fraction(2))
            forward = [(x, max(Fraction(1), y - Fraction(1, 10000)),
                        min(Fraction(2), y + Fraction(1, 10000))) for x, y in zip(xs[1:-1], ys[1:-1])]
            segment = recover_tetration_segment_intervals(
                2, forward=forward, height_tolerance="0.3", value_tolerance="0.3")
            if segment is None:
                continue
            accepted += 1
            truth = TetrationSegment(xs, ys)
            for x in xs + segment.heights:
                self.assertLessEqual(abs(truth.tetrate(x) - segment.tetrate(x)), Fraction("0.3"))
            for y in ys + segment.values:
                self.assertLessEqual(abs(truth.slog(y) - segment.slog(y)), Fraction("0.3"))
        self.assertGreater(accepted, 10)


if __name__ == "__main__":
    unittest.main()
