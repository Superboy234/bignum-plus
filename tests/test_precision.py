"""Precision checks against held-out table samples and interpolation invariants."""

import unittest

from bignum_plus import BigNum
from bignum_plus._constants import CRITICAL_TETR_VALUES


class CriticalPrecisionTests(unittest.TestCase):
    def test_held_out_samples_improve_over_linear_interpolation(self):
        linear_errors = []
        cubic_errors = []
        for row in CRITICAL_TETR_VALUES:
            coarse = row[::2]
            for index in range(1, 10, 2):
                expected = row[index]
                linear_errors.append(abs((row[index - 1] + row[index + 1]) / 2 - expected))
                cubic_errors.append(abs(BigNum._interpolate_critical_row(index / 10, coarse) - expected))
        self.assertLess(sum(cubic_errors), sum(linear_errors) / 4)
        self.assertLess(max(cubic_errors), max(linear_errors))

    def test_knots_monotonicity_and_inverse(self):
        for row in CRITICAL_TETR_VALUES:
            for index, expected in enumerate(row):
                self.assertEqual(BigNum._interpolate_critical_row(index / 10, row), expected)
            previous = row[0]
            for index in range(501):
                height = index / 500
                value = BigNum._interpolate_critical_row(height, row)
                self.assertGreaterEqual(value, previous)
                self.assertLessEqual(value, row[-1])
                self.assertAlmostEqual(BigNum._invert_critical_row(value, row), height, places=13)
                previous = value


if __name__ == "__main__":
    unittest.main()
