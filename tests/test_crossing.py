"""Checks of the certified height bounds against direct tower iteration."""

import builtins
from decimal import Decimal
from importlib.util import find_spec
import unittest
from unittest.mock import patch

from bignum_plus import tower_crossing_height_bounds


class CrossingInputTests(unittest.TestCase):
    def test_invalid_inputs(self):
        for mu in (0, "-1e-6", "1e-3", "NaN", "Infinity", "typo"):
            with self.subTest(mu=mu), self.assertRaises(ValueError):
                tower_crossing_height_bounds(mu)
        for threshold in ("-0.0001", "0.1", "-Infinity"):
            with self.subTest(threshold=threshold), self.assertRaises(ValueError):
                tower_crossing_height_bounds("1e-6", threshold=threshold)
        with self.assertRaises(TypeError):
            tower_crossing_height_bounds(1e-6)

    def test_dependency_is_optional_until_called(self):
        original_import = builtins.__import__

        def import_without_flint(name, *args, **kwargs):
            if name == "flint":
                raise ModuleNotFoundError("No module named 'flint'", name="flint")
            return original_import(name, *args, **kwargs)

        with patch("builtins.__import__", side_effect=import_without_flint):
            with self.assertRaisesRegex(ImportError, "requires python-flint"):
                tower_crossing_height_bounds("1e-6")


@unittest.skipUnless(find_spec("flint"), "python-flint is optional")
class CertifiedCrossingTests(unittest.TestCase):
    @staticmethod
    def _direct_height(mu: str, threshold: str = "0.0625") -> int:
        # Use the original tower variable and exponentiation, independently
        # of the normalized recurrence and the bound's phase function. Arb
        # comparisons certify the side of the threshold at every iterate.
        from flint import arb, ctx

        with ctx.workprec(192):
            offset = arb(mu)
            log_base = (offset - 1).exp()
            target = (arb(threshold) + 1 - offset) / log_base
            value = arb(1)
            for height in range(100_000):
                if value >= target:
                    return height
                if not value < target:
                    raise AssertionError(f"direct iteration straddled the threshold at {height}")
                value = (log_base * value).exp()
            raise AssertionError("direct iteration did not reach the threshold")

    def test_default_threshold_matches_direct_iteration(self):
        expected_bounds = [(409, 409), (1369, 1370), (4407, 4408), (14014, 14014), (44393, 44394)]
        for exponent, expected in enumerate(expected_bounds, 4):
            mu = f"1e-{exponent}"
            with self.subTest(mu=mu):
                bounds = tower_crossing_height_bounds(mu)
                exact = self._direct_height(mu)
                self.assertEqual(bounds, expected)
                self.assertLessEqual(bounds[0], exact)
                self.assertLessEqual(exact, bounds[1])

    def test_other_thresholds(self):
        for threshold in ("0", "0.0001", "0.03"):
            with self.subTest(threshold=threshold):
                lo, hi = tower_crossing_height_bounds(Decimal("1e-6"), threshold=Decimal(threshold))
                exact = self._direct_height("1e-6", threshold)
                self.assertLessEqual(lo, exact)
                self.assertLessEqual(exact, hi)
                self.assertIn(hi - lo, (0, 1))

    def test_extremely_small_offset_has_a_unique_height(self):
        exact = 444_288_293_815_836_624_666
        self.assertEqual(tower_crossing_height_bounds("1e-40"), (exact, exact))
        center = 222_144_146_907_918_312_333
        self.assertEqual(tower_crossing_height_bounds("1e-40", threshold=0), (center, center))

    def test_precision_adapts_and_restores_the_arb_context(self):
        from flint import ctx

        with ctx.workprec(37):
            with patch("bignum_plus._crossing._MAX_WORK_PRECISION", 128):
                with self.assertRaises(ArithmeticError):
                    tower_crossing_height_bounds("1e-120", threshold="1e-60")
            self.assertEqual(ctx.prec, 37)
            lo, hi = tower_crossing_height_bounds("1e-120", threshold="1e-60")
            self.assertEqual(ctx.prec, 37)
            self.assertIn(hi - lo, (0, 1))
            self.assertGreater(lo, 10**59)


if __name__ == "__main__":
    unittest.main()
