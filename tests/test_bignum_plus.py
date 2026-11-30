import copy
import json
import math
import pickle
import sys
import unittest

from bignum_plus import BNConfig, BNState, BigNum


class BigNumTestCase(unittest.TestCase):
    def assertMagnitude(self, number, expected, *, rel_tol=1e-12):
        value = number.to_float(percision=False)
        self.assertIsNotNone(value)
        self.assertTrue(
            math.isclose(value, expected, rel_tol=rel_tol),
            f"{number!r} converted to {value!r}, expected {expected!r}",
        )


class RepresentationTests(BigNumTestCase):
    def test_constructor_and_factory_share_normalization(self):
        self.assertEqual(BigNum(), BigNum(0, 0))
        self.assertEqual(BigNum(0, 0).state, BNState.ZERO)
        self.assertEqual(BigNum(0, 1), BigNum.from_int(1))
        self.assertMagnitude(BigNum.from_layers(-1, 1), 0.1)
        self.assertMagnitude(BigNum.from_layers(-1, 1, sign=-1), -0.1)
        with self.assertRaises(ValueError):
            BigNum.from_layers(9, -1)

    def test_normalization_is_idempotent_and_preserves_signed_layers(self):
        for top, layers in ((-4, 2), (4, 2), (-100, 1), (3, 0)):
            with self.subTest(top=top, layers=layers):
                value = BigNum.from_layers(top, layers)
                self.assertEqual(value.copy().update_self(), value)
                self.assertEqual(value.sign, 1)

        self.assertMagnitude(BigNum.from_layers(4, 2).log10().log10(), 4)
        self.assertMagnitude(BigNum.from_layers(-4, 2).log10(), -10000)

    def test_values_stay_ordered_across_normalization_boundaries(self):
        for boundary in (1 / 2**53, float(2**53)):
            with self.subTest(boundary=boundary):
                probes = math.nextafter(boundary, 0.0), boundary, math.nextafter(boundary, math.inf)
                numbers = [BigNum.from_float(probe) for probe in probes]
                self.assertEqual(numbers[1].to_float(percision=False), boundary)
                self.assertTrue(numbers[0] <= numbers[1] <= numbers[2])
                for number in numbers:
                    self.assertEqual(number.copy().update_self(), number)

    def test_binary64_range_endpoints_remain_convertible(self):
        largest = sys.float_info.max
        smallest = math.ulp(0.0)
        for value in (largest, -largest, smallest, -smallest):
            with self.subTest(value=value):
                self.assertMagnitude(BigNum.from_float(value), value, rel_tol=2e-13)

    def test_special_states_are_disjoint_and_ordered(self):
        zero, nan, pos_inf, neg_inf = map(BigNum.from_float, (0, math.nan, math.inf, -math.inf))
        self.assertFalse(nan.iszero())
        self.assertFalse(zero.isnan())
        self.assertEqual((zero.layers, nan.layers, pos_inf.layers, neg_inf.layers), (0, 0, 0, 0))
        self.assertEqual(pos_inf.state, BNState.INF)
        self.assertLess(neg_inf, BigNum.from_layers(-100, 6, sign=-1))
        self.assertGreater(pos_inf, BigNum.from_layers(100, 6))
        for other in (nan, zero, pos_inf):
            self.assertFalse(nan == other)
            self.assertFalse(nan < other)
            self.assertFalse(nan <= other)
            self.assertFalse(nan > other)
            self.assertFalse(nan >= other)

    def test_configuration_index_round_trip(self):
        original = BNConfig.get(3)
        try:
            BNConfig.set(3, not original)
            self.assertEqual(BNConfig.get(3), not original)
        finally:
            BNConfig.set(3, original)

    def test_copy_and_pickle_preserve_independent_values(self):
        original = BigNum.from_layers(-8, 3, sign=-1)
        clones = copy.copy(original), copy.deepcopy(original), pickle.loads(pickle.dumps(original))
        for clone in clones:
            with self.subTest(clone=repr(clone)):
                self.assertEqual(clone, original)
                self.assertIsNot(clone, original)
                clone *= -1
                self.assertEqual(original.sign, -1)
                self.assertEqual(clone.sign, 1)


class ArithmeticTests(BigNumTestCase):
    def test_exact_equality_and_close_comparison_are_distinct(self):
        one = BigNum.from_int(1)
        nearby = BigNum.from_float(1.0 + 1e-12)
        self.assertNotEqual(one, nearby)
        self.assertTrue(one.isclose(nearby))
        self.assertFalse(one.isclose(-one))
        self.assertMagnitude(nearby - one, 1.0 + 1e-12 - 1.0)

    def test_comparison_with_tiny_magnitudes_uses_log_direction(self):
        ordinary = BigNum.from_float(0.01)
        tiny = BigNum.from_layers(-4, 2)
        smaller = BigNum.from_layers(-5, 2)
        self.assertTrue(0 < smaller < tiny < ordinary)
        self.assertTrue(-ordinary < -tiny < -smaller < 0)

    def test_logarithm_and_power_preserve_nonzero_tiny_values(self):
        tenth = BigNum.from_float(0.1)
        self.assertMagnitude(tenth.log10(), -1)
        self.assertEqual(tenth.log10().sign, -1)
        self.assertMagnitude(tenth.ln(), math.log(0.1))
        self.assertTrue(BigNum.from_int(1).log10().iszero())
        tiny = BigNum.from_int(10) ** -1000
        self.assertTrue(tiny.isfinite())
        self.assertGreater(tiny, 0)
        self.assertMagnitude(tiny.log10(), -1000)

    def test_layered_product_and_division_preserve_magnitude(self):
        tiny = BigNum.from_layers(-4, 2)
        self.assertLess(3 * tiny, 1)
        self.assertMagnitude((tiny * 3).log10(), -10000 + math.log10(3))
        self.assertMagnitude((tiny / 3).log10(), -10000 - math.log10(3))
        self.assertMagnitude(tiny * tiny.reciprocal(), 1)
        self.assertMagnitude((BigNum.from_layers(4, 2) * tiny).log10(), 0)

    def test_ordinary_integers_round_trip_and_keep_divmod_consistent(self):
        for integer in (500, -500, 1001, 2**53 - 1):
            with self.subTest(integer=integer):
                self.assertEqual(BigNum.from_int(integer).to_int(), integer)
        for lhs, rhs in ((-500, 7), (500, -7), (999, 3), (1001, 11), (7, 3)):
            with self.subTest(lhs=lhs, rhs=rhs):
                quotient, remainder = divmod(BigNum.from_int(lhs), rhs)
                self.assertEqual((int(quotient), int(remainder)), divmod(lhs, rhs))

    def test_int_factory_handles_integers_beyond_decimal_string_limit(self):
        huge = BigNum.from_int(10**5000)
        self.assertTrue(huge.isfinite())
        self.assertMagnitude(huge.log10(), 5000)

    def test_decimal_shifts_accept_integral_counts_and_are_reversible(self):
        value = BigNum.from_int(12)
        self.assertMagnitude(value << BigNum.from_int(3), 12000)
        self.assertMagnitude(value >> 3, 0.012)
        self.assertMagnitude((value << 1000) >> 1000, 12, rel_tol=1e-11)
        with self.assertRaises((ValueError, TypeError)):
            value << -1
        with self.assertRaises((ValueError, TypeError)):
            value >> 0.5
        same_value = value
        value <<= 2
        self.assertIs(value, same_value)
        self.assertMagnitude(value, 1200)
        value >>= 2
        self.assertMagnitude(value, 12)

    def test_roots_respect_sign_and_layered_logarithms(self):
        self.assertTrue(BigNum.from_int(-4).sqrt().isnan())
        self.assertMagnitude(BigNum.from_int(-8).cbrt(), -2)
        self.assertMagnitude(BigNum.from_layers(4, 2).sqrt().log10(), 5000)
        cube_root = BigNum.from_layers(4, 2, sign=-1).cbrt()
        self.assertLess(cube_root, 0)
        self.assertMagnitude(abs(cube_root).log10(), 10000 / 3)


class CodecTests(BigNumTestCase):
    def test_decimal_scientific_and_tower_parsing(self):
        self.assertMagnitude(BigNum.from_str("-3.2e-45"), -3.2e-45)
        self.assertMagnitude(BigNum.from_str("1e-1000").log10(), -1000)
        self.assertMagnitude(BigNum.from_str("1e1e6").log10(), 1e6)
        self.assertMagnitude(BigNum.from_str("10^(4)"), 10000)
        self.assertTrue(BigNum.from_str("1e").isnan())

    def test_scientific_notation_uses_correct_exponents(self):
        self.assertEqual(BigNum.from_float(9.9e-6).format("scientific"), "9.90e-6")
        self.assertEqual(BigNum.from_layers(4, 2).format("sci"), "1.00e10000")
        self.assertEqual(BigNum.from_str("-9.999e-500").format("sci"), "-1.00e-499")
        number = BigNum.from_layers(4, 2)
        self.assertEqual(format(number, "r"), repr(number))
        self.assertEqual(format(number, ">20sci").strip(), "1.00e10000")

    def test_layer_notation_round_trips_numeric_and_log_signs(self):
        number = BigNum.from_layers(-8.125, 3, sign=-1)
        for notation in (str(number), number.f_notation(), number.hyperE_notation()):
            with self.subTest(notation=notation):
                self.assertEqual(BigNum.from_str(notation), number)

    def test_strict_json_and_legacy_payloads(self):
        values = [
            BigNum.from_layers(-8, 3, sign=-1),
            BigNum.from_int(0),
            BigNum.from_float(math.inf),
            BigNum.from_float(-math.inf),
            BigNum.from_float(math.nan),
        ]
        for value in values:
            with self.subTest(value=repr(value)):
                encoded = json.dumps(value.to_json(), allow_nan=False)
                decoded = BigNum.from_json(json.loads(encoded))
                self.assertEqual(
                    (decoded.state, decoded.sign, decoded.layers),
                    (value.state, value.sign, value.layers),
                )
                if not value.isnan():
                    self.assertEqual(decoded, value)

        old_zero = {"log": -math.inf, "layers": 1, "sign": 0, "state": "ZERO"}
        old_negative_inf = {"log": math.inf, "layers": 1, "sign": -1, "state": "INF"}
        self.assertTrue(BigNum.from_json(old_zero).iszero())
        self.assertEqual(BigNum.from_json(old_negative_inf), BigNum.from_float(-math.inf))


class HyperoperationTests(BigNumTestCase):
    def test_integer_height_identities_and_pentation(self):
        two = BigNum.from_int(2)
        self.assertMagnitude(two @ 4, 65536)
        self.assertMagnitude(two.pentate(3), 65536)
        self.assertMagnitude(two.iterated_log(10, -1), 100)
        for base in (0, 1, 2):
            self.assertMagnitude(BigNum.from_int(base).tetrate(0, payload=7), 7)
        self.assertTrue(BigNum.from_int(10).tetrate(-1).iszero())

    def test_fractional_tetration_and_slog_are_inverses(self):
        for base in (2, 3.7, 10, 20):
            number = BigNum.from_float(base)
            for analytic in (True, False):
                for height in (-1.9999, -1, -0.5, 0, 0.25, 0.9, 1, 1.75, 3.2):
                    with self.subTest(base=base, analytic=analytic, height=height):
                        tower = number.tetrate(height, analytic=analytic)
                        self.assertAlmostEqual(tower.slog(base, analytic=analytic), height, places=8)
            self.assertTrue(number.tetrate(-2).isnan())

    def test_endpoint_matched_profile_across_extended_bases(self):
        for b in (1.001, 1.2, 1.4, 1.45, 1.6, 1.8, 20.0, 100.0, 1e100):
            base = BigNum.from_float(b)
            for h in (-1.75, -1.25, -0.75, -0.25, 0.125, 0.5, 0.875, 1.25, 2.75):
                with self.subTest(base=b, height=h):
                    value = base.tetrate(h)
                    # A small base can be within a few ulps of its fixed point.
                    self.assertAlmostEqual(value.slog(base), h, places=5 if b == 1.001 else 7)
                    self.assertTrue(base.tetrate(h + 1).isclose(base ** value, eps=1e-8))
            if b < 1000 and not 1.7 <= b <= 10 and b not in (20, 100):
                step = 1e-6
                left = (1 - base.tetrate(-step).to_float()) / step
                right = (base.tetrate(step).to_float() - 1) / step
                self.assertTrue(math.isclose(left, right, rel_tol=2e-5))

    def test_slog_direct_loop_respects_iteration_budget(self):
        base = BigNum.from_float(1.4)
        value = base.tetrate(25.5)
        self.assertTrue(math.isnan(value.slog(base, max_iters=24)))
        self.assertAlmostEqual(value.slog(base, max_iters=25), 25.5, places=8)

    def test_negative_fractional_heights_for_base_just_above_one(self):
        base = BigNum.from_float(math.nextafter(1.0, 2.0))
        for height in (-1.75, -1.25, -0.75, -0.25):
            with self.subTest(height=height):
                self.assertAlmostEqual(base.tetrate(height).slog(base), height, places=12)

    def test_high_tower_uses_layers_instead_of_float_conversion(self):
        base = BigNum.from_int(10)
        high = base.tetrate(100_000.25)
        self.assertTrue(high.isfinite())
        self.assertAlmostEqual(high.slog(base), 100_000.25, places=8)
        huge_height = 10**400
        huge = base.tetrate(huge_height)
        self.assertTrue(huge.isfinite())
        self.assertEqual(huge.layers, huge_height - 1)
        self.assertEqual(huge.slog(base), math.inf)

    def test_super_root_recovers_base_for_a_layered_target(self):
        base = BigNum.from_int(10)
        self.assertMagnitude(base.tetrate(3).sroot(3), 10, rel_tol=1e-9)

    def test_fractional_iterated_log_recovers_payload(self):
        base = BigNum.from_int(2)
        tower = base.tetrate(0.4, payload=5)
        self.assertMagnitude(tower.iterated_log(base, 0.4), 5, rel_tol=1e-9)

    def test_fractional_tetration_preserves_fixed_point_branches(self):
        base = BigNum.from_float(1.4)
        for payload in (2.2, 12):
            self.assertEqual(BigNum.from_float(payload).slog(base, payload=payload), 0.0)
            for height in (-0.3, 0.3):
                with self.subTest(payload=payload, height=height):
                    tower = base.tetrate(height, payload)
                    self.assertMagnitude(tower.iterated_log(base, height), payload, rel_tol=1e-9)
                    self.assertTrue(base.tetrate(height + 1, payload).isclose(base ** tower))
                    self.assertAlmostEqual(tower.slog(base, payload=payload), height, places=8)
                    self.assertTrue(math.isnan(tower.slog(base)))
        self.assertTrue(math.isnan(BigNum.from_int(12).slog(base, payload=2.2)))
        self.assertMagnitude(BigNum.from_float(0.5).tetrate(0.5), math.sqrt(0.5))

    def test_lambert_w_branches_and_infinite_tower_endpoints(self):
        for branch in (0, -1):
            self.assertEqual(BigNum.lambertw_float(-1 / math.e, branch), -1)
            result = BigNum.lambertw_float(-0.1, branch)
            self.assertAlmostEqual(result * math.exp(result), -0.1, places=13)
            self.assertEqual(result > -1, branch == 0)
        self.assertEqual(BigNum.tetrate_infinite_limit(1), 1)
        self.assertAlmostEqual(BigNum.tetrate_infinite_limit(math.exp(-math.e)), 1 / math.e)
        self.assertAlmostEqual(BigNum.tetrate_infinite_limit(math.exp(1 / math.e)), math.e)
        huge_input = 1e308
        result = BigNum.lambertw_float(huge_input)
        self.assertAlmostEqual(result + math.log(result), math.log(huge_input), places=11)

    def test_tower_and_slog_share_infinite_height_endpoints(self):
        base = BigNum.from_float(1.4)
        lower = base.tetrate(math.inf)
        upper = base.tetrate(-math.inf, payload=12)
        self.assertEqual(base.tetrate(1, payload=upper), upper)
        self.assertEqual(base.tetrate(2.5, payload=lower), lower)
        self.assertEqual(lower.slog(base), math.inf)
        self.assertEqual(lower.slog(base, payload=2.2), math.inf)
        self.assertEqual(upper.slog(base, payload=2.2), -math.inf)
        self.assertEqual(upper.slog(base, payload=12), -math.inf)
        self.assertTrue(math.isnan(upper.slog(base)))
        self.assertTrue(base.tetrate(math.inf, payload=12).isinf())
        self.assertTrue(BigNum.from_float(0.01).tetrate(math.inf).isnan())


if __name__ == "__main__":
    unittest.main()
