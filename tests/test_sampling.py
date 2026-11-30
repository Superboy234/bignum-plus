import pickle
import unittest
from fractions import Fraction
from itertools import product

from bignum_plus import (
    BigNum,
    TetrationSegment,
    recover_tetration_segment,
    recover_tetration_segment_intervals,
    sample_tetration_segment,
    sample_tetration_segment_intervals,
    tetration_query_budget,
)


class SamplingTests(unittest.TestCase):
    def test_big_num_uses_one_prepared_segment_across_all_heights(self):
        base = BigNum.from_float(1.4)
        segment = TetrationSegment(
            tuple(map(Fraction, (0, "0.5", 1))), tuple(map(Fraction, (1, "1.3", "1.4"))),
        )
        self.assertEqual(base.tetrate(0.5, segment=segment).to_float(), 1.3)
        self.assertIs(segment._binary64(), segment._binary64())
        self.assertEqual(pickle.loads(pickle.dumps(segment)), segment)
        for height in (-1.75, -0.2, 0.5, 1.25, 5.75):
            value = base.tetrate(height, segment=segment)
            self.assertAlmostEqual(value.slog(base, segment=segment), height, places=10)
            self.assertAlmostEqual(value.iterated_log(base, height, segment=segment).to_float(), 1)
        with self.assertRaises(ValueError):
            BigNum.from_int(2).tetrate(0.5, segment=segment)
        with self.assertRaises(ValueError):
            base.tetrate(0.5, segment=segment, analytic=False)
        with self.assertRaises(ValueError):
            base.tetrate(0.5, payload=2.2, segment=segment)
        narrow = TetrationSegment((Fraction(0), Fraction(1)), (Fraction(1), 1 + Fraction(1, 2**100)))
        with self.assertRaises(ValueError):
            narrow._binary64()

    def test_interval_sampler_exhaustion_and_refinement(self):
        values_seen = set()
        heights_seen = set()

        def forward(x):
            self.assertNotIn(x, heights_seen)
            heights_seen.add(x)
            midpoint = 1 + x / 2
            return midpoint - Fraction(1, 100), midpoint + Fraction(1, 100)

        def inverse(y):
            self.assertNotIn(y, values_seen)
            values_seen.add(y)
            midpoint = 2 * (y - 1)
            return midpoint - Fraction(1, 100), midpoint + Fraction(1, 100)

        options = dict(height_tolerance="1/4", value_tolerance="1/8")
        segment = sample_tetration_segment_intervals("1.5", forward, inverse,
                                                     max_refinements=1, **options)
        self.assertIsNotNone(segment)
        for j in range(101):
            x = Fraction(j, 100)
            y = 1 + x / 2
            self.assertLessEqual(abs(segment.tetrate(x) - y), Fraction(1, 8))
            self.assertLessEqual(abs(segment.slog(y) - x), Fraction(1, 4))
        self.assertIsNone(sample_tetration_segment_intervals(
            "1.5", lambda _: (1, "1.5"), lambda _: (0, 1), max_refinements=1, **options,
        ))

    def test_interval_inputs_are_not_substituted_with_midpoints(self):
        options = dict(height_tolerance="0.35", value_tolerance="0.18")
        exact = [("0.3", "1.12"), ("0.7", "1.28")]
        segment = recover_tetration_segment("1.4", exact, **options)
        brackets = [(x, y, y) for x, y in exact]
        self.assertEqual(recover_tetration_segment_intervals("1.4", forward=brackets, **options),
                         segment)
        self.assertIsNone(recover_tetration_segment_intervals(
            "1.4", forward=[("0.3", "1", "1.24"), ("0.7", "1.16", "1.4")], **options,
        ))
        with self.assertRaises(ValueError):
            recover_tetration_segment_intervals(
                "1.4", forward=[("0.4", "1.3", "1.4")],
                inverse=[("1.2", "0.6", "0.8")], **options,
            )
        with self.assertRaises(ValueError):
            recover_tetration_segment_intervals(
                "1.4", forward=[("0.4", "1.3", "1.31"), ("0.4", "1.32", "1.33")], **options,
            )

    def test_mixed_interval_certificate_covers_multiple_exact_truths(self):
        segment = recover_tetration_segment_intervals(
            "1.4",
            forward=[("0.3", "1.119", "1.121"), ("0.7", "1.279", "1.281")],
            inverse=[("1.2", "0.49", "0.51")],
            height_tolerance="0.35", value_tolerance="0.18",
        )
        self.assertIsNotNone(segment)
        for y0, x1, y2 in product(("1.119", "1.121"), ("0.49", "0.51"), ("1.279", "1.281")):
            truth = TetrationSegment(
                tuple(map(Fraction, ("0", "0.3", x1, "0.7", "1"))),
                tuple(map(Fraction, ("1", y0, "1.2", y2, "1.4"))),
            )
            # The error of two polygons takes its maximum at a knot of either.
            for x in truth.heights + segment.heights:
                self.assertLessEqual(abs(truth.tetrate(x) - segment.tetrate(x)), Fraction("0.18"))
            for y in truth.values + segment.values:
                self.assertLessEqual(abs(truth.slog(y) - segment.slog(y)), Fraction("0.35"))

    def test_two_knots_certify_without_interpolating(self):
        segment = recover_tetration_segment(
            "1.4", [("0.3", "1.12"), ("0.7", "1.28")],
            height_tolerance="0.35", value_tolerance="0.18",
        )
        self.assertIsNotNone(segment)
        self.assertTrue(all(a < b for a, b in zip(segment.values, segment.values[1:])))
        for x in map(Fraction, ["0", "0.15", "0.3", "0.5", "0.99", "1"]):
            self.assertEqual(segment.slog(segment.tetrate(x)), x)

        # Independent endpoint checks for the four worst-case inequalities.
        knots = [("0", "1"), ("0.3", "1.12"), ("0.7", "1.28"), ("1", "1.4")]
        knots = [(Fraction(x), Fraction(y)) for x, y in knots]
        h, v = Fraction("0.35"), Fraction("0.18")
        for (x, y), (next_x, next_y) in zip(knots, knots[1:]):
            self.assertGreaterEqual(segment.tetrate(x), next_y - v)
            self.assertLessEqual(segment.tetrate(next_x), y + v)
            self.assertGreaterEqual(segment.slog(y), next_x - h)
            self.assertLessEqual(segment.slog(next_y), x + h)

    def test_mixed_cell_strictness(self):
        samples = [("0.3", "1.12"), ("0.7", "1.28")]
        self.assertIsNone(recover_tetration_segment(
            "1.4", samples, height_tolerance="0.35", value_tolerance="0.16",
        ))
        self.assertIsNotNone(recover_tetration_segment(
            "1.4", samples, height_tolerance="0.4", value_tolerance="0.16",
        ))

    def test_relaxed_certificate_skips_unsampled_grid_node(self):
        calls = []

        def forward(x):
            calls.append(("forward", x))
            return {Fraction(1, 3): "1.12", Fraction(2, 3): "1.32"}[x]

        def inverse(y):
            calls.append(("inverse", y))
            self.assertEqual(y, Fraction(17, 15))
            return "0.4"

        options = dict(height_tolerance="0.35", value_tolerance="0.18")
        segment = sample_tetration_segment("1.4", forward, inverse, **options)
        self.assertEqual(len(calls), 3)
        self.assertEqual(tetration_query_budget("1.4", **options), 4)
        self.assertGreater(Fraction("1.32") - Fraction(17, 15), Fraction("0.18"))
        self.assertLessEqual(segment.tetrate("2/3"), Fraction(17, 15) + Fraction("0.18"))

    def test_corner_attains_budget_and_grid_deduplicates(self):
        base = Fraction(7, 5)
        scale = Fraction(1, 1000)
        calls = []

        def forward(x):
            calls.append(x)
            return 1 + (base - 1) * x / (scale + (1 - scale) * x)

        def inverse(y):
            calls.append(y)
            z = (y - 1) / (base - 1)
            return scale * z / (1 - (1 - scale) * z)

        options = dict(height_tolerance="0.25", value_tolerance="0.1")
        segment = sample_tetration_segment(base, forward, inverse, **options)
        self.assertEqual(len(calls), tetration_query_budget(base, **options))
        self.assertEqual(len(calls), 6)
        self.assertEqual(segment.slog(base), 1)

        def unexpected(_):
            self.fail("an already sampled coordinate was requested again")

        segment = sample_tetration_segment(base, lambda x: 1 + (base - 1) * x,
                                           unexpected, height_tolerance="0.5",
                                           value_tolerance="0.2")
        self.assertEqual(segment.slog("1.2"), Fraction(1, 2))

    def test_zero_queries_and_invalid_samples(self):
        def unexpected(_):
            self.fail("known endpoints should suffice")

        result = sample_tetration_segment("1.4", unexpected, unexpected,
                                          height_tolerance=1, value_tolerance="0.4")
        self.assertEqual(result.tetrate("0.5"), Fraction(6, 5))
        with self.assertRaises(ValueError):
            recover_tetration_segment("1.4", [("0.5", "1.2"), ("0.6", "1.1")],
                                      height_tolerance=1, value_tolerance=1)
        with self.assertRaises(ValueError):
            result.slog("1.5")


if __name__ == "__main__":
    unittest.main()
