"""Large-base accuracy against a different numerical engine."""

import json
from pathlib import Path
import unittest

from bignum_plus import BigNum
from research.large_base_benchmark import measure


class LargeBaseTests(unittest.TestCase):
    def test_huge_base_model_arithmetic(self):
        fixture = Path(__file__).parents[1] / "research" / "large_base_model.json"
        data = json.loads(fixture.read_text(encoding="utf-8"))
        self.assertFalse(data["canonical_reference_available"])
        result = measure(data["base"], data["samples"], timings=False)
        self.assertLess(result["max_phase_error"], 1e-14)
        self.assertLess(result["max_slog_error"], 1e-14)

    def test_held_out_independent_reference_accuracy(self):
        fixture = Path(__file__).parents[1] / "research" / "large_base_reference.json"
        data = json.loads(fixture.read_text(encoding="utf-8"))
        for base, entry in data["bases"].items():
            # The test heights must never become the interpolation nodes.
            for h in entry["samples"]:
                self.assertNotEqual((float(h) % 1) * entry["intervals"],
                                    round((float(h) % 1) * entry["intervals"]))
            result = measure(base, entry["samples"], timings=False)
            self.assertLess(result["max_phase_error"], 1e-8)
            self.assertLess(result["max_slog_error"], 2e-8)

    def test_large_phase_inverse_and_cross_layer_recurrence(self):
        for text in ("20", "100", "1e1000"):
            base = BigNum.from_str(text)
            log_base = base.ln().to_float(percision=False)
            for i in range(1, 200):
                t = i / 200
                phase = base._smooth_fraction(t, log_base)
                self.assertAlmostEqual(base._invert_smooth_fraction(phase, log_base), t, places=13)
            for h in (-1.999, -1.33, -.123, .363, .877, 1.583, 3.187, 1000.123):
                value = base.tetrate(h)
                self.assertFalse(value.isnan())
                self.assertAlmostEqual(value.slog(base), h, places=10)
                self.assertTrue(base.tetrate(h + 1).isclose(base ** value, eps=1e-10))
        for text in ("20", "100"):
            self.assertFalse(BigNum.from_str(text).tetrate(.5, linear_fallback=False).isnan())


if __name__ == "__main__":
    unittest.main()
