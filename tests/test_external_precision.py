"""Compare the base-e Decimal backend with external Kneser-branch values."""

import unittest
from decimal import Context, Decimal, localcontext

from bignum_plus import slog_e, tetrate_e
from research.precision_benchmark import load_references


class ExternalPrecisionTests(unittest.TestCase):
    def test_natural_tetration_and_slog_against_external_samples(self):
        values = load_references()["external"]["values"]
        tested = set()
        with localcontext(Context(prec=80)):
            for key, reference in values.items():
                operation, base, argument, _ = key.split("|")
                if base != "e":
                    continue
                tested.add(operation)
                expected = Decimal(reference)
                with self.subTest(key=key):
                    if operation == "sexp":
                        error = abs(tetrate_e(argument) - expected) / max(Decimal(1), abs(expected))
                    else:
                        error = abs(slog_e(argument) - expected)
                    self.assertLessEqual(error, Decimal("1e-28"))
        self.assertEqual(tested, {"sexp", "slog"})

    def test_error_after_extending_the_external_tetration_seed(self):
        values = load_references()["external"]["values"]
        seed = Decimal(values["sexp|e|0.9375|80"])
        with localcontext(Context(prec=80)):
            expected_log = seed.exp().exp()
            self.assertLessEqual(abs(tetrate_e("3.9375").ln() - expected_log), Decimal("1e-27"))

    def test_natural_branch_agrees_with_an_independent_published_solver(self):
        values = load_references()["published_base_e"]["values"]
        for key, reference in values.items():
            operation, _, argument = key.split("|")
            result = tetrate_e(argument) if operation == "sexp" else slog_e(argument)
            with self.subTest(key=key):
                self.assertLessEqual(abs(result - Decimal(reference)), Decimal("5e-14"))


if __name__ == "__main__":
    unittest.main()
