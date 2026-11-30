"""Measure BigNum and the Decimal backend against frozen numerical references."""

import argparse
import json
import math
from collections import defaultdict
from decimal import Context, Decimal, localcontext
from pathlib import Path

from bignum_plus import BigNum


def load_references():
    with Path(__file__).with_name("reference_values.json").open(encoding="utf-8") as source:
        return json.load(source)


def _evaluate_bignum(operation, base, argument):
    base_number = BigNum.from_float(math.e if base == "e" else float(base))
    if operation == "sexp":
        result = base_number.tetrate(float(argument)).to_float(percision=False)
        if result is None:
            raise ArithmeticError(f"sample overflow: {base}^{argument}")
    else:
        result = BigNum.from_float(float(argument)).slog(base_number)
    if not math.isfinite(result):
        raise ArithmeticError(f"non-finite {operation} sample at base {base}, input {argument}")
    return Decimal.from_float(result)


def _derivative_jumps():
    print("\nOne-sided height derivatives at h=0 (second-order differences, step 1e-5)")
    print(f"{'base':>5} {'left':>13} {'right':>13} {'abs jump':>13}")
    step = 1e-5
    for base in ("2", "2.5", "e", "10"):
        center = float(_evaluate_bignum("sexp", base, 0))
        left_near = float(_evaluate_bignum("sexp", base, -step))
        left_far = float(_evaluate_bignum("sexp", base, -2 * step))
        right_near = float(_evaluate_bignum("sexp", base, step))
        right_far = float(_evaluate_bignum("sexp", base, 2 * step))
        left = (3 * center - 4 * left_near + left_far) / (2 * step)
        right = (-3 * center + 4 * right_near - right_far) / (2 * step)
        print(f"{base:>5} {left:13.6e} {right:13.6e} {abs(right-left):13.6e}")


def _fixed_point_sensitivity():
    base = BigNum.from_float(math.sqrt(2))
    fixed = float(base.tetrate(math.inf))
    print(f"\nBase sqrt(2) represented attracting fixed point: {fixed:.17g}")
    print(f"{'gap':>12} {'height':>16} {'height change per ULP':>23}")
    for power in (8, 12, 15, 16):
        gap = 10.0**-power
        value = fixed - gap
        successor = math.nextafter(value, math.inf)
        height = BigNum.from_float(value).slog(base)
        next_height = BigNum.from_float(successor).slog(base)
        if math.isfinite(height) and math.isfinite(next_height):
            delta = f"{abs(next_height-height):.6e}"
        else:
            delta = "fixed-point saturation"
        print(f"{gap:12.1e} {height:16.8f} {delta:>23}")


def _report(references, baseline_only):
    errors = defaultdict(list)
    if not baseline_only:
        from bignum_plus import slog_e, tetrate_e

    def record(backend, base, operation, result, expected):
        absolute = abs(result - expected)
        scale = max(Decimal(1), abs(expected)) if operation == "sexp" else Decimal(1)
        errors[backend, base, operation].append((absolute, absolute / scale))

    for key, value in references["external"]["values"].items():
        operation, base, argument, _ = key.split("|")
        expected = Decimal(value)
        record("BigNum", base, operation, _evaluate_bignum(operation, base, argument), expected)
        if base == "e" and not baseline_only:
            result = tetrate_e(argument) if operation == "sexp" else slog_e(argument)
            record("Decimal", base, operation, result, expected)

    cauchy = references["cauchy"]
    base = cauchy["base"]
    for height, value in cauchy["grids"][-1]["values"].items():
        record("BigNum", base, "sexp", _evaluate_bignum("sexp", base, height), Decimal(value))
        record("BigNum", base, "slog", _evaluate_bignum("slog", base, value), Decimal(height))

    print(f"{'backend':>8} {'base':>5} {'op':>5} {'N':>3} {'mean abs':>12} {'max abs':>12} {'max scaled':>12}")
    for (backend, base, operation), samples in sorted(errors.items()):
        absolute, scaled = zip(*samples)
        mean = sum(absolute) / len(samples)
        print(f"{backend:>8} {base:>5} {operation:>5} {len(samples):3} "
              f"{mean:12.4E} {max(absolute):12.4E} {max(scaled):12.4E}")

    if not baseline_only:
        printed_table = references["published_base_e"]["values"]
        published_errors = []
        for key, value in printed_table.items():
            operation, _, argument = key.split("|")
            result = tetrate_e(argument) if operation == "sexp" else slog_e(argument)
            published_errors.append(abs(result - Decimal(value)))
        print(f"\nKouznetsov table 2 ({len(printed_table)} base-e samples), "
              f"maximum absolute error: {max(published_errors):.4E}")

        print("\nBase e error after extending the external h=0.9375 reference")
        print(f"{'height':>7} {'log abs error':>15} {'|d(log T)/dseed|':>17}")
        reference = Decimal(references["external"]["values"]["sexp|e|0.9375|80"])
        height = Decimal("0.9375")
        log_error = abs(tetrate_e(height).ln() - reference.ln())
        print(f"{height:>7} {log_error:15.4E} {1 / reference:17.4E}")
        amplification = Decimal(1)
        for shift in (1, 2, 3):
            height += 1
            log_error = abs(tetrate_e(height).ln() - reference)
            print(f"{height:>7} {log_error:15.4E} {amplification:17.4E}")
            if shift < 3:
                reference = reference.exp()
                amplification *= reference

    _derivative_jumps()
    _fixed_point_sensitivity()


def _verify_cauchy(reference):
    from research.cauchy_tetration import recompute_grid

    grids = reference["grids"]
    results = []
    tolerance = 1e-9
    print("\nBase 2.5 Cauchy integral checks")
    for grid in grids:
        values, residual = recompute_grid(grid["extent"], grid["nodes"], grid["sweeps"], grid["values"])
        results.append(values)
        print(f"A={grid['extent']}, N={grid['nodes']}, sweeps={grid['sweeps']}, overlap residual={residual:.4e}")
        for height, value in values.items():
            error = abs(value - float(grid["values"][height]))
            print(f"  h={height}: {value:.16g} (snapshot difference {error:.4e})")
            if not math.isfinite(error) or error >= tolerance:
                raise ArithmeticError(f"Cauchy grid disagrees with the frozen snapshot at h={height}")
        if not math.isfinite(residual) or residual >= tolerance:
            raise ArithmeticError("Cauchy integral violates the overlap tolerance")

    coarse, fine = results
    disagreement = max(abs(coarse[height] - fine[height]) for height in fine)
    print(f"Maximum grid disagreement: {disagreement:.4e}")
    if disagreement >= tolerance:
        raise ArithmeticError("Cauchy grids disagree beyond tolerance")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-only", action="store_true", help="measure only the existing BigNum backend")
    parser.add_argument("--recompute-cauchy", action="store_true", help="verify both Cauchy grids (requires NumPy and SciPy)")
    args = parser.parse_args()
    references = load_references()
    with localcontext(Context(prec=80, Emax=9_999_999, Emin=-9_999_999)):
        _report(references, args.baseline_only)
    if args.recompute_cauchy:
        _verify_cauchy(references["cauchy"])


if __name__ == "__main__":
    main()
