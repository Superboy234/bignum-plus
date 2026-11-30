"""Time public fractional tower calls and compare with independent references."""

import argparse
import json
import math
from pathlib import Path
from time import perf_counter
from timeit import repeat

from bignum_plus import BigNum, RegularTetration


_DIRECT_BASES = (
    "1.001", "1.2", "1.4", "1.444", "1.45", "1.6", "1.7", "1.75", "1.8", "1.9", "2", "2.5",
    "e", "10", "20", "100", "1e100", "1e1000",
)
_HEIGHTS = (-1.75, -0.25, 0.125, 0.5, 0.875, 1.25, 2.75, 12.25, 40.25)
_RESEARCH = Path(__file__).parent


def base_number(text):
    return BigNum.from_float(math.e) if text == "e" else BigNum.from_str(text)


def microseconds(operation, rounds, size):
    return min(repeat(operation, number=rounds, repeat=3)) * 1e6 / (rounds * size)


def check_timing(label, base, heights, rounds, **options):
    towers = [base.tetrate(height, **options) for height in heights]
    coordinates = [value.slog(base, **options) for value in towers]
    errors = [abs(x - h) for x, h in zip(coordinates, heights) if math.isfinite(x)]
    saturated = len(heights) - len(errors)
    recurrence = sum(
        base.tetrate(h + 1, **options).isclose(base ** y, eps=1e-10)
        for h, y in zip(heights, towers)
    )
    t_us = microseconds(lambda: [base.tetrate(h, **options) for h in heights], rounds, len(heights))
    s_us = microseconds(lambda: [y.slog(base, **options) for y in towers], rounds, len(heights))
    print(f"{label:>13} {t_us:8.3f} {s_us:8.3f} {max(errors, default=0):11.4g} "
          f"{saturated:3d} {recurrence:2d}/{len(heights)}")


def load_references():
    refs = {}
    data = json.loads((_RESEARCH / "reference_values.json").read_text(encoding="utf-8"))
    for key, value in data["external"]["values"].items():
        kind, base, height, _ = key.split("|")
        if kind == "sexp":
            refs.setdefault(base, {})[float(height)] = float(value)
    data = json.loads((_RESEARCH / "fractional_cauchy.json").read_text(encoding="utf-8"))
    for base, entry in data["values"].items():
        refs[base] = {float(h): value for h, value in entry["samples"].items() if float(h) != 0.5}
    return refs


def reference_errors(base, samples, **options):
    t_errors, s_errors = [], []
    for height, reference in samples.items():
        y = base.tetrate(height, **options).to_float(percision=False)
        actual_h = BigNum.from_float(reference).slog(base, **options)
        t_errors.append(abs(y - reference) / max(1, abs(reference)))
        s_errors.append(abs(actual_h - height))
    return max(t_errors), max(s_errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=200)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("--rounds must be positive")
    print("        base    T(us) slog(us)  round trip sat recurrence")
    for text in _DIRECT_BASES:
        check_timing(text, base_number(text), _HEIGHTS, args.rounds)

    refs = load_references()
    try:
        import flint  # noqa: F401 - optional reference generator
    except ImportError:
        print("python-flint absent; skipping subcritical references and the prepared segment")
    else:
        for text in ("1.001", "1.2", "1.4", "1.444"):
            tower = RegularTetration(base_number(text).to_float())
            refs[text] = {h: float(tower.tetrate(h, digits=20)) for h in _HEIGHTS[:7]}
        tower = RegularTetration("1.4")
        start = perf_counter()
        table = tower.tabulate()
        elapsed = perf_counter() - start
        if table is None:
            raise ArithmeticError("could not prepare benchmark table")
        print(f"{len(table.heights)} prepared table knots in {elapsed:.3f}s")
        check_timing("1.4 prepared", base_number("1.4"), _HEIGHTS, args.rounds, segment=table)
        print("Prepared table error on reference heights:", reference_errors(base_number("1.4"), refs["1.4"], segment=table))

    print("        base   n   default-T   geom-T default-slog geom-slog")
    for text in _DIRECT_BASES:
        if text not in refs:
            continue
        samples = refs[text]
        default_t, default_s = reference_errors(base_number(text), samples)
        geom_t, geom_s = reference_errors(base_number(text), samples, analytic=False)
        print(f"{text:>13} {len(samples):3d} {default_t:10.3g} {geom_t:10.3g} "
              f"{default_s:12.3g} {geom_s:9.3g}")


if __name__ == "__main__":
    main()
