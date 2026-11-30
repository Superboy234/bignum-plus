"""Compare large-base phase accuracy and time the public BigNum entry points."""

import json
import math
from pathlib import Path
from timeit import repeat

from bignum_plus import BigNum


def microseconds(operation, *, count=100):
    return min(repeat(operation, number=count, repeat=3)) * 1e6 / count


def measure(base, samples, *, timings=True):
    number = BigNum.from_str(base)
    log_base = number.ln().to_float(percision=False)
    errors, inverse_errors = [], []
    rows = []
    for text, phase in samples.items():
        h, reference = float(text), float(phase)
        # Recover the fundamental value from any height by logarithms or
        # exponentials. For h >= 0, this is log_b(T(h)) on the fundamental strip.
        n = math.floor(h)
        actual = number.tetrate(h)
        reduced = actual
        if n >= 0:
            for _ in range(n + 1):
                reduced = reduced.logn(number)
        elif n < -1:
            reduced = number ** actual
        phase_error = abs(reduced.to_float(percision=False) - reference)
        expected = BigNum.from_float(reference)
        if n >= 0:
            expected = BigNum.from_float(log_base * reference).exp()
            for _ in range(n):
                expected = number ** expected
        elif n < -1:
            expected = expected.logn(number)
        inverse_error = abs(expected.slog(number) - h)
        errors.append(phase_error)
        inverse_errors.append(inverse_error)
        # Relative output error is usable whenever the true output fits in
        # binary64. The phase error stays meaningful for all tested heights.
        av, ev = actual.to_float(percision=False), expected.to_float(percision=False)
        relative = None if av is None or ev is None else abs(av - ev) / max(1, abs(ev))
        row = dict(height=h, phase_error=phase_error, slog_error=inverse_error,
                   output_normalized_error=relative)
        if timings:
            row.update(tetrate_us=microseconds(lambda: number.tetrate(h)),
                       slog_us=microseconds(lambda: actual.slog(number)))
        rows.append(row)
    result = dict(max_phase_error=max(errors), max_slog_error=max(inverse_errors), samples=rows)
    if not timings:
        return result
    heights = [float(h) for h in samples]
    values = [number.tetrate(h) for h in heights]
    timing = lambda f: microseconds(f) / len(heights)
    result.update(tetrate_us=timing(lambda: [number.tetrate(h) for h in heights]),
                  slog_us=timing(lambda: [y.slog(number) for y in values]))
    return result


def main():
    source = Path(__file__).with_name("large_base_reference.json")
    document = json.loads(source.read_text(encoding="utf-8"))
    results = {}
    for base, entry in document["bases"].items():
        # The former endpoint-matched profile is the baseline. Disable only
        # the new data lookup while retaining the same arithmetic entry points.
        original = BigNum.__dict__.get("_large_phase_curve")
        BigNum._large_phase_curve = classmethod(lambda cls, log_base: None)
        try:
            before = measure(base, entry["samples"])
        finally:
            if original is None:
                del BigNum._large_phase_curve
            else:
                BigNum._large_phase_curve = original
        after = measure(base, entry["samples"])
        results[base] = dict(before=before, after=after)
        print(base, json.dumps({"before": {k: v for k, v in before.items() if k != "samples"},
                                "after": {k: v for k, v in after.items() if k != "samples"}}))
    model = json.loads(Path(__file__).with_name("large_base_model.json").read_text(encoding="utf-8"))
    results["1e1000"] = dict(reference_kind=model["reference_kind"],
                              canonical_reference_available=False,
                              arithmetic=measure("1e1000", model["samples"]))
    print("1e1000 arithmetic model", json.dumps(
        {k: v for k, v in results["1e1000"]["arithmetic"].items() if k != "samples"}))
    Path(__file__).with_name("large_base_results.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
