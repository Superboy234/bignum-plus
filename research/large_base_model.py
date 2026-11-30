"""Check the 1e1000 fallback's arithmetic with independent mpmath evaluation.

This checks evaluation of the explicitly selected endpoint-matched model.
Its agreement does not establish accuracy against the Kneser branch.
"""

import json
from pathlib import Path

import mpmath as mp

def main():
    reference = json.loads(Path(__file__).with_name("large_base_reference.json").read_text(encoding="utf-8"))
    heights = tuple(reference["bases"]["20"]["samples"])
    runs = []
    for digits in (80, 120):
        with mp.workdps(digits):
            log_base = 1000 * mp.log(10)
            values = {}
            for text in heights:
                h = mp.mpf(text)
                t = h - mp.floor(h)
                # Independently evaluate in power form, avoiding the production
                # implementation's binary64 expm1 and inverse log1p formulas.
                phase = (mp.power(log_base, t) - 1) / (log_base - 1)
                values[text] = mp.nstr(phase, digits)
            runs.append(values)
    with mp.workdps(140):
        difference = max(abs(mp.mpf(runs[0][h]) - mp.mpf(runs[1][h])) for h in heights)
        document = dict(base="1e1000", reference_kind="endpoint-matched model arithmetic",
                        canonical_reference_available=False, precision_runs=[80, 120],
                        max_phase_difference=mp.nstr(difference, 14), samples=runs[1])
    Path(__file__).with_name("large_base_model.json").write_text(
        json.dumps(document, indent=2) + "\n", encoding="utf-8")
    print("1e1000 model arithmetic precision comparison", document["max_phase_difference"])


if __name__ == "__main__":
    main()
