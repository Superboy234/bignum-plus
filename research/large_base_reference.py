"""Build independent large-base references with an external PARI/GP engine.

Requires gp-tetration commit 23ab1955b8b6576602a26bf2810c350f093ab929
on PYTHONPATH, PARI/GP and mpmath. The production package is not imported.
"""

import argparse
import json
from pathlib import Path

import mpmath as mp
from fatou_backend.gp_backend import FatouGP


COMMIT = "23ab1955b8b6576602a26bf2810c350f093ab929"
HEIGHTS = ("-1.987", "-1.813", "-1.637", "-1.417", "-1.123", "-0.987", "-0.813",
           "-0.637", "-0.417", "-0.123", "0.013", "0.187", "0.363", "0.583", "0.877",
           "1.013", "1.187", "1.363", "1.583", "1.877")


def build(base, executable, engine="fork", digits=55, intervals=128):
    grid = [str(mp.mpf(i) / intervals - 1) for i in range(intervals + 1)]
    # Always evaluate in [-1,0] first. Logarithmic coordinates for larger
    # heights are reconstructed from these independent values in the benchmark.
    probes = [str(mp.mpf(h) % 1 - 1) for h in HEIGHTS]
    with FatouGP(gp_exe=executable, fatou_gp=engine, dps=digits,
                 state_cache=False, init_timeout=300) as gp:
        values = gp.sexp_batch(base, grid + probes)
    if any(abs(v.imag) > mp.mpf("1e-20") for v in values):
        raise ArithmeticError("reference has a significant imaginary part")
    return [mp.nstr(v.real, digits) for v in values]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp-exe", required=True)
    parser.add_argument("--bases", nargs="+", default=["20", "100"])
    parser.add_argument("--write-table", action="store_true")
    args = parser.parse_args()
    mp.mp.dps = 100
    output = Path(__file__).with_name("large_base_reference.json")
    document = json.loads(output.read_text(encoding="utf-8")) if output.exists() else {
        "source": "https://github.com/Lightrunnerwastaken/gp-tetration",
        "commit": COMMIT,
        "method": "Independent PARI/GP Kneser engine, original/fork and precision comparison",
        "status": "Empirical agreement, not certified enclosures",
        "bases": {},
    }
    for base in args.bases:
        low = build(base, args.gp_exe, "original", 35)
        high = build(base, args.gp_exe, "fork", 55)
        difference = max(abs(mp.mpf(a) - mp.mpf(b)) for a, b in zip(low, high))
        if difference > mp.mpf("1e-20"):
            raise ArithmeticError(f"independent settings disagree at base {base}: {difference}")
        document["bases"][base] = {
            "reference_kind": "Kneser independent engine comparison",
            "settings": [dict(engine="original", dps=35), dict(engine="fork", dps=55)],
            "max_phase_difference": mp.nstr(difference, 12),
            "intervals": 128,
            "phase_grid": high[:129],
            "samples": dict(zip(HEIGHTS, high[129:])),
        }
        output.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
        print(base, "max phase difference", difference, flush=True)
    if args.write_table:
        lines = ['"""Kneser phase samples T(t-1). See research/large_base_reference.json."""',
                 '', 'LARGE_PHASE_ROWS = {']
        for base, entry in document["bases"].items():
            values = [0.0, *map(float, entry["phase_grid"][1:-1]), 1.0]
            lines.append(f'    {base!r}: (')
            for i in range(0, len(values), 4):
                lines.append('        ' + ', '.join(map(repr, values[i:i + 4])) + ',')
            lines.append('    ),')
        lines.append('}')
        (Path(__file__).parents[1] / 'bignum_plus' / '_large_data.py').write_text(
            '\n'.join(lines) + '\n', encoding='utf-8')


if __name__ == "__main__":
    main()
