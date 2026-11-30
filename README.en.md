<div align="center">

# BigNum+ (`bignum-plus`)

[繁體中文](README.md) | **English**

**Layered real arithmetic, fractional tetration, super-logarithms (`slog`), super-roots, pentation, and certified interval/Lean 4 bounds in Python.**

[![Release](https://img.shields.io/github/v/release/Superboy234/bignum-plus)](https://github.com/Superboy234/bignum-plus/releases/tag/v0.1.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![Core Dependencies](https://img.shields.io/badge/Core%20Dependencies-stdlib%20only-2EA44F)](pyproject.toml)
[![Interval Arithmetic](https://img.shields.io/badge/Optional%20Certified-Arb%20%2F%20python--flint-blue)](pyproject.toml)
[![Formal Proofs](https://img.shields.io/badge/Formal%20Proofs-Lean%204.28-blueviolet)](research/lean/)

</div>

> **繁體中文摘要**：**BigNum+（`bignum-plus`）** 是一個預設零外部相依（純 Python 3.11+ 標準函式庫）的**分層大數（Layered Big Number）與超運算數學函式庫**，支援任意高度整數與**分數四重冪（Fractional Tetration）**、**超對數（Super-Logarithm / `slog`）**、**迭代對數（`iterated_log`）**、**超根（Super-Root / `sroot`）**與**五重冪（Pentation）**。同時內建底數 $e$ 的 30 位有效數字 `Decimal` Kneser 入口（`tetrate_e`、`slog_e`）、可選裝 `python-flint`（Arb 區間算術）的次臨界 Schröder 正則求值（`RegularTetration`）與臨界冪塔跨越高度界（`tower_crossing_height_bounds`），以及附帶 Lean 4 形式化證明的雙向取樣誤差證書重建 API。完整中文文件請參閱 [README.md](README.md)。

---

## Overview

**BigNum+** represents arbitrarily huge and tiny real numbers using a canonical layered representation (a `binary64` top magnitude plus a base-10 layer count and independent sign), inspired by googology and layered floating-point towers. For bases $b > 1$, fractional tetration and its inverse super-logarithm share the exact same fundamental segment and extend monotonically to arbitrary heights—including huge integer heights—via repeated exponentiation and logarithms.

Beyond fast default evaluation using only the Python standard library, the repository includes:
- High-precision **base-$e$ Kneser tetration and `slog`** (`tetrate_e`, `slog_e`, 60-digit working precision, rounded to 30 significant digits).
- **Arb-certified subcritical Schröder tetration** (`RegularTetration`) and **supercritical crossing-height bounds** (`tower_crossing_height_bounds`) via optional `python-flint`.
- **Two-way certified rational polygon recovery** (`TetrationSegment`, `recover_tetration_segment`, `sample_tetration_segment`, and interval variants) backed by formal **Lean 4.28** proofs in [`research/lean/`](research/lean/).

## Key Features

- **Zero-Dependency Core (`stdlib` only)**: Works out of the box on Python 3.11+ with full Python numeric protocol support (`+`, `-`, `*`, `/`, `//`, `%`, `**`, `divmod`, `<<`/`>>` decimal shifts, `@` tetration shorthand, `isclose`, JSON & pickle serialization).
- **Rich Hyperoperations & Notations**:
  - `tetrate`, `slog`, `iterated_log`, `sroot` (super-root), `pentate`, and real `lambertw_real` / `lambertw_float`.
  - Parses and formats scientific notation, Knuth up-arrow strings (`10^^3`, `2^^^3`), `10^(...)`, `e...`, layer `F`-notation (`10.0F+3`), and Hyper-E notation (`E10.0#+3`).
- **Accurate Fractional Tetration Across Base Regimes**:
  - **Bases `[1.7, 10]`**: PCHIP (Fritsch–Butland monotone cubic interpolation) over Cauchy-integral reference tables, with monotonic bisection/Newton inversion on the exact same curve.
  - **Large bases `20` and `100`**: Built-in 129-point Kneser fundamental segments generated with PARI/GP `fatou.gp` (held-out max normalized tetration error `5.31e-7` / `4.73e-7`, max `slog` error `1.16e-8` / `1.22e-8`).
  - **Other bases ($b > 1$, including subcritical and huge bases like `1e1000`)**: $C^1$ endpoint-slope-matched analytic profile with direct logarithmic inverse, or pass a prebuilt `TetrationSegment` for custom/certified accuracy.
- **30-Digit Base-$e$ Kneser Entry Points**: `tetrate_e` and `slog_e` use 60-digit `Decimal` working precision with a 60-term Kneser Taylor polynomial and seam-matched correction term, achieving $\sim 10^{-30}$ max error on published external samples.
- **Arb-Certified Bounds (`python-flint`)**:
  - `RegularTetration(base)` for $1 < b < e^{1/e}$ computes inclusive `Fraction` enclosures (`tetrate_bounds`, `slog_bounds`) and builds reusable two-way certified segments via `tabulate()`.
  - `tower_crossing_height_bounds(mu)` encloses the first integer crossing height for supercritical bases $0 < \mu = 1 + \ln\ln b \le 10^{-4}$ down to 1 or 2 adjacent integers (even at $\mu = 10^{-40}$).
- **Formal Lean 4 Proofs & Reproducible Benchmarks**: Seven Lean 4.28 + Mathlib proof files in [`research/lean/`](research/lean/) plus offline/reproducible benchmark scripts under [`research/`](research/).

## Installation

`bignum-plus` is currently installed directly from source (requires **Python 3.11+**):

```sh
# Clone and install the zero-dependency core package
git clone https://github.com/Superboy234/bignum-plus.git
cd bignum-plus
python -m pip install .
```

Or install directly from GitHub:

```sh
python -m pip install "git+https://github.com/Superboy234/bignum-plus.git"
```

Optional extras:

```sh
# Certified Arb interval arithmetic (python-flint==0.9.0) for RegularTetration & tower_crossing_height_bounds
python -m pip install ".[certified]"

# Research & benchmark dependencies (numpy, scipy, mpmath, python-flint==0.9.0)
python -m pip install ".[research]"
```

## Quick Start

### 1. Layered Big Numbers, Fractional Tetration & Hyperoperations

```python
from bignum_plus import BigNum

# Fractional tetration and inverse super-logarithm (slog)
base = BigNum.from_str("1.8")
value = base.tetrate(2.75)
assert abs(value.slog(base) - 2.75) < 1e-10

# Power towers, @ shorthand, notations, super-root, and pentation
tower = BigNum.from_int(10) @ 4          # 10^^4 -> 10.0F+3 (layers = 3)
print(tower.f_notation())                # +10.0F+3
print(tower.hyperE_notation())           # +E10.0#+3
print(BigNum.from_int(16).sroot(2))      # ~2.745368023567463 (since x^x = 16)
print(BigNum.from_int(2).pentate(3))     # 65536.0

# Custom payload (starting value instead of 1)
base10 = BigNum.from_int(10)
payload = BigNum.from_int(2)
shifted = base10.tetrate(1.25, payload=payload)
assert abs(shifted.slog(base10, payload=payload) - 1.25) < 1e-10
```

### 2. High-Precision Base-$e$ Tetration & `slog` (stdlib only)

```python
from bignum_plus import slog_e, tetrate_e

value = tetrate_e("0.5")
print(value)          # 1.64635423375119458097192403159
print(slog_e(value))  # 0.499999999999999999999999999999
```

### 3. Certified Two-Way Segment Recovery (stdlib only)

```python
from fractions import Fraction
from bignum_plus import recover_tetration_segment, tetration_query_budget

options = dict(height_tolerance="0.35", value_tolerance="0.18")
segment = recover_tetration_segment(
    "1.4", [("0.3", "1.12"), ("0.7", "1.28")], **options
)
assert segment is not None
assert segment.slog(segment.tetrate("0.5")) == Fraction(1, 2)
assert tetration_query_budget("1.4", **options) == 4
```

### 4. Arb-Certified Subcritical Tetration & Supercritical Crossing Bounds (`python-flint`)

Requires `python -m pip install ".[certified]"`:

```python
from bignum_plus import BigNum, RegularTetration, tower_crossing_height_bounds

# Subcritical base (1 < b < e^(1/e)): certified Fraction bounds & reusable BigNum segment
tower = RegularTetration("1.4")
lo, hi = tower.tetrate_bounds("0.5", tolerance="1e-25")
segment = tower.tabulate(height_tolerance="0.002", value_tolerance="0.002")
assert segment is not None

base = BigNum.from_float(1.4)
val = base.tetrate(3.25, segment=segment)
assert abs(val.slog(base, segment=segment) - 3.25) < 1e-10

# Supercritical crossing height for mu = 1 + ln(ln(b)) = 1e-40
print(tower_crossing_height_bounds("1e-40"))
# (444288293815836624666, 444288293815836624666)
```

## Architecture & Public API

Top-level exports in [`bignum_plus/__init__.py`](bignum_plus/__init__.py):

| Module / Export | Role |
| --- | --- |
| `BigNum`, `BNConfig`, `BNState` ([`_core.py`](bignum_plus/_core.py), [`_constants.py`](bignum_plus/_constants.py)) | Canonical layered real representation, normalization, arithmetic, comparisons, and Python numeric protocol |
| `BigNum` hyperoperations ([`_hyper.py`](bignum_plus/_hyper.py), [`_large_data.py`](bignum_plus/_large_data.py)) | `tetrate`, `slog`, `iterated_log`, `sroot`, `pentate`, Lambert $W$, PCHIP critical tables, and base-20/100 Kneser phase tables |
| `BigNum` codec ([`_codec.py`](bignum_plus/_codec.py)) | Text parsing (`^^`, `^^^`, `F`, `Hyper-E`), scientific/tower formatting, strict JSON (`to_json`/`from_json`), and pickle |
| `tetrate_e`, `slog_e` ([`_natural.py`](bignum_plus/_natural.py)) | 30-significant-digit `Decimal` Kneser approximation for base $e$ |
| `RegularTetration` ([`_regular.py`](bignum_plus/_regular.py)) | Arb-certified Schröder regular branch for $1 < b < e^{1/e}$ (`tetrate`, `slog`, `tetrate_bounds`, `slog_bounds`, `tabulate`) |
| `tower_crossing_height_bounds` ([`_crossing.py`](bignum_plus/_crossing.py)) | Certified integer crossing-height bounds near the critical base $e^{1/e}$ |
| `TetrationSegment`, `recover_tetration_segment*`, `sample_tetration_segment*`, `tetration_query_budget` ([`_sampling.py`](bignum_plus/_sampling.py)) | Exact and interval-sample rational polygon reconstruction with two-way uniform error certificates |
| [`research/`](research/) & [`research/lean/`](research/lean/) | Benchmarks, independent reference datasets (Cauchy / PARI-GP / mpmath), and Lean 4.28 formal proofs |

## Testing & Benchmarks

Run the full unit test suite from the repository root (certified tests are automatically skipped if `python-flint` is not installed):

```sh
python -m unittest discover -s tests -v
```

Run bundled offline benchmarks:

```sh
python -B -m research.fractional_benchmark
python -B -m research.precision_benchmark
python -B -m research.large_base_benchmark
```

## Documentation & Mathematical Notes

- [Package Usage, Base Regimes & API Details (zh-TW)](bignum_plus/README.md)
- [Large-Base Independent Reference & Speed Benchmarks (zh-TW)](research/LARGE_BASES.md)
- [Precision Roadmap, Subcritical Asymptotics, Query Complexity & Lean 4 Proofs (zh-TW)](bignum_plus/PRECISION_ROADMAP.md)
- [Critical Power Tower Crossing-Height Proofs (zh-TW)](bignum_plus/CRITICAL_TOWERS.md)
- [Third-Party Notices & Numerical Data Attributions](bignum_plus/THIRD_PARTY_NOTICES.txt)

## FAQ

<details>
<summary><strong>Do I need <code>python-flint</code>, NumPy, or SciPy to use BigNum+?</strong></summary>

No. `BigNum`, fractional tetration/`slog`, `tetrate_e`/`slog_e`, and all `TetrationSegment` recovery/sampling functions run on the Python 3.11+ standard library alone. `python-flint==0.9.0` is only required when calling `RegularTetration` or `tower_crossing_height_bounds`.
</details>

<details>
<summary><strong>Why does <code>base.tetrate(h).slog(base)</code> guarantee round-trip consistency?</strong></summary>

For any base $b > 1$, `tetrate` and `slog` share the exact same fundamental segment (whether the PCHIP critical table, the base-20/100 Kneser tables, the $C^1$ endpoint-matched curve, or a caller-provided `TetrationSegment`) and invert it monotonically—as long as both calls use matching `analytic`, `payload`, and `segment` arguments. Near attracting fixed points, binary64 rounding can still saturate height precision.
</details>

<details>
<summary><strong>What is the difference between <code>==</code> and <code>isclose()</code> on <code>BigNum</code>?</strong></summary>

`==` compares the exact stored canonical representation (`state`, `sign`, `layers`, `log`), whereas `isclose()` compares approximate values with matching sign and layer.
</details>

<details>
<summary><strong>Where do the numerical reference tables come from?</strong></summary>

Critical-section base tables inherit seed data from `break_eternity.js` (MIT), extended with dual-grid Cauchy integral references; base-20 and base-100 Kneser segments use `gp-tetration` (`fatou.gp`, MIT); base-$e$ Taylor coefficients come from Sheldon Levenstein's Kneser calculation. Full attributions live in [`bignum_plus/THIRD_PARTY_NOTICES.txt`](bignum_plus/THIRD_PARTY_NOTICES.txt).
</details>

## License

This project is licensed under the [MIT License](LICENSE) (`Copyright (c) 2026 Superboy234`). See [`bignum_plus/THIRD_PARTY_NOTICES.txt`](bignum_plus/THIRD_PARTY_NOTICES.txt) for third-party numerical data licenses and attributions.
