<div align="center">

# BigNum+（`bignum-plus`）

**繁體中文** | [English](README.en.md)

**Python 分層大數（Layered Big Number）函式庫，支援分數四重冪（Tetration）、超對數（Super-Logarithm / `slog`）、超根、五重冪，以及 Arb 區間與 Lean 4 形式化證明界。**

[![Release](https://img.shields.io/github/v/release/Superboy234/bignum-plus)](https://github.com/Superboy234/bignum-plus/releases/tag/v0.1.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![Core Dependencies](https://img.shields.io/badge/Core%20Dependencies-stdlib%20only-2EA44F)](pyproject.toml)
[![Interval Arithmetic](https://img.shields.io/badge/Optional%20Certified-Arb%20%2F%20python--flint-blue)](pyproject.toml)
[![Formal Proofs](https://img.shields.io/badge/Formal%20Proofs-Lean%204.28-blueviolet)](research/lean/)

</div>

> **English Summary**: **BigNum+ (`bignum-plus`)** is a zero-dependency Python 3.11+ library for canonical layered real arithmetic, fractional tetration, super-logarithms (`slog`), iterated logarithms, super-roots (`sroot`), and pentation. It also provides 30-digit base-$e$ Kneser entry points (`tetrate_e`, `slog_e`), optional Arb-certified interval arithmetic via `python-flint` (`RegularTetration`, `tower_crossing_height_bounds`), and two-way certified segment recovery backed by Lean 4.28 formal proofs. See [README.en.md](README.en.md) for the full English documentation.

---

## 專案簡介

**BigNum+** 是為 Python 3.11+ 設計的**分層大數與超運算（Hyperoperation）套件**，以正規化的「頂層 binary64 數值 + 底數 10 層數（`layers`）+ 獨立正負號（`sign`）」表示從普通實數到超高冪塔的大數與極小數。當底數 $b > 1$ 時，分數高度的四重冪及其反函數超對數（`slog`）共用同一條基本段曲線，並透過指數與對數延拓至任意實數或超大整數高度。

預設求值**僅使用 Python 標準函式庫**；此外專案還提供：
- 底數 $e$ 的 **30 位有效數字 Kneser 級數高精度入口**（`tetrate_e`、`slog_e`，60 位 `Decimal` 工作精度）。
- 選裝 `python-flint`（Arb 區間算術）後的**次臨界 Schröder 正則分支區間求值**（`RegularTetration`）與**超臨界冪塔首次跨越高度界**（`tower_crossing_height_bounds`）。
- 支援精確點與誤差區間的**有理數折線雙向誤差證書重建 API**（`TetrationSegment`、`recover_tetration_segment*`、`sample_tetration_segment*`），並於 [`research/lean/`](research/lean/) 提供對應的 **Lean 4.28** 形式化證明。

## 核心特色

- **預設零外部相依（純標準函式庫）**：支援完整的 Python 數值協定（`+`、`-`、`*`、`/`、`//`、`%`、`**`、`divmod`、`<<`/`>>` 十進位位移、`@` 四重冪簡寫、`isclose`、嚴格 JSON 與 pickle 序列化）。
- **完整超運算與大數記法**：
  - 內建 `tetrate`（四重冪）、`slog`（超對數）、`iterated_log`（迭代對數）、`sroot`（超根）、`pentate`（五重冪）與實數 Lambert $W$（`lambertw_real`、`lambertw_float`）。
  - `from_str` 支援十進位、科學記號、高德納箭號記法（`10^^3`、`2^^^3`）、`10^(...)`、`e...`、分層 `F` 記法（`10.0F+3`）與 Hyper-E 記法（`E10.0#+3`）。
- **多底數區間的高精度分數四重冪**：
  - **底數 `[1.7, 10]`**：採用 Fritsch–Butland 單調三次插值（PCHIP）與雙網格 Cauchy 積分數值參考表，正反解共享同一條單調曲線。
  - **大底數 `20`、`100`**：內建由獨立 PARI/GP `fatou.gp` 引擎生成的 129 點 Kneser 基本段表格，20 個非節點測例的四重冪最大正規化誤差分別為 `5.31e-7`、`4.73e-7`，超對數最大高度誤差分別為 `1.16e-8`、`1.22e-8`。
  - **其他底數（涵蓋次臨界底數、`(1.45, 1.7)` 以及 `1e1000` 等超大底數）**：預設使用可 $C^1$ 跨整數接合且可直接對數求反的端點斜率匹配曲線；亦可傳入預建 `TetrationSegment` 供 `BigNum.tetrate` 與 `slog` 共用。
- **底數 $e$ 的 30 位高精度入口**：`tetrate_e` 與 `slog_e` 採 60 項公開 Kneser 泰勒係數、Horner 法與接縫修正項，在外部基準樣本上最大誤差達 $10^{-30}$ 等級。
- **Arb 嚴格區間算術（選裝 `python-flint`）**：
  - `RegularTetration` 針對次臨界底數 $1 < b < e^{1/e}$ 提供精確 `Fraction` 上下界（`tetrate_bounds`、`slog_bounds`），並可透過 `tabulate()` 建表直接交給 `BigNum` 重覆使用。
  - `tower_crossing_height_bounds(mu)` 針對 $0 < \mu = 1 + \ln\ln b \le 10^{-4}$ 計算冪塔首次跨越門檻的嚴格整數高度界，即使在 $\mu = 10^{-40}$ 也能精準定界於 1 或 2 個相鄰整數內。
- **Lean 4 形式化證明與可重現基準測試**：[`research/lean/`](research/lean/) 收錄 7 份 Lean 4.28 + Mathlib 證明檔，[`research/`](research/) 附完整離線與可重現的誤差／測速腳本。

## 安裝方式

需要 **Python 3.11 以上**；目前可直接從原始碼或 GitHub 倉庫安裝：

```sh
# 複製倉庫並安裝零相依核心套件
git clone https://github.com/Superboy234/bignum-plus.git
cd bignum-plus
python -m pip install .
```

或直接透過 GitHub URL 安裝：

```sh
python -m pip install "git+https://github.com/Superboy234/bignum-plus.git"
```

選裝功能組：

```sh
# 安裝 Arb 區間算術（python-flint==0.9.0），啟用 RegularTetration 與 tower_crossing_height_bounds
python -m pip install ".[certified]"

# 安裝研究與基準重算工具（numpy、scipy、mpmath、python-flint==0.9.0）
python -m pip install ".[research]"
```

## 快速上手

### 1. 分層大數、分數四重冪與超運算

```python
from bignum_plus import BigNum

# 分數高度四重冪與超對數（slog）互逆
base = BigNum.from_str("1.8")
value = base.tetrate(2.75)
assert abs(value.slog(base) - 2.75) < 1e-10

# 冪塔、@ 簡寫、分層記法、超根與五重冪
tower = BigNum.from_int(10) @ 4          # 10^^4 -> 10.0F+3（layers = 3）
print(tower.f_notation())                # +10.0F+3
print(tower.hyperE_notation())           # +E10.0#+3
print(BigNum.from_int(16).sroot(2))      # 約 2.745368023567463（解 x^x = 16）
print(BigNum.from_int(2).pentate(3))     # 65536.0

# 自訂起始值（payload，預設為 1）
base10 = BigNum.from_int(10)
payload = BigNum.from_int(2)
shifted = base10.tetrate(1.25, payload=payload)
assert abs(shifted.slog(base10, payload=payload) - 1.25) < 1e-10
```

### 2. 底數 $e$ 的 30 位有效數字高精度入口（純標準函式庫）

```python
from bignum_plus import slog_e, tetrate_e

value = tetrate_e("0.5")
print(value)          # 1.64635423375119458097192403159
print(slog_e(value))  # 0.499999999999999999999999999999
```

### 3. 由取樣資料重建雙向誤差證書折線（純標準函式庫）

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

### 4. Arb 區間驗證：次臨界正則分支與超臨界跨越高度（需 `python-flint`）

需先安裝 `python -m pip install ".[certified]"`：

```python
from bignum_plus import BigNum, RegularTetration, tower_crossing_height_bounds

# 次臨界底數（1 < b < e^(1/e)）：取得精確 Fraction 上下界並預建 segment 給 BigNum 重複使用
tower = RegularTetration("1.4")
lo, hi = tower.tetrate_bounds("0.5", tolerance="1e-25")
segment = tower.tabulate(height_tolerance="0.002", value_tolerance="0.002")
assert segment is not None

base = BigNum.from_float(1.4)
val = base.tetrate(3.25, segment=segment)
assert abs(val.slog(base, segment=segment) - 3.25) < 1e-10

# 超臨界底數（mu = 1 + ln(ln(b)) = 1e-40）的首次跨越整數高度界
print(tower_crossing_height_bounds("1e-40"))
# (444288293815836624666, 444288293815836624666)
```

## 程式架構與公開 API 導覽

頂層匯出項目定義於 [`bignum_plus/__init__.py`](bignum_plus/__init__.py)：

| 模組／公開介面 | 功能說明 |
| --- | --- |
| `BigNum`、`BNConfig`、`BNState`（[`_core.py`](bignum_plus/_core.py)、[`_constants.py`](bignum_plus/_constants.py)） | 分層實數表示、正規化、比較、基本算術與 Python 數值協定 |
| `BigNum` 超運算（[`_hyper.py`](bignum_plus/_hyper.py)、[`_large_data.py`](bignum_plus/_large_data.py)） | `tetrate`、`slog`、`iterated_log`、`sroot`、`pentate`、Lambert $W$、PCHIP 臨界表格與底數 20／100 Kneser 基本段資料 |
| `BigNum` 編解碼（[`_codec.py`](bignum_plus/_codec.py)） | 字串解析（`^^`、`^^^`、`F`、`Hyper-E`）、格式化輸出、嚴格 JSON（`to_json`／`from_json`）與 pickle |
| `tetrate_e`、`slog_e`（[`_natural.py`](bignum_plus/_natural.py)） | 底數 $e$ 的 30 位有效數字 `Decimal` Kneser 近似 |
| `RegularTetration`（[`_regular.py`](bignum_plus/_regular.py)） | 次臨界底數 $1 < b < e^{1/e}$ 的 Arb 區間 Schröder 正則求值（`tetrate`、`slog`、`tetrate_bounds`、`slog_bounds`、`tabulate`） |
| `tower_crossing_height_bounds`（[`_crossing.py`](bignum_plus/_crossing.py)） | 臨界底數 $e^{1/e}$ 附近超臨界冪塔的嚴格整數跨越高度界 |
| `TetrationSegment`、`recover_tetration_segment*`、`sample_tetration_segment*`、`tetration_query_budget`（[`_sampling.py`](bignum_plus/_sampling.py)） | 精確取樣與誤差區間取樣的有理數折線雙向誤差證書重建與查詢預算公式 |
| [`research/`](research/) 與 [`research/lean/`](research/lean/) | 基準測試、獨立數值參考資料（Cauchy／PARI-GP／mpmath）及 Lean 4.28 形式化證明 |

## 測試與基準腳本

在倉庫根目錄執行單元測試（若未安裝 `python-flint`，Arb 相關測試會自動跳過）：

```sh
python -m unittest discover -s tests -v
```

執行內建離線誤差與速度基準：

```sh
python -B -m research.fractional_benchmark
python -B -m research.precision_benchmark
python -B -m research.large_base_benchmark
```

## 深入文件與數學研究筆記

- [套件完整用法、底數範圍與參數說明](bignum_plus/README.md)
- [大底數（20、100、1e1000）獨立基準與速度量測](research/LARGE_BASES.md)
- [數值誤差、次臨界漸近展開、最少查詢次數與 Lean 4 驗證](bignum_plus/PRECISION_ROADMAP.md)
- [臨界底數附近的冪塔跨越高度證明](bignum_plus/CRITICAL_TOWERS.md)
- [第三方授權聲明與數值來源](bignum_plus/THIRD_PARTY_NOTICES.txt)

## 常見問題（FAQ）

<details>
<summary><strong>使用 BigNum+ 必須安裝 <code>python-flint</code>、NumPy 或 SciPy 嗎？</strong></summary>

不需要。`BigNum`、分數四重冪與 `slog`、`tetrate_e`／`slog_e` 以及 `TetrationSegment` 取樣重建 API 全部只依賴 Python 3.11+ 標準函式庫。僅在呼叫 `RegularTetration` 或 `tower_crossing_height_bounds` 時才需要選裝 `python-flint==0.9.0`。
</details>

<details>
<summary><strong><code>base.tetrate(h).slog(base)</code> 為什麼能保持一致的互逆結果？</strong></summary>

對於底數 $b > 1$，正向四重冪與反向超對數共享同一條單調基本段（無論是內建 PCHIP 表格、底數 20／100 的 Kneser 表格、端點斜率匹配曲線，或自行傳入的 `TetrationSegment`）。只要兩次呼叫傳入相同的 `analytic`、`payload` 與 `segment` 參數即可互逆（但在吸引固定點附近仍會受 binary64 捨入精度飽和影響）。
</details>

<details>
<summary><strong><code>BigNum</code> 的 <code>==</code> 與 <code>isclose()</code> 有什麼差別？</strong></summary>

`==` 嚴格比較儲存的正規化表示（`state`、`sign`、`layers`、`log`）；若需比較同號同層的近似數值，請使用 `isclose()`。
</details>

<details>
<summary><strong>內建數值表格與參考係數的來源是什麼？</strong></summary>

臨界區底數初始表格繼承自 `break_eternity.js`（MIT），並以雙網格 Cauchy 積分擴充；底數 20 與 100 的 Kneser 基本段由 `gp-tetration`（`fatou.gp`，MIT）產生；底數 $e$ 泰勒係數取自 Sheldon Levenstein 公開的 Kneser 計算結果。完整來源與授權詳見 [`bignum_plus/THIRD_PARTY_NOTICES.txt`](bignum_plus/THIRD_PARTY_NOTICES.txt)。
</details>

## 授權資訊

本專案以 [MIT License](LICENSE) 授權釋出（`Copyright (c) 2026 Superboy234`）。第三方數值資料與上游授權聲明請見 [`bignum_plus/THIRD_PARTY_NOTICES.txt`](bignum_plus/THIRD_PARTY_NOTICES.txt)。
