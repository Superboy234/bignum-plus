# BigNum+

在此套件的上一層目錄執行 Python 即可匯入。需要 Python 3.11 以上。分層運算及底數 \(e\) 的高精度入口使用標準函式庫。

```python
from bignum_plus import BigNum

base = BigNum.from_int(10)
tower = base.tetrate(3.5)
assert abs(tower.slog(base) - 3.5) < 1e-10

payload = BigNum.from_int(2)
value = base.tetrate(1.25, payload=payload)
assert abs(value.slog(base, payload=payload) - 1.25) < 1e-10
```

## 四重冪與超對數

- 高度為整數時，`base.tetrate(n, payload=p)` 從 `p` 開始做 `n` 次 `x ↦ base ** x`。預設起始值為 1。負整數高度依序取對數，直到超出實數定義域。`base @ h` 是四重冪簡寫。
- `analytic=True` 對底數 `1.7` 至 `10` 及底數 `20`、`100` 使用數值表格。其他底數，起始值 1 的分支使用可直接求反的端點斜率匹配曲線，涵蓋次臨界底數、`1.45` 至 `1.7` 的區間，以及 `1e1000` 等大底數。底數極接近 1，或其自然對數超出雙精度範圍時，使用幾何相位。`analytic=False` 保留幾何插值，`linear_fallback=False` 可要求內建表格或顯式傳入的 `segment`。求逆時，兩次呼叫應傳入相同的 `analytic`、`payload` 與 `segment`。
- 底數大於 1、起始值為 1 的實數分支涵蓋有限高度 `h > -2`。其中 `h = -1` 得 0。`slog` 以起始值為高度 0，同一單調分支之外的值回傳 `NaN`。底數為 1 時冪塔為常數，底數介於 0 和 1 時冪塔會交替，這兩種情況都沒有全域唯一反函數。底數介於 0 和 1 時，僅為正分數高度提供連續插值。
- 正無限高度依底數與起始值求固定點或發散結果。超大冪塔以分層表示，`tetrate` 也可直接接收任意大小的 Python `int` 高度。`slog` 回傳 Python `float`。冪塔在固定點附近會因精度飽和而失去原始高度。數值迭代預設最多 10,000 步，超出上限時回傳 `NaN`，可用 `max_iters` 調整。

分數高度是實數數值近似。表格之外的曲線符合整數延拓遞迴，絕對誤差會隨底數及高度而變。新增的表格列由兩套 Cauchy 積分網格比對。 [原有插值資料](https://github.com/Patashu/break_eternity.js/issues/22) · [新增數值參考](../research/fractional_cauchy.json) · [Lambert W 的實數分支](https://dlmf.nist.gov/4.13)

底數 `20` 和 `100` 另有 129 點的 Kneser 基本段資料，預設自動使用，正反解共享同一條單調三次曲線。用外部 PARI/GP 引擎產生未參與建表的 20 個高度，在 `-1.987` 至 `1.877` 的測例上，四重冪最大正規化誤差分別為 `5.31e-7`、`4.73e-7`，超對數最大高度誤差分別為 `1.16e-8`、`1.22e-8`。底數 `1e1000` 目前使用端點匹配公式，高精度核對涵蓋該公式的算術誤差，相對於 Kneser 分支的誤差仍待獨立參考值。[大底數量測與重現方式](../research/LARGE_BASES.md)

## 次臨界底數的分數高度

`RegularTetration` 求值於 \(1<b<e^{1/e}\) 的吸引固定點下方，採從 1 出發的 Schröder 正則分支。需要選裝 `python-flint`。四重冪接受所有有限實數高度 `h > -2`，超對數接受固定點以下的實數。

~~~python
from bignum_plus import RegularTetration

tower = RegularTetration("1.4")
value = tower.tetrate(0.5)
print(value)             # 約 1.2371826705352846
print(tower.slog(value)) # 約 0.5

lo, hi = tower.tetrate_bounds("0.5", tolerance="1e-25")
table = tower.tabulate(height_tolerance="0.002", value_tolerance="0.002")
assert table is not None
print(float(table.tetrate("0.5")))
print(float(table.slog("1.2")))
~~~

標量求值回傳 `Decimal` 近似值。`tetrate_bounds` 和 `slog_bounds` 回傳精確 `Fraction` 端點，區間總寬不超過指定的絕對 `tolerance`。數字字串以十進位值解讀，`float` 以其實際二進位值解讀。非常接近臨界底數時可提高建構參數 `max_steps`，有限精度或迭代量不足時會引發 `ArithmeticError`。

`tabulate` 只做超對數的區間取樣，再用雙向誤差證書建立折線。預建一次後可反覆用於高度 `[0, 1]` 與數值 `[1, base]`，正反方向共享同一條折線。若 `max_samples` 內無法取得指定保證，回傳 `None`。仍可用直接求值器處理基本區間之外的高度。[誤差推導](PRECISION_ROADMAP.md#次臨界分支的區間求值)

也可把預建表格直接傳給 `BigNum`。`BigNum` 會快取表格的浮點座標，並沿用現有的指數、對數及分層延拓來求基本區間之外的高度。

~~~python
from bignum_plus import BigNum, RegularTetration

base = BigNum.from_float(1.4)
segment = RegularTetration("1.4").tabulate()
assert segment is not None
value = base.tetrate(3.25, segment=segment)
assert abs(value.slog(base, segment=segment) - 3.25) < 1e-10
~~~

`segment` 適用於通過 1 的分支，底數必須一致，表格座標在浮點捨入後也必須維持嚴格遞增。雙向區間證書適用於基本區間上的原始有理數折線。`BigNum` 的捨入與分層延拓另外影響誤差。

~~~powershell
python -B -m research.fractional_benchmark
~~~

## 由取樣資料重建正向與反向曲線

若有高度 \([0,1]\) 內的精確取樣，可重建一條嚴格遞增的折線，以及相容的超對數反函數。折線允許偏離內部取樣點，以便更早達成兩項誤差界。

~~~python
from fractions import Fraction

from bignum_plus import recover_tetration_segment, tetration_query_budget

options = dict(height_tolerance="0.35", value_tolerance="0.18")
segment = recover_tetration_segment(
    "1.4", [("0.3", "1.12"), ("0.7", "1.28")], **options
)
assert segment is not None
assert segment.slog(segment.tetrate("0.5")) == Fraction(1, 2)
assert tetration_query_budget("1.4", **options) == 4
~~~

`recover_tetration_segment` 自動加入 `(0, 1)` 與 `(1, base)`。資料不足以保證指定誤差時回傳 `None`。`sample_tetration_segment(base, tetrate, slog, **options)` 可用同一分支上互逆的兩個精確求值函數自動取樣，並在取得誤差保證時停止。兩個回呼均接收 `Fraction`，輸入資料與回傳值可用 `Fraction`、有限 `Decimal`、整數或有理數字串。重建後的正向與反向求值均回傳 `Fraction`。

誤差界相對於所有與輸入精確點相容的連續嚴格遞增曲線。把捨入後的求值當成精確點，得到的是相對於該份資料的保證。`tetration_query_budget` 在[指定的次臨界實解析類別](PRECISION_ROADMAP.md)給出精確最壞查詢數，對任意底數大於 1 的嚴格遞增連續基本段，則給出可達到的查詢上限。

### 帶誤差的取樣

`recover_tetration_segment_intervals` 接收兩組閉區間。`forward` 每項為 `(高度, 數值下界, 數值上界)`，`inverse` 每項為 `(數值, 高度下界, 高度上界)`。區間端點用精確有理數表示。例如從以 `1.18` 為中心、絕對誤差不超過 `0.01` 的讀值，可填入 `("0.4", "1.17", "1.19")`，前提是該讀值的查詢高度為 `0.4`。

~~~python
from bignum_plus import recover_tetration_segment_intervals

segment = recover_tetration_segment_intervals(
    "1.4",
    forward=[("0.3", "1.119", "1.121"), ("0.7", "1.279", "1.281")],
    inverse=[("1.2", "0.49", "0.51")],
    height_tolerance="0.35",
    value_tolerance="0.18",
)
assert segment is not None
~~~

`sample_tetration_segment_intervals(base, tetrate, slog, ...)` 用兩個回傳 `(下界, 上界)` 的回呼自動取樣。若初始網格不足，最多將網格二分 `max_refinements` 次，預設為 2。通過時回傳同時保證正向和反向誤差的折線，資料不足時回傳 `None`，區間彼此矛盾時引發 `ValueError`。區間必須由呼叫端保證涵蓋真值。精確查詢模型的最壞次數公式適用於精確資料，區間資料使用獨立的細化上限。

## 底數 e 的高精度入口

~~~python
from bignum_plus import slog_e, tetrate_e

value = tetrate_e("0.5")
print(value)          # 1.64635423375119458097192403159
print(slog_e(value))  # 0.499999999999999999999999999999
~~~

兩者接受十進位字串、`Decimal` 或整數，並回傳捨入至 30 位有效數字的 `Decimal`。四重冪從 1 開始，有限高度必須大於 \(-2\)。Kneser 級數的誤差會隨冪塔高度放大，超過 `Decimal` 表示範圍的冪塔會引發 `OverflowError`。輸出捨入也可能讓超對數在 \(-2\) 附近失去與端點的差值。參見[精準度量測](PRECISION_ROADMAP.md)。

## 臨界冪塔的整數高度

`tower_crossing_height_bounds` 使用選裝套件 `python-flint` 的 Arb 區間算術。可用 `python -m pip install python-flint==0.9.0` 安裝。

~~~python
from bignum_plus import tower_crossing_height_bounds

print(tower_crossing_height_bounds("1e-40"))
# (444288293815836624666, 444288293815836624666)
~~~

輸入 \(\mu=1+\ln\ln b\)，其中 \(0<\mu\le10^{-4}\)。請直接傳入十進位偏移量，以保留底數接近臨界值時的資訊。`threshold` 是正規化門檻 \(u\in[0,1/16]\)，預設 \(1/16\)，對應原冪塔值 \((1+u-\mu)e^{1-\mu}\)。結果包含上下界，兩者相同時即為確定高度。參見[公式與證明](CRITICAL_TOWERS.md)。

## 程式結構

- `_core.py` 負責分層表示、正規化、比較、算術與 Python 數值介面。
- `_hyper.py` 負責四重冪、超對數、迭代對數、超根和五重冪。
- `_codec.py` 負責文字解析、顯示與 JSON、pickle。新版 JSON 保留 `log`、`layers`、`sign`、`state`，以字串記錄非有限 `log`，並可讀取舊版浮點表示。

BigNum 的 `==` 比較儲存的數值表示。`isclose` 可比較同號同層的近似值。十進位位移 `x << k` 與 `x >> k` 分別乘與除以 `10**k`。超出分層表示精度時，取餘可能回傳 `NaN`。Python 的 `math.ceil(x)` 與 `round(x)` 回傳整數。`x.ceil()` 回傳 BigNum。

`iterated_pow(exponent, 0)` 回傳原值副本，次數需為非負整數。`sroot` 尋找底數至少為 1 的一個超根；不同基本段近似可能提供多個解，可用 `base=` 提示指定已知候選。[邊界測試範圍與修正](../research/EDGE_TESTS.md)

在套件上一層目錄執行測試。

```powershell
python -m unittest discover -s tests -v
```
