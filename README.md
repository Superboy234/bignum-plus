# BigNum+

BigNum+ 是 Python 的分層大數套件，支援分數高度的四重冪、超對數與超根。底數大於 1 時，四重冪及其反函數使用同一個基本段，並透過指數及對數延拓到其他高度。預設求值使用標準函式庫。

```sh
python -m pip install .
```

```python
from bignum_plus import BigNum

base = BigNum.from_str("1.8")
value = base.tetrate(2.75)
assert abs(value.slog(base) - 2.75) < 1e-10
```

次臨界底數可透過 `RegularTetration` 取得嚴格區間，或先建立 `segment` 再傳給 `BigNum.tetrate` 和 `slog`。安裝選項為 `python -m pip install ".[certified]"`。

```sh
python -m unittest discover -s tests -v
python -B -m research.fractional_benchmark
```

[套件用法與底數範圍](bignum_plus/README.md) · [大底數獨立基準與速度](research/LARGE_BASES.md) · [數值誤差、速度與 Lean 驗證](bignum_plus/PRECISION_ROADMAP.md) · [第三方授權聲明](bignum_plus/THIRD_PARTY_NOTICES.txt)
