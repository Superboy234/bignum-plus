# 數學研究與精準度路線

## 第一階段已完成

原臨界區以間隔 0.1 的表格做線性插值。高度方向改用 PCHIP，保留樣本值、單調性與節點的一階連續性。超對數在對應區間內以二分法反解同一曲線。底數方向仍採線性插值。

使用 10 組底數，每組保留偶數高度節點作為間隔 0.2 的輸入，將 50 個奇數節點當作保留驗證資料。絕對誤差的平均值由 0.0721079741 降為 0.0111283246，最大值由 0.577615241 降為 0.155005299，分別約改善 6.48 與 3.73 倍。

這個實驗量測同一份既有資料的插值能力。完整 0.1 網格上的真實解析四重冪誤差仍需獨立參考值驗證。互逆測試則用來檢查數值一致性。PCHIP 保證區間內的一階連續性，高度跨整數時的函數方程導數接合仍待後續研究。

方法依據為 Fritsch–Butland 的單調三次插值。等距內部節點使用相鄰割線斜率的調和平均，端點使用單側估計及單調限制。實作僅使用標準函式庫。

- [Fritsch–Butland 原始論文](https://epubs.siam.org/doi/10.1137/0905021)
- [SciPy PCHIP 演算法說明](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.PchipInterpolator.html)
- [原始四重冪表格與近似討論](https://github.com/Patashu/break_eternity.js/issues/22)

## 獨立數值基準

保存了底數 2、\(e\)、10 的 98 筆外部四重冪與超對數數值，以及 4 筆來自 Kouznetsov 論文表 2 的底數 \(e\) 數值。論文採 Cauchy 積分求解，與 Kneser 級數後端在刊載精度內相符。底數 2.5 的高度 \(0.25,0.5,0.75\) 由兩組 Cauchy 積分網格分別求得，最大差距為 \(3.282\times10^{-13}\)。在這三點上，補入 2.5 資料之前的 BigNum 插值最大四重冪絕對誤差約 \(6.692\times10^{-3}\)。[外部數值與來源](../research/reference_values.json) · [Cauchy 積分法](https://doi.org/10.1090/S0025-5718-09-02188-7)

底數 \(\sqrt2\) 的吸引固定點為 2。舊版幾何相位測試取固定點下方的兩個相鄰浮點值，距離固定點約 \(10^{-12}\) 時，反解高度相差約 \(1.397\times10^{-3}\)。距離約 \(10^{-15}\) 時，相差約 \(4.859\times10^{-2}\)。距離約 \(10^{-16}\) 時，輸入已捨入到固定點。

## BigNum 分數高度的底數與速度測試

底數表格擴展至 \([1.7,10]\)，另補入 `2.5` 的直接資料。新增資料以兩組 Cauchy 積分網格比對，表格含 0.1 高度間距。表格外用 \(A(t)=\operatorname{expm1}(t\log L)/(L-1)\)，其中 \(L=\log b\)，並以 \(T(t)=\exp(L A(t))\) 作為基本段。\(A(0)=0\)、\(A(1)=1\) 且 \(A'(1)=L A'(0)\)，因此用指數與對數延拓時，高度在整數交界的一階導數相接。反解可直接用對數。這個曲線提供快速近似，表格及近似曲線切換時的底數方向誤差仍應按不同分支評估。 [新增的雙網格數值參考](../research/fractional_cauchy.json)

本機 Python 3.12 測試共 18 個底數，包含 `1.001`、`1.45`、`20`、`100` 及分層底數 `1e1000`。各測 9 個高度，由 `-1.75` 到 `40.25`。共 162 組通過整數位移遞迴檢查，其中 3 組的值已捨入到吸引固定點，反解無法分辨原始高度。複現命令為 `python -B -m research.fractional_benchmark`。

對底數 `1.4`、高度 `40.25` 的超對數，關閉直接浮點迭代時約 310 微秒，預設路徑約 53 微秒，約快 5.9 倍。底數 `20`、`100` 的半高求值，新基本段也比使用 `analytic=False` 的路徑快約 9% 與 18%。

| 底數 | 四重冪／超對數平均時間（µs） | 四重冪最大正規化誤差 | 超對數最大高度誤差 |
| --- | ---: | ---: | ---: |
| 1.4 快速近似 | 8.9／17.1 | 1.39e-2 | 4.46e-3 |
| 1.4 預建 `segment` | 10.2／18.2 | 1.09e-7 | 5.78e-8 |
| 1.7 | 19.4／30.7 | 4.67e-6 | 6.95e-6 |
| 1.75（底數插值） | 19.1／30.8 | 6.67e-4 | 3.49e-4 |
| 2.5 | 22.1／35.3 | 1.08e-5 | 1.12e-5 |
| 20 | 16.8／24.6 | — | — |
| 100 | 16.9／22.6 | — | — |
| 1e1000 | 25.2／31.2 | — | — |

後續已補上 20 與 100 的外部 PARI/GP 參考值及預設基本段表格。20 個非節點高度的實際誤差、前後速度及 1e1000 的參考引擎失敗記錄見[大底數量測](../research/LARGE_BASES.md)。

四重冪正規化誤差為 \(|T-T_{\rm ref}|/\max(1,|T_{\rm ref}|)\)。表中的絕對精度比較使用次臨界區間求值或獨立 Cauchy 網格數值。`20`、`100`、`1e1000` 本次量測的是速度、互逆及遞迴，表內的空位留給獨立數值參考。`segment` 的 1,025 個節點約花 0.21 秒預建，此處的誤差為測例實測，嚴格區間證書另以基本段的原始有理數表格為準。 [測速程式](../research/fractional_benchmark.py)

## 底數 e 的 Kneser 近似

底數 \(e\) 的 `tetrate_e` 和 `slog_e` 使用 60 位 `Decimal` 工作精度，輸出捨入至 30 位有效數字。使用 60 項公開的泰勒係數與 Horner 法，在 \([-1/2,1/2]\) 評估近似。修正項 \(h^2(1+2h)^2(a+bh)\) 保留 \(h=-1/2,0\) 的值與斜率，使右端符合 \(T(1/2)=\exp(T(-1/2))\) 及其導數關係。跨區間使用指數或對數，超對數反解同一中央多項式。[Kneser 級數係數](https://www.tetrationforum.org/showthread.php?tid=993)

| 底數 \(e\) 的外部樣本 | 樣本數 | BigNum 最大誤差 | Decimal 後端最大誤差 |
| --- | ---: | ---: | ---: |
| 四重冪，\(\lvert T-T_{\rm ref}\rvert/\max(1,\lvert T_{\rm ref}\rvert)\) | 17 | \(1.1413\times10^{-4}\) | \(3.3680\times10^{-30}\) |
| 超對數，絕對高度誤差 | 16 | \(4.9891\times10^{-5}\) | \(4.7440\times10^{-30}\) |

30 位是輸出位數。高冪塔會放大中央級數誤差，接近實數端點 \(-2\) 時超對數也受輸出捨入影響。在 \(h=3.9375\) 的樣本，冪塔自然對數對初始值的局部導數約 \(4.1594\times10^6\)，自然對數的實測絕對誤差為 \(2.4488\times10^{-31}\)。公開係數與外部參考資料均為數值結果，表中精度是樣本實測。

~~~powershell
python -B -m research.precision_benchmark
python -B -m research.precision_benchmark --recompute-cauchy
~~~

第一個命令離線讀取隨附資料。第二個命令使用 NumPy 和 SciPy 重算底數 2.5 的兩組參考值。

## 臨界冪塔的有限高度界

推導了底數略高於 \(e^{1/e}\) 時的[首次跨越高度界](CRITICAL_TOWERS.md)。公式以 64 次前置迭代與幾次初等函數運算，將高度界定在一個或兩個相鄰整數。程式用 Arb 控制捨入誤差，因而能在 \(\mu=10^{-40}\) 的測試中得到唯一的整數高度。

## 臨界底數下方的正則超對數

令 \(\beta>0\)、\(\lambda=e^{-\beta}\)、\(L=\lambda e^{-\lambda}\)、\(b=e^L\) 和 \(p=e^\lambda\)。\(p\) 是 \(y\mapsto b^y\) 的吸引固定點，乘數為 \(\lambda\)。取下方的 Schröder 正則分支，並以 \(\operatorname{slog}_b(1)=0\) 固定高度原點。記 \(A_\beta(w)=\operatorname{slog}_b(p-w/L)\)，而 \(A_0\) 表示臨界底數的吸引 Fatou 分支。定義

\[
C_* = \lim_{w\downarrow0}\left(A_0(w)-\frac2w-\frac13\ln w\right).
\]

當 \(\beta\downarrow0\)，下式在 \(s\) 的任意正緊區間上一致成立。

\[
\begin{aligned}
A_\beta(\beta s)={}&\frac{\ln(1+2/s)}{\beta}+\frac13\ln\beta+C_*
+\frac13\ln(s+2)-\frac1{3(s+2)}\\
&+\beta\left(\frac{s+1}{36}-\frac1{18(s+2)^2}\right)+o(\beta).
\end{aligned}
\]

Corral、Sardanyés 與 Alsedà 的有限時間尺度律已給出整數軌道的主尺度。Ueda 證明了 Schröder 座標與 Fatou 座標之間的收斂。Trappmann 與 Kouznetsov 在恰好臨界時給出 \(C_*\approx-3.029297214418\)。在這次查閱的資料中，尚未找到 \(w=\beta s\) 同時趨零時的完整修正公式，尤其是有限項、顯式 \(\beta\) 係數與一致的 \(o(\beta)\) 餘項。此處保留為首創性候選。 [有限時間尺度律，式 (3)–(4)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6079039/) · [Ueda 的同時線性化](https://ems.press/journals/prims/articles/2135) · [臨界超對數，式 (36)–(38)](https://mizugadro.mydns.jp/PAPERS/2012e1eMcom2590.pdf#page=9)

### 證明

在 \(w=L(p-y)\) 座標中，映射變為 \(f(v)=\lambda(1-e^{-v})\)。令 \(d(v)=v-f(v)\)、\(v_i=f^i(v)\)、\(d_i=d(v_i)\)，以及 \(Q(t)=(t/2)/\sinh(t/2)\)，其中 \(Q(0)=1\)。定義

\[
P_\beta(v)=\prod_{i\ge0}Q(d_i),\qquad
\rho_\beta(v)=\frac{(1-e^{-\beta})e^{-v/2}}{\beta d(v)}P_\beta(v),\qquad
a_\beta=\lambda-L.
\]

\((1-e^{-\beta})/\beta\) 在 \(\beta=0\) 取 1。對 \(0<v\le1\)，\(f^i(v)\downarrow0\)，且 \(d\) 遞增。由 \(\sinh x/x\) 的級數逐項比較，\(0\le-(\ln Q)'(t)\le t/12\) 對 \(t\ge0\) 成立。具體而言，\(g(x)=\sinh x/x\) 滿足 \(g'(x)\le xg(x)/3\)，因為兩邊的 \(x^{2k-1}\) 係數比為 \(3/(2k+1)\)。因此 \(0\ge\ln P_\beta(v)\ge-vd(v)/24\)，利用了 \(d_i\le d(v)\) 和 \(\sum_i d_i=v\)。恆等式 \(d(f(v))=f'(v)(e^{d(v)}-1)\) 給出 \(\rho_\beta(f(v))f'(v)=\rho_\beta(v)\)。\(\int_{f(v)}^v\rho_\beta\) 沿軌道不變。當 \(v\downarrow0\)，若 \(\beta>0\)，則 \(\rho_\beta(v)=1/(\beta v)+O(1)\) 且 \(f(v)/v\to e^{-\beta}\)。若 \(\beta=0\)，則 \(\rho_0(v)\sim2/v^2\) 且 \(v-f(v)\sim v^2/2\)。兩種情形下積分極限均為 1，所以 \(B_\beta(v)=\int_v^{a_\beta}\rho_\beta(u)\,du\) 是在 \(a_\beta\) 取零的 Abel 座標。固定 \(\beta>0\) 時，\(B_\beta(v)+\ln v/\beta\) 在零點有有限極限，符合 Schröder 正規化。對 \(\beta=0\)，下方的密度展開給出 \(B_0(v)=2/v+(\ln v)/3+C+O(v)\)，符合吸引 Fatou 正規化。各自與正則座標的差沿軌道不變，且在零點有有限極限，故差為常數。在 \(a_\beta\) 比較得 \(B_\beta=A_\beta\)。[Szekeres 生成場的相關公式](https://arxiv.org/pdf/1912.09305#page=19) · [吸引 Fatou 正規化](https://arxiv.org/pdf/1105.4735#page=5)

在固定 \(v\) 下，令 \(u_i=\partial_\lambda v_i\)、\(h_i=1-e^{-v_i}\)、\(\alpha_i=\lambda e^{-v_i}\)。由 \(u_0=0\) 及 \(u_{i+1}=h_i+\alpha_i u_i\)，有 \(0\le u_i\le1\)。對 \(e_i=u_{i+1}-u_i\)，遞推給出

\[
e_{i+1}=\alpha_{i+1}e_i-(1-\lambda u_i)(h_i-h_{i+1}),\qquad |e_i|\le 2v.
\]

最後一界來自 \(|e_0|\le v\) 和 \(0\le h_i-h_{i+1}\le d_i\)。故 \(|\partial_\lambda\ln P_\beta(v)|\le v^2/6\)。級數的導數尾項至多 \(vv_N/6\)，其中 \(v_N\le(1/v+N/3)^{-1}\) 於 \(0<v\le1\) 成立，因為 \(f(v)\le v-v^2/3\)。這給出臨界端點在內的一致收斂。

取 \(t=\beta/v\)。在 \(v\ge\beta s_0\) 且 \(s_0>0\) 固定時，\(t\) 有界。此時 \(\ln P_\beta(v)=O(v^3)\) 且 \(\partial_t\ln P_{vt}(v)=O(v^3)\)。將密度的分子展至二次、分母 \(d(v)/v^2\) 展至二次並相除，得到

\[
\rho_\beta(v)=\frac{2}{v(v+2\beta)}
-\frac{v+3\beta}{3(v+2\beta)^2}-\frac1{36}
-\frac{\beta^3}{9(v+2\beta)^3}+S(v,\beta),
\qquad S=O(v),\quad \partial_\beta S=O(1).
\]

其中分母三項為 \(t+1/2\)、\(-v(t^2/2+t/2+1/6)\)、\(v^2(t^3/6+t^2/4+t/6+1/24)\)。分子三項為 \(1\)、\(-v(t+1)/2\)、\(v^2(t^2/6+t/4+1/8)\)。兩個展開的餘項及其 \(t\) 導數均為 \(O(v^3)\)，故相除後餘項及其 \(t\) 導數均為 \(O(v)\)。零次係數化簡為 \(-1/36-t^3/[9(1+2t)^3]\)。這些界先在小 \(v\) 上成立，於離開零點的緊區間上則由乘積及參數導數的一致收斂延伸，涵蓋所有積分上端 \(a_\beta\)。對 \(s\) 的固定正緊區間，取 \(s_0\) 不大於其下端。

令

\[
J_\beta(v)=\frac{\ln(1+2\beta/v)}{\beta}+\frac13\ln(v+2\beta)
-\frac{\beta}{3(v+2\beta)}+\frac v{36}-\frac{\beta^3}{18(v+2\beta)^2},
\quad
M(\beta)=-J_\beta(a_\beta)+\int_{\beta s_0}^{a_\beta} S(v,\beta)\,dv.
\]

由 \(-J'_\beta=\rho_\beta-S\) 及 \(S=O(v)\)，\(A_\beta(\beta s)=J_\beta(\beta s)+M(\beta)+O(\beta^2)\) 一致成立。\(M(0)=C_*\)。由 \(\partial_\beta S=O(1)\) 和支配收斂，\(M\) 在零點有右導數。具體而言，在積分下端切除的 \(S(v,0)\) 只貢獻 \(O(\beta^2)\)，而對每個 \(v>0\) 的差商，\(v\ge\beta s_0\) 時都有一致界。

為求此右導數，先固定原始輸入 \(0<y<e\)。令 \(z_0=Ly\)、\(z_{i+1}=L e^{z_i}\)，則 \(d_i=z_{i+1}-z_i\) 只依賴 \(L\)。由 \(\partial_\beta L|_0=0\)，每個有限 \(d_i\) 的 \(\beta\) 導數在零點為零。乘積可逐項微分，因為移動初值 \(v=\lambda-Ly\) 時，\(|\partial_v d_i|\le1\)，並已有 \(|\partial_\lambda d_i|\le2v\)，故導數尾項至多為常數乘上 \(v_N\)。將 \(d(v)=L(b^y-y)\) 代入 \(L\rho_\beta(\lambda-Ly)\)，其餘因子只依賴 \(L\)，或含 \((1-e^{-\beta})e^{-\lambda/2}/\beta\)，後者在零點的導數為零。因此在固定 \(y\) 時，對從 1 到 \(y\) 的密度積分取 \(\beta\) 右導數得零。改回固定 \(v\)，由 \(y=(\lambda-v)/L\) 的右導數為 \(-e\)，得到 \(\partial_\beta A_\beta(v)|_0=-\rho_0(v)\)。

最後對固定 \(v>0\) 的恆等式 \(A_\beta(v)=J_\beta(v)+M(\beta)-\int_{\beta s_0}^v S(u,\beta)\,du\) 取右導數。由 \(\partial_\beta J_\beta(v)|_0=-2/v^2+1/(3v)\)、\(\rho_0(v)=2/v^2-1/(3v)-1/36+O(v)\)，以及 \(\int_0^v\partial_\beta S(u,0)\,du=O(v)\)，令 \(v\downarrow0\) 得 \(M'(0^+)=1/36\)。代回 \(J_\beta(\beta s)\) 即得展開式。

### 數值交叉檢查

在 \(\beta=0\) 且 \(0<v\le1\)，令 \(a=d(v)/v^2\)、\(a_2=1/2-v/6+v^2/24\)、\(B=2-v/3-v^2/36\)。泰勒界給出 \(a\ge1/3\)、\(|a-a_2|\le v^3/120\)、\(0<B\le2\)。又 \(|P_0(v)-1|\le v^3/48\)。由 \(Ba_2=1-v/2+v^2/8-v^3/108-v^4/864\) 及 \(e^{-v/2}\) 的二階泰勒界，

\[
\left|e^{-v/2}P_0(v)-Ba\right|
\le \left(\tfrac1{48}+\tfrac1{48}+\tfrac1{108}+\tfrac1{864}+\tfrac1{60}\right)v^3
=\tfrac{11}{160}v^3.
\]

除以 \(v^2a\)，得到 \(|S(v,0)|\le33v/160\)。臨界軌道滿足 \(A_0(v_n)=n\)，所以 \(|C_*-(n-J_0(v_n))|\le33v_n^2/320\)。用 192 位 Arb 迭代 100,000 步得到 \(C_*\in[-3.029297214459,-3.029297214376]\)。計算使用此區間。

對每組 \(\beta>0\)，從 \(v=a_\beta\) 逐步算到首次 \(v_n\le\beta\)，每次比較均由 Arb 決定。代入 \(s=v_n/\beta\)，正則超對數的精確值為 \(n\)。下表的殘差為 \(n\) 減去展開式右側截至 \(\beta\) 項的數值。區間只對表中的三個樣本成立。 [Arb 區間算術](https://flintlib.org/doc/arb/elementary.html)

| \(\beta\) | \(n\) | 完整公式的高度殘差區間 |
| ---: | ---: | ---: |
| 0.0100 | 106 | \([1.4832,1.4841]\times10^{-7}\) |
| 0.0010 | 1094 | \([5.7462,5.8288]\times10^{-9}\) |
| 0.0002 | 5488 | \([3.0894,3.9144]\times10^{-10}\) |

再用 Schröder 極限獨立驗證非整數高度。令 \(v_N=f^N(v)\)、\(a_N=f^N(a_\beta)\)。由 \(e^{-x/2}\le (1-e^{-x})/x\le1\) 及 \(f(x)\le\lambda x\)，有

\[
\left|A_\beta(v)+\frac{\ln(v_N/a_N)}{\beta}\right|
\le\frac{v_N+a_N}{2\beta(1-\lambda)}.
\]

取 \(\beta=0.001\)、\(v=\beta\)、\(N=40{,}000\)，得 \(A_\beta(v)\in[1093.53554873431740,1093.53554873431742]\)，完整公式的殘差在 \([5.7501,5.8343]\times10^{-9}\) 內。

~~~powershell
python -B -m research.verify_subcritical
~~~

Lean 引理涵蓋密度展開的兩個係數、單步密度恆等式、軌道倒數下界、雙曲正弦商的對數導數界，以及參考原函數的微分和縮放。無窮乘積的收斂、匹配積分與一致的 \(o(\beta)\) 餘項由上方書面證明處理。使用 Lean 4.28.0 與同版本的 Mathlib，在 Mathlib 專案目錄執行下列命令。 [TowerAlgebra.lean](../research/lean/TowerAlgebra.lean)

~~~powershell
$proof = Join-Path $bigNumProject 'research/lean'
lake env lean --root="$proof" "$proof/TowerAlgebra.lean"
~~~

## 四重冪與超對數的最少取樣次數

給定開底數區間 \(I\subset(1,e^{1/e})\)，考慮在 \(I\times(-2,\infty)\) 上聯合實解析的四重冪族 \(T_b(h)\)。假設 \(T_b(0)=1\)、\(T_b(h+1)=b^{T_b(h)}\)，且 \(\partial_h T_b>0\)。此類別容許保持遞迴關係的週期性高度變換。誤差保證對整個類別取最壞情況。 [實解析解的週期自由度](https://arxiv.org/pdf/1006.3981#page=2)

吸引分支提供起始解。寫 \(B=\exp(\lambda e^{-\lambda})\)，\(0<\lambda<1\)，這是導數為正的解析底數參數。在任意 \(\lambda_0\) 附近，取 \(\lambda_0<q<\sqrt{\lambda_0}\)，限制複鄰域使 \(|f_\lambda(v)|\le q|v|\) 且 \(|\lambda|>q^2\)。由 \(f_\lambda(v)=\lambda v+O(v^2)\)，正規化迭代 \(\lambda^{-n}f_\lambda^n(v)\) 的相鄰差受等比級數控制。極限 \(\chi_\lambda\) 對 \(\lambda,v\) 聯合解析，且 \(\chi_\lambda(0)=0\)、\(\chi_\lambda'(0)=1\)、\(\chi_\lambda\circ f_\lambda=\lambda\chi_\lambda\)。對所有實數 \(v>0\)，\(0<f_\lambda(v)<v\)，軌道收斂至 0。透過有限次迭代拉回 \(\chi_\lambda\)，可在所有 \(v>0\) 聯合解析地延伸，並由 \(f_\lambda'>0\) 得 \(\chi_\lambda'>0\)。

令 \(v=\lambda-y\log B\) 且 \(a=\lambda-\log B=f_\lambda(\lambda)\)。在 \(y<e^\lambda\) 上，\(A_B(y)=\log(\chi_\lambda(v)/\chi_\lambda(a))/\log\lambda\) 有正導數、\(A_B(1)=0\) 且 \(A_B(B^y)=A_B(y)+1\)。當 \(y\uparrow e^\lambda\)，\(v\downarrow0\) 且 \(A_B(y)\to\infty\)。當 \(y\to-\infty\)，\(v\to\infty\) 且 \(f_\lambda(v)\to\lambda\)，故 \(\chi_\lambda(v)\to\lambda^{-1}\chi_\lambda(\lambda)=\lambda^{-2}\chi_\lambda(a)\)，給出 \(A_B(y)\to-2\)。實解析反函數定理遂給出 \(I\times(-2,\infty)\) 上的起始族 \(T_B=A_B^{-1}\)。

在目標底數 \(b\)，已知 \((0,1)\) 和 \((1,b)\)。每次查詢可輸入高度 \(h\in[0,1]\) 取得 \(T_b(h)\)，或輸入數值 \(y\in[1,b]\) 取得 \(T_b^{-1}(y)\)。查詢也可要求該點有限階的精確導數。允許在 \(I\) 的其他底數查詢。輸出須為通過目標底數上所有已知圖形點的連續嚴格遞增插值 \(P_b\)，並同時滿足

\[
\lVert P_b-T_b\rVert_{\infty,[0,1]}\le\varepsilon_T,\qquad
\lVert P_b^{-1}-T_b^{-1}\rVert_{\infty,[1,b]}\le\varepsilon_A,
\qquad \varepsilon_T,\varepsilon_A>0.
\]

在上述條件下，確定性演算法的精確最壞查詢數為

\[
\left\lceil\frac{1}{\varepsilon_A}\right\rceil+
\left\lceil\frac{b-1}{\varepsilon_T}\right\rceil-2.
\]

其中至少 \(\lceil1/\varepsilon_A\rceil-1\) 次輸入高度，至少 \(\lceil(b-1)/\varepsilon_T\rceil-1\) 次輸入數值。以 \(b=\sqrt2\) 且兩項誤差容許值皆為 0.1 為例，最壞情況需要 9 次輸入高度和 4 次輸入數值。對有限個目標底數，最低總數為各底數所需次數之和。鄰近底數的查詢與有限階導數無法降低這個最壞界。

上界在高度與數值各取一組等距網格，合併圖形點後線性插值。每個相鄰點所夾矩形的寬與高，分別不超過 \(\varepsilon_A\) 與 \(\varepsilon_T\)。真曲線和插值及其反函數都受同一矩形限制。

下界對每個相鄰點所夾的矩形，累加 \(\lceil\Delta h/\varepsilon_A\rceil-1\) 和 \(\lceil\Delta y/\varepsilon_T\rceil-1\)。輸入高度時，演算法決定水平切分。由 \(\lceil a\rceil+\lceil c\rceil\ge\lceil a+c\rceil\)，水平總和最多減一。垂直方向令 \(x=\Delta y/\varepsilon_T\)，選擇 \(0<r<\min(1,x-\lceil x\rceil+1)\) 使兩段長度以 \(\varepsilon_T\) 為單位分別為 \(r,x-r\)。此時 \(\lceil r\rceil+\lceil x-r\rceil=\lceil x\rceil+1\)，垂直總和不變。輸入數值時交換兩軸。只要任一總和為正，仍有一個過寬或過高的矩形。連續插值在矩形端點附近接近端點值，相容真曲線卻可在同一位置任意接近另一個端點的值，所以無法保證所需誤差。

為使每次切分保留實解析性，令 \(b_*=e^{1/e}\)，並取

\[
\begin{aligned}
P(B)&=e^{-1/(b_*-B)^2}\prod_c(B-c)^{2m},\\
K(h)&=\sin^{2m}(\pi h)\prod_{h_j}\sin^{2m}(\pi(h-h_j)),\\
\psi_{a,B}(h)&=h+aP(B)K(h).
\end{aligned}
\]

\(c\) 走過先前查詢的其他底數，\(h_j\) 走過目前底數的已知高度。取正整數 \(m\) 使 \(2m\) 大於所有已回傳的導數總階數。由於 \(I\) 有界、\(K'\) 週期且連續，\(D=\sup_{B\in I,h\in\mathbb R}|P(B)K'(h)|\) 有限。對 \(|a|<1/(2\max(1,D))\)，\(\partial_h\psi_{a,B}>1/2\)。每一步固定所有整數，且 \(\psi_{a,B}(h+1)=\psi_{a,B}(h)+1\)。有限合成 \(\phi_B\) 保有這些性質以及聯合實解析性，並將 \((-2,\infty)\) 遞增雙射到自身，所以 \(T_B\circ\phi_B\) 仍滿足四重冪遞迴與正導數條件。

在底數 \(b\) 的同一開取樣區間內，給定起點 \(u\) 和終點 \(v\)。\(P(b)>0\)，且 \(K\) 在連接兩點的閉線段上有正最小值。將線段等分成足夠多段，每一步在節點 \(u_k\) 取 \(a_k=(u_{k+1}-u_k)/(P(b)K(u_k))\)。係數落在上述範圍內，有限合成精確地將 \(u\) 送至 \(v\)。在任意已知點，\(\psi_{a,B}(h)-h\) 含 \((B-c)^{2m}\) 或 \((h-h_j)^{2m}\) 的解析因子，故至 \(2m-1\) 階的聯合 Taylor 係數與恆等映射一致。有限合成及與 \(T_B\) 的複合保留這些係數。映射 \((B,h)\mapsto(B,T_B(h))\) 的 Jacobian 可逆，且有限階反映射的 Taylor 係數由同階正向係數決定，故相同結論也適用於超對數查詢。

以目前相容的四重冪族為起點，正向查詢可先指定希望回傳的區間內數值，再把查詢高度送至該數值原先的高度。反向查詢用同一構造，把希望回傳的高度送至查詢數值原先的高度。重複查詢或要求舊點的更高階導數時，直接從目前相容族回傳，往後的構造再提高 \(m\)。每個有限查詢紀錄都由至少一個相容族精確實現。若演算法宣稱有有限的最壞查詢上限，對抗過程必在上限前結束，否則該長度的有限紀錄已給出反例。結束時取一個相容族即可實現整條分支的兩種查詢次數。對有限個目標底數，逐一保留各底數的兩項成本。每次查詢最多只減少被查詢底數的一項成本，因此各底數的下界可以相加。

若 \(I\) 的右端是 \(b_*\)，有限合成的位移滿足 \(\sup_h|\phi_B(h)-h|\le |P(B)|\sup_h|K(h)|\sum_k|a_k|\)。反映射有同樣的一致界。由 \(b_*-B\asymp\beta^2\)，每次有限修改造成的超對數變化比任意 \(\beta\) 的正次方更小，故臨界漸近律仍成立。定理的量詞涵蓋允許上述週期高度變換的實解析遞迴類別。固定複解析正規化的個別分支另有不同的資訊模型。

既有成果包括單調函數的正向自適應取樣、以等距函數值定位反函數節點，以及 Abel 方程的週期變換。此次檢索尚未找到同時給出兩種查詢的精確次數、允許跨底數取樣與有限階導數，且保留臨界漸近律的同等命題。 [單調函數的自適應取樣](https://arxiv.org/abs/2309.07530) · [Korneichuk 的主動函數重建](https://doi.org/10.1007/BF01060984) · [等距數值節點的構造](https://arxiv.org/pdf/2602.02066#page=140) · [Abel 方程與複解析唯一性](https://arxiv.org/abs/1006.3981)

### 允許輸出偏離內部取樣點時的充要條件

固定一份可實現的查詢紀錄，將圖形點排序成 \((x_i,y_i)_{i=0}^n\)，首尾為 \((0,1),(1,b)\)。記 \(X_i=x_{i+1}-x_i\)、\(Y_i=y_{i+1}-y_i\)、\(H=\varepsilon_A\)、\(V=\varepsilon_T\)。存在一個連續嚴格遞增的雙射 \(P_b:[0,1]\to[1,b]\)，對所有相容四重冪同時滿足兩項誤差界，若且唯若

1. 首尾水平格寬均不超過 \(H\)，首尾垂直格高均不超過 \(V\)。
2. 任兩個相鄰水平格寬之和不超過 \(2H\)，任兩個相鄰垂直格高之和不超過 \(2V\)。
3. 同一格若 \(X_i\ge H\) 且 \(Y_i\ge V\)，必須有 \(X_i=H\) 且 \(Y_i=V\)。

**證明。** 固定某個格內的高度，所有內部數值均可由相容曲線取到。固定某個格內的數值也能取遍所有內部高度。由連續性及單調性，兩項誤差界等價於每格施加以下端點限制，並固定整體首尾。移位後超出 \([0,1]\) 的限制自動成立。

\[
P_b(x_i)\ge y_{i+1}-V,\qquad P_b(x_{i+1})\le y_i+V,
\]
\[
P_b(x_i+H)\ge y_{i+1},\qquad P_b(x_{i+1}-H)\le y_i.
\]

例如在 \(x_i<x<x_{i+1}\)，所有可能的正向真值介於 \(y_i\) 和 \(y_{i+1}\)，所以 \(P_b(x)\) 必須介於 \(y_{i+1}-V\) 和 \(y_i+V\)。取兩側極限即得第一組限制，反過來由單調性即能控制全格。第二組先對反函數做同樣推導，再用雙射性轉為 \(P_b\) 的點值限制。查詢節點的誤差界由連續性取得。

在每個出現的高度合併上下界為 \([L_j,U_j]\)，以 \([1,b]\) 補全未指定的一側，並依高度遞增排序。可行的折線存在若且唯若 \(L_j\le U_j\)，且對每個 \(j<k\) 有 \(L_j<U_k\)。必要性直接來自嚴格遞增。充分性可取任意 \(\eta>0\) 使 \(\eta(k-j)\le U_k-L_j\) 對所有 \(j<k\) 成立，然後令節點值為 \(j\eta+\max_{i\le j}(L_i-i\eta)\)，再逐段線性連接。這些節點值滿足各自的上下界，且每相鄰兩值至少差 \(\eta\)。

比較較早位置的下界與較晚位置的上界，即可得到三項幾何條件。同側端點的比較給出首尾限制。比較兩個垂直限制時，只有同格或相鄰格可能衝突，分別要求 \(Y_i<2V\) 與 \(Y_i+Y_{i+1}\le 2V\)。交換兩軸給出相應的 \(X_i\) 條件。嚴格的單格限制已由首尾與相鄰和推得，因為每個間距皆為正。比較不同方向的限制時，若兩條限制來自不同格，則下界位置晚於上界位置，或下界值嚴格小於上界值。來自同一格時，\(X_i=H\) 使兩限制同位置，故需 \(Y_i\le V\)。\(X_i>H\) 使下界位置較早，故需 \(Y_i<V\)。這正是第三項。以兩軸各五個候選內部節點、十二種正容許誤差做有理數窮舉，36,288 組設定的幾何判準均與點值界判準相符。

例如將數值線性正規化至 \([0,1]\)，已知點為 \((0,0),(3/10,3/10),(7/10,7/10),(1,1)\)。取 \(H=7/20\)、正規化的 \(V=9/20\)。任何通過取樣點的輸出都會因中央格寬 \(2/5\) 而超出反向誤差界。改用通過 \((0,0),(7/20,3/10),(13/20,7/10),(1,1)\) 的折線，反向最壞誤差為 \(7/20\)，正向最壞誤差為 \(31/70<9/20\)。

### 放寬插值後的精確最壞查詢數

即使放寬內部插值要求，確定性演算法的精確最壞查詢數仍為

\[
N=\left\lceil1/H\right\rceil+\left\lceil(b-1)/V\right\rceil-2.
\]

**證明。** 原雙網格構造給出上界。設 \(L=b-1\)、\(m_x=\lceil1/H\rceil-1\)、\(m_y=\lceil L/V\rceil-1\)，取 \(0<\delta_x<1-m_xH\) 與 \(0<\delta_y<L-m_yV\)。這兩個餘量嚴格為正，包含比值為整數的情形。沿用上方的解析變換，在只有兩端點已知時，使真曲線滿足 \(T_b(\delta_x)>b-\delta_y\)。因此沒有圖形點能同時滿足 \(x>\delta_x\) 與 \(y<b-\delta_y\)。這條真曲線可在演算法開始前固定。

任一成功的取樣紀錄都必須滿足上一節的幾何判準。將取樣點含端點依序編為 \(0,\dots,n\)，令 \(p\) 是最後一個 \(x_p\le\delta_x\) 的索引，\(q\) 是第一個 \(y_q\ge b-\delta_y\) 的索引。考慮高度座標的尾段 \(p,\dots,n\)，從左起將相鄰格成對，若尾格未配對，則用末端格寬界。每對格寬合計至多 \(2H\)，故 \(1-\delta_x\le 1-x_p\le(n-p)H\)。而 \(m_xH<1-\delta_x\)，即 \(n-p-1\ge m_x\)。同理，數值座標的首段 \(0,\dots,q\) 從右起成對，必要時用首格上界，得到 \(L-\delta_y\le y_q-1\le qV\)，即 \(q-1\ge m_y\)。這兩段內部點的索引分別為 \(p+1,\dots,n-1\) 與 \(1,\dots,q-1\)。前者的高度大於 \(\delta_x\)，後者的數值小於 \(b-\delta_y\)，兩組互斥，故至少需要 \(m_x+m_y\) 個不同的內部點。

有限階導數和跨底數資料仍由解析變換保留，成功時的兩個單軸必要條件依然適用。下界計入兩組不同的圖形點，每個圖形點都可以經由任一查詢方向取得。以 \(H=7/20\)、\(V=9(b-1)/20\) 為例，某些紀錄只需兩個內部點，最壞情況仍需四次查詢。

本次文獻檢索找到 Niyogi 的單調函數循序最佳恢復、Gaillard 等人的正向 \(L^p\) 自適應取樣，以及 Korneichuk 用正向查詢定位等值節點的構造。目前尚未找到放寬內部插值後、同一個遞增雙射及其反函數的混合查詢確切最壞界。 [Niyogi 原始技術報告](https://dspace.mit.edu/entities/publication/0f285c7a-aac0-42d5-a6a4-c3f03733bc4e) · [Gaillard 等人](https://arxiv.org/abs/2309.07530) · [Korneichuk 構造，第 9.2 例](https://arxiv.org/pdf/2602.02066#page=140)

追加檢索涵蓋俄文原始文獻及觀測誤差。Babenko、Ligun 與 Motornyi 的回顧記載了 Korneichuk 對嚴格單調、有指定連續模函數的正向均勻恢復，給出漸近精確的步數。Foucart 與 Liao 的觀測誤差結果使用一般最佳恢復框架，研究線性資訊和凸模型等情形。此次查到的結果尚未涵蓋這裡的精確雙向查詢界。 [Korneichuk 成果回顧](https://umj.imath.kiev.ua/index.php/umj/article/download/4391/5486/) · [Foucart 與 Liao](https://foucart.github.io/publi/OR_Uncertainty_v2.pdf)

### 區間讀值的雙向誤差證書

令 \(F:[0,1]\to[1,b]\) 為連續嚴格遞增雙射。把正向讀值寫為 \(F(x)\in[\ell,u]\)，反向讀值 \(F^{-1}(y)\in[\ell,u]\) 則等價於 \(F(\ell)\le y\le F(u)\)。兩種讀值合併成有限點值上下界，同一自變數的限制取交集，再固定兩端點。用上方的有限嚴格遞增判準檢查是否至少有一條相容曲線。交換兩軸可對 \(F^{-1}\) 建立同類的點值限制。

將一個方向上有界限的自變數排序為 \(t_i\)。任一相容曲線在 \((t_i,t_{i+1})\) 上受下界前綴最大值 \(L_i\) 和上界後綴最小值 \(U_{i+1}\) 夾住。給定格內任一自變數，把其點值選成 \((L_i,U_{i+1})\) 內任意數值，並插入同一有限判準，仍可通過每對點的嚴格順序條件。因此這兩個界是逐點的下確界與上確界。對連續遞增估計函數 \(P\)，整格均勻誤差至多 \(\varepsilon\) 的充要條件為 \(P(t_i)\ge U_{i+1}-\varepsilon\) 且 \(P(t_{i+1})\le L_i+\varepsilon\)。反向以同樣方式求得對 \(P^{-1}\) 的限制，再改寫為對 \(P\) 的點值限制。合併兩組限制後用有理數建構折線，便能用同一條曲線和其反函數提供兩項保證。 [區間取樣 API](README.md#帶誤差的取樣)

### 次臨界分支的區間求值

令 \(w=\lambda-y\log b\)、\(a=\lambda-\log b\)、\(c=1-\lambda\)。沿用上方的 \(w_{i+1}=\lambda(1-e^{-w_i})\) 與 Koenigs 函數 \(\chi\)。超對數直接由 \((\log\chi(a)-\log\chi(w))/\beta\) 得到。對軌道尾端 \(u=w_n\)，設 \(u_j\) 為從 \(u\) 出發的軌道。由 \(0\le\lambda u_j-u_{j+1}\le\lambda u_j^2/2\) 與 \(u_j\le \lambda^ju\)，得到

\[
0\le \frac{u}{c}-\sum_{j\ge0}u_j
\le\frac{\lambda u^2}{2c(1-\lambda^2)}.
\]

單步的對數修正介於 \(-u_j/2\) 和 \(-u_j/2+u_j^2/24\)。因此 \(\log\chi(w)\) 等於 \(\log u+n\beta-u/(2c)\) 加上一項介於 0 和 \(u^2(\lambda/(4c)+1/24)/(1-\lambda^2)\) 的餘項。尾端誤差隨 \(u^2\) 衰減，可比只用一次尾界更早截斷。 [正則四重冪的 Schröder 構造](https://mizugadro.mydns.jp/PAPERS/2010sqrt2.pdf)

四重冪在 \(q=w/\lambda\in[0,1]\) 反解對數座標。Arb 符號比較和導數下界共同維護根的區間，Newton 只用來提出下一個試點。導數下界來自 \(\chi'(w)=\exp(-\sum_{j\ge0}w_j)\)。在 \(w=\lambda\) 記第 \(n\) 步為 \(u\)，則整段的 \(d\log\chi(\lambda q)/dq\) 至少為
\(\lambda\exp(-n\beta-\sum_{j<n}w_j-u/c)/u\)。其中使用了所有較小初值的軌道皆較小，以及 \(\chi(w)\le\lambda^{-n}w_n\)。對 \(-2<h<-1\)，先算 \(h+1\) 再用區間對數回推。預建表格只取樣超對數，直接用上節的區間證明產生雙向近似。 [Python 用法](README.md#次臨界底數的分數高度)

速度優先的預設路徑用二進位 64 位元浮點數連續執行留在第零層的冪運算，到層級切換才回到分層表示。`BigNum.slog` 在已定位的三次曲線上執行有區間保護的 Newton 反解，`slog_e` 則反解同一個 Decimal 多項式。270 組涵蓋負高度、分數、高塔和迭代上限的測例，其四重冪結果與原逐步路徑一致。底數 `1.4` 的正則表格在兩項誤差均為 `0.002` 的測速設定下，預建約 0.17 秒，預建後的單次正向與反向查詢分別約 12 與 6 微秒。這兩個數字量測基本區間內的表格查詢。

### Lean 驗證

已驗證網格與取整成本、策略樹上同一分支的對抗下界、單格最壞誤差與有限點值可行性，以及實解析高度變換的有限合成、三角乘積的正性與解析因子。放寬插值的驗證涵蓋單格端點限制、相鄰格界、取整的嚴格餘量，以及從左上角集中條件推出的計數下界。公理檢查僅列出 `propext`、`Classical.choice`、`Quot.sound`。 [取整與網格](../research/lean/MixedSamplingPotential.lean) · [策略樹下界](../research/lean/MixedSamplingTranscript.lean) · [誤差與可行性](../research/lean/MixedSamplingCertificate.lean) · [高度變換](../research/lean/MixedSamplingAnalytic.lean) · [放寬插值的計數下界](../research/lean/MixedSamplingRelaxed.lean)

`exists_analytic_tower_requiring_queries` 現已將值查詢的證明接通。以已存在的聯合實解析四重冪族為輸入，Lean 構造保有正高度導數與遞迴的極端族，保留目標底數的所有查詢值和其他已查底數的整條曲線，並證明相容曲線可以取遍每個格內點。最後將兩方向的均勻誤差要求轉成格寬限制，推出任何成功紀錄的下界。起始吸引分支的存在、混合高階導數及反函數導數的保留和臨界漸近保留仍由書面證明處理。 [整合定理](../research/lean/MixedSamplingTower.lean)

Python 套件用有理數精確比較點值限制，再由同一條折線提供兩個互逆的數值入口。以幾何判準交叉檢查 36,288 組有理數設定，得到 15,278 組可行輸出，逐一滿足兩個方向的端點誤差界。區間版另比對 7,000 組正反向混合的零寬區間，結果與精確資料版一致。 [Python 用法](README.md#由取樣資料重建正向與反向曲線)

用 Lean 4.28.0 與同版本 Mathlib，在 Mathlib 專案目錄編譯。將 `$bigNumProject` 設為本專案的絕對路徑。先建立本地 `.olean` 並把它所在的目錄加入 Lake 所用的模組路徑。

~~~powershell
$proof = Join-Path $bigNumProject 'research/lean'
$build = Join-Path ([System.IO.Path]::GetTempPath()) 'bignum-mixed-sampling-lean'
New-Item -ItemType Directory -Force $build | Out-Null
$env:LEAN_PATH = "$build;$env:LEAN_PATH"
foreach ($module in @('MixedSamplingPotential', 'MixedSamplingCertificate',
    'MixedSamplingAnalytic', 'MixedSamplingRelaxed')) {
    lake env lean --root="$proof" -o "$build/$module.olean" "$proof/$module.lean"
    if ($LASTEXITCODE -ne 0) { throw "Lean compilation failed for $module" }
}
lake env lean --root="$proof" "$proof/MixedSamplingTower.lean"
lake env lean --root="$proof" "$proof/MixedSamplingTranscript.lean"
~~~
