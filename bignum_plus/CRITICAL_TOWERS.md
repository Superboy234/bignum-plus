# 臨界底數附近的冪塔跨越高度

令 \(y_0=1\)、\(y_{n+1}=b^{y_n}\)，底數 \(b\) 略高於 \(e^{1/e}\)。給定一個門檻，目標是求冪塔首次達到門檻的整數高度。鞍結分岔的反平方根延遲律、臨界底數的 Abel 座標與近似 Fatou 座標已有研究。這裡給出指數冪塔的一個顯式有限誤差界，以及可直接用區間算術求值的公式。[離散鞍結分岔的尺度律](https://repositorio.ipl.pt/entities/publication/2be5889e-c076-405a-afa6-e4185a7b5d70) · [臨界底數的 Abel 座標](https://arxiv.org/abs/1105.4735) · [近似 Fatou 座標](https://arxiv.org/abs/1907.04140)

## 命題

設 \(L=\ln b\)、\(\mu=1+\ln L\)、\(x_n=L y_n+\mu-1\) 及 \(r=1/16\)。則

\[
x_0=e^{\mu-1}+\mu-1,\qquad x_{n+1}=F_\mu(x_n)=e^{x_n}-1+\mu .
\]

固定 \(0<\mu\le 10^{-4}\) 和 \(0\le u\le r\)。令 \(H=\min\{n\ge 0:x_n\ge u\}\)，即原冪塔首次達到 \(y=(1+u-\mu)e^{1-\mu}\) 的高度。定義

\[
\begin{aligned}
d(x)&=F_\mu(x)-x,\qquad q(x)=\mu+x^2/2,\\
\Phi_\mu(x)&=\sqrt{2/\mu}\arctan\!\bigl(x/\sqrt{2\mu}\bigr)
-\tfrac13\bigl(\ln q(x)+\mu/q(x)\bigr)+\tfrac12\ln d(x),\\
P&=\Phi_\mu(u)-\Phi_\mu(x_{64}),\qquad D=\mu+15r^2/28 .
\end{aligned}
\]

此時 \(H\) 介於以下兩個整數之間。

\[
64+\max\!\left(1,\left\lceil P-\tfrac54(u-x_{64}+D)\right\rceil\right)
\;\le H\le\;
64+\left\lceil P+\tfrac54(u-x_{64})\right\rceil .
\]

兩個取整前的界相距至多 \((5/4)(4r+D)<1\)，因此只有一個或兩個相鄰整數候選。

## 證明

### 前 64 步

在 \(\mu=0\) 時令 \(z_n=-x_n(0)\)，則 \(1/2<z_0<1\)，且 \(z_{n+1}=1-e^{-z_n}\)。由 \(e^z\ge 1+z\) 及三階泰勒界，當 \(0<z<1\) 有

\[
\frac{z}{1+z}\le 1-e^{-z}\le z-z^2/2+z^3/6\le z(1-z/3).
\]

逐步取倒數得 \(1+n/3<1/z_n<n+2\)。特別是 \(x_{64}(0)>-r\)。對 \(\mu>0\)，令 \(\delta_n=x_n(\mu)-x_n(0)\)。映射與初值對 \(\mu\) 遞增，且 \(0\le\delta_0\le 2\mu\)。只要 \(x_n(\mu)<0\)，中值定理給出 \(\delta_{n+1}\le\delta_n+\mu\)。由 \(-1/(n+2)+(n+2)\mu<0\) 對 \(0\le n\le64\) 成立，歸納得 \(x_n(\mu)<0\) 及 \(\delta_n\le(n+2)\mu\)。因此 \(-r<x_{64}(\mu)<0\)。

### 單步誤差

在 \(I=[-1/15,1/15]\) 上令 \(m=14/15\)、\(M=15/14\)、\(K=3375/1372\)。由指數函數的泰勒界和中值定理，

\[
m\le d''=e^x\le M,\qquad |d'|\le 1/14,\qquad
d\ge\mu+\tfrac{7}{15}x^2,\qquad (d')^2\le Kd .
\]

寫 \(w=d-q\)。直接微分可得

\[
\Phi_\mu'=\frac1d+\frac{d'}{2d}+E,\qquad
E=\frac{w-x^3/6}{q^2}-\frac{w^2}{q^2d}.
\]

四階泰勒餘項給出 \(0\le w-x^3/6\le Mx^4/24\)。另有 \(|w|\le M|x|^3/6\)。利用 \(q\ge x^2/2\)、\(d\ge 7x^2/15\) 得 \(-375/1372\le E\le 5/28\)，在 \(x=0\) 也直接成立。這些界和 \(d\le10^{-4}+M(1/15)^2/2\) 證明 \(\Phi_\mu'>0\) 於 \(I\)。

取完整落在 \(I\) 內的一步，記 \(\Delta=d(x)\) 與 \(g(t)=d(x+t\Delta)/\Delta-1\)，其中 \(0\le t\le1\)。有 \(13/14\le1+g(t)\le15/14\)。由 Cauchy–Schwarz 不等式和 \((d')^2\le Kd\)，得到 \(g(t)^2\le (15/14)Kt^2\Delta\)。因此

\[
\begin{aligned}
\Phi_\mu(F_\mu(x))-\Phi_\mu(x)-1
={}&\left(\tfrac12g(1)-\int_0^1g(t)\,dt\right)
+\int_0^1\frac{g(t)^2}{1+g(t)}\,dt\\
&+\tfrac12\bigl(\ln(1+g(1))-g(1)\bigr)
+\int_x^{F_\mu(x)} E(s)\,ds .
\end{aligned}
\]

第一項等於 \(\tfrac{\Delta}{2}\int_0^1 t(1-t)d''(x+t\Delta)\,dt\)，介於 \(0\) 和 \(M\Delta/12\)。第二項介於 \(0\) 和 \(15K\Delta/39\)。對第三項積分使用 \(\ln(1+g)-g=-\int_0^g t/(1+t)\,dt\)，界為 \([-15K\Delta/52,0]\)。加上最後一項的界，整步誤差介於

\[
-\frac{70125}{71344}\Delta
\quad\text{和}\quad
\frac{43305}{35672}\Delta ,
\]

所以其絕對值不超過 \(5\Delta/4\)。

### 累積到首次跨越

由 \(e^x\ge1+x\)，每一步至少增加 \(\mu>0\)，所以 \(H\) 有限且 \(H>64\)。跨越前各點在 \([-r,u)\)，其步長不超過 \(D\)。末點 \(x_H\le u+D<1/15\)，因此每一步都在單步誤差界的適用區間。對任意 \(64\le n\le H\)，將誤差相加得

\[
\left|\Phi_\mu(x_n)-\Phi_\mu(x_{64})-(n-64)\right|
\le\tfrac54(x_n-x_{64}).
\]

令 \(n=H\)，利用 \(\Phi_\mu(x_H)\ge\Phi_\mu(u)\) 及超越量至多 \(D\)，即得下界。令 \(n=H-1\)，利用 \(\Phi_\mu(x_{H-1})<\Phi_\mu(u)\)，得到 \(H-65<P+\tfrac54(u-x_{64})\)，即得上界。

## 漸近式與計算

固定 \(u>0\) 時，上下界與 \(P\) 的距離一致有界。反正切項給出 \(H=\pi\sqrt{2/\mu}+O(1)\)。在 \(u=0\) 時只跨過一半的臨界區，且 \(\Phi_\mu(0)=(\ln\mu)/6-1/3\)，故

\[
H=\frac{\pi}{\sqrt{2\mu}}+\frac{\ln\mu}{6}+O(1).
\]

這兩個式子描述 \(\mu\downarrow0\) 的趨勢。實際整數高度由命題的有限上下界決定。

| \(\mu\) | 預設門檻的 Arb 高度區間 | 原冪塔逐步迭代 |
| --- | ---: | ---: |
| \(10^{-4}\) | 409 | 409 |
| \(10^{-5}\) | 1369–1370 | 1370 |
| \(10^{-6}\) | 4407–4408 | 4407 |
| \(10^{-7}\) | 14014 | 14014 |
| \(10^{-8}\) | 44393–44394 | 44393 |
| \(10^{-20}\) | 44428829346 | — |
| \(10^{-40}\) | 444288293815836624666 | — |

單一數值代表上下界相等。逐步迭代欄使用 192 位元 Arb 直接計算 \(y_{n+1}=\exp(L y_n)\)，並在每一步驗證門檻比較。高度界求值使用 64 步前置迭代，之後只計算區間端點的初等函數。若區間捨入精度不足，程式提高工作位元數重算。[Arb 的區間保證](https://flintlib.org/doc/arb/elementary.html)

~~~powershell
python -B -m unittest discover -s tests -p test_crossing.py -v
~~~
