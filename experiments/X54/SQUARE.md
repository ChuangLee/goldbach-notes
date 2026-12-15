# [B] X54 · 一条禁带何时锁住奇偶，怎样用一个平方行打开

[推过] 接 [PARITY](PARITY.md) 第 7 节与 [CHAIN](CHAIN.md)。设 $U=X^{1/2+\nu}$，令禁带为
$$ (X/2)^\alpha<m\le Y_*=X^{\alpha+\tau_*},\quad
 0\le\alpha\le1/2,\quad 0<\tau_*<\nu.$$
对改动行要求禁带内的每个除数都不出现，即 $w(mn)=0$ 逐项成立。保持每个预定箱 $K$ 上 $A_d(w)=0$（$1\le d\le U$）和所有真表示行 $w=1$。

* 若固定 $\alpha+\tau_*<1/2-\nu$，则 [CHAIN](CHAIN.md) 的路径与该要求相容。仍可逐箱精确并保持所有带平方因子的行不动。事实上只要箱左端点 $a$ 满足 $a/U\ge Y_*$ 即可，因每个路径素数都大于 $a/U$。
* 若 $\alpha+\tau_*\ge1/2-\nu$，每个奇数箱必须改动至少一个带平方因子的行。每个奇数箱改一条足够，偶数箱仍可全部不动。充分性的例外集可统一于全部 $\alpha$，每个固定 $H>0$ 为 $O_{B,H}(X/L^H)$。
* 保留所有带平方因子行且只要求 Type II 的误差时，任一 $\alpha$ 均可用原路径，见 CHAIN 第 5 节。

## 1 · 必要性给出精确等式

用 $\mathrm d(x)$ 表示 $x$ 的约数个数。若 $Y_*\ge\sqrt X$，则禁带包含 $(\sqrt{X/2},\sqrt X]$。任一非零改动行 $x\in(X/2,X]$ 的互补因子必有且仅有一个 $\le\sqrt X$，因此
$$\sum_{d\le\sqrt X}A_d(w)=\sum_x w(x)\mathrm d(x)/2.$$
若 $X/U\le Y_*<\sqrt X$，禁带包含 $(Y_*/2,Y_*]$。一端 $\le Y_*$ 的因子对，其另一端必大于 $X/Y_*$。反过来也成立。剩余的因子都在 $(Y_*,X/Y_*]$ 中，且关于互补封闭。因此
$$\sum_{d\le Y_*}A_d(w)+\tfrac12\sum_{Y_*<d\le X/Y_*}A_d(w)
       =\sum_x w(x)\mathrm d(x)/2.$$
上限 $X/Y_*\le U$ 保证所有左端读数可见。两种情况左端都等于零。若只改平方自由的行，右端每条合数的权 $2^{\omega(x)-1}$ 均为偶数，素数权为 1，故奇数箱无解。若禁带上端与阈值相差常数倍，第二种情况在端点为 $a,b$ 的单箱还可将 $X$ 换成 $b$，只需 $Y_*\ge b/U$。此处若 $Y_*\ge\sqrt b$，则直接在 $\sqrt b$ 处分割，因 $a\ge X/2$ 且改动行严格大于 $X/2$。

## 2 · 一条带平方因子行与两条单位行

在 $(\gamma,\eta)=(.30,.40),(.31,.38)$ 中取一组，使 $\gamma,\eta$ 都离 $\alpha$ 至少 $.004$。两组的指数集相距至少 $.01$，故总能做到。设素数
$$p\asymp X^\gamma,\quad q\asymp X^\eta,\quad u,v>U$$
使 $p^2q,pu,qv$ 均在本箱，且三个补数 $N-p^2q,N-pu,N-qv$ 都为素数。因 $2\gamma+\eta=1$，$p^2,pq>U$，这些行除 1 外的可见因子依次为 $\{p,q\},\{p\},\{q\}$。故
$$ [p^2q]-[pu]-[qv] $$
使 $A_1$ 减少一，其余 $A_d$ 不变。按 PARITY 第 7 节取 $\nu<.001,\tau_*<10^{-7}$，三行都不含禁带内的因子。三行本身还避开了整个 $[X/(2U),U]$。

对奇数箱先按 PARITY 第 6 节取 $Z_1=-G_j+1$。在该节给 $d>1$ 回填单位行之后，每个允许且初始好的坐标仍有至少 $\kappa V_d/2$ 条单位行未用，因最后的三因子校正只改 $o(V_d)$ 条。坏坐标的单位行全部未用。下节保证 $p,q$ 两个允许坐标都满足 $V_p,V_q\to\infty$，所以可选择未用的 $pu,qv$。$p^2q$ 非平方自由，原构造不曾动用。照 CHAIN 第 4 节合并，唯独每个奇数箱需改动一条带平方的行。

## 3 · 真地址上的平方均方

两组指数均同时处理。令 $D=X^\gamma,T=X^\eta$，$D^2T=X$。在 $[D,2D]$ 和 $[T/8,2T]$ 上取对数网格，步长 $L^{-C}, C=B+3$。每个箱 $K\subset J_N$ 中可选出完整段 $D_0,T_0$，使每个 $p\in D_0,q\in T_0$ 都有 $p^2q$ 严格在箱内。例如先取 $p=1.1D$，$q$ 由 $p^2q$ 在箱的中点给出，两处均选包含相应值的网格段。

对任意固定 $A,H>0$，除 $O(X/L^H)$ 个中心外，上述全部可用段对同时满足
$$ \#\{q\in T_0:q,N-p^2q\text{ 均为素数}\}\gg T/L^{C+2}
 \quad\text{对 }D_0\text{ 内除 }O(D/L^A)\text{ 个以外的素数 }p.\tag{9} $$
大弧用 [CHAIN](CHAIN.md) 第 3 节的同一推导，因 $p^2$ 与所有大弧分母互素，且 $p^2T\asymp X$。以下给出小弧的改动。

取 $Q=L^P$，$P$ 依 $A,H,C$ 充分大。小弧 $\theta$ 上有既约 $a/k$，$Q<k\le\lceil X/Q\rceil$，$|\theta-a/k|\le k^{-2}$。写 $R(\theta)=\sum_{q\in T_0,\ q\text{ 素}}e(q\theta)$。令 $F_h=\sum_{D\le r\le2D}e(h r^2\theta)$，其中 $r$ 取整数。先按 $h=q-q'$ 展开，再用 Cauchy 得
$$ \sum_{D\le r\le2D}|R(r^2\theta)|^2
 \ll DT+T\left(T\sum_{1\le h\ll T}|F_h|^2\right)^{1/2}.$$
展开后一个平方和，$r^2-s^2=n\ne0$ 的重数至多 $\mathrm d(|n|)$，故
$$\sum_{1\le h\ll T}|F_h|^2
 \ll DT+\sum_{n\ll D^2}\mathrm d(n)\min(T,1/\|n\theta\|).$$
利用 $\sum_{n\ll D^2}\mathrm d(n)^2\ll D^2 L^3$，对第二项再用 Cauchy。平方后上界
$$\ll D^2 L^3 T (D^2/k+1)(T+k\log k).$$
这里用 [HEIGHT](HEIGHT.md) 第 5 节的分块间距。除以 $(D^2T)^2$ 得
$$\ll L^3(1/k+L/T+1/D^2+kL/X)\ll L^{4-P}.$$
故 $\sum_h |F_h|^2\ll D^2T L^{2-P/2}$，进而 $\sum_r|R(r^2\theta)|^2\ll DT^2L^{1-P/4}$。再乘首端素数指数和的均方 $O(X)$，对 $N$ 使用 Parseval，可知超过 $T/L^{C+3}$ 的例外对数 $\ll XD L^{2C+7-P/4}$。令 $P/4>A+H+4C+12$，按中心取 Markov，再对 $O(L^{2C})$ 个段对求和即得 (9)。

最后，由 PARITY 第 2 节的供应下界，$D_0,T_0$ 中分别至多 $O(D/L^A),O(T/L^A)$ 枚素数缺少所需的单位行。取 $A>C+4$，先选供给好且满足 (9) 的 $p$，再从其足量邻点中选供给好的 $q$。上一步应用于真正的素数与真实整数行，不要求预先给定两个固定素数同时适用。
