# X113 · 固定素数带，只读一段最大公因数之和

[B] 独立应用与反例。**推过** 条件归约及放宽后的边界。**灵感** 下述短区间算法。直接采用 X100 的整数标记、Dirichlet GRH 和提取条件。

## 要留下的读数

令 $b=\log N,\ H=b^{1/3}(\log b)^{2/3},\ V=b^{2/3}(\log b)^{1/3}$。沿用 X100 的 $\log B=\Theta(H)$，整轮固定
\[
 M=\prod_{\sqrt B<p\le B}p,\qquad
 S_B(c,T)=\sum_{t=1}^T\gcd(M,c+t).
\]
**仅给三个 $O(V)$ 位整数 $\alpha,\beta,T$**，$\beta,T>0$。偏移 $c\bmod M$ 在每个 $p\mid M$ 处取 $\alpha/\beta$，唯有 $p\mid\beta$ 时取零。这里不提供自选电路、任意素数掩码或第二份直线程序。$M$ 有 $\Theta(B)$ 位，筛出、相乘、CRT 都计入 $e^{O(H)}$。

若对所需的充分大固定 $C$，能在确定性位时间 $e^{O_C(H)}$ 内给出 $S_B$ 的相对误差 $e^{-CH}$，则任意整数可在 $L_N[1/3,O(1)]$ 确定性位时间内完整分解。允许成本为 $\operatorname{poly}(B,1/\varepsilon)$。读数只需 $O_C(H)$ 位尾数和量级。还可把它写成
\[
 \#\{1\le t\le T,\ 0\le x<M:(c+t)x\equiv0\bmod M\}
 =\deg\gcd\left((X^M-1)^T,\prod_{t=1}^T(X^{c+t}-1)\right)
\]
（取非负偏移，在有理数域计算）。一边数循环群平移的轨道，另一边按单位根重数计。整周期是 [Pillai 函数](https://cs.uwaterloo.ca/journals/JIS/VOL13/Toth/toth10.pdf#page=3)，[圆分赋值公式](https://adamczewski.perso.math.cnrs.fr/q-integrality.pdf#page=6)能读单个圆分因子的重数。逐项算仍可花 $e^{\Theta(V)}$。把有限乘积写成一个符号没有付掉这笔费用。

## 从连续区间到光滑判据

**先消步长和删素数。** 一维等差列 $n_t=a+qt>0$，$1\le t\le L$，各量及禁用因子 $K$ 均为 $O(V)$ 位。取 $M_0=M/(M,K), E=(M,Kq), M'=M/E,\ G=(a,q,M_0)$，记 $F_m(n)=(m,n)$。取正整数 $c\equiv a/q\bmod M'$ 且 $c\equiv0\bmod E^R$，$R>1+2\log L/\log B$。于是 $F_{M_0}(n_t)=G F_{M'}(c+t)$。在狄利克雷卷积下
\[
 F_M=F_{M'}*h,\qquad h(e)=\varphi(e)1_{e\mid E},\qquad
 g=h^{-1},\quad g(p^j)=1_{p\mid E}(1-p)^j\quad(j\ge1).
\]
以 $g_{\le L}$ 表示截断。$g_{\le L}*h=\delta_1+\rho$，$\rho$ 只在 $de>L$ 上出现，$d\le L,\ \operatorname{rad}d\mid E,\ e\mid E$。$\omega(E),\Omega(d)=O(V/H)$，共 $e^{O(V/H)}$ 项。每个超界项在窗内至多一个倍数，直接取 gcd 精确扣回。

保留项的读数为 $S_B(c/d,\lfloor L/d\rfloor)$。其三个输入恰为 $aE,qdE,\lfloor L/d\rfloor$。高次 CRT 使 $de\mid c+t$ 等价于 $de\mid t$，故
\[
 \sum_{d\le L}|g(d)|\sum_{d\mid c+t,\ 1\le t\le L}F_E((c+t)/d)
 \le L\,2^{\omega(E)}\#\{d\le L:\operatorname{rad}d\mid E\}
 =L e^{o(H)} .
\]
又 $G F_{M'}((c+t)/d)\le \max_t n_t$。所以相对误差 $\varepsilon$ 经有符号消元后，绝对误差至多 $\varepsilon L\max_t n_t\,e^{o(H)}$。按比值 $1+e^{-C'H}$ 切分正值区间，各段用左端代替分母，便可把 $F_{M_0}(n)/n$ 的均值算到任意指定的 $e^{-C'H}$ 量级，取 $C>C'$ 并留常数余量。

**再去掉残余因子。** 令 $f(n)=F_{M_0}(n)/n$。平方自由且全在允许带内等价于 $n\mid M_0$。写 $1_{n\mid M_0}=(f*r)(n)$，局部卷积给出
\[
\begin{array}{c|cc}
 &r(p)& r(p^j),\ j\ge2\\ \hline
 p\nmid M_0&-1/p&0\\
 p\mid M_0&0&(-1)^{j-1}(1-1/p)^{j-2}/p .
\end{array}
\]
外部因子只留 $d\le e^{DH}$，逐 $n$ 遗漏至多 $e^{-DH/2}\prod_{p\mid n}(1+p^{-1/2})\le e^{-DH/2+O(\sqrt V)}$。内部只留至多 $J$ 种不同素数，指数放到 $O(V/H)$。因 $\sum_{p\mid(n,M_0)}v_p(n)/p\ll V/\sqrt B$，尾部为 $O((V/\sqrt B)^{J+1})$。取足够大的固定 $D,J$ 即可。所留组合共 $e^{O(H)}$ 个，逐 $n$ 的绝对权和为 $e^{o(H)}$。各个 $d\mid n_t$ 切出的 $n_t/d$ 本身仍为一维等差列。负值翻号，零单列。

由 [X100 一维归约 §§3–4](../../X100/moment/short-window.md) 在原盒上逐层同时平分各坐标，双标记平行四边形分格，单轴平均值相乘，最后对当层近似测试向量作凸组合压缩。此处直接查询每个所需窗口，无需那个文件的短窗猜想。由[整数标记的系数绝对和界](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-universal-score-sampler.md#L21-L35)，$O(V)$ 层累计误差乘 $e^{O(H)}$ 仍可压至 $o(1)$。沿 [C1、C3–C4](../../X100/FACTOR.md) 逐叶验阶倍数、平方分裂、递归。所有额外循环合计 $e^{O(H)}$。

## 反例边界 · 任选同带素数子积

[Peter Shor 2011](https://cstheory.stackexchange.com/a/4785) 已用短区间内的素数把 Subset Sum 送到区间因子判定。这里再让**粗相对精度的 gcd 和**直接判定，并标出恢复解数的位价。

给定 $m$ 个非负整数权 $w_i$、目标 $u$ 和基数 $1\le k\le m$。令 $W=2+u+\sum w_i,\ D=4(m+\lceil\log_2 W\rceil+10),\ \eta=2^{-D},\ Y=2^{8D}$。每项在以下互不重叠的区间中抽一个素数
\[
 p_i/Y\in 1+\eta w_i+\frac{\eta}{100m^2}[i,i+1/2],\qquad 1\le i\le m.
\]
相同权由下标分开，不同权的主间距至少 $\eta$。[RH 的素数定理误差](https://arxiv.org/pdf/2312.05628#page=2) 给出足够密度，随机采样加确定性验素的预期位时间为输入长度的多项式。所有标签均在 $(Y,2Y)$，可取带上界 $2Y$，但只选择 $M_*=\prod_i p_i$。读整数窗 $I=Y^k(1+\eta[u-1/4,u+1/4])$ 内的和。

展开 $\sum_{n\in I}(n,M_*)=\sum_{d\mid M_*}\varphi(d)\#\{n\in I:d\mid n\}$。高于 $k$ 阶全无。低于 $k$ 阶总量至多 $2^m(|I|+2Y^{k-1})$，其中 $|I|$ 是实长度。$k$ 阶仅能命中 $n=d$，乘积除以 $Y^k$ 为 $1+\eta\sum_{i\in S}w_i+O(\eta/100+\eta^2 W^2)$，恰由目标和选中。每项权除以 $Y^k$ 为 $1+O(\eta W+m/Y)$。合计误差小于 $1/16$。因此相对误差 $1/4$ 足够判有无，$2^{-m-4}$ 足够四舍五入读解数。遍历 $k$ 即得 [#SubsetSum](https://arxiv.org/pdf/1501.06729#page=5)。

若任选子积时按实际输入位长计费，常数精度的多项式算法已给随机多项式判定。精确计数那档的 $\operatorname{poly}(1/\varepsilon)$ 可达 $2^{O(m)}$，与穷举同阶。按带上界计费也已有 $B>2^m$。本例用稀疏自选子积，窗长约 $\eta Y^k$，没有复现完整带和 X100 固定尺度的联合条件。**下一步**保留整带与短分式偏移，找能同时合计大批圆分次数的机制。可先比较相同 $M$、相同长度下小分母偏移与逐素数任意 CRT 偏移的成本。
