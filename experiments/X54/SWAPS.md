# 单个目标类的全部计数能遗漏多少真表示

[推过 · 待独立复核] 令 $L=\log X,\ U=\sqrt X$，$I=(X/2,X]$。取偶数 $3X/2\le N\le33X/20$，$J_N=I\cap(N-I)$，长度 $H_N=2X-N\asymp X$。称 $x\in J_N$ 为行，第一端是 $p=N-x$。记
$$
 \mathcal P_N=\{x\in J_N:N-x\text{ 为素数}\},\qquad
 G(E)=\#\{x\in E:x\text{ 为素数}\},\qquad G=G(\mathcal P_N).
$$
对 $E\subset J_N$ 中的整数，公开整个向量
$$
                   A_d(E)=\#\{x\in E:d\mid x\},\qquad 1\le d\le U.          \tag{1}
$$
在第一端只问模 $d$ 的一个类 $N\bmod d$。包含 $d=1$、偶数和非平方自由模数。

**结论。** 对除 $o(X)$ 个外的所有上述偶数，同时成立以下三点。

1. 真素数表 $\mathcal P_N$ 内有 $\gg G$ 个相互不交的三换三。可取两张真实子表 $E,F$，全部 $A_d$ 相同，$G(E)\gg G$ 而 $G(F)=0$。按每组交换任选一边，还可造 $2^{\gg G}$ 张不同的同向量子表。
2. 若限定为下文这两种交换，真实子表最多吞掉 $(2\log\phi+o(1))G$ 个真表示，其中 $\phi=(1+\sqrt5)/2$，$2\log\phi=0.96242365\ldots$。这个上界针对相互不交的同向交换。
3. 若允许新增的第一端是两枚不同素数之积，且较小者大于 $X^\eta$，其中 $\eta>0$ 为某个绝对常数，则从**完整** $\mathcal P_N$ 出发，只更换 $\lceil3G/2\rceil$ 行就可保持全部 $A_d$ 而将 $G$ 降至零。其余所有第一端原样保留。

这里分别变化的是子集和第一端的素性条件。固定 $N$、要求第一端恰好为完整真素数表时，单是集合定义已唯一确定输入。以上结论给出只利用 (1) 且要在上述放宽条件下保持成立的推断所受的限制。

**所有剩余类是另一种输入。** 若第一端都为奇数，在每个奇 $d\le U$ 保存所有类的计数，且可能地址的区间宽度小于 $.4X$，则这些计数唯一确定地址列。令两列的差为 $e_p$，$p_0$ 为最小可能奇数。多项式 $\sum_p e_p z^{(p-p_0)/2}$ 在所有奇 $d\le U$ 的原始 $d$ 次单位根上都为零。所需总次数为 $\sum_{d\le U,\ d\text{ 奇}}\varphi(d)\sim 2X/\pi^2$，由 $\varphi(d)=d\sum_{k\mid d}\mu(k)/k$ 求和即得。这超过多项式的次数上限 $.2X$。式 (1) 只保留每个模数中的一类。

## 1　交换

取互异素数 $a,b,c\le U$，使每个两两乘积都大于 $U$。取素数 $u,v,w>U$ 及两枚不同的真素数行 $x_1,x_2$。若行均在窗内，则
$$
                    (abc,\ x_1,\ x_2)\ \longmapsto\ (au,\ bv,\ cw)       \tag{2}
$$
保持 (1) 逐坐标相同。确实，两边除 $d=1$ 外各只暴露一次 $a,b,c$。另有
$$
                    (ab,\ x_1)\ \longmapsto\ (au,\ bv)                    \tag{3}
$$
要求 $a\ne b$ 为不超过 $U$ 的素数且 $ab\in J_N$。两种交换分别吞掉两个和一个真表示。每个新行有唯一的小素因子，两个小素因子不同的供应池天然不交。两种交换均使用实际物理地址。

## 2　需要的两个均方读数

记
$$
 \mathfrak S(N)=
 \prod_{\ell\mid N}\frac{\ell}{\ell-1}
 \prod_{\ell\nmid N}\left(1-\frac1{(\ell-1)^2}\right),\qquad
 W_N=\mathfrak S(N)H_N/L^2 .
$$
乘积遍历素数，偶数时有绝对正常数下界。下文每个固定精度可各自去掉 $o(X)$ 个中心。

**第一种读数。** 取 $p$ 真素数，$x=N-p$。对下列三种 $x\in I$ 形状，按权计数依次为 $(\kappa+o(1))W_N$。

- $x$ 是素数，$\kappa=1$，特别地 $G\sim W_N$。
- $x=abc$，$a,b,c$ 为素数。令 $\alpha=\log a/L,\ \beta=\log b/L$，$(\alpha,\beta)$ 落在有限个互不交的固定矩形组成的区域 $\mathcal R$，其闭包在 $0<\alpha<\beta<1-\alpha-\beta<1/2$ 内。此时
$$
 \kappa=\iint_{\mathcal R}\frac{d\alpha\,d\beta}{\alpha\beta(1-\alpha-\beta)}.
$$
- $x=au$，$a,u$ 为素数，$\lambda\le\alpha=\log a/L\le1/2$，按每个有序分解计权 $\alpha-\lambda$，$0<\lambda<1/3$ 固定。为作上界，这里也计 $u\le U$。此时
$$
 \kappa=\int_\lambda^{1/2}\frac{\alpha-\lambda}{\alpha(1-\alpha)}\,d\alpha.
$$

给出推导以明确范围。令 $S(\theta)=\sum_{p\in I}e(p\theta)$，其中 $p$ 只取素数。令 $T(\theta)$ 是相应 $x$ 形状的指数和，含所述权。各整数的系数有界，故 $\int|T|^2\ll X$。用[高度证明第 5 节](HEIGHT.md)同样的大弧 $q\le Q=L^B,\ |\theta-h/q|\le Q/X$，$(h,q)=1$。小弧上由 [Vaughan 素数指数和估计，Bell 定理 7](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/) 有
$$
 \sup |S|\ll (XQ^{-1/2}+X^{4/5})L^{O(1)} .
$$
用 Dirichlet 取 $Q<q\le\lceil X/Q\rceil$，再从 $\Lambda$ 权扣去高次幂并分部求和。取 $B$ 充分大，对 $ST$ 的小弧系数用 Parseval 即得所需误差。

大弧上用 [Siegel–Walfisz](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)。对 $x=abc$ 先固定 $a,b$，因 $ab$ 与 $q$ 互素，$c$ 所遍历的可逆类给出 $\mu(q)/\varphi(q)$，再用素数定理将 $a,b$ 两重无扭和换成积分。每层误差可取任意负对数幂，因所有变量均大于 $X$ 的某一固定正幂，部分积分的权变差至多多付 $O(1+Q)$ 因子。对 $c$ 的误差按 $X/(ab)$ 所在尺度求和只多付有界的 $\sum1/(ab)$。所得的连续密度为
$$
 w(x)=\iint_{\mathcal R}\frac{d\alpha\,d\beta}{\alpha\beta\log(x/X^{\alpha+\beta})}
       =\frac{\kappa+O(1/L)}{L},\qquad x\in I.
$$
第三种形状同理得 $w(x)=\int_\lambda^{1/2}(\alpha-\lambda)d\alpha/[\alpha\log(x/X^\alpha)]$，第一种为 $1/\log x$。均有 $w'(x)=O(1/(XL^2))$。因此
$$
 T(h/q+\xi)=\frac{\mu(q)}{\varphi(q)}\int_I e(x\xi)w(x)\,dx+O_C(X/L^C)
$$
对任意固定 $C$ 成立。对 $S$ 同样处理。按[高度证明第 5 节](HEIGHT.md)补齐积分，截断的奇异级数尾绝对值按 $N$ 平均为 $O(Q^{-1/2})$。主项为 $\mathfrak S(N)\int_{J_N}w(x)\,dx/\log(N-x)$，得到第一种读数。

**第二种读数。** 设 $a$ 是 $[D,1.01D]$ 内的素数，$X^\delta\le D\le U$，$\delta>0$ 固定。取素数 $u$ 在尺度 $Y=X/D$ 的固定比例区间中，保证 $N-au\in I$，且 $au\in I$。对几乎所有中心，这段里除 $O(D/L^{10})$ 个 $a$ 外，同时成立
$$
 \#\{u:N-au\text{ 为素数}\}\gg\mathfrak S(N)\frac{X}{aL^2},              \tag{4}
$$
$$
 \#\{u:N-au=rs,\ r,s\text{ 为素数},\ X^\eta<r<X^{1/10}\}
 \gg H(\eta)\mathfrak S(N)\frac{X}{aL^2},\quad
 H(\eta)=\int_\eta^{1/10}\frac{d\gamma}{\gamma(1-\gamma)} .             \tag{5}
$$
先固定 $0<\eta<1/10$ 再令 $X$ 充分大，(5) 的隐常数可与 $\eta$ 无关。允许同时使用 $O_\delta(L)$ 段，区间长度与尺度的比值须有固定正下界。

(4) 就是[高度证明第 5 节式 (4)](HEIGHT.md)的 $s=1$，保留其证明中的 $\mathfrak S(N)$。对 (5) 把该证明的 $S$ 换成 $rs$ 的指数和。$s>r$ 使系数最多为 1，小弧证明原封不动。大弧同上得到密度 $\int_\eta^{1/10} d\gamma/[\gamma\log(x/X^\gamma)]=(H(\eta)+O_\eta(1/L))/L$。主项的区间长度正比于 $Y$，故得到 (5)。这些估计对于 $\log D/L$ 留在固定正幂范围内是一致的。例外对数 $O_A(XD/L^A)$ 任取大 $A$，按中心用 Markov 后可同时覆盖所有段。下文也用少数别的固定比例段，它们均可细分成上述长度。

## 3　真实子表里的正比例下界

第 2 节的三因子矩形可以取到 $\kappa>0.55$。写 $\gamma=1-\alpha-\beta$，让这些矩形从内部穷尽严格有序的开区域。对称展开六份后，利用 $1/(\alpha\beta\gamma)=1/(\alpha\beta)+1/(\beta\gamma)+1/(\gamma\alpha)$，极限积分为
$$
 \frac16\iint_{0<\alpha,\beta,\gamma<1/2}\frac{d\alpha\,d\beta}{\alpha\beta\gamma}
 =\frac12\int_0^{1/2}\frac{-\log(1-2\alpha)}{\alpha}\,d\alpha
 =\frac{\pi^2}{12}.
$$
固定这样一组矩形。所有实际因子都在 $[X^\delta,X^{1/2-\delta}]$，其中 $\delta>0$ 固定。两两乘积均大于 $U$。这些行共有 $(\kappa+o(1))G$ 条。

记 $D_a$ 为其中含素因子 $a$ 的行数。对任一 $a$ 有
$$
                      D_a\ll_\delta \mathfrak S(N)X/(aL^2).             \tag{6}
$$
确实，固定另一因子 $b$，余下因子 $c$ 与 $N-abc$ 都为素数。对 $c\asymp X/(ab)$ 用[三元笔记第 4 节](RESULTS.md)的不交小弧上界筛，筛到 $X^{\delta/30}$。每个筛素数 $\ell$ 与 $ab$ 互素，禁 $0$ 和 $N/(ab)\bmod\ell$ 两类，若 $\ell\mid N$ 则只禁一类。故上界为
$$
 \ll_\delta \frac{X}{abL^2}\prod_{\substack{\ell\mid N\\\ell>2}}
 \frac{\ell-1}{\ell-2}\ll_\delta\frac{\mathfrak S(N)X}{abL^2}.
$$
对所有可能的 $b$ 求和，用 $\sum_{X^\delta\le b\le U,\ b\text{ 素数}}1/b\ll_\delta1$ 即得。

把小因子范围分为相邻的 $[D,1.01D)$ 段。每段取素数 $u\in(.73X/D,.76X/D)$，则 $u>U$ 且 $au\in J_N$。把不满足第 2 节 (4) 或 (5) 的 $a$ 全删，并删掉含它们的三因子行。每段至多删 $O((D/L^{10})(X/D))$ 行，合计 $o(G)$。

余下素因子 $a$ 各自可供 $V_a$ 个不同的 $au\in\mathcal P_N$。由 (4)、(6)，$D_a\le K V_a$，$K$ 为固定常数。在余下三因子行中取极大的子族，各 $a$ 使用至多 $V_a$ 次。选中的行数记 $m$。每个未选行都含一枚已经用满额度的 $a$，所以
$$
             (\kappa+o(1))G-m\le\sum_{a\text{ 用满}}D_a
                     \le K\sum_{a\text{ 用满}}V_a\le3Km .
$$
于是 $m\gg G$。保留其中至多 $\lfloor G/2\rfloor$ 条，给每条分配两枚互不重复的真素数行和三条不同的供应行，便得到结论 1 的两张子表。

## 4　真实三换三的消耗上界

令 $m$ 为相互不交的真实三换三个数。对所有实际供应行 $au$，以 $(\log a/L-\lambda)_+$ 计权。每组 (2) 的三个新行合计至少消耗
$$
 \log(abc)/L-3\lambda\ \ge\ 1-3\lambda-\log2/L.
$$
由第 2 节的第三种形状，故
$$
 \frac{m}{G}\le
 \frac{(1-\lambda)\log(2(1-\lambda))+\lambda\log(2\lambda)}{1-3\lambda}+o(1).
$$
取 $\lambda=(3-\sqrt5)/4$，则 $2\lambda=\phi^{-2}$，$2(1-\lambda)=\phi$，右边为 $\log\phi+o(1)$。(3) 的 $a,b$ 同在 $(U/2,U]$，这类 $ab$ 至多 $O(X/L^2)$ 个。每个 $ab$ 对应 $O(X/L)$ 个使第一端为素数的 $N$，故对几乎所有中心，这类行只有 $o(X/L^2)=o(G)$ 个。合并得到结论 2。该计算允许同一个 $a$ 重复出现，要求互异的是实际行。

## 5　允许首端为粗半素数时的全表交换

固定 $\eta>0$ 足够小。因 $H(\eta)\to\infty$，(5) 给出的供应总量对每枚保留的 $a$ 都超过 (6)。选 $\lfloor G/2\rfloor$ 个剩余三因子行，逐因子分配供应行即可同时换掉偶数个真表示。所有新增第一端都为真正的半素数，故新增行与完整旧表不重合。

若 $G$ 奇，需再用一次 (3)。取 $a\in(.82,.83)U,\ b\in(.85,.86)U$，均为素数。它们的积总在 $J_N$。对这两段分别取 $u\in(1.04,1.06)U$，仍有 $au,bu\in J_N$。应用 (5) 得两段各自至多 $O(U/L^{10})$ 个坏因子。另对 $a$ 用 (4)，取 $u$ 为上述 $b$ 段中的素数，每个合格 $a$ 给出 $\gg U/L^2$ 个使 $N-ab$ 为素数的 $b$。去坏因子后仍有合格的 $a,b$。这两段与先前三元行的因子范围不交。故可再执行 (3)，合计更换 $\lceil3G/2\rceil$ 行，得结论 3。

## 6　有限例和读数边界

[数值] [swaps.py](swaps.py) 对每个输入从未筛的完整真素数列重建因子表，按 $x$ 升序贪心。先用三换三，再用二换二，逐一独立复算 $d=1,\ldots,\lfloor\sqrt X\rfloor$ 全部计数。新增的半素数第一端要求不同素因子都大于 $X^{1/12}$。此处固定的 $1/12$ 用于数值实验，第 5 节没有给出这么大的指数。

- [原例](swaps.json) $X=1600,N=2400$，真实交换 $[1001,1571,1579]\mapsto[1589,1199,1417]$。左边 $1001=7\cdot11\cdot13$，右边 $7\cdot227,11\cdot109,13\cdot109$。六个第一端都是素数。合并实际找到的交换，两张 16 行子表的 $G$ 为 10 和 0，带符号总和 $C$ 都为零。[进位法](CARRY.md)在两张表分别读到 16 和 0 个非零权局部项，进位为 4 和 0。
- $X=400000,N=641012$，真实两张 1199 行子表 $G$ 为 798 和 0。全表共 12559 行，容许半素数首端后换掉 1959 行，$G$ 从 1306 降至零。见[交换原件与向量](swaps-witness.json)。执行 python3 -B verify_swaps.py 可独立用第一端剩余类重算。
- 迁移至 $X=600000,N=974482$，真实子表 $G$ 从 1084 降至零，半素数首端的全表贪心从 1770 降到 108。$X=10^6,N=1501500$ 时全表从 13902 降至 7053，有限规模且固定粗度的贪心未吞尽。

[灵感] 下一步在式 (1) 的核中寻找允许多个因子同现的交换。上界 $2\log\phi$ 来自单独暴露各枚小素因子时消耗的质量。若还保留二因子乘积坐标，可从四因子行及其删因子子积尝试造新的同向量输入。另一端需要找出完整真素表独有且能被不带地址的少量读数检出的必要条件。
