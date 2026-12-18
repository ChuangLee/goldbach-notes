# [B] X127　单个大模数能否读回同一行

[推过，用 Dirichlet GRH，依赖预印本 Zhou 等命题 6.2] 仍用 [ROW](ROW.md) 的普通进程均值。固定 $0<\delta<5/32$。对每个大偶数 $N$，在
$$
 N^{11/16+\delta}\le Q\le N^{1-\delta},\qquad Q<q\le 2Q
$$
中，除 $O_\delta(QN^{-c_\delta})$ 个整数模数外，
$$
 \frac{C_q}N=\frac{G}N-\mathfrak S(N)+O_\delta(N^{-c_\delta}),\qquad c_\delta>0.
 \tag{1}
$$
例外随 $N$ 变化。该范围内取素模，或任一占比至少 $N^{-o(1)}$ 的子集，相对例外仍趋零。用共同的 Ramanujan 截断时，[另一版 §7](prime/RESULTS.md) 能处理更稀疏的子集。这里在算 $C_q$ 时只用模 $q$ 的原始计数、$\varphi(q)$ 与 $N$。

## 1　把误差和确定性偏差分开

下文 $X=N/Q,\ x=N/q$，$w_q(j)=(1-|j|/x)_+$，写 $S(s)=\mathfrak S(s)$，奇数取零。用 $P$ 在 $[1,N)$ 的同一截断，令
$$
 R(h)=(P*P)(N+h)-(N-|h|)S(N+h),\quad |h|<N .
$$
有
$$
 \sum_{|h|<N}|R(h)|^2\ll_\epsilon N^{19/8+\epsilon}.\tag{2}
$$

**(2) 的来源。** 用 [Zhou 等 Proposition 6.2](https://hexagonmath.org/pdf/2612.01454v1#page=25) 和 [X48 §5 (9)–(11)](../../x/kg/research-X48-application.md#5zhou-等的四次矩能否保留严格中窗)。取 $Y=4N$，两份权均取 $[1,N)$。原文光滑权在此等于一。X48 的卷积换窗只用区间核的 $L^1\ll\log N$，无需截掉起点。式 (11) 此处也可直接用 [ROW §1](ROW.md) 的本原特征短和均方。Farey 阶 $\lfloor\sqrt Y\rfloor$ 时的混合项，对每个分母 $r$、层 $1+Y|\beta|\asymp B$ 单独计，合计 $\ll N^2\log^C N$。离开最近有理数的几何和总贡献 $O(\sqrt N\log^C N)$，其各项平方之和 $O(N\log^{2C} N)$。所以逼近主项乘积时的误差平方积分仍为 $O(N^2\log^C N)$。Parseval 给整个输出区间的估计。对 $1\le s<2N$，补齐奇异级数每项损失 $O_\epsilon(N^{1/2+\epsilon})$，用 [ROW §2](ROW.md) 的尾界。三角权的整数计数差一，去素数幂也是同一误差内。这里使用的是四次矩，原文定理 1.1 中无截窗的卷积不能直接用于 $s>N$。

每个非零 $h$ 至多在 $\tau(|h|)$ 个模数上出现，每个 $q$ 有至多 $2X$ 个非零项。故
$$
 \sum_{q\sim Q}\left|N^{-1}\sum_{0<|j|<x} R(jq)\right|^2
 \ll_\epsilon N^\epsilon N^{11/8}/Q .                                      \tag{3}
$$
$q\sim Q$ 在本文总指 $(Q,2Q]$。对照 [Vaughan §7](https://personal.science.psu.edu/rcv4/personal/Publications/vrprapg.pdf#page=23) 的同一除数计数。把 $j=0$ 原样留下，再按 [ROW §1](ROW.md) 展开均值交叉项，(1) 左右之差等于 (3) 中的内和加上 $O_\epsilon(N^{1/2+\epsilon}/Q)$ 和
$$
 B_q=\sum_{|j|<x}w_q(j)S(N+jq)-xS_q(N).
$$
$B_q$ 只涉及局部模型，不能在挑选模数后以整段的有号平均代替。

## 2　局部模型在多个模数上的均方

[推过] 只用加法大筛和正交，有
$$
 \sum_{q\sim Q}|B_q|^2\ll_\epsilon N^\epsilon
          (Q X^{-2/5}+X^{6/5}).                                          \tag{4}
$$
这里 $1\ll X\le\sqrt N$。开 $S(s)=\sum_d\mu^2(d)c_d(s)/\varphi(d)^2$，截到 $N^2$。每个 $s$ 在 $[1,2N)$，故所有尾项每模共 $O_\epsilon(XN^{-2+\epsilon})$。令 $D=X^{4/5}$。

**小分母 $d\le D$。** 若 $d\mid q$，频率恰好共振，$\sum_j w_q(j)=x+O(1/x)$，主项与 $xS_q(N)$ 中这一项精确抵消。若 $d\nmid q$，用
$$
 \left|\sum_j w_q(j)e(j\theta)\right|\ll 1/(x\|\theta\|^2).
$$
离散二阶差分的绝对和 $\ll1/x$ 即得。令 $g=(d,q)$，对单位 $a\bmod d$ 求 $\|aq/d\|^{-2}$ 之和至多 $O(d^2/g)$。合计每模 $O_\epsilon(N^\epsilon D/X)$。$xS_q(N)$ 中 $d>D$ 的项按模数求平方和，利用每模至多 $\tau(q)$ 项和 $|h_N(d)|\ll_\epsilon N^\epsilon/d$，得 $O_\epsilon(N^\epsilon Q X^2/D^2)$ 若仅逐项取上界。再用 $d\mid q$ 的出现次数及 $(N,d)$，可得下面所需的估计
$$
 \ll_\epsilon N^\epsilon Q X^2 \sum_{d>D}\frac{(N,d)^2}{d^5}
 \ll_\epsilon N^\epsilon Q X^2/D^3 .
$$
末步用 $(N,d)^2\le d(N,d)$ 再按共同因子求和。$S(N)$ 在 $j=0$ 处的 $d>D$ 尾项每模 $O_\epsilon(N^\epsilon/D)$。

**大分母 $R<d\le2R$，$j\ne0$。** 先取 $1\le j\le u\le X$ 不带三角权。以下 $e(t)=\exp(2\pi i t)$。分解
$$
 h=(d,j),\quad d=hr,\quad j=h l,\qquad (h,r)=(l,r)=1 .
$$
$d$ 为平方自由数。固定 $h$，按不同既约频率 $b/r$ 展开关于 $q$ 的函数。系数恰为
$$
 \frac{\mu^2(hr)c_h(N)}{\varphi(h)^2\varphi(r)^2}
 \sum_{\substack{l\le u/h\\(l,r)=1}}
          e\left(\frac{bN\overline{hl}}r\right) ,\qquad r\asymp R/h,
$$
上划线在此表示逆元，$r=1$ 时取平凡相位。两项 $l,l'$ 相撞等价于 $l\equiv l'\pmod{r/(N,r)}$。扩大到全部 $b\bmod r$ 求平方，内部和的平方总计至多
$$
 r(X/h)\big(1+(X/h)(N,r)/r\big).
$$
由 $\sum_{r\asymp R/h}(N,r)\ll_\epsilon (R/h)N^\epsilon$，本组系数的 $\ell^2$ 范数至多
$$
 \ll_\epsilon N^\epsilon\,\frac{(N,h)}{h^{3/2}}
          \frac{\sqrt X}{R}\sqrt{1+X/R}.
$$
大筛乘 $\ll\sqrt{Q+R^2}$ 即可转成在 $q$ 上的 $\ell^2$ 范数。对 $h$ 用三角不等式，因 $\sum_h (N,h)h^{-3/2}\ll_\epsilon N^\epsilon$。负半轴同理。恢复三角权用
$w_q(j)=(q/N)\int_0^X 1_{|j|\le u}1_{u\le N/q}\,du$ 对 $j\ne0$，故不改变阶数。

综上各段的平方和界是 $N^\epsilon(Q+R^2)X R^{-2}(1+X/R)$。二倍段数吸入 $N^\epsilon$，与前两项 $Q(D/X)^2$、$QX^2/D^3$ 合并即得 (4)。由 (3)、(4) 与 Chebyshev 得 (1)。例如 $c_\delta=\delta/12$ 足够。此处的 $2/5$ 只是分段平衡所得。

**[灵感] 改判。** 即使一批预先挑出的素模都报告同一缺口，(1) 也说明了读数重复的原因。在估计多次命中概率前，要能在剥去 $j=0$ 后仍看到传递，或独立控制 $C_q$ 的符号。仅把模数取稀不能提供这个输入。

## 前例与尺度

[推过] [Kuperberg 引理 3.1](https://arxiv.org/pdf/2301.06095#page=8) 的 $T(q,v,h)$ 即原文 $S(q,v,h)$，取 $v=N\bmod q$。三角权和等于
$S_q(N)[T(q,v,2N)-2T(q,v,N)]/N$，因为模 $q$ 的因子在整个类内不变。该式的误差常数依赖 $q$。这里 $q$ 随 $N$ 长大。[Goldston 等推论 1](https://arxiv.org/pdf/1409.2151#page=3) 控全区间尾平方，$j$ 的倍数抽样仍要分开。[Leung](https://doi.org/10.1515/forum-2024-0292) 的同类矩与这里的移动反射类也有区别。式 (4) 用[加法大筛](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf)。

[数值] `python3 -B experiments/X127/one.py` 读 [one.json](one.json)。$N=2^{20}$，$32768<q\le65536$ 内 3030 个素模，总差均方根 0.17919。局部 $B_q$、非零位移和、交叉项误差分别为 0.17622、0.06968、0.05556。逐项先有号相加再取均方根。$N=1021020$ 的相应素模，局部项本身均方根达 1.30043。
