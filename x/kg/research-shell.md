# X22 · 从正交残差到两组非最小素因子

## X22　一枚标记能不能比另一枚更容易遇到素数

[B] [推过 · 待复核] 接 [X21](research-rows.md)、[M50 的标记商](research-minimum.md)与 [M53](research-escape.md)。给每个中央整数 $n$ 两种小整数权 $c(n),b(n)$。它们只在 $\Omega(n)\ge3$ 时非零。分别按这两种权抽样，比较 $N-n$ 为素数的频率。主攻以下**单边比较**，两个频率都保留同一个 $N$。

$$
 \liminf_{N\ {\rm even}}\frac{\Pr_c(N-n\text{ 素})}{\Pr_b(N-n\text{ 素})}
 \ \ge 99/100. \tag{Q}
$$

下文的核算成立时，(Q) 足以推出中央表示的正比例下界。还有[两端都是合数的版本](research-shell-pair.md)，以及[对照与独立性检查](research-shell-pair.md#奇偶世界能承受多少正交约束)。问题的难点在两种抽样的相关性。界 (Q) 是待攻输入。

### 先把原直觉推翻一半

[推过] [X21 的投影](research-rows-sieve.md)要求
$\sum_{w:d\mid w}z_w=0$，其中 $1<d\le D$。任意支撑在 $P^-(w)>D$ 上的正测度都满足它。允许所有带小素数的交集，这个事实仍成立。甚至可取一个素数余因子的单点。正交性本身与乘法完全相容。它也没有说明单点能承载真实 $F_w$ 所需的总能量。

改为追踪素数端相对于普通整数的**带符号偏差**。保留素数 $q$，固定 $n=qw$，把 $q$ 是最小素因子的行和另有更小因子的行同时纳入一个可估总量。改变筛限，迫使一边的超额在另一边退款。与 X21 的全列上界不同，下面对 $q$ 精确分组。所用权重与余因子范围重新定义。

### 两个权的完整定义

$N$ 为大偶数，$I=(N/4,3N/4],\ X=N/2,\ L=\log N$，$S=\mathfrak S(N)$ 如 [X17](research-comb.md)，$G$ 数 $n\in I$ 的有序表示。对 $n\in I$ 写 $r=P^-(n)$。$q$ 只跑**不同**素因子，$N^{1/8}<q\le N^{99/200}$。两种权为

$$
 \begin{aligned}
 c(n)&=\#\{q\mid n:q>r,\ q^2r^{12}>N\},\\
 b(n)&=\#\{q\mid n:q>r,\ q^2r^{12}\le N<q^2r^{24}\}.
 \end{aligned}
$$

每种权在 0 到 7 之间。若 $n=rq$，则 $n\le N^{.99}<N/4$ 对充分大的 $N$ 成立。故被选中的行至少含三枚素因子（按重数）。同一个 $n$ 允许用不同 $q$ 进两个表。实现 `python3 x/rev/gen/X22/shell.py --mark N n` 只比较整数幂。下文 $C,B$ 表示相应的标记集合，$B$ 与 X21 的列质量符号分开使用。

### 总量、最小因子和两次截断

令 $Q$ 为上面的素数区间。每对 $(q,w)$ 只要求 $q\in Q,\ qw\in I$。记
$$
 t_q=\log q/L,\quad d_q=1/2-t_q,\quad
 K_s=\{(q,w):P^-(w)>(\sqrt N/q)^{1/s}\},\quad
 H=\{(q,w):P^-(w)\ge q\}.
$$
因为筛限小于 $q$，逐行有不交分解
$$
 K_6=H\sqcup C,\qquad K_{12}=H\sqcup C\sqcup B . \tag{1}
$$
同一 $n$ 可以有多个标记，$H$ 中只能有一个。平方行留在 $H$。只用下面两个线性读数
$$
 U_D=\frac L X\#D,\qquad
 P_D=\frac{L^2}{SX}\#\{(q,w)\in D:N-qw\text{ 素}\}.
$$
于是 $\Pr_c/\Pr_b=(P_C/U_C)/(P_B/U_B)$。每个下标可再限 $q$ 属于指定集合。

**基础输入 SCbase**。用 [X17 的线性下筛](research-comb.md)及 [X21 的近平方带上界](research-rows.md)，令
$$
 M=89/25,\quad R=4\log3-16\log(100/99),\quad J=R-M>0.673643 .
$$
有
$$
 G L^2/(SX)+P_H\ge R-o(1),\qquad U_H\le M+o(1). \tag{2}
$$
理由是每个 $N^{1/8}$ 粗合数按最小素因子恰好登记一次。仅当这枚因子大于 $N^{.495}$ 时漏掉，另一因子必为素数。对每枚漏标的 $q$ 在素数商上筛 $N-qw$，费用至多 $16\sum 1/q+o(1)$，取到 $\sqrt{3N/4}$。普通侧直接用粗合数总量 $8\omega(8)-1\le M$，省去 X21 的整列边界。这里 $\omega$ 是 [Buchstab 函数](https://arxiv.org/pdf/2306.03347#page=2)。

**带标记输入 SCscreen**。对 $s=6,12$ 和任意 $Q'\subseteq Q$，令 $T'=\sum_{q\in Q'}1/(q d_q)$。在所限的行上，$U_{K_s}$ 和 $P_{K_s}$ 各自在
$$
 [s e^{-\gamma}f(s),\,s e^{-\gamma}F(s)]\,T'+o(1) \tag{3}
$$
之间。误差按所有 $q$ 的绝对余项求和，对选取的子集一致。全区间 $T\to 2\log297$。以下给出所用核算，留作独立复核。

- 固定 $q\nmid N$，在素数 $p\in N-I,\ p\equiv N\bmod q$ 中筛 $w=(N-p)/q$。对小素数 $\ell\nmid N$ 的局部密度为 $1/(\ell-1)$。$\ell\mid N$ 时为零。筛限 $y=N^{d_q/s}$，对 $q$ 一致有 $N^{1/2400}\le y\le N^{1/16}<q$。局部积为 $(1+o(1))S e^{-\gamma}/\log y$，漏掉的 $\ell>y$ 且 $\ell\mid N$ 只有有界个。$q\mid N$ 时素数侧没有行，普通侧删去或补回都为 $o(1)$。
- 用 [最大端点 BV 定理 8](https://arxiv.org/pdf/math/0412220#page=13)，给每个 $q$ 的分布水平 $\sqrt N/(q L^A)$。这使筛参数一致趋向 $s$。所有误差模数为 $qm$，每个模数至多有有界个 $q>N^{1/8}$。总余项允许固定对数损失。按 [线性筛引理 2.5](https://arxiv.org/pdf/2405.19063#page=5) 逐 $q$ 计算，保留主项 $X/((q-1)L)$，再求和。所用线性筛的误差写成主项的一致小量加水平内余项绝对和，故不要求单个 $q$ 上的素数渐近。$1/(q-1)$ 换为 $1/q$ 代价 $o(1)$。
- 普通整数侧筛 $w$，局部密度 $1/\ell$，同一水平下总取整代价 $\ll\sqrt N\sum 1/q$。用素数倒数和得到 $T\to\int_{1/8}^{.495}dt/(t(1/2-t))$。端点等号可以用半整数筛限处理。
- 标准线性筛函数满足 $s e^{-\gamma}F(s)=s\omega(s)+\rho(s-1)$ 和 $s e^{-\gamma} f(s)=s\omega(s)-\rho(s-1)$，$\rho$ 是 Dickman 函数。由[线性筛延迟方程](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf)相加、相减并读 $1\le s\le2$ 的初值得到。$1/2\le\omega(s)\le.57$ 对 $s\ge2$ 成立。$k\rho(k)=\int_{k-1}^k\rho(v)\,dv\le\rho(k-1)$，故 $\rho(5)\le(1-\log2)/60$，$\rho(11)\le1/11!$。

### 负偏差必须出现在哪

[推过] 用 $a=2.994,\ b_*=3.426,\ e=.01024$。由 (3)
$$
 aT'-o(1)\le U_{K_6}\le b_* T'+o(1),\quad
 |P_{K_6}-U_{K_6}|\le eT'+o(1).
$$
全范围有 $U_C>30.53$，$U_B>29.31$，且
$$
 \frac{P_B}{U_B}\ge
 1-\frac{e+2/11!}{6-1/11!-b_*}-o(1)>0.99602-o(1). \tag{4}
$$
因此如果 (Q) 成立，$\liminf P_C/U_C\ge0.986061$。单独假设 $\liminf P_C/U_C\ge .985$ 也足够。对任何下界 $0\le h\le1$，由 (1) 得
$$
 \liminf G L^2/(S X)\ge J-eT-(1-h)(b_*T-M). \tag{5}
$$
此处 $T$ 取极限值。关键在于 $P_H=P_{K_6}-P_C\le hU_H+(1-h)U_{K_6}+eT+o(1)$。在 $U_H=M$ 的最坏端点计算，不能把 $b_*T-M$ 当所有 $U_C$ 的上界。(Q) 给 (5) 大于 $0.06286$，单用 $.985$ 给大于 $0.02523$。

**反向**。若 $G=o(SX/L^2)$，则 $P_H-U_H\ge J+M-U_H-o(1)$。于是 $U_C-P_C\ge J-eT+M-U_H-o(1)$，至少出现 $0.55703$ 的负偏差。因 $(J-eT+M-x)/(b_*T-x)$ 在 $0\le x\le M$ 上递减，代入 $M$ 给 $\limsup P_C/U_C\le0.984289$，并由 (4) 得
$$
 \limsup \Pr_c(N-n\text{ 素})/\Pr_b(N-n\text{ 素})\le0.988220 .
$$
这是无解世界在三枚以上因子上的代价。`python3 x/rev/gen/X22/shell.py` 给全部常数的外向舍入。[下一页](research-shell-pair.md) 追同一枚 $q$ 上的差异、把另一端也换成合数，并检查伪世界。
