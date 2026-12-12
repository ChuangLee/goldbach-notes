# T19 · 复相位的扭转和与主特征断点

[本工程已证，证明在 proofs/]（R6 独立审稿 2026-12-11 通过）　非主特征界条件于 Dirichlet GRH；主特征首项与反例无条件。　〔原标注：[猜想]（待独立审稿）　…；审稿报告 codex-tasks/R6-report.md〕

证明已写全。非主特征的幂次界用 Dirichlet GRH。主特征的反例无条件。

写 $F_z(n)=z^{\Omega(n)}$，$|z|=1$，$S_z(x)=\sum_{n\le x}F_z(n)$。对模 $q$ 的非主特征、$b\ge1$、$x\ge2$、实数 $t$ 及每个 $\eta>0$，有

$$
\left|\sum_{\substack{n\le x\\(n,b)=1}}F_z(n)\chi(n)n^{it}\right|
\ll_\eta [qb(2+|t|)]^\eta x^{3/4+\eta}. \tag{1}
$$

对 $z=\pm i$，取主特征 $q=b=1,t=0$ 时，左边渐近于 $|c_z|x/\log x$，其中

$$
c_z=\frac1{\Gamma(z)}
\prod_p\frac{(1-1/p)^z}{1-z/p}\ne0.
\tag{2}
$$

**证明。** 设 $\chi^*$ 为本原诱导特征。在绝对收敛域，未剔除素数时的本原级数是

$$
L(s,\chi^*)^z H_z(s,\chi^*),\qquad
H_z=\prod_p\frac{(1-\chi^*(p)p^{-s})^z}{1-z\chi^*(p)p^{-s}} .
$$

分子对数用在 $p^{-s}=0$ 取零的分支。局部对数的一次项相消，故 $H_z$ 在 $\Re s>1/2$ 解析且不为零，在 $\Re s\ge3/4$ 一致有界。恢复原特征及互素条件须乘 $\prod_{p\mid qb}(1-z\chi^*(p)p^{-s})$。其模在此带上 $\ll_\eta(qb)^\eta$，因为对充分大的 $p$，$\log(1+p^{-3/4})\le\eta\log p$。

对非主本原特征，GRH 给出半平面 $\Re s>1/2$ 上从 Euler 级数延拓的解析 $\log L$。以下同时控制它的实部和虚部。以 $2+iv$ 为圆心，在半径 $23/16$ 的圆盘上，用特征部分和的平凡界 $q$ 及分部求和，得 $|L|\ll q(2+|v|)$。Borel–Carathéodory 不等式与圆心的绝对收敛给半径 $11/8$ 上 $|\log L|\ll\log(3q(2+|v|))$。半径 $1/2$ 上由 Euler 级数得 $|\log L|\ll1$。Hadamard 三圆定理用于这两个半径之间的 $5/4$，给出

$$
|\log L(\sigma+iv,\chi^*)|\ll(1+\log(q(2+|v|)))^\theta,\qquad
\theta=\frac{\log(5/2)}{\log(11/4)}<1,\quad 3/4\le\sigma\le2.
$$

所以 $|\exp(z\log L)|\ll_\eta(q(2+|v|))^\eta$。这一步也控制 $z=i$ 时的 $\exp(-\Im\log L)$。对扭转 $n^{it}$ 将自变量换成 $s-it$。取 $x'=\lfloor x\rfloor+1/2$，在 $1+1/\log x'$ 用高 $T=(x')^2$ 的截断 Perron 公式。因系数模至多一，误差 $O(1+x'\log^2(2x')/T)$（在 $x'/2<n<2x'$ 按 $|n-x'|\ge1/2$ 作调和求和，外侧用绝对收敛）。大 $x$ 时移到 $3/4$ 无留数。竖边付 $O(\log(2T))$，水平边付 $O(x'/T)$，两者再乘上相应的级数界。竖边另乘 $(x')^{3/4}$。先把级数界的指数取为 $\eta/10$，用 $2+|v-t|\le(2+|t|)(2+T)$，即得 (1)。有界 $x$ 由平凡界吸收。

主特征模一给 $\zeta(s)^zH_z(s,1)$。经典 Selberg–Delange 首项给每个固定的 $z\ne-1$（此处 $|z|=1$）

$$
S_z(x)=c_z x(\log x)^{z-1}
      +O_z\!\left(x(\log x)^{\Re z-2}\right). \tag{3}
$$

所需正则因子在 $1$ 左侧绝对收敛，式 (2) 的乘积非零，$\Gamma(\pm i)$ 有限非零。对任意固定 $q,b,t$，主特征的首项是
$c_z\prod_{p\mid qb}(1-z/p)\,x^{1+it}(\log x)^{z-1}/(1+it)$。
先以有限容斥剔除素数，再对 $n^{it}$ 分部求和，误差仍为 $O_{z,q,b,t}(x(\log x)^{\Re z-2})$。在一般随 $N$ 变的模数和扭转上，这个固定参数误差不能直接使用。对 $z=-1$ 则有 $\zeta(2s)/\zeta(s)$，在 $1$ 有零点。Selberg–Delange 的任意固定阶展开中 $1/\Gamma(-1-j)=0$，因而 $S_{-1}(x)\ll_B x/\log^B(2x)$ 对每个固定 $B$ 成立。以上使用经典解析型 Selberg–Delange 公式。[de la Bretèche–Tenenbaum，§1](https://arxiv.org/pdf/2010.12929#page=1)

特别地，(1) 若含模一特征，取 $0<\eta<1/4,z=i$ 就与 (2)–(3) 矛盾。甚至 $\sum_{x/2<n\le x}F_i(n)=\tfrac12 c_i x(\log x)^{i-1}+O(x/\log^2 x)$。这里用的是真实的全乘性函数，每个素数都取 $i$，取 GRH 也保留这一反例。它检验的是 CK 的全特征一维输入。带筛选掩码的二元和需要另行计算。∎
