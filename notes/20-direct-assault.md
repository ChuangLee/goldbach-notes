# T17 · 在中心素数的补数上筛余因子

**目标取 E。没有证出 E 或充分大偶数的哥德巴赫。** 对每个充分大的偶数 $N$，有 $\gg_\eta \mathfrak S(N)N/\log^2N$ 个不同的中心左端素数 $p$ 满足

$$
 N-p=mq,\qquad q\in\mathbb P,\quad q>N^{3/5},\quad
 1\le m<\tfrac23N^{2/5},\quad P^-(m)>N^\eta .
$$

这里可取 $\eta=10^{-10}$，$P^-(m)$ 是最小素因子，$P^-(1)=\infty$。即使删去所有 $m\le N^{\delta_0}$，其中 $\delta_0=10^{-9}$，同量级的下界仍成立。最后还差 $m=1$ 是否至少出现一次。 [固定幂预筛的完整推导](../proofs/T17-rough-large-factor.md)

六份引理均附完整证明和障碍自查，按章程暂标 **[猜想]（待独立审稿）**。式 $(*)$ 是本轮未能证明的断言。推导使用经典无条件定理。Q1 已用移位素数乘积识别素数对，本轮在 E 的窗口中估计通过预筛的大素因子质量。 [工程章程](../CLAUDE.md) · [Q1 §3(e)](05-chebyshev-pairs.md) · [E 的原口径](../codex-tasks/R4-report.md)

## 目标与充分性

对偶数 $N\ge8$，记 $I=[N/3,2N/3]\cap\mathbb Z,\ J=[N/3,N/2)\cap\mathbb Z,\ H=N/6,\ L=\log N$。写 ${\cal P}_N=\{p\in J\cap\mathbb P:p\nmid N\}$。令 $a(n)=1_{n\in I\cap\mathbb P}1_{(n,N)=1}$，$A_\chi=\sum_n a(n)\chi(n)$。**[猜想 E]** 存在 $N_0$，使每个偶数 $N\ge N_0$ 都满足 $\sum_{\chi\bmod N}\chi(-1)|A_\chi|^2>0$。

展开平方，特征正交性只留下 $n+m\equiv0\bmod N$，每项的系数为 $\varphi(N)$。因 $n,m\in I$，该同余等于 $n+m=N$。对角 $n=m=N/2$ 被互素条件排除，其余每个素数对的两端自动与 $N$ 互素。于是能量等于 $2\varphi(N)\#\{p\in{\cal P}_N:N-p\in\mathbb P\}$。若 E 成立，每个充分大的偶数就有一对和为 $N$ 的素数。所选目标只要求一对非对角中心表示。 [完整恒等式 (4)](../proofs/T17-factor-identity.md)

## 证明链与最远到达点

1. **先找一个确实很大的素因子。** 取 $x=N^{3/5}$。将所有 $p\in{\cal P}_N$ 的 $\log(N-p)$ 按素因子重数拆开。小模数用普通 Bombieri–Vinogradov，从平方根除以一个对数幂起、直到 $x$ 的素模用区间 Brun–Titchmarsh，遗漏的高次幂单算。剩下的 $q>x$ 的对数质量至少为 $(\tfrac12-2\log(5/4)-o(1))H$，系数约 $0.05371$。因为 $x^2>2N/3$，每个命中的 $N-p$ 恰有一个这样的 $q$。 [大素因子下界 (5)](../proofs/T17-large-prime-factor.md)
2. **尝试扣去有余因子的项。** 固定 $m$ 在 $N-p=mq$ 上做两线性式上筛，再利用 $(m,N)=1$ 求和。总计 $m\le M\le N^{2/5}$ 的对数质量至多 $K(N/L)\log(2\max(M,L))$。因而即便删去 $m\le N^\delta$ 的每一项，某个固定 $\delta>0$ 下仍留下 $\gg N$ 的质量。对未预筛的和，合数项的实际占比至少为 $1-O(\log L/L)$。因此对任一固定 $c>0$，要求该占比至多为 $1-c$ 最终都会失败。 [小余因子上筛 (10)–(11)](../proofs/T17-small-cofactors.md)
3. **在取大素因子之前，先排除有小素因子的补数。** 对 $P^-(N-p)>z=N^\eta$ 做分块容斥。小模数中的每个 $dq^j$ 只有一种拆法，因为 $d$ 的素因子不超过 $z$，而 $q>z$。在中间素模 $q$ 上筛变量 $m$，需要 $N-qm$ 为素数且 $m$ 无小素因子。给大筛分母作有限乘积展开，下界为 $V^{-1}(\log R-\sum_{\ell\in S}\log\ell/(\ell-1))$，其中 $S=\{2<\ell\le z:\ell\in\mathbb P,\ \ell\nmid N\}$，$V=\prod_{\ell\in S}(1-1/(\ell-1))$。这保住了中段上界的常数 2。 [分母引理 (15)](../proofs/T17-sieve-denominator.md)
4. **最远到达点。** 记 $B_{N,z}$ 为通过预筛的补数中 $q>x$ 的对数质量，$C_{N,z}$ 为其中 $m\ge3$ 的质量。对每个固定 $0<\eta\le10^{-10}$，取 $z=N^\eta$，对所有充分大的偶数都有

   $$
   \frac{HV}{30}\le B_{N,z}\le 2HV,\qquad
   \frac{HV}{60}\le C_{N,z}\le B_{N,z}.
   $$

   对固定的 $\eta$，$V\asymp\mathfrak S(N)/(\eta L)$，其中 $\mathfrak S(N)=2\prod_{\ell>2}(1-(\ell-1)^{-2})\prod_{2<\ell\mid N}(\ell-1)/(\ell-2)$，乘积均取素数。$C_{N,z}$ 中即使只保留 $m>N^{\delta_0}$，下界 $HV/60$ 仍成立。每项的 $\log q$ 在 $3L/5$ 与 $L$ 之间，由此得到文首的计数。 [固定幂预筛 (16) 及其扣除余因子的末步](../proofs/T17-rough-large-factor.md)

## 唯一卡点

**[猜想 $(*)$]** 固定 $\eta=10^{-10}$。存在整数 $N_0\ge100$，使每个偶数 $N\ge N_0$ 在 $x=N^{3/5},\ z=N^\eta$ 下均满足下列严格不等式。记

$$
 {\cal Q}_{N,z}=\{p\in{\cal P}_N:P^-(N-p)>z\},\qquad
 K_{N,z}(d)=\#\{p\in{\cal Q}_{N,z}:p\equiv N\bmod d\}
 \quad(d\in\mathbb Z_{\ge1}).
$$

$$
\begin{aligned}
 C_{N,z} &=
 \sum_{\substack{m\in\mathbb Z,\ 3\le m<2N/(3x)\\
                  m\ {\rm odd},\ (m,N)=1,\ P^-(m)>z}}
   \ \sum_{\substack{q\in\mathbb P,\ q>x\\ N/2<mq\le2N/3\\
                    N-mq\in{\cal P}_N}}\log q ,\\
 B_{N,z} &=
 \sum_{p\in{\cal Q}_{N,z}}\log(N-p)
 -\sum_{\substack{\ell\in\mathbb P\\z<\ell\le x}}\log\ell
       \sum_{\substack{j\in\mathbb Z_{\ge1}\\\ell^j\le2N/3}} K_{N,z}(\ell^j).
\end{aligned}
$$

$$
 \boxed{C_{N,z}<B_{N,z}.}
 \tag{*}
$$

在 $B_{N,z}$ 中，小素因子幂的扣除逐项来自唯一分解。在 $C_{N,z}$ 中，因 $q>x>z$，乘积 $mq$ 通过预筛等价于 $m$ 通过。每个素补数 $N-p>N/2$ 总是通过预筛。右侧减左侧因此**精确等于**

$$
                 \sum_{\substack{p\in{\cal P}_N\\N-p\in\mathbb P}}\log(N-p).
$$

一对就使差大于 $\log(N/2)$。如果只有一对，差占 $B_{N,z}$ 的比例为 $\asymp \eta L^2/(\mathfrak S(N)N)$。反过来，只要差为正，这个有限和就至少有一项。故 $(*)$ 与总图中的 E 是同一命题，逐个充分大的 $N$ 就已等价。两份量级为 $HV$ 的下界没有决定严格号。 [00-status 的有向图](00-status.md)

我也尝试把预筛界提高到可以直接判素的位置。若 $z\ge(2/3)N^{2/5}$，由 $m<(2/3)N^{2/5}$，通过预筛的余因子只能是 1。在 $q\asymp N^{3/5}$ 的列上，为保持大筛分子 $O(H/q)$，需要 $R=O(\sqrt{H/q})$。(20) 实取的半径还要除以 $L^2$。在 $\eta=1/5$ 时，这个 $R$ 已小于 $z$，不能将全部预筛素模放进 (15)。推导在达到 $2/5$ 之前已经中断。 [中间素因子的估计 (20)](../proofs/T17-rough-large-factor.md)

## 反检

删除所有素补数以后，$2\le d\le N/2$ 的每条命中列及左侧每个 $m\ge3$ 的格都逐项相同。首端取 $b$ 乘素数、$b\asymp L^2$ 为不整除 $N$ 的素数，并作同样删除，得到支撑于 $\lambda=+1$ 且混合配对数为零的表。它通过固定既约类的首项检验，也通过 (16) 的扣后下界。改成 $p+2=mq$ 时同一计数也过关，$m=1$ 才会给孪生对。这两项反检限制了已推得的结果能证明什么。 [删列引理 (14)](../proofs/T17-deleted-columns.md) · [孪生与 Liouville 检查](../proofs/T17-rough-large-factor.md)

**[数值证据]** $8\le N\le4096$ 的 2045 个偶数逐个核过素因子重数。未预筛时 $N=86$ 的中心左端为 $29,31,37,41$，补数依次为 $57,55,49,45$。只有 $57=3\cdot19$ 贡献越过 $N^{3/5}$ 的素因子，故 $B=C=\log19>0$。$43+43$ 被 E 的对角规则排除。 [可复现实验](../experiments/T17-assault/RESULTS.md)

对「卡点比原缺口 E 严格更弱」的把握为 **0%**。
