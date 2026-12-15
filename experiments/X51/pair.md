# 只许看两个短除数同时命中

[B] X51　[独立构造与两个逆](reviews/packing-check.md)　[八行证书](reviews/packing-check.json)　[前例](../../x/kg/surveys/X51-locks.json)

取大偶数 $N$，$L=\log N,\ H=\log L,\ R=\sqrt N$。$S(N)$ 沿用 [X50](../X50/RESULTS.md) 的奇异因子。$B$ 为 $n=N-p,\ N/4<p\le N/3,\ p$ 素的任一子集。给 $j$ 个不超过 $R$ 的正整数，同时命中的行数是 $A_{[d_1,\ldots,d_j]}$。目标为子集内的素数行数 $P(B)$。公布的是汇总数，未公布每个被选地址。

## 精确能力

[证过] 三重总够。对每个平方自由 $u\le N$，只由不超过 $R$ 的素因子组成，把各素因子按 $\log_R q$ 放进容量一的箱子。起初每个一箱，任意两箱能合就合。停时若有四箱，配成两对，重量之和大于二，矛盾。于是 $A_u$ 是一个三重读数。求和
$$
 \sum_{\substack{u\le N\\ P^+(u)\le R}}\mu(u)A_u
$$
（含 $u=1$）在每行恰好检测没有短素因子。窗中每个素数行都超过 $R$，每个合数行都有短因子。此处只分不同素因子，重复幂自动处理。

[数值] 二重在 $N=490854$ 失效。两侧分别为
$$
 (347261,329573,329227,329887),\quad
 (337747,367993,357043,327311).
$$
全部 $700^2=490000$ 个有序读数相同，素数行数为 0 与 1。每侧四行最小，按一位切开归纳见[独立证明第 1 节](reviews/packing-check.md)。同一偶数的子袋可变，整窗内的真实素数性始终固定。

[推过] 限为平方自由袋，二重已有精确有理逆。把每个短素因子送到左右两端，分配权为 $a_q,1-a_q$，记 $r=\prod_{q\mid n,q\le R}q$，$k=\omega(r)$，$f(n)=\sum_{d\mid n,d\le R}\mu(d)$。只用互素的短短对，权与 $\mu(de)$ 相乘。没有短因子时单行值为 1，其他行值为
$$
 F_n=f(n)\left(\prod_{q\mid r}a_q+\prod_{q\mid r}(1-a_q)\right).
$$
因为删去的左右超长分配互斥，分别求和就得出此式。取共同变量 $a$，先扣去所有由两短组可读的平方自由整行的**全部**贡献。剩余只须消去 $a^k+(1-a)^k$ 的奇 $k\ge3$，用 $\mathcal L(a^m)=B_m(1)$ 即可。这个逆有大系数。[构造和高阶代价](reviews/packing-check.md)

## 有限幅度与全窗代价

[推过] 不限重因子。令 $\theta_v=\pi\log v/(2L)$，$a_q=e^{i\theta_q}/(2\cos\theta_q)$。同一 $A_u$ 的所有短短分配合并，实系数绝对值至多一，因为每一份去掉 $\mu(u)$ 后的实部都非负，完整分配总和为一。记相应线性公式为 $F(B)$。有
$$
 \sup_B |F(B)-P(B)|\ \le\sum_{n\ {\rm composite}}|F_n|
 \ll \frac{S(N)NH}{L^3}.
$$
这给出比 $S(N)N/L^2$ 小的误差。仍需获取一整组长最小公倍数的真实计数。以下补全[单行公式 (3)](reviews/packing-check.md)到整窗的求和。

**一个横跨截止的除数。** 若 $r\le R$ 且 $k>0$ 则 $f=0$。若有大素因子，剩余积也小于 $R$。故只考虑 $r=\operatorname{rad}n>R$。写 $b=n/r$，$p_0$ 为最小素因子，以下简记为 $\ell$。因 $\prod\sec\theta_q\le2$，$\cos\theta_r\ll (1+\log b)/L$，
$$
 |F_n|\ll L^{-1}(1+\log b)\, 2^{-k}|f(n)|.
$$
把 $d$ 与 $\ell d$ 配对，只剩 $d\mid r/\ell,\ R/\ell<d\le R$，写 $n=b\ell dt$。现在可以对这些 $d$ 逐个取绝对值。

**两个端部。** $b>N^{1/100}$ 的行有一个平方因子 $s^2\mid n$，$s\ge\sqrt b$。对所有 $s>N^{1/200}$ 求 $N/s^2$ 得幂次节省，单行误差有界。若 $b\le N^{1/100}$ 而 $\ell>N^{1/100}$ 则 $b=1$。用二维上界筛排除 $n,N-n$ 的小因子，有 $O(S(N)N/L^2)$ 行，$2^{-k}|f|\le1$，这一项够用。

**矩形内的权。** 余下 $b,\ell\le N^{1/100}$。令 $DT=\operatorname{rad}b/\gcd(\ell,\operatorname{rad}b)$，按所属端分入 $d=Dv,\ t=Tu$，$B_0=b\ell DT$。对 $v$ 二分，至多 $O(\log(2\ell))$ 个矩形，取 $v\asymp V,\ u\asymp U$，$VU\asymp N/B_0,\ V,U\gg N^{0.45}$。原有 $v,u$ 都无小于 $\ell$ 的素因子，互素且平方自由。上界可放掉后两项条件，余权压在 $2^{-\omega(v)-\omega(u)}$ 下。

在 $q<z=N^{1/50}$ 上始终排除 $N-B_0vu\equiv0\bmod q$。对两坐标的零余类，$q<\ell$ 一律排除，其他 $q$ 各以概率一半独立排除。原来的带权和至多为筛余数的期望。每种固定选择维数至多三。若 $(B_0,N)>1$ 则原矩形无解，因该公因子远小于反射素数。其余情形方块模 $q$ 禁区至多 $3q$ 点，平方自由模 $h$ 的格点误差为 $O(3^{\omega(h)}(V+U+h))$。取筛水平 $N^{1/10}$，误差和有幂次节省。用 [Tao, Notes 4, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) 的上界筛。有限个小素数可预先去掉。

取期望后，$q\nmid NB_0$ 的局部密度为 $1-(1+2\rho_q)/q+O(q^{-2})$，$\rho_q$ 分别为 $1,1/2$。$q\mid NB_0$ 至多损失一份 $(1-1/q)^{-1}(1+O(q^{-2}))$。由 Mertens 乘积，矩形贡献至多
$$
 \ll \frac{N}{B_0}\frac{S(N)}{L^2\log(2\ell)}\frac{B_0}{\varphi(B_0)}.
$$
二分数目刚好消去分母中的 $\log(2\ell)$。最后 $B_0/\varphi(B_0)\ll 1+\log b$。若 $\ell\nmid b$，求和 $\sum_{\ell\le N^{1/100}}1/\ell=O(H)$。若 $\ell\mid b$，改付 $\omega(b)$，因为此时 $B_0=b\operatorname{rad}b$。两端分配共至多 $2^{\omega(b)}$ 种，且
$$
 \sum_b\frac{2^{\omega(b)}(1+\log b)^2(1+\omega(b))}
                 {b\operatorname{rad}b}<\infty
$$
由 Euler 乘积略留一小幂即得。连同单行的 $1/L$ 得所求。下一道题是跨截止符号和能否再省去 $H$，以及是否有匹配的全表反例。
