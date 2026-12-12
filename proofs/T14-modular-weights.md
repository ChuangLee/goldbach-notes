# T14 草稿 · 模形式检测单端素数的两种方向

**[草稿，未独立审稿]** 这里给出两个可以单点算的卷积、一个全级有限权的素幂限制，以及一个类数与平方和的双端同余。已发表结果按出处标明。下文 $q=e^{2\pi i\tau}$，$D=q\,d/dq$，$N$ 偶，$a,b\ge2$ 且 $a+b=N$ 时按有序对计。记该表示数为 $R(N)$，其中只计双素数。对一个整值非负检测量 $v(n)$，写

$$
B_v(q,T)=\sum_{n\ge2}q^nT^{v(n)}.
$$

当 $v(n)=0$ 恰在素数处成立时，$[q^NT^0]B_v(q,T)^2=R(N)$。这个等式同时说明最后一步需要哪一个系数的正下界。

## 1　一个真正拟模的非负检测量

**[已知定理+出处]** Craig、van Ittersum、Ono 的素数检测形式 $H_6$ 给出以下系数（取其正指标傅里叶系数的 6 倍，忽略常数项）。对 $n\ge1$，令

$$
h(n)=(n^2-n+1)\sigma_1(n)-\sigma_3(n)
    =\sum_{de=n}d(d^2-1)(e^2-1). \tag{1}
$$

展开右端，用 $d^2e^2=n^2$ 及 $\sum_{de=n}de^2=n\sigma_1(n)$ 即得。正项恰对应 $d,e>1$，故 $h(1)=0$，且在 $n\ge2$ 上 $h(n)=0$ 当且仅当 $n$ 素。这也说明不应在判定域中包括 1。[Craig–van Ittersum–Ono，PNAS 2024](https://arxiv.org/abs/2405.06451) · [Kane–Krishnamoorthy–Lau，$H_6$ 及定理 1.1](https://link.springer.com/article/10.1007/s40687-025-00541-7)

**[草稿]** 用标准归一化 $E_2=1-24\sum\sigma_1(n)q^n$、$E_4=1+240\sum\sigma_3(n)q^n$ 及 $\Delta=\sum\tau(n)q^n$。由 (1) 得 $F=\sum_{n\ge1}h(n)q^n=(D^2-D+1)(1-E_2)/24-(E_4-1)/240$，其最高权为 6。平方给出单点封闭公式

$$
\begin{aligned}
840\sum_{a=1}^{N-1}h(a)h(N-a)
={}&(77-497N+497N^2-350N^3+70N^4-14N^5)\,\sigma_1(N)\\
 &+(273-140N+238N^2-56N^3+15N^4)\,\sigma_3(N)\\
 &+(-147+49N-21N^2)\,\sigma_5(N)+7\sigma_7(N)-\tau(N). \tag{2}
\end{aligned}
$$

**证明。** 记四行系数多项式依次为 $P_1,P_3,P_5,P_7$（$P_7=7$），$S_r=\sum_{n\ge1}\sigma_r(n)q^n$。代入 $S_1=(1-E_2)/24,S_3=(E_4-1)/240,S_5=(1-E_6)/504,S_7=(E_4^2-1)/480$，以及 $\Delta=(E_4^3-E_6^2)/1728$。在 $\mathbf Q[E_2,E_4,E_6]$ 上使用

$$
DE_2=(E_2^2-E_4)/12,\quad DE_4=(E_2E_4-E_6)/3,\quad DE_6=(E_2E_6-E_4^2)/2.
$$

按乘积法则展开即得 $840F^2-\sum_{r=1,3,5,7}P_r(D)S_r+\Delta=0$。随附 PARI/GP 脚本逐单项式验证这个多项式恒等式，并用直接因子和核对 $2\le N\le1000$。[符号校验与数值复算](../experiments/T14-exact/check_modular.gp) · [Duke，Ramanujan 微分公式](https://www.math.ucla.edu/~wdduke/preprints/ramanujan.pdf)

普通 Goldbach 对此 $h$ 等价于 $[q^NT^0]B_h^2>0$。式 (2) 的每个正贡献来自合合格，对所有偶 $N\ge8$，单取 $4+(N-4)$ 已使左端为正。它提供非平凡的双端实权信息。要推出素素格，还需要把这项信息转成双零点质量。[双端矩的有理耦合反模型](T14-moment-coupling.md)

**[已知定理+出处]** 全级 $\mathrm{SL}_2(\mathbb Z)$、全纯、整数权、有限个权可混合时，非负并恰以素数为零的拟模形式都属于 Eisenstein 级数及其导数张成的空间。Kane 等还证明“全部素数系数为零”已迫使尖点部分消失。范围限于此处的全级条件。[依赖预印本: On the structure of prime-detecting quasimodular forms in higher levels] 较高级别的相应分类另容许拟模旧形式。[Kane–Krishnamoorthy–Lau，2025，定理 1.1、§2](https://link.springer.com/article/10.1007/s40687-025-00541-7) · [van Ittersum–Mauth–Ono–Singh，另一证明](https://arxiv.org/abs/2507.20432) · [高水平的相应预印本](https://arxiv.org/abs/2601.21267)

## 2　全级的素数支撑直接法受到素幂限制

**[草稿]** 设 $F=\sum c(n)q^n$ 是全级全纯拟模形式，含有限个非负整数权。忽略其常数项，设 $F$ 有非恒定项。存在只依赖所取权上界的整数 $s$，使得对每个素数 $p$，如果 $c(p^r)=0$ 对 $2\le r\le s+1$ 成立，则 $c(p)=c(1)=0$。若所有 $c(n)$（$n\ge1$）为整数，且 $(p,m)=1$，将上述所有等式同时换成模 $m\ge2$ 的同余，推论仍然成立。

**证明。** 正指标傅里叶系数可写成有限线性组合 $n^j a_f(n)$，其中 $a_f(1)=1$。这里 $f$ 遍历正规化的尖点 Hecke 本征形式和 Eisenstein 系数 $a_f(n)=\sigma_{k-1}(n)$（含 $k=2$），$j\ge0$，$k+2j$ 不超过权上界。Eisenstein 的素幂公式由几何级数直接给出。尖点项用 Hecke 素幂递推。两类都满足

$$
\sum_{r\ge0} p^{jr} a_f(p^r)X^r
=\frac1{1-p^j a_f(p)X+p^{2j+k-1}X^2}.
$$

取该上界内所有这些标准项的分母乘积 $P_p(X)$，包括每个尖点本征系的所有 Galois 共轭。Hecke 特征值是代数整数，其相应全系统在共轭下稳定，故 $P_p\in\mathbb Z[X]$。其次数 $s$ 与 $p$ 无关，常数项 1，最高系数为 $p^A$。即使若干项分母相同，乘积仍可逐项约去一个二次因子，故 $P_p(X)\sum_{r\ge0}c(p^r)X^r$ 是次数至多 $s-2$ 的多项式。整系数情形分子也整，直接从乘积级数的系数看出。[Zagier，《Elliptic Modular Forms and Their Applications》，Hecke 算子、Euler 乘积与拟模微分](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf) · [全级拟模 Eisenstein／尖点导数分解](https://link.springer.com/article/10.1007/s40687-025-00541-7)

若 $c(p^2),\ldots,c(p^{s+1})$ 都为零，该分子至 $s+1$ 次与 $P_p(X)(c(1)+c(p)X)$ 相同。先比较 $s+1$ 次，再比较 $s$ 次，依次得 $c(p)=0,c(1)=0$。在 $\mathbb Z/m\mathbb Z$ 中相同论证只需最高系数 $p^A$ 可逆。证毕。

因此想找单个上述 $F$ 让全部合数系数为零、在某一素数的系数非零，整数等式版即有矛盾。模 $m$ 的版本对每个 $p\nmid m$ 也有矛盾。这排除一条很具体的捷径，即把正的素数权造为同一固定全级拟模形式的系数，再平方。式 (1) 取的是相反的零点条件。从 $h$ 逐项取零点指示会遇到这里的限制。高水平、随 $N$ 增长的权或模数、mock 形式及多序列交叉条件需要分别研究。

## 3　Eisenstein 系数、四平方与一个 eta 商

**[已知定理+出处]** 对 $n\ge2$，$v_3(n)=\sigma_3(n)-1-n^3$ 非负且只在素数处为零。全级权 4 的 $E_4$ 满足 $E_4^2=E_8$，所以

$$
\sum_{a=1}^{N-1}\sigma_3(a)\sigma_3(N-a)
=\frac{\sigma_7(N)-\sigma_3(N)}{120}. \tag{3}
$$

需要 $a,b\ge2$ 时再扣 $2\sigma_3(N-1)$。若 $n=p^2$，则 $v_3(n)=p^3$，若 $n=pr$ 且 $p\ne r$ 都是素数，则 $v_3(n)=p^3+r^3$。所需的最后一步仍为 $[q^NT^0]B_{v_3}^2>0$。[Zagier，Eisenstein 系数和低权空间](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

令 $r_k(n)=\#\{\mathbf x\in\mathbb Z^k:\sum x_i^2=n\}$。Jacobi 四平方公式给 $r_4(n)=8\sum_{d\mid n,\ 4\nmid d}d$。奇数 $n\ge3$ 时，$r_4(n)/8\ge n+1$，等号恰在素数处。特别地，这个 theta 权在大偶数的所有可能素数端点均可用。$r_2$ 的原始值则有 $r_2(5)=r_2(45)=8$，也有 $r_2(3)=r_2(15)=0$。[Jacobi 四平方公式的证明](https://emis.de/ft/4772) · [NIST DLMF，平方和公式](https://dlmf.nist.gov/27.13)

**[已知定理+出处]** 设 $N=2m$，非整数自变量的 $\sigma_r$ 记为零。令 $\psi(x)=\sum_{j\ge0}x^{j(j+1)/2}$。四、八三角数公式及 Gauss 乘积给出

$$
\begin{aligned}
B(q)&=\sum_{\substack{n\ge1\\n\ {\rm odd}}}\sigma_1(n)q^n
=q\psi(q^2)^4=\frac{\eta(4\tau)^8}{\eta(2\tau)^4},\\
B(q)^2&=\frac{E_4(2\tau)-E_4(4\tau)}{240},\\
\sum_{\substack{a+b=2m\\a,b\ge1\ {\rm odd}}}\sigma_1(a)\sigma_1(b)
 &=\sigma_3(m)-\sigma_3(m/2)
 =2^{3v_2(m)}\sigma_3(m/2^{v_2(m)}). \tag{4}
\end{aligned}
$$

具体地 $[x^j]\psi(x)^4=\sigma_1(2j+1)$，$[x^{m-1}]\psi(x)^8=\sum_{d\mid m,\ m/d\ {\rm odd}}d^3$。对 $N\ge4$，排除 1 和 $N-1$ 扣 $2\sigma_1(N-1)$。对 $N\ge6$，Goldbach 等价于在剩余奇数格找到 $(r_4(a)+r_4(N-a))/8=N+2$。在这条精确卷积只保留奇数后，偶偶格已全部消失。奇数前缀满足 $\sum_{n\le x,\ n\ {\rm odd}}\sigma_1(n)=\pi^2 x^2/32+O(x\log x)$，可对 $\sum_{m\le x,\ m\ {\rm odd}}\sum_{d\le x/m,\ d\ {\rm odd}} d$ 使用 $\sum_{d\le y,\ d\ {\rm odd}}d=y^2/4+O(y+1)$。因而在 $3\le a\le N-3$ 的奇数线上，原题 $u_N$ 的均值仍为 $(\pi^2/8-1)N+O(\log N)$。[四三角数公式](https://emis.de/ft/4772) · [Chan 等，八三角数公式 (2.3)](https://mrc.sdu.edu.cn/zhf/papers/54.pdf#page=2)

## 4　Hurwitz 类数和二平方的两种余类

**[已知定理+出处]** 通常归一化取 $H(0)=-1/12$，$H(n)=0$ 当 $n<0$ 或 $n\equiv1,2\bmod4$。Kronecker–Hurwitz 关系为
$\sum_{r\in\mathbb Z}H(4m-r^2)=\sum_{d\mid m}\max(d,m/d)$（$m\ge1$）。它计算的是平方位移类数和，单取 $H(5)=H(9)=0$ 已显示原始 $H$ 的数值不能分离全部素合。其生成函数需非全纯补项才获得模性。一般的 $H*H$ 没有由上式给出的封闭式。[Popa–Zagier，Kronecker–Hurwitz 关系](https://arxiv.org/abs/1711.00327) · [Hurwitz 生成级数的模补](https://pmc.ncbi.nlm.nih.gov/articles/PMC7486760/)

但平方自由条件下存在真的两类素数指示。对奇数 $n\ge3$ 令 $A_1(n)=r_2(n)/8$ 当 $n\equiv1\bmod4$ 且平方自由，否则取 0。令 $A_3(n)=3H(n)$ 当 $n\equiv3\bmod4$ 且平方自由，否则取 0。其他指标包括 $n=1$ 一律补 0。则 $A_i(n)$ 都为整数，且

$$
A_i(n)\equiv{\bf1}_{n\ {\rm prime},\ n\equiv i\ (4)}\pmod2\qquad (i=1,3). \tag{5}
$$

对 $i=1$，Jacobi 公式 $r_2(n)=4\sum_{d\mid n}\chi_{-4}(d)$ 在平方自由 $n$ 上有两种情况。有 $3\bmod4$ 的素因子时值为零，所有素因子均为 $1\bmod4$ 时值为 $4\cdot2^{\omega(n)}$。对 $i=3$，Chen–Garvan 定理 2.5 说明在 $n\equiv3\bmod4$ 中，$3H(n)$ 为奇数恰当 $n=p^{4a+1}b^2,\ (b,p)=1$。平方自由条件迫使 $a=0,b=1$。去掉该条件会收进 $63=7\cdot3^2$，其 $H(63)=5$。[Chen–Garvan，定理 2.5](https://qseries.org/fgarvan/papers/mockmod4.pdf#page=8)

**[草稿]** 写 $\mathcal A_i(q)=\sum_n A_i(n)q^n$。当 $N\ge8$ 且 $4\mid N$ 时，一对奇素数恰有一项在每个余类，因而无序计数有

$$
g(N)\equiv[q^N]\mathcal A_1(q)\mathcal A_3(q)\pmod2. \tag{6}
$$

在此子族可避免同一特征 2 级数平方只读对角。$g(12)=1$、$g(16)=2$ 已排除全称奇数证书。若需所有偶数均有精确判定，将 (5) 的系数取模 2 后按 $0,1$ 提升到整数，记两个级数为 $P_i(q)$。则 $N\ge6$ 时 $R(N)=[q^N]\bigl(P_1+P_3\bigr)^2$。仍须证明逐点正性。平方自由截取是逐项操作，现有 theta/mock 恒等式没有为 (6) 的乘积提供固定权级的闭式。

还可说明平方因素具体花在哪里。仅在 $n\equiv3\bmod4$ 定义 $C(n)=\sum_{d^2\mid n}\mu(d)3H(n/d^2)$。由 Chen–Garvan 得 $C(n)\bmod2={\bf1}_{n=p^{2s+1}}$。若平方自由核含多个素数，所有加数都是偶数。若 $n=p^{2s+1}m^2,(m,p)=1$ 且 $m>1$，任选 $\ell\mid m$ 在 $d$ 的平方自由选项间配对，$p$ 的指数及判定均相同。若 $m=1$ 且 $s>0$，$d=1,p$ 两项恰一项满足 $v_p\equiv1\bmod4$。$s=0$ 只有 $d=1$。所以平方 Möbius 反演后仅余奇次素幂误点，超过素数的一端误点到 $X$ 至多 $O(X^{1/3}\log X)$。代价是级数含 $\sum_{d\ {\rm odd}}\mu(d) V_{d^2}$ 的无限层，$V_t f(q)=f(q^t)$。一个初等的误点上界也不能把逐目标模 2 误差控制到零。

## 5　其他候选及障碍范围

$\Delta=\eta^{24}$ 是确切的 eta 乘积，$\Delta^2$ 也有固定权，但 $\tau(3)=252>0,\tau(7)=-16744<0$。合数 $9,15$ 的 $\tau$ 同样各有一符号。另一方面 $\tau(n)$ 为奇数恰当 $n$ 是奇平方，不能以此检测素数。这里的反例针对符号和此模 2 判据。[Bennett 等，$\tau$ 的奇性](https://personal.math.ubc.ca/~bennett/BeGhPaSi-MathAnn-2022.pdf#page=2)

下表中 $\lambda$ 指 Liouville 假素数支撑，D 指 Droll 删除／重加权的真素数支撑，T 指 T7 零相关权。只把真算术量当旁观数据时，三类假权当然也可以读到它。下表检验能否把它当作假权自身的素性判据。

| 路线 | B1 | B2 及 $\lambda$、D、T | B3 | B4 孪生 | B5 | B6 | B7 |
|---|---|---|---|---|---|---|---|
| (1)–(2) 检测权 | $F^2$ 逐系数精确，双零项无贡献。头两矩见耦合证明 | 因子式在真合数严格正，$\lambda$ 假素不能替换。D 所删真素仍给零。T 的权零同样不成为该因子式零点判据 | 无 GRH 输入 | $h(n)=h(n+2)=0$ 也检测孪生，但位移相关不是 $F^2$ 的系数 | 代数维数不作复杂度假设 | 精确式与概率无涉 | 拟模空间对算子的闭合性没有把长段 $\lambda$ 写成固定线性递推 |
| 素幂限制 | 排除直接固定权素数卷积，未对相位给界 | Hecke 分母来自真本征系，不授予 $\lambda$、D 或 T。任何拟采用的假权若在合数都为零，也受相同的候选形式限制 | 无 GRH 输入 | 一端支撑尚未得到，对孪生也适用 | 固定上界只约束上述形式 | 每条素幂链恒等 | 本引理在 $p^r$ 上递推，B7 指固定起点等差列 |
| (3) 与 (4) | 全和、奇数和逐点已知，算到的是两端因子质量。奇数层均值仍为线性量 | $\lambda$ 假合数不能实现等号。D 和 T 删去的真素仍实现等号。没有对应的假 theta/eta 恒等式标识这些权 | 无 GRH 输入 | 单端等号仍判定素数，乘积的正幂系数限于和，位移关联须另行估计 | 无复杂度主张 | 无随机转移 | 固定权乘法非等差列线性推进 |
| (5)–(6) 类数／二平方 | 混合余类消去对角退化，最终系数可偶。平方自由限制还需处理 | 真二次型和类群判定不随 $\lambda$ 支撑变化，也不随 D 删素或 T 调权变化 | 无 GRH 输入 | 固定移位也能用 (5) 逐端识别，(6) 的普通乘积不读该位移 | 无复杂度主张 | 模 2 结论均系逐项证明 | Möbius 平方反演用变尺度，非固定线性推进 |

**[依赖预印本: Chrobak–Craig，Universal Ramanujan-type congruences]** 2026-08-19 的原稿对每个素数模 $\ell$ 找到一个等差列，使整模块内这些素数检测形式的系数在该列同时可被 $\ell$ 整除。其同余方向是单端共同消失。[Chrobak–Craig 原稿](https://arxiv.org/abs/2608.18892)

**[依赖预印本: Allen–Craig，Quasimodular Forms, Partitions, and Primes in Intervals]** 2026-09-25 的预印本把单端检测系数的分布同区间素数、最小素因子联系起来，也讨论等差列。该文处理的是单端区间量词。对 2026-12-08/09 的日期窗，以 Goldbach、prime-detecting quasimodular forms、Hurwitz 和 polynomial 检索，未找到该窗口以内用这类刚性量给双素数逐点非零的原文。[Allen–Craig 原稿](https://arxiv.org/abs/2609.32053)
