# R7 独立审稿 · T17 的六份引理

六份引理按正文写出的前件与量词均**成立**。其中，删列引理证明的是同一个首端表删前、删后的恒等式，以及一个按目标选取的加权模型。把这个模型认作与 $\Lambda$ 有相同 I 型和的权，会得到可以反驳的结论。预筛引理给出的逐点正下界在删尽素补数后仍成立。式 $(*)$ 的严格号仍是猜想。

## 按严重程度排序的裁决表

| 裁决 | 命题与范围 | 文件与行 |
|---|---|---|
| **错误（问题 7 的强读）** | 具体假端与真素数在变动模数上也有相同 I 型和，或两张表只有 $m=1$ 格不同。取 $d=b$ 即可分辨。若还把加权下界读成不同假端的个数下界，整个假支撑都不够大。 | [T17-deleted-columns.md](/root/ai-workspace/article/goldbach/proofs/T17-deleted-columns.md:36) 第 9、22、34、36 行。[T17-rough-large-factor.md](/root/ai-workspace/article/goldbach/proofs/T17-rough-large-factor.md:25) 第 19、25、113 行 |
| **有缺口（若要求一般 $\Lambda^\sharp$ 的转移）** | 给定一个非负权，仅指定 I 型资料和 $\lambda=+1$ 的支撑，缺少预筛后中间素模上的加权上界，以及扣小余因子的两线性式上界。下节写出所缺估计。正文第 36 行已把模型结论限于固定模数。 | [障碍表 B2](/root/ai-workspace/article/goldbach/notes/01-landscape.md:38) 第 38–41 行。[T17-rough-large-factor.md](/root/ai-workspace/article/goldbach/proofs/T17-rough-large-factor.md:78) 第 76–88、97–111 行 |
| **成立** | 删列稿的 (14)、删后 (5) 同一系数、删后 (10)、固定既约类首项及混合配对数为零。粗筛后的复合余因子计数保留原来的带权下界。 | [T17-deleted-columns.md](/root/ai-workspace/article/goldbach/proofs/T17-deleted-columns.md:14) 第 3–36 行 |
| **成立** | 预筛稿的 (16)–(20)，包括删去整个 $m\le N^{10^{-9}}$ 区间后的 $HV/60$，以及 $b=1$ 的不同素数个数。量词为先固定 $0<\eta\le10^{-10}$，再取 $N\ge N_0(\eta)$。 | [T17-rough-large-factor.md](/root/ai-workspace/article/goldbach/proofs/T17-rough-large-factor.md:11) 第 11–36、38–111 行 |
| **成立** | 大素因子稿的 (5)–(9) 对所有给定的 $b$ 一致。$c(3/5)=0.05371289737158\ldots$。 | [T17-large-prime-factor.md](/root/ai-workspace/article/goldbach/proofs/T17-large-prime-factor.md:12) 第 5–21、28–76 行 |
| **成立** | 小余因子稿的 (10)、(11)、(12a)、(13)，包括 (12a) 的绝对乘数 $10^4$ 及对 $N$ 有许多小素因子的情形。 | [T17-small-cofactors.md](/root/ai-workspace/article/goldbach/proofs/T17-small-cofactors.md:31) 第 5–22、24–85 行 |
| **成立** | 分母稿的 (15) 对全部实数 $R\ge z\ge2$ 及指定的任意奇素数集 $S$ 成立。 | [T17-sieve-denominator.md](/root/ai-workspace/article/goldbach/proofs/T17-sieve-denominator.md:16) 第 5–48 行 |
| **成立** | 恒等式稿的 (1)–(4) 以及主笔记中 $(*)$ 两侧之差的精确公式。正差与该 $N$ 上的非对角中心表示等价。 | [T17-factor-identity.md](/root/ai-workspace/article/goldbach/proofs/T17-factor-identity.md:41) 第 5–26、29–61 行。[主笔记](/root/ai-workspace/article/goldbach/notes/20-direct-assault.md:63) 第 36–69 行 |

## 删列与假世界

**同一个 $b$ 的删前、删后。** 删除的每个 $v=N-br$ 都是大于 $N/2$ 的素数。它在正整数整除表中恰好命中 $d=1,v$ 两列。(14) 的第一行避开了这两列，第二行中即便 $\ell^j>N/2$，底数 $\ell\le N^{3/5}<v$ 也排除了命中。所有 $m\ge3$ 格均由合数构成，逐格保留。大因子分解中消失的恰是 $m=1$ 格。同时 $K_b(1)$ 减少删去的行数，补数总对数质量及 $B_b(N^\alpha)$ 各减少 $U_b(1)$，大素数列 $d=v$ 也随之改变。这里的列计数 $K_b$ 本身不带前置权 $b$。见删列稿第 9、14–34、36 行。

对固定 $\alpha$ 在 (5) 的范围内，最终 $N^\alpha<N/2$。(10) 给 $U_b(1)\ll N\log L/L=o(H)$，故用 (5) 的 $\varepsilon/2$ 即保留同一 $c(\alpha)$。删后 (10) 由非负性保留。粗筛后的 $HV/60$ 则直接来自 $m>N^{\delta_0}$ 的原有项。这里需要预筛稿第 109–111 行的估计，仅有 $o(H)$ 的损失不足以比较 $HV$。

**换成 $b\asymp L^2$ 的假端。** 区间 $[L^2,2L^2]$ 中素数的对数和 $\sim L^2>\log N$，能选到 $b\nmid N$ 的素数。首端 $br$ 均有 $\lambda(br)=+1$。固定 $d$ 后，最终 $b$ 在模 $d$ 下可逆，$br\equiv a$ 对应 $r\equiv ab^{-1}$。固定模数的素数定理给带权首项 $H/(\varphi(d)L)$。删除的带权个数至多 $U_b(1)/\log(N/2)=o(H/L)$，即使集中在一个固定既约类也保留首项。在这个删后表上，每个补数都为合数，混合配对数确为零。固定 $\eta>0$ 后最终 $b<z$，故 $V_{Nb}(z)/V_N(z)=F(b)=1+1/(b-2)=1+O(L^{-2})$。见大素因子稿第 76 行、删列稿第 22、34、36 行。[固定模数素数定理，Kedlaya §4.4](https://kskedlaya.org/ant/chap-primes-in-ap.html)

三个区别可以直接检验。

1. 取变动模数 $d=b$，假端全部为 $0\bmod b$，真素数端在本窗全部为模 $b$ 的单位。若逐字采用 von Mangoldt 权，$b\mid n$ 只可能留下 $b$ 的幂，窗内至多一个，权至多 $\log b$。甚至指定 $a=N\bmod b$ 时，假端这一列恒空，真端最终有 $\asymp H/((b-1)L)$ 个。后者由 (7) 所引 BV 的两端式取足够大的 $A$ 即得，因 $b\asymp L^2$，去素数幂和端点误差皆小于首项。模数 $d=b$ 与 $N$ 互素，属于真端的检验范围。缩放首端的 (17) 明限 $(d,Nb)=1$，已剔除此模数。两表的非平凡余因子格也会改变。例如 $N=10000$ 时 $10000-3361=3\cdot2213$ 是真端的大因子格，$3361$ 不在 $b=89$ 的首端支撑上。
2. 每个假端自带权 $b$。整个未删支撑也只有 $(1+o(1))H/(bL)=O(N/L^3)$ 个不同整数。因 $F(N)\ge1$，$\gg_\eta F(N)N/L^2$ 的**无权**个数下界对这个假支撑是错误的。对它成立的是加权下界，或把加权计数除以 $b$ 后的个数下界。预筛稿第 19–25、111 行将原尺度的无权结论明确限于 $b=1$。
3. 即便取 $b=1$，删后也不能照抄 (17) 对任意 $A$ 的误差。取素数 $p\in[X,1.1X]$、$s\in[1.5X,1.6X]$，每对给 $p<s<2p$，故 $p\in J_{p+s}$。素数定理给 $\gg X^2/\log^2X$ 对，落在 $O(X)$ 个偶数上。故沿无穷多个 $N\asymp X$，仅 $h=1$ 就删掉 $\gg N/\log^2N$ 项，与两表都满足 (17) 的 $A=3$ 矛盾。这是对强读的反例，也说明了为什么删列稿单独估计总质量。

**一般权所缺的步骤。** 障碍表 B2 未指定「同 I 型和」的模数范围与误差。删列稿中的 $b$ 和删除的行都随 $N$ 选取，也没有构造一个所有目标共用的权。以 $w_N(n)$ 代替首端素数指标，保留窗和单位限制，并按计数权归一化（窗上的 $\Lambda$ 权约多一个 $L$）。即使给出 (17) 水平的小模数资料，要照推 (20)，至少还需中段的加权总扣款上界。令 $\beta=0.499,\ z=N^\eta,\ V=V_N(z)$，所需陈述为

$$
\sum_{\substack{N^\beta<q\le N^{3/5}\\q\ {\rm prime}}}\!\!\log q
 \sum_{\substack{n\in J,\ q\mid N-n\\P^-(N-n)>z}}w_N(n)
 \ \le\ \left(2\log\frac{1-\beta-2\eta}{\,2/5-2\eta\,}+o(1)\right)HV .
$$

在扣小余因子的步骤，照用原稿的 $HV/30$ 下界还需

$$
\sum_{\substack{n\in J,\ N-n=mq,\ q\in\mathbb P,\ q>N^{3/5}\\1\le m\le N^{\delta_0},\ P^-(m)>z}}w_N(n)\log q\ \le\ HV/60,
$$

或给出足以保住同一扣后下界的更精确余量。正文用真素数 $r$ 的禁类以及 (12a) 得到这两步。指定 $\lambda(n)=+1$ 和固定既约类首项并不提供这些输入。具体 $br$ 模型逐条满足前述较弱结论，一般 $\Lambda^\sharp$ 的转移没有在草稿中证明。见预筛稿第 69、78–88、97–111 行和障碍表 B2 第 38–41 行。

**孪生窗。** 对 $p\in[X,2X)$，$v=p+2\in[X+2,2X+2)$。删去素数 $v$ 后，所有 $2\le d\le X$ 列及 $m\ge3$ 格逐项相同，$d=1,v$ 同上例会变。对大 $X$，$q>X^{3/5}$ 至多出现一次。$m=1$ 正好给一对真孪生素数。BV 中的类改为 $-2\bmod h$，只用奇 $h$。两线性式的根仅在素模 2 重合。带 $b$ 的版本以 $X$ 为尺度，$b\le(\log X)^3$，在 $(h,2b)=1$ 上取 $-2b^{-1}$。中段由 $qm=br+2,\ m=m_0+bt$ 得 $r=(qm_0-2)/b+qt$，两个被禁的类在 $\ell\nmid2bq$ 时相异。窗口长度换为 $X$，取 $V_{2b}(X^\eta)$。小余因子段的 $T=X/(mb)+O(1)$ 仍满足原估计用的 $5T\le6X/(mb)$，$\log q\le\log X+O(1)$。故大因子质量、粗筛后复合项的同阶计数及删除检验成立。两端都取同一奇素数 $b>2$ 的倍数时，差不可能为 2。单端加权模型与一般 I 型权的区别在此同样存在。见恒等式稿第 63 行、大素因子稿第 78 行、小余因子稿第 87 行、预筛稿第 113 行、删列稿第 36 行。

## 大素因子质量的常数

以下 $X=N/b,\ h=X/6,\ H=bh=N/6,\ L=\log N$。$\log X=L+O(\log L)$，$X\ge N/L^3$。窗内素数数目为 $(1+o(1))h/\log X$。删掉 $r\mid N$ 至多损失 $L/\log2$ 个。每个 $v=N-br$ 的 $\log v=L+O(1)$，给出 (6) 的 $H(1+o(1))$。$(v,Nb)=1$，所以 $\ell\mid Nb$ 不贡献，其余 $\ell^j$ 只指定一个既约类。见大素因子稿第 21–28 行。

| 扣除范围 | 实际输入、端点与扣款 |
|---|---|
| $\ell^j\le Y=\sqrt X/L^{B+2}$ | BV 对每个端点 $t$ 给 $\sum_{d\le\sqrt t/(\log t)^B}\max_{(a,d)=1}\lvert\psi(t;d,a)-t/\varphi(d)\rvert\ll_A t/(\log t)^A$。取 $A=4$，$t_0=\lceil X/3\rceil-1,\ t_1=\lceil X/2\rceil-1$，则 $(t_0,t_1]$ 中的整数恰为半开窗，$t_1-t_0=h+O(1)$，两端都覆盖 $Y$。两端 $\psi$ 之差除以 $\log(X/3)$ 给素数**个数上界**，幂次带正权。每个 $d=\ell^j$ 的素数底数唯一，乘 $b\log\ell$ 后的 BV 误差为 $O(N/L^4)$。主和 $\sum_{\ell^j\le Y}\log\ell/\varphi(\ell^j)=\log Y+O(1)$，其中 $j\ge2$ 的和至多为收敛的 $\sum_\ell\log\ell/(\ell-1)^2$。故扣至多 $(1/2+o(1))H$。见第 30–48 行。[Kedlaya 定理 17.1](https://kskedlaya.org/ant/chap-bombieri.html) |
| $\ell^j>Y,\ j\ge2$ | 每一类至多 $h/\ell^j+1$ 个整数。用 $T(u)\ll\sqrt u\log^2(2u)$ 分部求和，扣款为 $O(H\log^2(2Y)/\sqrt Y+b\sqrt N\log^2(2N))=o(H)$。这里 $Y\ge\sqrt N/L^{B+7/2}$。见第 50–58 行。 |
| $Y<\ell\le N^\alpha,\ j=1$ | Montgomery–Vaughan 原文定理 2 式 (1.10) 对 $u,y>0,\ (a,k)=1,\ y>k$ 给出 $\pi(u+y;k,a)-\pi(u;k,a)<2y/(\varphi(k)\log(y/k))$。取 $u=t_0,\ y=h+2=h'$，覆盖首端窗。因 $h'/N^\alpha\to\infty$ 对 $b$ 一致，可取 $k=\ell$ 直到 $N^\alpha$。分子用实区间长度，权 $\log\ell$ 留在模数和内。见第 60–74 行。[Montgomery–Vaughan，原文第 121 页](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3) |

具体地，$D(t)=\sum_{\ell\le t}\log\ell/(\ell-1)=\log t+O(1)$。乘子 $1/\log(h'/t)$ 在积分段递增，最大为 $O_\alpha(1/L)$，故用 $dt/t$ 替换 $dD$ 的端点与总变差误差均为 $O_\alpha(1/L)$。所得积分为 $\log(\log(h'/Y)/\log(h'/N^\alpha))=\log((1/2)/(1-\alpha))+o(1)$。乘 $2bh'=2H+O(b)$，给 $c(\alpha)=1/2-2\log((1/2)/(1-\alpha))$。在所写的 $1/2\le\alpha<1-\tfrac12e^{-1/4}$ 上此数严格为正，$\alpha=1/2$ 时中段仅为 $o(H)$，故 (5) 允许 $N_0$ 只依赖 $\alpha,\varepsilon$。在 $\alpha=3/5$ 时中段上界为 $(0.4462871026\ldots+o(1))H$，剩余下界为 $(0.05371289737\ldots-o(1))H$。每个 $p$ 至多贡献 $\log(N-p)\le L$，故可除以 $L$ 得不同 $p$ 的下界。上述 Mertens 和式及下文的乘积式均已核对。[Sutherland 定理 18.3，第 1 页](https://math.mit.edu/classes/18.785/2019fa/LectureNotes18.pdf#page=1)

**常数的容差。** 保持这段模数分割，若小段多扣 $sH$，BT 常数由 2 增至 $2+t$，剩余系数即 $0.05371289737\ldots-s-t\log(5/4)$。只改 BT 时，其常数须小于 $1/(2\log(5/4))=2.24071005886\ldots$ 才能由此保证正余量。若实际 BV 水平降为固定幂 $\theta\le1/2$，同一计算给 $1-\theta-2\log((1-\theta)/(2/5))$，临界水平约 $0.481658$。实引定理仅在平方根处损失对数幂。端点取整及高次幂也都只改变 $o(H)$。

## 小余因子与大筛分母

**两线性式上筛。** 在小余因子稿第 24–43 行，任一命中必有 $m$ 奇且 $(m,Nb)=1$。由 $q=q_0+bt,\ r=s-mt,\ bs+mq_0=N$，素模 $\ell\mid b$ 时 $q_0$ 是单位，$\ell\mid m$ 时 $s$ 是单位。其余素模的两根重合恰当 $\ell\mid N$。故 $\rho=1$ 于 $\ell\mid Nbm$（含 2），其余为 2，且合格位置的 $r,q>w$。

已核原文推论 1，式 (1.7)–(1.8) 的分母是 $\sum_{d\le R}(T+3dR/2)^{-1}\mu^2(d)\prod_{\ell\mid d}\omega(\ell)/(\ell-\omega(\ell))$，$\omega$ 为实际漏类数。对非空集合取漏类数下界 $\rho$，只保留 $d\mid P,\ d\le R$，再放大 $T+3dR/2$，正好给草稿第 45–51 行的分式。空集上界直接成立。两线性式上界及其常数在草稿内部由这条推论导出。[Montgomery–Vaughan，原文第 120 页](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)

对 $Z=\prod_{\ell\le w}(1+g(\ell))$ 归一化，$\log d$ 的均值为 $\sum_{\ell\le w}(\rho(\ell)/\ell)\log\ell\le2\log w+O(1)$。$w=R^{1/8}$ 使 $d>R$ 的质量最终小于 $Z/2$。$T\ge N^{3/5}/(6L^3)$ 给 $\log w\ge L/30$ 和 $5T\le N/(mb)$。上筛至多 $5T/Z$，局部乘积 $Z^{-1}\le2F(Nb)F(m)(2/\log w)^2$。故 (12a) 的乘数至多 $8\cdot30^2=7200<10^4$。见小余因子稿第 53–71 行。

写 $D=\max(M,L)$。乘 $b\log q\le bL$ 后，互素条件使 $\sum F(m)/m\le\prod_{2<\ell\le D,\,\ell\nmid Nb}F(\ell)$，因 $1+F(\ell)/(\ell-1)=F(\ell)$。乘回 $F(Nb)$ 后，$\ell\le D$ 的部分恰为全体奇素数的乘积，$O(\log(2D))$。尾积对数 $O(\log(Nb)/(D\log D))=O(1)$。这给出 (10) 的一致常数。再由 $B_1\ge3cH/4$、$\delta<c/(48K)$ 得 $U_1(N^\delta)\le2K\delta N\le cH/4$。另由 $B_1-C_1=U_1(1)\ge0$，除以 $B_1\gg N$ 得 (11) 第二式。(3)、(5)、(10) 均对合格的 $b$ 一致，同一扣除及比例估计也适用于文末的带权假端。见小余因子稿第 73–85 行。

**分母 (15)。** 分母稿第 21–37 行先把每个特殊素模的增量展开为 $h(\ell)=\ell/((\ell-2)(\ell-1))$。选取增量的素数乘为 $e$，其余乘为 $d$。平方自由条件留下精确的限制 $(d,e)=1,\ de\le R$。把倒数和按 $\operatorname{rad}(n)=d$ 分组，每个平方自由 $d$ 的全组和为 $1/\varphi(d)$。所以上限 $Y=R/e$ 的内和覆盖全部 $n\le Y,(n,e)=1$ 的倒数。释放 $n$ 的支撑于 $e$ 的素因子部分，至多引入乘数 $e/\varphi(e)$。内和遂至少为 $(\varphi(e)/e)\log Y$。

补入 $e>R$ 的项时 $\log(R/e)<0$，保留下界方向。设 $u(\ell)=h(\ell)\varphi(\ell)/\ell=1/(\ell-2)$，则 $\prod(1+u)=V^{-1}$，归一化的 $\log e$ 均值为 $\sum_{\ell\in S}\log\ell/(\ell-1)$。这给出所写的 $V^{-1}(\log R-\sum_{\ell\in S}\log\ell/(\ell-1))$，包括 $S=\varnothing$。引理自身没有 $N$ 或 $\eta$ 的限制。见分母稿第 37–48 行。

## 预筛、三段扣款及删除 $m\le N^{\delta_0}$

1. **BV 误差。** 预筛稿第 27–36 行取 $\sigma=0.4995$。对 $t\asymp X$，$N^\sigma<\sqrt t/(\log t)^B$ 最终对所有 $b\le L^3$ 成立。逐模从 $\psi$ 去掉素数幂，总代价 $O(N^\sigma\sqrt X\log^2 X)=o_A(XL^{-A})$。在两端与分部求和的积分中逐 $t$ 应用同一 BV 界，取整和剔除 $r\mid N$ 的总代价 $O((1+L)N^\sigma)$ 也可吸收。这给出 (17)。BV 的平均变量一直是模数。目标 $N$ 始终固定。
2. **分块容斥。** 第 38–65 行的偶数截断给 $0\le I_i\le U_i,\ U_i-I_i\le D_i$。乘积逐因子替换的总误差至多 $\sum_i D_i\prod_{j\ne i}U_j$，下权可取负值。各块不交，故 $d\le z^{4K+4}=z^{132}$，$|\lambda_d^\pm|\ll1+\log\log(3z)$。形式乘积中 $g_\ell=1/(\ell-1)\le1/2$，每块 $\sum g_\ell\le6$ 由第 54 行的阶乘估计得到。于是 $V_i\ge e^{-12}$，$\mathbb E D_i\le6^{k_i}/k_i!$。取 $K=32$，相对截断误差的首项至多 $e^{12}(6e/64)^{64}<1.7\cdot10^{-33}$，后续之比至多 $36/(65\cdot66)$。两权的乘积均值满足 (18) 的相对误差 $10^{-3}$。独立性只用于求有限多项式的系数和。真实计数另由 (17) 控误。
3. **总质量及短模。** 第 64–76 行令 $Y=N^\beta,\ \beta=0.499$。在 $\eta\le1/(4000\cdot132)$ 时，$Yz^{132}\le N^{0.49925}<N^\sigma$。先用 (17)、(18) 数通过预筛的首端，再以 $\log v=L+O(1)$ 加权，全部质量为 $(1\pm0.001+o(1))HV$。此处 $bI_b\sim H/L$，$V\gg1/\log z$，因而计数绝对误差 $O(N/L^4)$ 足够。对 $q>z,\ q^j\le Y$，凡出现的模数 $h=dq^j$ 只有一个大于 $z$ 的素因子，恢复 $q$ 后 $j=v_q(h),\ d=h/q^j$ 唯一。已经合并的 $\lambda_d^+$ 可以有符号，每个 $h$ 的 BV 误差只乘一次 $bL\max|\lambda_d^+|$。主项可分离，(18) 及不限制素模的正和 $\log Y+O(1)$ 给短段上界 $((1+0.001)\beta+o(1))HV$。$q^j>Y,\ j\ge2$ 释放粗性条件后用 (8)，代入本段的 $Y$ 仍为 $o(HV)$。
4. **中段。** 第 78–93 行对 $Y<q\le x=N^{3/5},\ q\nmid Nb$ 取 $T=\lceil H/(bq)\rceil+2,\ R=\lfloor\sqrt T/L^2\rfloor$。一致有 $R\gg N^{1/5}/L^{7/2}>z$ 且 $R\ll N^{(1-\beta)/2}<q$。由 $r>R,\ \ell\nmid q$，每个 $\ell\le R$ 禁一个 $r=0$ 类。对 $\ell\in S$，$\ell\nmid b$，还禁一个 $m=0$ 类。二者重合将迫使 $\ell\mid br+qm=N$，与 $\ell\in S$ 矛盾。故 (15) 分母至少为 $V^{-1}(\log R-\log z-O(1))$。分子 $T+3R^2/2=T(1+O(L^{-4}))$，而 $2\log R=L-\log q+O(\log L)$。这给第 81 行的 $2+o(1)$ 和分母 $L-\log q-2\log z$，后者至少为 $(2/5-2\eta)L$。再对 $\sum_{q\le t}\log q/q$ 分部求和，正好扣去至多 (20) 的系数 $2\log((1-\beta-2\eta)/(2/5-2\eta))+o(1)$。
5. **$HV/30\le B_{b,z}\le2HV$。** 上界由总质量及非负性给出。下界把短段、中段、高次幂各扣一次。对 $\eta\le10^{-5}$，中段比值至多 $0.501/0.39998<e^{0.23}$。余量至少为 $(1-0.001-1.001\cdot0.499-0.46-o(1))HV=(0.039501-o(1))HV>HV/30$。见第 67、69–76、84–93 行。
6. **$N$ 的局部因子和最后一次扣除。** 第 95 行给全体奇素模的乘积 $(2e^{-\gamma}C_2+o(1))/\log z$，$C_2=\prod_{\ell>2}(1-(\ell-1)^{-2})\ge1/2$。剔除 $\ell\mid Nb$ 后乘以这些素模的 $F(\ell)$，遗漏的 $\ell>z$ 尾积对数至多 $O(\log(Nb)/(z\log z))=o_\eta(1)$。因此 $V\asymp F(Nb)/(\eta L)$，下界常数 $c_0=1/8$ 足够。对 $b=1$，$\mathfrak S(N)=2C_2F(N)$，甚至有 $V=(e^{-\gamma}+o_\eta(1))\mathfrak S(N)/(\eta L)$。这些相对估计覆盖有许多小素因子的 $N$。

   第 97–111 行只对可命中的 $m$ 用 (12a)，再放开互素限制求非负的上界。对固定 $\eta\le\delta\le2/5$，粗余因子的 $\sum F(m)/m$（含 $m=1$）至多为 $\prod_{z<\ell\le N^\delta}F(\ell)\le4\delta/\eta$，由 Mertens 比值和收敛尾积得到。取 $K_2=4\cdot10^4$，则

   $$
   \frac{U_{b,z}(N^{\delta_0})}{HV}
   \le \frac{K_2 NF(Nb)\delta_0}{L\eta}\frac{6\eta L}{c_0NF(Nb)}
   = 0.00192 < \frac1{60}.
   $$

   这里 $\delta_0=10^{-9}$。$\eta_0=10^{-10}$ 是同时满足 $\eta_0\le\delta_0,\ \eta_0\le10^{-5},\ 132\eta_0\le1/4000$ 及 $z<R$ 的充分选择。在 $q\asymp N^{3/5},\ b=1$ 的列上，实际 $R\asymp N^{1/5}/L^2$，所以把 $\eta$ 改为 $1/5$ 已超出此用法。由 $B_{b,z}\ge HV/30$ 扣除整个 $U_{b,z}(N^{\delta_0})$ 仍有 $HV/60$。每个素补数都通过预筛，故 $C_{b,z}=B_{b,z}-U_b(1)$ 包含这些保留项，并且 $C_{b,z}\le B_{b,z}$。在 $b=1$ 时每个命中 $p$ 的权在 $(3L/5,L]$ 中，除以相应的界即得主笔记第 25–32 行的上下计数。所有极限允许 $N_0$ 依赖固定的 $\eta$。

## 有限恒等式与循环性

恒等式稿第 5–18、48–50 行用 $N/(3b)>2$，使 $v=N-br$ 为奇数，且 $N/2<v\le2N/3$。素数幂 $\ell^j\mid v$ 与该整除列的同余完全等价，每个 $j$ 各扣一个 $\log\ell$，得 (1)。因 $x^2>2N/3$，一个 $v$ 至多贡献一个 $q>x$，且重数为 1。$(v,N)=(v,b)=1$ 由 $r\nmid N,\ (b,N)=1$ 得到。故 $v=mq$ 中的奇数 $m\ge3$ 与 (2) 的格双射，严格上界 $m<2N/(3x)$ 来自 $q>x$。奇合数的任何素因子都 $\le v/3\le2N/9$，素补数则 $>N/2>x$（$N\ge8$）。这也验证了 (3) 在两种截点顺序下都成立。

第 52–61 行的特征和展开后，在单位上求 $\sum_\chi\chi(-n)\overline{\chi(m)}$，所得为 $\varphi(N)1_{m\equiv-n\bmod N}$。两端都在闭窗 $I$ 时，和落在 $[2N/3,4N/3]$，其中唯一的 $N$ 的倍数是 $N$。$n=m=N/2$ 被单位条件排除。不同素数相加为 $N$ 时两者自动与 $N$ 互素。每个无序对有且仅有一个端点在 $J=[N/3,N/2)$，交换给两个有序项。因此能量恰为 $2\varphi(N)$ 乘非对角无序中心素数对数。

主笔记第 39–69 行对 (1) 逐项附加 $P^-(v)>z$。因 $q>x>z$，复合项的筛选等价于 $P^-(m)>z$。素补数 $v>N/2>x$ 全部保留。故

$$
B_{N,z}-C_{N,z}=\sum_{\substack{p\in\mathcal P_N\\N-p\ {\rm prime}}}\log(N-p).
$$

一对就贡献大于 $\log(N/2)$ 的权，空和精确为零。若只有一对，除以 $B_{N,z}\asymp HV$ 即为主笔记所写的比例 $\asymp\eta L^2/(\mathfrak S(N)N)$。**循环性检查通过。** 上述恒等式容许空和，两线性式筛对空集同样给上界，BV、BT、Mertens 与有限乘积均未输入逐点素数对下界。若把 $(*)$ 当作输入，才等于输入 E 本身。E 要求中心、非对角表示，强于允许任意位置和对角的逐点表示。

## 独立有限复算

独立程序以试除分解补数，又分别按补数侧的素数幂倍数、按 $m$ 枚举的素数乘积计数，用 $q^5>N^3$ 定截点。直接比较非负整数重数向量“总量 = 短列 + 真余因子格 + 素补数格”。另用 PARI/GP 枚举全部 Dirichlet 特征，在单位群指数对应的圆分环内精确算 (4) 左侧。复算入口为 `python3 -B experiments/R7-check/recompute.py` 和 `gp -fq experiments/R7-check/energy.gp`。[整数与有理数复算](/root/ai-workspace/article/goldbach/experiments/R7-check/recompute.py:45) · [圆分环复算](/root/ai-workspace/article/goldbach/experiments/R7-check/energy.gp:1)

- $8,10,\ldots,4096$ 共 **2045** 个偶数，未预筛及 $z=\min(7,\lfloor N^{3/5}\rfloor)$ 两套恒等式全部相等。大因子质量为正且中心配对为空恰有 **62、86**。$N=86$ 的补数按左端递增为 $57,55,49,45$，仅 $57=3\cdot19$ 过截点，$B=C=\log19$。[RESULTS.md 第 3–5、19 行](/root/ai-workspace/article/goldbach/experiments/T17-assault/RESULTS.md:5)
- 六组假端的 $b$ 依次为 $89,137,173,191,193,211$，分别在未预筛及 $z=13$ 下核过。84 组分母均通过有理数比较，比较对象是比 (15) 更强的截断调和下界 $\sum_{e\mid P,\,e\le R}u(e)H_{\lfloor R/e\rfloor}$。另验 $8\le N\le406$ 的 **200** 个偶数的特征能量，以及这 200 个偶数与 200 个孪生窗的全部整除列在删除前后的变化。[RESULTS.md 第 5–7 行](/root/ai-workspace/article/goldbach/experiments/T17-assault/RESULTS.md:7)

下表为独立输出。两列对数比值只在最后一步舍入，七行与原表逐格相同。[RESULTS.md 第 9–17 行](/root/ai-workspace/article/goldbach/experiments/T17-assault/RESULTS.md:9)

| $N$ | $B/H$ | $C/B$ | $z$ | 筛后 $m>1$ 个数 | 非对角无序中心对 |
|---:|---:|---:|---:|---:|---:|
| 86 | 0.205426 | 1.000000 | 7 | 0 | 0 |
| 10000 | 0.547753 | 0.677054 | 31 | 0 | 34 |
| 100000 | 0.513413 | 0.670663 | 31 | 45 | 257 |
| 510510 | 0.643983 | 0.307201 | 31 | 1234 | 3012 |
| 1000000 | 0.482017 | 0.720337 | 31 | 831 | 1693 |
| 1048576 | 0.439544 | 0.768674 | 31 | 625 | 1334 |
| 2000000 | 0.477398 | 0.731260 | 31 | 1721 | 3062 |

## 可升级为 `[本工程已证]`

- 恒等式稿 (1)–(4)，主笔记 $(*)$ 的差值公式及正差与 E 的逐点等价。
- 大素因子稿 (5) 及其不同真素数个数下界。小余因子稿 (10)、(11)、(12a) 的显式常数和 (13)。
- 分母稿 (15)。预筛稿 (16)–(20)，固定 $\eta$ 的 $V$ 与奇异级数比较，删尽 $m\le N^{10^{-9}}$ 后的 $HV/60$，以及 $b=1$ 的无权计数。
- 删列稿 (14)、删后 (5) 和 (10)、同 $b$ 的粗筛复合格保留、按目标选取的 Liouville 偶性加权模型的固定模数首项与零混合配对。相应的 $p+2$ 复合补数计数、删列恒等式也成立。

## 不可升级

- $(*)$ 的严格号、E 的逐点正性、预筛表中必有 $m=1$，以及由这些估计推出的逐点哥德巴赫或窗内孪生素数存在性。
- 该具体假权与 $\Lambda$ 有相同的全范围 I 型和，换用该假支撑仍有原尺度的无权个数，或真端表与假端表只差 $m=1$ 格。这些强读已有反例。
- 对仅由 I 型资料和 Liouville 支撑描述的一般 $\Lambda^\sharp$ 作相同转移。中段加权扣款和小余因子扣款尚缺输入。上述有限核对按章程保留为 `[数值证据]`。
