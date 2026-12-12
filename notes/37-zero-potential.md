# T27　稀疏和的零点位势

**[草稿，待独立审稿] 结构陈述成立。** 设 $\pi=1-\zeta$，$v(\pi)=1$，$\tau_\xi=\zeta^\xi-1$。本原 $f$ 的每个 Fourier 赋值都是同一组 $\lambda<M$ 个圆盘内根对该频率的贡献之和。一个同余类分成 $p$ 个子类后，只有根进入的子类才会超过该结点的一般值。下文给出全部形状的充要条件，包括哪些形状能由 $\mathcal O$ 系数实现。[树公式与逆构造](../proofs/T27-tree.md)

**[已证伪] “精确支撑极值等于最小距离的逆函数”的猜测。** $M=4$ 时，三个模 $2$ 非零系数使 $\bar F(1)=1$，故 $\Lambda_2(3)=0$，而距离公式给 $2$。距离控制“至多 $k$ 项”。**[草稿，待独立审稿]** “恰好 $k$ 项”的数字闭式见 §2。对每个 $p,a,k$，任意指定 $\Lambda_a(k)$ 个频率，都可使它们恰为全部真零点。[闭式与取等证明](../proofs/T27-weights.md)

**[草稿，待独立审稿] 与 Meshulam 的比较。** 只知道普通支撑至多 $k$ 时，此法得到循环群的**精确最优阶梯** $\theta(G,k)$。它总不低于 Meshulam 定理 1.2 的折线 $u(M,k)$。精确剩余支撑 $\bar k=k$ 还能在 $k$ 有多于一个非零 $p$ 进数字时严格提高这个阶梯。下文 §3 也给出对折线取整后仍严格的充要条件。[比较与两次重证](../proofs/T27-trials.md)

## 1　沿同余树读出每个赋值

**[草稿，待独立审稿]** 令 $F(X)=\sum_{x=0}^{M-1}f(x)X^x$，$g(T)=F(1+T)$，$\lambda=\operatorname{ord}_T\bar g$。Weierstrass 预备写 $g=UP$，$U$ 在开单位圆盘上取单位值，$P$ 是 $\lambda$ 次 distinguished 多项式。其根 $\rho_i$ 都满足 $v(\rho_i)>0$。记 $D(\xi,\xi)=\infty$，异点间记 $D(\xi,\eta)=p^{v_p(\xi-\eta)}$。于是
$$
 v(\widehat f(\xi))=\sum_i v(\tau_\xi-\rho_i),\qquad
 v(\tau_\xi-\tau_\eta)=D(\xi,\eta).
$$
给定频率 $\eta_\nu$ 和下述参数，**全部可能形状**由下式给出。
$$
 \boxed{\quad V(\xi)=\sum_\nu d_\nu\min\{t_\nu,D(\xi,\eta_\nu)\},\qquad
              d_\nu\ge1,\quad \sum_\nu d_\nu=\lambda<M.\quad}
$$
这里 $d_\nu$ 是整数，$\eta_\nu$ 是频率，$t_\nu$ 为正整数除以 $d_\nu$ 或为 $\infty$。若 $t_\nu=1,p,\ldots,p^{a-1}$ 中的一项，须有 $d_\nu\ge2$。每个不可约因子的共轭根可共选一个最近频率 $\eta_\nu$，得到该式。反过来，每个允许的求和项均有首一整多项式实现。在分支高度上，一个 $K=\mathbf Q_p(\zeta)$ 有理根一定会进入某一子球，因为这 $p$ 个方向取遍剩余域。次数 $d_\nu\ge2$ 时可用剩余域上的不可约多项式让根停在该高度。[充要条件的证明](../proofs/T27-tree.md)

**[草稿，待独立审稿]** 对 $v_p(\xi)=h<a$ 的一层，写 $R=p^h,\ s_i=v(\rho_i)$。层的一般值是 $b_h=\sum_i\min(R,s_i)$。只有 $s_i=R$ 的根会使某个非零首位类 $\xi\equiv t p^h\bmod p^{h+1}$ 超额。若该根满足 $v(\rho_i-\tau_\xi)>R$，则该类中**所有**频率都超额。因此精确的例外集是有此类根的子类之并，其大小至多为
$$
        p^{a-h-1}\min\bigl(p-1,\#\{i:s_i=R\}\bigr).
$$
零频率的值是 $\sum_i s_i$。若要在任意父类 $C\bmod p^h$ 继续细分，选 $c\in C$，以 $G_C=\sum_i\min(R,v(\rho_i-\tau_c))$ 为一般值。一个子类 $J$ 超额当且仅当它的开球 $v(z-\tau_j)>R,\ j\in J$ 有根。超额子类数至多为 $\min(p,\#\{i:v(\rho_i-\tau_c)\ge R\})$。每条边上赋值的增量，是该边各高度处根数的积分。平移 $g(\tau_c+T)$ 的 Newton 多边形给出这些计数，逐叶与整数 $j$ 比较即得模 $\pi^j$ 的零集。[分支公式 (3)–(6)](../proofs/T27-tree.md)

**[草稿，待独立审稿]** 对每个 $0\le h<a$，模 $\pi^{1+\lambda p^h}$ 为零的频率至多有 $p^{a-h-1}\min(\lambda,p^{h+1})$ 个，因为这样的叶要求某个根进入对应的开子球。取 $h=a-1$ 得至多 $\lambda$ 个。在给定 $\bar k=k$ 时，用 $\Lambda_a(k)$ 代入末层界两侧，计数上界仍能取等。[模幂计数](../proofs/T27-tree.md)

**[草稿，待独立审稿]** 一个可手算的例子是 $M=9,\ P(T)=(T-\tau_1)(T-\tau_4)$。在 $\xi\not\equiv1\bmod3$ 的六个叶上值为 $2$。模 $3$ 的类 $1$ 上，一般值升到 $6$，在 $7$ 取到，在 $1,4$ 为 $\infty$。一般值取到与否取决于有没有空子球。若 $a\ge2$，在根结点的每个子球各放一个频率根，就有 $\lambda=p$ 而全局最小值严格大于 $p$。

**[草稿，待独立审稿] 对 notes/36 §2 的核对。** $a=1$ 时 $\lambda\le\bar k-1<p$，因为特征 $p$ 下前 $\bar k$ 个 Euler 矩构成可逆 Vandermonde。此时必留一个空叶球，故
$$
 n_0=\min_\xi v(\widehat f(\xi))=\sum_i\min(1,s_i)\le\lambda,\qquad
 \#\{\xi:v(\widehat f(\xi))>n_0\}\le\#\{i:s_i\ge1\}\le\min(n_0,\lambda).
$$
因此任取 $\lambda+1$ 个频率必遇到最小值。原草稿在给定整系数域上的四条均通过此次推导。要覆盖 Tao 的任意复系数，还须将支持窗和零点窗上的非零解下降到分圆数域，再作本原化。[素数阶核对](../proofs/T27-tree.md) · [复系数换域](../proofs/T27-trials.md)

## 2　精确剩余支撑的数字闭式

**[草稿，待独立审稿]** 本节 $k=|\operatorname{supp}\bar f|$。$p=2$ 有简式
$$
             \boxed{\Lambda_a(k)=2^a-2^{a-v_2(k)}.}
$$
任意 $p$ 的 $k=M$ 给 $M-1$。奇素数且 $k<M$ 时，按下列三行从最高位写出 $\Lambda_a(k)$ 的 $a$ 个 $p$ 进数字。

1. 写 $s=v_p(k)$ 个数字 $p-1$。令 $A=a-s,\ u=k/p^s,\ n=p^A$，$r_j$ 是 $(-1)^j u\bmod p$ 在 $1,\ldots,p-1$ 中的代表，$H=\min(n-u,\lfloor u/(p-1)\rfloor)$。
2. 写 $L$ 个数字 $p-2$，其中
   $$
   L=\max\bigl(\{0\}\cup\{1\le j\le A:(p-1)^{j-1}r_j\le H,\ r_j\le p^{A-j}\}\bigr).
   $$
   写满 $a$ 位即结束。
3. 若还有空位，令 $K=u$（$L=0$）或 $K=\min(p^{A-L},\lfloor H/(p-1)^{L-1}\rfloor)$（$L>0$），$m=1+\lfloor(K-r_L)/p\rfloor,\ d=p-r_L$。余下数字依次为 $p-1-\lceil d/m\rceil,\ m-1,\ 0,\ldots,0$，只写到第 $a$ 位。

例如 $M=27$ 时 $k=8$ 给 $111_3=13$，$k=26$ 给 $100_3=9$。数字的来源是把系数按 $x=r+t p^{a-1}$ 分列。最高位为 $p-1$ 时，每个非零列的 $p$ 项全非零。最高位为 $p-2$ 时，首系数非零的列恰缺一项，其余非零列全满。这给出了式中交替的余数 $r_j$。剩余情形由最轻列的重量决定，至多还出现两个非零数字。[完整证明及固定 $(k,\lambda)$ 的可行判据](../proofs/T27-weights.md)

**[已知定理+出处]** 对 $i=\sum i_\nu p^\nu$，固定重数恰为 $i$ 的最小重量是 $w(i)=\prod_\nu(i_\nu+1)$，整码的最小距离为 $d_i=\min_{i\le j<M} w(j)$。**[草稿，待独立审稿]** 故 $\max\{i:d_i\le k\}=\max_{h\le k}\Lambda_a(h)$，它与 $\Lambda_a(k)$ 相等当且仅当 $k$ 的 $p$ 进展开恰有一个非零数字。给定一个恰重的极值字 $\bar F=(X-1)^\lambda\bar H$，可把重因子提升为任意 $\lambda$ 个不同的 $X-\zeta^\xi$ 的积，而 $H(\zeta^\xi)$ 始终为单位。这证明了开头所述的逐格紧性。[Massey–Costello–Justesen，原文](https://www.isiweb.ee.ethz.ch/archive/massey_pub/pdf/BI419.pdf) · [Castagnoli 等，原文](https://www.isiweb.ee.ethz.ch/archive/massey_pub/pdf/BI433.pdf) · [取等构造](../proofs/T27-weights.md)

## 3　普通支撑下界与试运行

**[草稿，待独立审稿]** 此处只给普通支撑预算 $k$。$k<M$ 时唯一写 $p^j\le k<p^{j+1}$，$k=c p^j+r,\ 0\le r<p^j$，令 $m=p^{a-j-1}$。由计根和码距包络得到
$$
 B(k)=(p+1-c)m=\theta(\mathbf Z/M,k),\qquad
 B(k)-u(M,k)=\frac{mr}{p^j}.
$$
达到 $B(k)$ 的函数可取普通支撑恰为 $c p^j$。与未取整折线比较，$r>0$ 就严格较强。与整数界 $\lceil u\rceil$ 比较，严格较强当且仅当 $mr\ge p^j$。$k=M$ 全部取 $1$。若给的是**精确剩余支撑** $k$，则 $r>0$ 时 $M-\Lambda_a(k)\ge B(k)+1$，$r=0$ 时三者相等。[全部参数的证明与普通支撑取等构造](../proofs/T27-trials.md)

**[草稿，待独立审稿]** 按一次代数变换、估计或逻辑归结计一步，并计入复系数换域，Tao 下界为本文 6 步、原文 6 步，**无压缩力**。Meshulam 在 $a\ge2$ 的循环素数幂下界为本文 9 步、原文专化 8 步，**无压缩力**。后一比较把原文数值命题也专化到相邻 $p$ 幂。两条路线在相同的支撑预算上完成计算。[逐步对照表](../proofs/T27-trials.md) · [Tao 原文](https://arxiv.org/pdf/math/0308286) · [Meshulam 原文](https://arxiv.org/pdf/math/0312407)

## 4　先行工作与实测

| 已核材料 | 核到的内容 |
|---|---|
| **[已知定理+出处]** Stevenhagen–Lenstra，原文，期刊 pp. 28–29 | 他们叙述 Chebotarëv 换到分圆局部域、按列作二项展开，用两个 Vandermonde 算子式首项。该证明直接给子式赋值。[作者稿 pp. 5–6](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf#page=5) |
| **[已知定理+出处]** Frenkel 与 Evra–Kowalski–Lubotzky，均为原文 | Frenkel 将不同单位根的线性因子约化为同一重根。后者命题 4.4、引理 4.5、定理 4.6 已使用同特征的重数界及特化。[Frenkel](https://arxiv.org/pdf/math/0312398) · [Evra–Kowalski–Lubotzky](https://arxiv.org/pdf/1703.01080#page=9) |
| **[已知定理+出处]** Feng–Hollmann–Xiang 与 Borello–Solé，均为原文 | 前者用真零集的 shift bound，后者在 $(n,q)=1$ 的 Mattson–Solomon 变换上用 BCH 界。正文给出了各自所需的系数域假设。[Feng–Hollmann–Xiang](https://arxiv.org/pdf/1804.00367) · [Borello–Solé](https://arxiv.org/pdf/2007.04159) |
| **[已知定理+出处]** Kriz–Nordentoft 与 Zúñiga-Galindo，均为原文 | 前者 §2 用 Amice 变换、预备定理计算有限阶特征值的赋值，命题 2.7 比较有限群 Fourier 系数的赋值。后者以根的同余树和路径重数统计模 $p^j$ 的解。[Kriz–Nordentoft](https://arxiv.org/pdf/2310.20678#page=7) · [Zúñiga-Galindo](https://arxiv.org/pdf/math/0204360#page=7) |
| **[已知定理+出处]** Delvaux–Van Barel 与 Pan–Bao–Lin–Liu，均核作者正文 | 前者定理 10 给出循环素数幂的普通支撑阶梯。后者 §3 按精确重量和线性复杂度研究二元周期序列，复杂度在这里等于 $2^a-\lambda$。[Delvaux–Van Barel](https://www.academia.edu/50129059/Rank_deficient_submatrices_of_Fourier_matrices) · [Pan–Bao–Lin–Liu](https://freedisciplina.github.io/publications/2016.ICICS_The%20Linear%20Complexity%20and%202-Error%20Linear%20Complexity%20Distribution%20of%202%5En-Periodic%20Binary%20Sequences%20with%20Fixed%20Hamming%20Weight.pdf#page=4) |

在所核材料中，查不到把固定 $p^a$ 上逐频率的模 $\pi^j$ 零集、分支例外数和精确剩余支撑的极值合在一起的陈述。Monsky 的相关总赋值公式只核到后人复述。逐文出处与核查范围见专页。[文献核对](../proofs/T27-literature.md)

**[数值证据]** $M=4,8,9$ 分别穷举 $15,255,19{,}682$ 个非零剩余字及其规范提升。$M=25,27$ 对全部 $k$ 分层抽样，另用分列法算全体可行 $(\lambda,k)$。五个模数共核对 $21{,}290$ 次本原输入的 $203{,}996$ 个 Fourier 值，包含 $3{,}636$ 个精确零。所有 73 个 $(M,k)$ 都实测达到 $\Lambda_a(k)$，零点位置逐个吻合。全部判零、赋值和 Newton 斜率使用精确算术。[实验、种子与复算方法](../experiments/T27-zero-potential/RESULTS.md)

## 状态更新（2026-12-11 第 14 轮，据 R11 审稿 codex-tasks/R11-report.md）

R11 通过的条目升级为 `[本工程已证]`：T27 的树形状充要条件、恰重闭式、重量递推、零点构造、普通支撑阶梯及两次下界重证（proofs/T27-*.md）；T26 命题 1、3、4。其中与文献重合的部分（Delvaux–Van Barel 的阶梯、Künzer–Weber 的初等因子、Lam–Leung 的消失判据）仍按已知定理记出处。稿中已自行否定的两项（用最小码距反推恰重极值；把普通支撑直接代入剩余恰重界）R11 确认为错误，保持否定。
