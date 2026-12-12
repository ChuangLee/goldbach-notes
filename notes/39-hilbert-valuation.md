# 39 · Fourier 子式的赋值需要整数评价子式与两组点的相对位置

**[已证伪] H(a) 的全称下界失效。** 在 $\mathbf F_2^6$ 的一个 36 阶子式上，

$$
               w(R)=80,\qquad w(S)=78,\qquad v_\pi(D_{R,S})=79 .
$$

[草稿，待独立审稿] 对每个固定素数都有反例，而且 $w(R)-v_\pi(D_{R,S})$ 可以任意大。原下界在 $k\le p$ 的范围内成立，并有显式的双侧 Hilbert 配对判定取等。固定一侧时可求出**所能保证的最大下界**。给定两侧后，**每一层赋值和真零**都由内积总和的带符号匹配数决定。[反例的手算证明](../proofs/T28-counterexample.md) · [单侧权重证明](../proofs/T28-hilbert-filtration.md) · [逐层公式证明](../proofs/T28-matching-layers.md)

| 分项 | 结论 | 级别 |
|---|---|---|
| (a) | 设 $\tau_X=\min\{m:h_X(m)=k\}$。若较大权重的一侧有 $\tau_X\le p$，则 $v\ge W=\max(w(R),w(S))$。全体点集上的最优单侧权重见下式 $u(X)$。 | 局部成立与修正式 [草稿，待独立审稿]。全称 H(a) [已证伪] |
| (b) | 若较大权重的一侧有 $\tau_X\le p-1$，则 $v=W\iff C_W\ne0$。一般在最优界处用 $L_X(Y)$。若要判定原数值 $W$ 是否恰好取到，用 $Q_W$。 | [草稿，待独立审稿] |
| (c) | 各匹配的内积总和分布给出全部更高层的有限整数公式。即使两侧 Hilbert 函数分别完全相同，赋值也可为 $2,3,\infty$。 | [草稿，待独立审稿] |
| (d) | 对 $k\ge2$，子式为零当且仅当每个内积总和类中的偶匹配与奇匹配等数。若行点构成完整仿射子空间，还等价于有两列在其方向子空间上给出相同的限制字符。 | [草稿，待独立审稿] |

## 1　固定行集，哪些列点达到最小赋值　[草稿，待独立审稿]

设 $D_{R,S}=\det(\zeta^{r\cdot s})$，$e=p-1,\ \lambda=\zeta-1=-\pi$。取 $v(0)=\infty$，所有首项都用 $\lambda$ 归一化。有限域点的每个坐标取 $0,\ldots,p-1$ 中的代表。设 $\mathcal A=\{0,\ldots,p-1\}^d$，对 $I\subset\mathcal A,\ \#I=k$ 记

$$
 b(I)=\sum_{\alpha\in I}|\alpha|,\qquad
 N_X(I)=\det\left(\prod_{\ell=1}^d\binom{x_\ell}{\alpha_\ell}\right)_{x\in X,\alpha\in I}
 \ \in\mathbf Z,\qquad
 V_X(I)=(x^\alpha)_{x\in X,\alpha\in I}\ \text{在 }\mathbf F_p\text{ 上}.
$$

给列固定任意次序，两边的行列式使用同一次序。最优单侧界为

$$
 \boxed{\quad u(X)=\min_I\{b(I)+e\,v_p(N_X(I))\}
                  =\min_{\#Y=k}v(D_{X,Y}).\quad}
$$

于是 $v(D_{R,S})\ge U=\max(u(R),u(S))$。从达到最大值的一侧取 $X$，另一侧为 $Y$，写 $q_I=v_p(N_X(I))$，略去零子式。首项为

$$
 L_X(Y)=\sum_{b(I)+e q_I=u(X)}
          (-1)^{q_I}\overline{N_X(I)/p^{q_I}}\,\det V_Y(I)
       =\overline{D_{R,S}/\lambda^U}.
$$

故 $v=U\iff L_X(Y)\ne0$。在实验中可用消元计算这些多项式，无须枚举全部 $I$。

证明的关键是逐坐标展开 $(1+\lambda z(s_\ell))^{r_\ell}$，其中 $z(t)=(\zeta^t-1)/\lambda\equiv t\bmod\lambda$。整个行块分解成整数二项式评价矩阵、权为 $\lambda^{|\alpha|}$ 的对角矩阵、一个在局部整数环上可逆的全网格评价矩阵。右乘可逆矩阵保持满阶子式理想，求最小值就得到 $u(X)$。模 $\lambda$ 约化时，$p/\lambda^{p-1}\equiv-1$ 给出式中的符号。虽然 $N_X(I)$ 用了规范坐标，最优值本身可由 Fourier 子式的最小值刻画，因而仿射不变。[分解 (6) 与首项消元](../proofs/T28-hilbert-filtration.md)

## 2　Hilbert 函数能读到哪一层　[草稿，待独立审稿]

$h_X$ 用 $\mathbf F_p$ 上的秩。每个变量的指数可取 $<p$，总次数可高至 $d(p-1)$。用 $x_j^p=x_j$ 约化不增加总次数。按次数选基得到 $w(X)=\min_{\det V_X(I)\ne0}b(I)=\sum_{m\ge0}(k-h_X(m))$。无条件地，

$$
 \sum_{m=0}^{p-1}(k-h_X(m))\ \le\ u(X)\ \le\ w(X).
$$

若模 $p$ 某组列亏秩 $t$，整数子式至少支付 $t(p-1)$ 的额外成本。若 $\tau_X\le p$，这足以补回用独立评价列替换亏秩列所需的次数，故 $u(X)=w(X)$。若 $\tau_X\le p-1$，成本在亏秩情形下严格超过 $w(X)$。较大权重的一侧满足后一个条件时，

$$
 C_W(R,S)=
 \sum_{\substack{\#I=k,\ I\subset\mathcal A\\ b(I)=W}}
 \frac{\det V_R(I)\det V_S(I)}{\prod_{\alpha\in I}\alpha!},
 \qquad v=W\iff C_W(R,S)\ne0 .
$$

此处 $\alpha!=\prod_\ell\alpha_\ell!$ 总是单位。由点分离多项式得 $\tau_X\le k-1$，因此 $k\le p$ 可以直接使用。条件与 $W$ 是否跨过 $p-1$ 无关。固定这样的行集，至少存在一组列点达到行集的权重，具体列集由配对判定。[次数截断、取等条件与证明](../proofs/T28-hilbert-filtration.md)

[已知定理+出处] $d=1$ 时 $C_W=V(R)V(S)/\prod_{j=0}^{k-1}j!$ 在 $\mathbf F_p$ 中非零，$v=\binom{k}{2}$。Stevenhagen–Lenstra, *Chebotarëv and his density theorem* (1996)，作者稿 pp. 5–6，核到原文的赋值等式。[作者稿](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf)

[草稿，待独立审稿] 两个边界例子说明为什么要保留整数整除次数。

- 在 $\mathbf F_2^3$，$R$ 取偶校验平面，$S=\{0,e_1,e_2,e_3\}$。此时 $v=W=4$，纯配对 $C_4=0$。实际首项来自权重 3、整数行列式为 $\pm2$ 的四列。这是 $\tau_R=p$ 的情形。[四阶手算](../proofs/T28-matching-layers.md)
- 在 36 点反例中，把六个布尔坐标分作三个坐标对，行点要求恰有零对或两对全为 1。列集取证明中对取子集封闭的 36 个支撑。三个“整对”单项式在三个额外点组上给出 $J-I$。它的整数行列式为 2，模 2 少一个方向。该方向到四次才由普通多项式补回，但 Fourier 子式只需支付一个 $v_2(2)$。更一般地，用 $p+1$ 个大小为 $t$ 的块，得到 $w(R)-v=t-(p-1)$。同一构造还有 Hilbert 函数相同而最优单侧界不同的两组行点。[块消元及任意素数的构造](../proofs/T28-counterexample.md)

## 3　两侧都固定时的精确值与真零　[草稿，待独立审稿]

设 $n_j$ 为满足 $\sum_i r_i\cdot s_{\sigma(i)}=j\in\mathbf F_p$ 的偶排列数减去奇排列数。只需 $p$ 个整数计数。置

$$
 b_i=\sum_{j=i}^{p-2}\binom ji(n_j-n_{p-1}),\qquad
 \boxed{\quad v(D_{R,S})=\min_{0\le i<p-1}\big(i+(p-1)v_p(b_i)\big).\quad}
$$

因为 $D=\sum_j n_j\zeta^j=\sum_{i=0}^{p-2}b_i\lambda^i$，余下的 $p-1$ 项赋值落在不同的模 $p-1$ 类中，最小项无从抵消。所有 $b_i=0$ 等价于所有 $n_j$ 相等。$k\ge2$ 又有 $\sum n_j=0$，故等价于每个 $n_j=0$。空子式为 1。

具体地，$d_{i+eq}=\lfloor b_i/p^q\rfloor\bmod p$（$0\le i<e$）。第一非零位的位置就是 $v$。若已知首层消失，看下一位即可继续判定 $v=U+1$ 或 $v>U+1$。对原题的 $W$，无需预设它是下界，也能使用

$$
 Q_W=(-1)^{\lfloor W/e\rfloor}d_W\prod_{n=0}^{W-1}(1-d_n^{p-1}),
 \qquad v=W\iff Q_W\ne0\quad\text{于 }\mathbf F_p .
$$

相对位置可以单独决定有限跳阶或真零。取 $R=(0,e_1,e_2)\subset\mathbf F_p^3,\ p\ge3$。列集依次取 $R$、$\{(t,2t,t^2):t=0,1,2\}$、$\{(t,0,t^2):t=0,1,2\}$。三组列与行都有 $h=(1,3,3,\ldots)$，第一种留下 $\lambda I_2$，第二种是一维三阶 Vandermonde，第三种有相同行，因此实际赋值依次是 $2,3,\infty$。[逐层证明与陪集非零时的精确值](../proofs/T28-matching-layers.md)

## 4　引理 T 与两组点的平坦极限

[草稿，待独立审稿] 独立检查引理 T 的形式复合、负指数、整性、收敛求值和首项单位判定，未发现漏洞。对整数提升，在特征零的 $[t^n]\det(\exp(t\,\tilde r\cdot\tilde s))$ 正是总权 $n$ 的两侧单项式子式乘积除以阶乘的和，指标遍历 $\mathbf N^d$。这个层和由方阵的两组点共同决定。一个改动单个坐标提升的例子把 $(g,d_g)=(3,2)$ 改成 $(2,2p)$，实际赋值同为 3。形式复合是在代入 $\pi$ 之前完成的。[独立核对与两点集展开 (1)](../proofs/T28-hilbert-filtration.md)

| 文献与核查级别 | 与本问题的关系 |
|---|---|
| [已知定理+出处] Schaback, *Multivariate interpolation by polynomials and radial basis functions*, Constructive Approximation 21 (2005), 293–317，**原文，作者稿** | §2 明确定义独立有序点集 $X,Y$ 的 $A_{c,X,Y}$，式 (3) 展开其行列式，§3 给出系数。§7 将高斯核分解为左右单点因子与 $\exp(2c\,x\cdot y)$。因此两组点的实平坦展开已有，代入高斯即可转到本题的双线性核。这是对该分解的直接应用。本文的有限域取等量与整数进位另由上文证明。[作者稿](https://num.math.uni-goettingen.de/schaback/research/papers/MIbPaRBF.pdf) |
| [已知定理+出处] Lee–Micchelli, *On collocation matrices for interpolation and approximation*, J. Approx. Theory 174 (2013), 148–181，**期刊摘要，推论 2.9 到复述** | 摘要讨论配置矩阵列向同一向量合并的渐近。Barthelmé–Usevich 在定理 4.1 后明确将其一维行列式展开归于该文推论 2.9。未核该推论全文的点集和维数假设。[期刊摘要](https://www.sciencedirect.com/science/article/pii/S0021904513001160) · [复述原文](https://arxiv.org/abs/1910.14067) |
| [已知定理+出处] Lee–Micchelli–Yoon, *A study on multivariate interpolation by increasingly flat kernel functions*, J. Math. Anal. Appl. 427 (2015), 74–87，**摘要** | 作者摘要确认多变量平坦插值涵盖有限函数族的配置矩阵和核的 Fredholm 矩阵，结论涉及 Lagrange 函数收敛。未核正文中对任意退化的两组点是否给出同一首项公式。[作者所在大学的摘要](https://pure.ewha.ac.kr/en/publications/a-study-on-multivariate-interpolation-by-increasingly-flat-kernel/) |
| [已知定理+出处] Barthelmé–Usevich, *Spectral properties of kernel matrices in the flat limit*，**原文文本抽取，定理 4.1、6.1、6.2** | 6.1 给一组点、两变量同时缩放时的行列式展开。所列主系数可能为零。6.2 在对称半正定、解析等假设下研究特征值。指数核中 $\exp((\delta x)\cdot(\delta y))=\exp(\delta^2 x\cdot y)$，用这里的 $t$ 计阶时有 $t=\delta^2$。[本地原文抽取](../refs/barthelme-usevich-1910.14067.txt) |

## 5　试运行与数值

[已知定理+出处] 试运行取仿射子空间陪集造成零子式的经典事实。Krahmer–Pfander–Rashkov 作者稿 §3 及命题 4.7 的 Fourier 块论证核到原文。[作者稿](https://num.math.uni-goettingen.de/~f.krahmer/KraPfaRa08.pdf)

[草稿，待独立审稿] 原证明的两列成比例计算用 2 步。匹配公式需要验证交换保持内积总和、在每一类里配对反号、调用零判据，共 3 步。**无压缩力**。[逐步对照](../proofs/T28-matching-layers.md)

[数值证据] 9,216 对逐点精确比较，匹配公式与独立的分圆域范数在赋值和单位剩余类上差异均为 0。二维、三维覆盖 $p=3,5,7,11$，另有二元三维与六维的指定见证。有限赋值至少 $p-1$ 的有 6,575 对，真正的零子式有 2,176 对。抽样含两侧同时退化与完整的 $\mathbf F_3^2$ 三点集对穷举。二维、三维样本未否定 H(a)，这个观察只及于已测样本。[实验分层、逐例数据与程序](../experiments/T28-hilbert-valuation/RESULTS.md)
