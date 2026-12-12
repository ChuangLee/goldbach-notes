# T27　普通支撑的最优阶梯、Meshulam 折线与两次重证

**[已知定理+出处]** Meshulam 的 $\theta(G,k)$ 是对所有普通支撑**至多** $k$ 的非零复函数取的最小 Fourier 支撑。其定理 1.2 给出显式折线 $u(M,k)$ 并证明 $\theta(G,k)\ge u(M,k)$。对循环素数幂群，Delvaux–Van Barel 给出了 $\theta$ 的精确阶梯。以下区分这两个数。Tao 的变换含 $1/p$，Meshulam 的字符有负号，这些约定均保持支撑大小。[Meshulam，原文定理 1.2 及其后定义](https://arxiv.org/pdf/math/0312407) · [Delvaux–Van Barel，作者稿定理 10](https://www.academia.edu/50129059/Rank_deficient_submatrices_of_Fourier_matrices) · [Tao，原文定理 1.1](https://arxiv.org/pdf/math/0308286)

## 1　两个支撑参数与所有参数的强弱比较

**[草稿，待独立审稿]** 记 $B(k)=M-L_a(k)$，其中 $L_a(k)=\max_{e\le k}\Lambda_a(e)$。对本原整系数 $f$，写 $\bar k=|\operatorname{supp}\bar f|$，$k=|\operatorname{supp}f|$。由树上的根数及重量公式，
$$
 |\operatorname{supp}\widehat f|\ge M-\Lambda_a(\bar k)
      \ \ge B(\bar k)\ \ge B(k).
$$
第一个数在给定 $\bar k$ 时总可达。只给普通支撑大小时，保留单调的 $B(k)$。例如 $M=4$，$F(X)=(X-1)(X-\zeta)$ 有三个非零系数，其中恰有两个是单位，并有两个 Fourier 真零点。把普通 $3$ 直接代入恰重的 $M-\Lambda_2(3)=4$ 会给出错误的谱支撑下界。[真零点的构造与两种极值](T27-weights.md)

若 $k<M$，写
$$
   p^j\le k<p^{j+1},\qquad k=c p^j+r,\qquad 0\le r<p^j,\qquad m=p^{a-j-1}.
$$
$k$ 在相邻因子 $p^j,p^{j+1}$ 间，故
$$
 \begin{split}
 B(k)&=m(p+1-c),\\
 u(M,k)&=\frac{M}{p^j p^{j+1}}(p^j+p^{j+1}-k)
          =B(k)-\frac{mr}{p^j},\\
 B(k)-\lceil u(M,k)\rceil&=\left\lfloor\frac{mr}{p^j}\right\rfloor .
 \end{split}                                                                    \tag{1}
$$
当 $k=M$，各界均为 $1$。这给出以下完整分类。

| 给定的参数 | 与 Meshulam 下界的关系 |
|---|---|
| 普通支撑预算 $k$，比较实数折线 $u$ | $r=0$ 时相同，$r>0$ 时阶梯严格较强。 |
| 普通支撑预算 $k$，比较实际的整数下界 $\lceil u\rceil$ | $mr<p^j$ 时相同，$mr\ge p^j$ 时阶梯严格较强。 |
| 模 $\pi$ 的支撑**恰为** $k$，数值上用同一 $k$ 比较 | $r=0$ 时 $M-\Lambda_a(k)=B(k)=u$。$r>0$ 时 $M-\Lambda_a(k)\ge B(k)+1>\lceil u\rceil$，因为达到 $L_a(k)$ 要求 $p^j\mid k$。 |
| 普通支撑预算 $k$，比较原文定义的 $\theta(G,k)$ | 对每个 $k$ 都有 $B(k)=\theta(G,k)$。上界见下方构造，复系数下界见 §2–3。 |

**[草稿，待独立审稿]** 构造达到 $B(k)$ 的普通函数。令 $\omega=\zeta^{p^{a-1}}$ 为 $p$ 次本原根，记 $m=p^{a-j-1}$，取
$$
 F(X)=\left(\sum_{b=0}^{p^j-1}X^{bpm}\right)
                \prod_{\ell=1}^{c-1}(X^m-\omega^\ell).
$$
右边的乘积模 $\pi$ 为 $(X^m-1)^{c-1}$，恰有 $c$ 项。左因子平移出互不相交的支撑，次数仍 $<M$。普通与剩余支撑都恰为 $c p^j\le k$。在 $\zeta^\xi$ 上，左因子恰在 $p^j\mid\xi$ 时非零。写 $\xi=p^jt$，右因子再去掉 $t\bmod p$ 中的 $c-1$ 个类，故余下 $m(p+1-c)=B(k)$ 个频率。同一多项式可在复分圆域中求值。$k=M$ 用常函数。这个构造在每个阶梯的左端取等，足够确定 $\theta(G,k)$。

## 2　Tao 定理 1.1 的下界方向

**[草稿，待独立审稿]** 对复函数的换域步骤两次试运行共用。设 $S=\operatorname{supp}f$、$Z=\{\xi:\widehat f(\xi)=0\}$。矩阵 $(\zeta^{\xi x})_{\xi\in Z,x\in S}$ 的元素属于抽象分圆数域。在复数域上有非零右核，故按子式判秩，在该数域也有非零右核。选数域解，令数域的本原根映到指定的局部本原根而嵌入 $K$，再除以一个赋值最小的非零坐标，得本原向量 $f_0$。其支撑包含于 $S$，其 Fourier 零集包含 $Z$。这也涵盖原来的系数超越、$Z$ 为空或解的部分坐标变成零的情况。

对 $M=p$，令 $\lambda=i(\bar F_0)$。每个 $\xi\in Z$ 都耗用一个互异的圆盘内根，故 $|Z|\le\lambda$。Euler 矩的 Vandermonde 界给 $\lambda\le|\operatorname{supp}\bar f_0|-1\le |S|-1$。移项即 $|S|+|\operatorname{supp}\widehat f|\ge p+1$。[素数阶引理和根的计数](T27-tree.md)

**步数。** 以一个代数变换、一次估计或一次逻辑归结为一步。共用的线性代数、有限域算术和通用预备定理作为可调用事实，列出专用于目标的中间步骤。Tao 的强于本目标的支撑实现方向不计入。

| 步 | 本文路线 | Tao 原文，引理 1.2、1.3，推论 1.4，定理 1.1 |
|---|---|---|
| 1 | 从复 Fourier 核下降到分圆数域的核并嵌入 $K$。 | 用 $\Phi_p$ 证明单位根处的整系数关系特化到 $1$ 后被 $p$ 整除。 |
| 2 | 在支持窗内除去共同的最低赋值，保留本原解。 | 将形式交错行列式分解为 Vandermonde 与整系数商。 |
| 3 | 用预备定理取出次数 $\lambda$ 的圆盘内因子。 | 用多项 Euler 微分和 Leibniz 法则在全 $1$ 点得到阶乘乘积乘商值。 |
| 4 | 频率互异，真零点数至多为因子次数。 | 对原行列式作相同微分，得到列指数的 Vandermonde，模 $p$ 非零。 |
| 5 | 对剩余支撑大小 $k_0$ 用前 $k_0$ 个 Euler 矩，得 $\lambda<k_0$。 | 用特化和互异单位根推出方块可逆，等势限制是同构。 |
| 6 | 用 $\lvert Z\rvert\le \lvert S\rvert-1$ 得下界。 | 如有 $\lvert S\rvert$ 个零频率，选为等势限制，非零核与同构矛盾。 |

本文 6 步，原文 6 步，**无压缩力**。Frenkel 本人已有把互异根的线性因子整除后再约化的证明，只数真零点时可直接使用这个步骤。[Tao 原文，pp. 3–5](https://arxiv.org/pdf/math/0308286) · [Frenkel 原文，pp. 2–3](https://arxiv.org/pdf/math/0312398)

## 3　Meshulam 定理 1.2 的循环素数幂情形

**[草稿，待独立审稿]** 对 §2 的 $f_0$ 写 $\lambda=\sum \lambda_\nu p^\nu$。逐层按 $x=r+t p^{a-1}$ 分列，对每列使用素数阶界，得到 $\prod_\nu(\lambda_\nu+1)\le|\operatorname{supp}\bar f_0|\le |S|$。在这个重量预算下最大化 $\lambda$，得到 (1) 的阶梯。于是
$$
        M-|Z|\ \ge M-\lambda\ \ge B(|S|)\ \ge u(M,|S|).
$$
这已对任意复系数成立。这里仅需恰重极值的单调包络。[分列证明与预算极值](T27-weights.md)

为在同一群上比较原证明，取 $|H|=p$，商群阶 $q=M/p$。Meshulam 先按陪集分组 Fourier 和。若输入支撑遇到 $t$ 个陪集，选其中支撑最小者，其大小 $s$ 满足 $st\le k$。对在此陪集上给出非零变换值的 $H$-字符 $\eta$，商群上的函数 $F_\eta$ 非零，支撑至多 $t$。$\widehat F_\eta$ 恰是 $\widehat f$ 在延拓 $\eta$ 的字符上的限制，各限制不交。故谱支撑至少为 $\theta(H,s)\theta(G/H,t)$。

原文命题 1.4 的算术在此可直接核对。$a\ge2$ 时取 $t=p^j x,\ 1\le x\le p,\ 0\le j\le a-2$。差 $u(p,s)u(q,t)-u(M,st)$ 除以 $q/p^{j+1}$，在 $sx\le p$ 时为 $(p+1)(s-1)(x-1)$，在 $sx\ge p$ 时为 $(p+1)(p-s)(p-x)/p$。二者非负。对 $a$ 归纳并用 $u$ 单调，即得原界。

| 步 | 本文路线 | Meshulam 原文在 $\lvert H\rvert=p$ 的专化 |
|---|---|---|
| 1 | 降下复 Fourier 核，嵌入局部域。 | 用 Tao 作素数阶基例，选子群 $H$。 |
| 2 | 取本原整解，使剩余支撑至多 $k$。 | 数活动陪集 $t$，取最轻者给 $st\le k$。 |
| 3 | 用预备定理抽出次数 $\lambda$ 的因子。 | 延拓 $H$-字符，按陪集求和得到商群变换的限制恒等式。 |
| 4 | 互异频率给 $\lvert Z\rvert\le\lambda$。 | 在最轻陪集用素数阶界，数到至少 $\theta(H,s)$ 个有效字符。 |
| 5 | 特征 $p$ 分列得到 $\lambda=bq+i(H_b)$。 | 在每个有效字符的商群函数上用归纳界。 |
| 6 | 每个首系数非零的列至少重 $b+1$。 | 加总不交的限制，得子群与商群两个界的乘积。 |
| 7 | 按位归纳得到重量乘积下界。 | 在相邻 $p$ 幂区间上验证命题 1.4 的乘积不等式。 |
| 8 | 按最高位优先最大化 $\lambda$，得到阶梯 $B$。 | 用 $st\le k$ 和单调性完成归纳。 |
| 9 | 用 (1) 从阶梯得到相邻因子的折线。 |  |

按与 §2 相同的口径，$a\ge2$ 时本文 9 步，原文专化 8 步，**无压缩力**。若把各自现成的中间命题全作为黑箱，本文可直接串接根数、码距包络和 (1)，Meshulam 也可直接串接命题 1.3、1.4 与归纳。较强的阶梯结论已有上述 Delvaux–Van Barel 出处。[Meshulam 原文，命题 1.3、1.4 与断言 2.1](https://arxiv.org/pdf/math/0312407)
