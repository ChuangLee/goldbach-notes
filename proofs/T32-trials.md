# T32 · 用同一条标记引理重写两份原证

两项结论均为 [已知定理+出处]，核查级别均为**读到原文**。Zagier 用 1990 年第 144 页，Pellet 用 1878 年第 1071–1072 页 §1 的有限素域证明。现代奇素数幂表述也读了 Conrad 引理 4.1。以下重写与步数判断标为 **[猜想]（完整证明草稿，待独立审稿）**。步数按表中可以分别核对的数学操作计，逐分支的代数验算和把最后的符号写成等价记号均并入所属一步。两栏用同一口径。[Zagier 原文](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2323918/fulltext.pdf#page=2) · [Pellet 第 1071 页](https://archive.org/download/comptesrendusheb86acad/page/n1076.jpg) · [第 1072 页](https://archive.org/download/comptesrendusheb86acad/page/n1077.jpg) · [Conrad 引理 4.1](https://kconrad.math.uconn.edu/articles/nonanalogy.pdf#page=7)

两处都用 $\phi_H(X)=\sum_{L\supseteq H}[B:L]n_L(X)$，其中 $n_L$ 数稳定子为 $L$ 的轨道，等变双射给出相同标记。第一处比较两个作用的平凡子群标记，第二处比较同一双点集的两种实现的整值标记。[标记引理 (M) 及证明](T32-marks-and-pell.md)

## 1　Zagier 的两平方和

设素数 $p\equiv1\bmod4$，令 $X=\{(x,y,z)\in\mathbb Z_{>0}^3:x^2+4yz=p\}$，由 $x^2<p,\ yz<p/4$ 可知有限。分段映射 $J$ 的三个分支如下。

$$
 J(x,y,z)=\begin{cases}
 (x+2z,\ z,\ y-x-z),&x<y-z,\\
 (2y-x,\ y,\ x-y+z),&y-z<x<2y,\\
 (x-2y,\ x-y+z,\ y),&2y<x.
 \end{cases}
$$

第一处分界 $x=y-z$ 会使 $p=(y+z)^2$，第二处 $x=2y$ 会使 $4\mid p$，都不出现。各段的新坐标严格正，展开即得同一 $x^2+4yz$。第一段输出的第一坐标大于新第二坐标的两倍。第三段输出的第一坐标小于新第二、三坐标之差。两段代回复原。中段输出仍在中段，固定 $y$ 且将 $x$ 变为 $2y-x$，再代一次还原全部坐标。因此 $J$ 是对合。其不动点只能在中段，恰有 $x=y,\ p=x(x+4z)$，故唯一点是 $(1,1,(p-1)/4)$。

对 $J$ 和 $S:(x,y,z)\mapsto(x,z,y)$ **分别**取作用群 $C_2$，用 (M) 得

$$
 1=\phi_{C_2}(X,J)\equiv \phi_1(X,J)=|X|=\phi_1(X,S)
 \equiv\phi_{C_2}(X,S)\pmod2 .
$$

所以 $S$ 有不动点。其上 $y=z$ 给 $p=x^2+(2y)^2$。对两个作用之间没有交换性要求。∎

| 步 | Zagier 原证 | 标记重写 |
|---|---|---|
| 1 | 构造 $X,J$，核验对合 | 同一构造与核验 |
| 2 | 求得唯一的 $J$ 不动点 | 同样解出该点 |
| 3 | 两个对合经同一 $\lvert X\rvert$ 传递奇偶 | 分别对两作用用 (M)，经 $\phi_1$ 比较 |
| 4 | 读交换不动点给出的平方和 | 同一读出 |

**4 步对 4 步，同长。** 原文也把部分验算留给读者，两列均计入相应构造。

## 2　Pellet–Stickelberger 的奇偶公式

设 $k=\mathbb F_q$，$q$ 奇，$f$ 首一、次数 $n\ge1$。对平方自由 $f=\prod_{i=1}^r f_i$，设各不可约因子次数为 $d_i$，则

$$
 \chi_k(\operatorname{disc} f)=(-1)^{n-r},\qquad
 \mu(f)=(-1)^n\chi_k(\operatorname{disc} f).
$$

重根时后一式两边均为 0。Pellet §1 写的是模奇素数、偶数次不可约因子的个数的奇偶。$\sum_i(d_i-1)=n-r$ 给出此处记号。在素数幂域上用 $q$ 次 Frobenius 可原样进行。原文 §2 对二次互反律的应用不计入本次试运行。[Pellet §1 上半](https://archive.org/download/comptesrendusheb86acad/page/n1076.jpg) · [§1 结尾](https://archive.org/download/comptesrendusheb86acad/page/n1077.jpg)

跟随原文，先归约到不可约 $P$。根差乘积按因子分组得
$\operatorname{disc} f=(\prod_i\operatorname{disc} f_i)\prod_{i<j}\operatorname{Res}(f_i,f_j)^2$，所有结式在 $k^\times$，故只需乘各因子的符号。

设 $P$ 次数为 $d$，根集 $Y$ 上的 $q$-Frobenius $F$ 是一个 $d$-圈，符号 $(-1)^{d-1}$。要定义 $Y$ 的取向，取根的排序 $\rho$ 和一个符号 $e=\pm1$，以 $(\rho\pi,e)\sim(\rho,\operatorname{sgn}(\pi)e)$ 为等价关系。所得集 $O(Y)$ 有两个点，在 $d=1$ 时也如此。令 $B=\langle F\rangle$ 作用于分裂域中的这些有限集。在 $O(Y)$ 上，正符号给两个稳定子为 $B$ 的点，负符号给一条二点轨道。故 (M) 计算的是

$$
 \phi_B(O(Y))=1+\operatorname{sgn}(F|Y).
$$

取 $V(\rho)=\prod_{i<j}(\rho_i-\rho_j)$。映射 $[\rho,e]\mapsto eV(\rho)$ 良定义，因为置换根的排序使根差积乘以该置换的符号。它与 $F$ 等变。又 $V^2=\operatorname{disc} P\ne0$，奇特征保证两值不同，所以这是到 $\{v:v^2=\operatorname{disc}P\}$ 的双射。右侧的 $B$-固定点恰是 $k$ 中的平方根，其数为 $1+\chi_k(\operatorname{disc}P)$。比较两个整值标记，得 $\chi_k(\operatorname{disc}P)=(-1)^{d-1}$。乘回各因子即证。这里必须分辨标记的 **0 和 2**。只用不动点数模 2 会丢掉全部符号信息。∎

| 步 | Pellet 1878，§1 | 标记重写 |
|---|---|---|
| 1 | 判别式模平方乘法，归约到不可约因子 | 同一归约 |
| 2 | 用一个根的连续共轭给根排序，构造根差积 | 将根排成 Frobenius 的一圈 |
| 3 | 移动起始根，根差积取一值或两值 | 圈的符号给取向双点集的整值标记 |
| 4 | 由两平方根的分裂判平方性，乘回因子 | 以带符号的根差积给到平方根集的等变双射 |
| 5 |  | 在平方根集计算同一标记，乘回因子 |

**4 步对 5 步，标记版多 1 步。** 多出来的对象是根集的两个取向。原文已经直接在根差积上读出了相同的信息。
