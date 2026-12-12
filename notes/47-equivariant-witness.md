# 47 · 等变见证集在 $N\equiv4\pmod8$ 上的模 4 公式

**答案是有。[猜想]（完整证明草稿，待独立审稿）。** 在 $K=\mathbb Q(\sqrt2)$，对每个 $N\ge4,\ N\equiv4\pmod8$，令 $e_N$ 表示 $(N^2-8)/8$ 为整数平方的指示函数。有序数 $r_K$ 和无序数 $u_K$ 的余数随即确定。

$$
 \boxed{\quad r_K(N)\equiv2e_N\pmod4,\qquad
               u_K(N)\equiv e_N\pmod2.\quad} \tag{1}
$$

给出非零余数的 $N$ 恰为 Pell 序列 $4,20,116,676,3940,\ldots$，无穷多个。每个非零余数都由一对互为共轭的范数 2 素元认证。整个数列 $N\equiv12\pmod{24}$ 给零余数，其中仍可有见证，例如 $r_K(12)=16$。对每个 $N\equiv4\pmod8$，有理惯性见证集都为空。[公式、Pell 下降与密度的证明](../proofs/T32-marks-and-pell.md) · [逐点数据](../experiments/T32-equivariant/quadratic.csv)

## 1　标记能读出什么

在素数次循环全实域中，$W_K(\alpha)$ 的点是两项均为全正素元、和为 $\alpha$ 的有序对。素元以生成非零素理想为准。在每个实嵌入下，第一项都严格介于 0 与该嵌入的 $\alpha$ 之间，故整点有限。记 $\tau$ 为交换，$r=|W|$，$u=|W/\langle\tau\rangle|$。为比较沿单位轨道的标记，取

$$
 G_\alpha=\{(v,g)\in U^+\rtimes\operatorname{Gal}(K/\mathbb Q):v g(\alpha)=\alpha\}
           \times\langle\tau\rangle .
$$

其第一因子同构于主理想 $(\alpha)$ 的 Galois 稳定子。$[W_K(\alpha)]\in A(G_\alpha)$ 为相应有限集的 Burnside 类，$\phi_H=|W^H|$。乘全正单位 $v$ 同时传送见证集和稳定子，故保留对应的全部标记。若 $\alpha=N$ 有理，第一因子正是通常的 Galois 群。搬到 $vN$ 后共轭 $g$ 的传送作用为 $x\mapsto(v/g(v))g(x)$。[定义与等变性的证明](../proofs/T32-marks-and-pell.md)

**[已知定理+出处]** 对有限阿贝尔群，稳定子为 $L$ 的一条轨道对 $\phi_H$ 的贡献在 $H\le L$ 时是 $[G:L]$，其余为零。倒解各轨道个数，并要求它们为整数，给出下表中**全部**通用标记同余。对实际集合，轨道个数还须非负。写 $s=\phi_{\langle\sigma\rangle}$，$t=\phi_{\langle\tau\rangle}$，$z=\phi_G$，二次时另写 $h=\phi_{\langle\sigma\tau\rangle}$。标准标记表的核查级别为权威综述。[Bouc §2.3、§3.2](https://lamfa.u-picardie.fr/bouc/burnamscorr.pdf#page=6) · [各轨道系数](../proofs/T32-marks-and-pell.md)

| $G_\alpha$ | 标记格的完整条件 |
|---|---|
| $C_2\times C_2$ | $s\equiv t\equiv h\equiv z\pmod2,\quad r-s-t-h+2z\equiv0\pmod4$ |
| $C_\ell\times C_2,\ \ell$ 奇素数 | $s\equiv z\pmod2,\ t\equiv z\pmod\ell,\ r-s-t+z\equiv0\pmod{2\ell}$ |
| 仅有交换 $C_2$ | $r\equiv t\pmod2$ |

**[猜想]（完整证明草稿，待独立审稿）。** 对有理偶数 $N$，$s$ 数有序惯性有理素数对，$t=z$ 是 $N/2$ 为惯性素数的指示函数。二次域中写第一项为 $a+b\sqrt2$。$\sigma$ 固定要求 $b=0$ 且两项均为 $3,5\bmod8$ 的素数。$\tau$ 固定要求两项同为 $N/2$。$\sigma\tau$ 固定要求 $a=N/2$ 且该元素为全正素元。故一般有 $r\equiv s+h-z\pmod4$。在 $N\equiv4\bmod8$ 上，两个惯性类不能相加到 4，给 $s=t=z=0$。这时 $a$ 为偶数，$\sqrt2\mid a+b\sqrt2$，素性迫使该元素生成唯一的二进素理想，等价于 $a^2-2b^2=2$。所以 $h=2e_N$，且除自由轨道外，整个类恰为 $e_N[G/\langle\sigma\tau\rangle]$。这一步算出了 (1) 的右端。[详细证明](../proofs/T32-marks-and-pell.md)

## 2　三次域的精确式与代价

**[猜想]（完整证明草稿，待独立审稿）。** 在 $K=\mathbb Q(\zeta_7)^+$，用 $s(N)$ 记两端均为 $2,3,4,5\bmod7$ 惯性素数的有序对。一般标记表在这里给 $r_K(N)\equiv s(N)\pmod6$。四个惯性类的两两和占满模 7 各类。对所有偶数 $N\ge4$，式 (C) 只用小除数、中国剩余定理（CRT）和区间取整就能算出该余数。其做法是对两端的合数事件 $p\mid x,\ x\ge p^2$ 分别容斥，用 CRT 合并两端的除数与模 7 条件，每项取一个等差数列在闭区间内的长度。只用 $p\le\sqrt{N-2}$，无需对任一候选素数对作素性测试。完整展开有 $4^{\pi(\sqrt{N-2})}$ 对子集。这是精确算法，计算量远大于 (1)。三次域仍缺少类似 Pell 序列的简短非零判据。[式 (C)、端点处理及证明](../proofs/T32-cubic.md)

## 3　函数域可以算到精确计数

**[猜想]（完整证明草稿，待独立审稿）。** 在 $E=\mathbb F_{q^\ell}$ 中取和为基域目标 $A$ 的两个同次首一不可约多项式，记有序数 $R$、无序数 $U$。系数 Frobenius 固定的是基域中的见证，且两项扩域后仍须不可约。次数 $n$ 的一个基域不可约式在扩域中分成 $(n,\ell)$ 个因子，故 $\phi_{\langle\sigma\rangle}=\mathbf1_{(n,\ell)=1}|W_{\mathbb F_q,n}(A)|$。[下降证明](../proofs/T32-finite-fields.md)

当 $q$ 奇、$\ell=n=2$，取 $A=2f,\ f=t^2+at+b,\ D=a^2-4b$，并写 $Q=q^2,\ \epsilon=\chi_q(-1)$。Pellet–Stickelberger 在次数 2 恰能检测不可约性。计算两个判别式沿一条直线的二次特征和，得到

$$
 \phi_{\langle\sigma\tau\rangle}=\frac{(q-\epsilon)(q+\epsilon-\chi_q(D))}{2},
 \qquad
 R=\begin{cases}Q(Q-1)/4&D\ne0,\\ (Q^2-1)/4&D=0.\end{cases}
$$

$\phi_{\langle\sigma\rangle}=\phi_{\langle\tau\rangle}=0$，故 $U=R/2$。无序计数为奇数，当且仅当 **$D\ne0$ 且 $q\equiv3,5\bmod8$**。例如 $q=3$，平方自由与重根两类目标给的有序数分别为 18 和 20。三次时，下面这一对目标证伪了只读判别式的主张 **[已证伪]**。在 $\mathbb F_5$，$t^3-t$ 与 $t^3+t+1$ 判别式同为 4，一个全裂，另一个不可约。在 $\mathbb F_{25}$ 对各自的两倍目标，有序奇偶分别为 0、1。[闭式与三次反例](../proofs/T32-finite-fields.md) · [穷举对照](../experiments/T32-equivariant/RESULTS.md)

## 4　实测分布

**[数值证据]** 下表计目标数。二次域的数据从完整见证集生成，三次域的直接枚举使用整基、整数对称式的全正判据及素理想范数判据。

| 域与范围，$N$ 偶 | 统计量 | 从余数 0 起的频数 |
|---|---|---|
| $\mathbb Q(\sqrt2),\ 4\le N\le3000$ | $u\bmod2$ | $944,555$ |
| 同上 | $r\bmod4$ | $879,56,499,65$ |
| $\mathbb Q(\zeta_7)^+,\ 4\le N\le210$，直接 | $r\bmod3$ | $33,34,37$ |
| 同一三次域，$4\le N\le3000$，有理下降 | $r\bmod3$ | $517,470,512$ |

二次域 $N\equiv4\bmod8$ 的 375 个目标中只有 4 个 $u$ 为奇。给出这一偏斜的是 (1)，在这条数列上的非零目标至 $X$ 只有 $\log X/\log(3+2\sqrt2)+O(1)$ 个。奇数的 $r$ 只出现在 $\chi_8(N/2)=-1$ 且 $N/2$ 为素数时。三次域各余数在样本中接近，每个模 7 类都取遍三个余数。已逐点交叉核对二次域 1499 行、三次域前九个偶数的完整计数，以及全部 104 个三次域有理标记的 CRT 值。[按特征值和剩余类分组、源代码与重跑命令](../experiments/T32-equivariant/RESULTS.md)

## 5　试运行及障碍标注

**[已知定理+出处]** 两个试运行都用 §1 的同一条轨道标记公式。**[猜想]（重写的完整证明草稿，待独立审稿）** 按逐项操作对照，Zagier 为 **4→4，同长**。Pellet 为 **4→5，多一步**。前者在两个对合间比较同一有限集的基数奇偶。后者需要取向双点集和判别式平方根集的等变双射，用整值标记区分 0 与 2。出处核查级别均为读到原文，含 Pellet 1878 §1 的两页扫描。[逐步对照与两份重写](../proofs/T32-trials.md) · [Zagier 原页](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2323918/fulltext.pdf#page=2) · [Pellet 原页](https://archive.org/download/comptesrendusheb86acad/page/n1076.jpg)

* **Liouville 假素数（B2）。** 取有理支撑 $S=\{n\ge2:\lambda(n)=+1\}$，在数域中允许其所有全正单位倍，群作用及 (M) 仍成立。$6\in S$，故 $N=12$ 有唯一交换对角点 $(6,6)$，有序假计数为奇。真二次域计数为 $0\bmod4$。真算术在“被 $\sqrt2$ 整除的素元必须与它伴随”这一步进入。若直接用理想 Liouville 支撑，允许非单位且主理想的素理想因子数（带重数）为偶数，也有反例。因 $(2)=(\sqrt2)^2$，$N=4$ 的 $(2,2)$ 是假对角，假计数为奇，而真计数为 2。
* **孪生素数（B4）。** 在 Galois 稳定的有限嵌入盒中固定 $y-x=2$，有序孪生对数模 $\ell$ 仍等于盒中两项惯性的有理孪生对数，这是 Galois 不动点标记。在 $\mathbb Q(\sqrt2)$ 中，奇的下端只能为 $3\bmod8$，上端为 $5\bmod8$。交换把差变为 $-2$，合并两个方向后交换自由。$\sigma\tau$ 也反转有理差，不能有固定点。乘单位把差变成 $2v$。Pell 推导用的是固定和及共轭，未给孪生数的非零结论。
* **随机模型（B6）。** 在三次域只保留单位、Galois 及惯性剩余类，给四个允许类的正奇整数独立公平着色，再加入全正单位倍。对每个 $m\ge1$、每个 $j\bmod3$，模型中 $R_*(14m)$ 取余数 $j$ 的概率与 $1/3$ 的差至多 $\frac23(\sqrt7/4)^{2m}$。证明用的是同一目标下端点互不重叠，结论仅限此模型。[量词、概率空间及完整证明草稿](../proofs/T32-cubic.md)
* **其余障碍。** (1) 用一个已知范数的共轭对认证特定目标，(C) 保留全部容斥项，两者均未给圆法赢回一个对数（B1），也没有把平均例外界变成逐点界（B3）。这里实际核算了平方检验和子集数的代价（B5）。未使用关于有界维数线性读出的假设（B7）。[工程障碍表 §3](01-landscape.md)
