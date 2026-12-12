# T23 · 两个筛界的可行性与大筛试运行

## 1　大筛的两边各用到了什么

[已知定理+出处] Montgomery–Vaughan，*The large sieve*，定理 1 式 (1.4) 给出长度 $N$、圆周间隔至少 $\delta$ 的加性大筛常数 $N+\delta^{-1}$。同文式 (2.7) 是漏掉余类所迫出的本原能量下界。该文推论 1 还用不等权版本，本节试运行使用定理 1。[原文定理 1、§2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

给整数区间 $I$（基数 $N$）及权 $w_n\in\mathbb C$，记

$$
 S_w(\alpha)=\sum_{n\in I}w_n\exp(2\pi i n\alpha),\qquad
 \mathcal E_d(w)=\sum_{a\bmod d}^{*}|S_w(a/d)|^2
 =\sum_{m,n\in I}\overline w_m\,c_d(m-n)\,w_n .
 \tag{15}
$$

最后的等式来自展开模方及 $c_d(-h)=c_d(h)$。若 $f$ 是推前到 $X$ 的权、$d\mid P$，此能量等于 $P f^* E_d f$。这给出与 Delsarte 内分布的逐项对应。将 $K_{d,I}=(c_d(m-n))_{m,n\in I}$ 写在整数标号上，可容许窗绕行。矩阵正半定给出 $\mathcal E_d(w)\ge0$，正是 Delsarte 的非负性。

若用通常的等差数列方差书写算术量，令 $h_d(r)=\sum_{n\equiv r\ (d)}w_n,\ M=\sum w_n$。在模 $d$ 的全部字符上用 Parseval，扣掉主字符，再按精确阶分组，即得
$$
 d\sum_{r\bmod d}|h_d(r)-M/d|^2
 =\sum_{\substack{v\mid d\\v>1}}\mathcal E_v(w).
$$
这说明全模数方差把哪些本原能量加在了一起。

**窗上的额外输入（草稿，待独立审稿）。** 令 $\mathcal D_Q=\{d\mid P:d\le Q\}$，$Q\ge1$。大筛给出一个算子**上**界

$$
 \sum_{d\in\mathcal D_Q}K_{d,I}\ \preceq\ (N+Q^2)I_N .
 \tag{16}
$$

将分数写成既约形式，不同 $a/d$ 在圆周上的距离至少为 $1/Q^2$，因为距离是某个非零整数除以 $dd'$。包括分母 1 的唯一点 0。对这些频率应用定理 1，再用 (15)，即得 (16)。只有一个频率时直接用 Cauchy–Schwarz。通常的全 Farey 大筛还含非平方自由分母，这些分母在本方案中没有导子，删去其非负能量即可。

界 (16) 的 $N+Q^2$ 需要连续整数的位置。若 $P>N+Q^2$，在全空间任一被选的导子空间上 $(N+Q^2)I_X-P\sum_{d\in\mathcal D_Q}E_d$ 有负特征值。离开连续窗就有反例。取 $P=210,Q=3,N=20$，可在模 3 同余于 1 的 24 个单位中任取 20 个。不加权时，$d=3$ 一项为 $2\cdot20^2$，已超过 $(20+9)20$。这些点及其子码均满足全部环境 Delsarte 非负性。失配的一步正是由本原能量非负跳到对一段连续窗的采样上界。

## 2　Selberg 平方权属于哪个线性规划

[已知定理+出处] Selberg 的 $\Lambda^2$ 上界用 $\lambda_1=1$ 的除数和平方逐点控制筛余指标。[Sarnak 的平方筛讲义](https://www.claymath.org/library/academy/LectureNotes05/Sarnak.pdf#page=15)

[依赖预印本: Lectures on Sieves] 对 notes/28 的引文核对到 Heath-Brown 讲义 §2 式 (2.1) 的平方展开及 §4 真实的优化对象。那里将一般上界筛权表为线性规划，在给定极端序列与参数下讨论本质最优性。下面的可行性直接由平方恒等式证明。[Heath-Brown，§§2、4](https://arxiv.org/pdf/math/0209360)

**外分布的矩规划（草稿，待独立审稿）。** 固定字 $x$ 及非负权 $f$，写 $b_e=B^f_{x,e}$，$M_v=\sum_{e:\,v\mid e}b_e$。固定 $\mathcal K\subseteq\{d:d\mid P\}$ 且 $1\in\mathcal K$，取 $\mathcal L=\{[d,d']:d,d'\in\mathcal K\}$，方括号表示最小公倍数。将已给的 $M_v$ 作为等式输入，对所有 $e\mid P$ 建立规划

$$
\begin{array}{ll}
 \mathrm{primal} & \max b_1,\qquad b_e\ge0,\quad
                      \sum_{e:\,v\mid e} b_e=M_v\quad(v\in\mathcal L),\\
 \mathrm{dual} & \min \sum_{v\in\mathcal L} y_v M_v,\qquad
                      \sum_{v\in\mathcal L:\,v\mid e}y_v\ge\mathbf1_{e=1}\quad(e\mid P).
\end{array}
\tag{17}
$$

实对偶变量 $y_v$ 可带符号。给任意支撑在 $\mathcal K$ 上的实数 $\lambda_d$，$\lambda_1=1$，取

$$
 y_v=\sum_{\substack{d,d'\in\mathcal K\\ \operatorname{lcm}(d,d')=v}}\lambda_d\lambda_{d'}.
$$

则对每个 $e$ 恰有 $\sum_{v\mid e}y_v=(\sum_{d\in\mathcal K:\,d\mid e}\lambda_d)^2$。在 $e=1$ 等于 1，其余非负，故这是一组对偶可行解。乘实际 $b_e$ 再求和证明 $b_1\le\sum_v y_v M_v$。若 $M_v=X_0 g(v)+R_v$，右边至多为 $X_0\sum_{d,d'}\lambda_d\lambda_{d'}g([d,d'])+\sum_v|y_v||R_v|$。Selberg 的常用优化是对这族平方权极小化主项。式 (17) 对任意窗成立，取单位窗权和 $x=N$ 就控制题面的 $p_N(I;z)$。

[已知定理+出处] 通常的最优主项也可在这里算出。设 $\mathcal K$ 对取因子封闭，$g(1)=1$，$g$ 乘性且 $0<g(q)<1$。置 $s_v=\prod_{q\mid v}(1-g(q))/g(q)$，$u_v=\sum_{d\in\mathcal K:\,v\mid d}\lambda_d g(d)$。由 $1/g((d,d'))=\sum_{v\mid(d,d')}s_v$，平方自由情形给出
$$
 \sum_{d,d'\in\mathcal K}\lambda_d\lambda_{d'}g([d,d'])
 =\sum_{v\in\mathcal K}s_v u_v^2,\qquad
 1=\lambda_1=\sum_{v\in\mathcal K}\mu(v)u_v .
$$
第二式是因子格反演，同一反演使 $u_v$ 可以在此约束下任取。Cauchy–Schwarz 给极小值 $1/G$，其中 $G=\sum_{v\in\mathcal K}1/s_v$，取 $u_v=\mu(v)/(Gs_v)$ 即达等号。这就得到 Selberg 上界 $X_0/G+\sum_v|y_v||R_v|$，其中 $y_v$ 按对应的极小权计算。若 $g(q)=\nu_q/q$ 且 $\mathcal K=\mathcal D_Q$，则 $G$ 正是下节的 $L(Q)$，因为 $1/s_q=\nu_q/(q-\nu_q)$。无禁类的素数可先从筛素数中删去。这一分母在两种筛法中共用，窗误差的控制各有其输入。[Heath-Brown 的主项对角化，§2](https://arxiv.org/pdf/math/0209360#page=7)

[已知定理+出处] 经典 Delsarte 码大小 LP 的原变量为**内**分布，施加 $a\mathsf Q\ge0$ 与允许的两两关系。一个经典对偶证书需要径向函数 $F(h)=\sum_d\beta_dc_d(h)$，$\beta_1>0,\ \beta_d\ge0$，并要求在允许的非对角差上 $F\le0$。谱系数条件使核正半定，求和给 $\sum_{u,v\in C} F(u-v)\ge \beta_1|C|^2$，非对角符号给上界 $|C|F(0)$。这两步说明了符号的必要角色。[Delsarte，§3.2–3.3，尤见 (3.12)–(3.14)](https://users.wpi.edu/~martin/RESEARCH/philips.pdf)

式 (17) 用单字外分布的除数矩，平方只保证**逐点**非负。例如在一个素数坐标上取 $\lambda_q=-1$，平方恰为 $\mathbf1_{q\nmid h}$。对应的平移核为 $J_q-I_q$，在非主特征上特征值为 $-1$。在整套坐标中也可将其余坐标取常数，只保留窗内两个模 $q$ 不同的字就有二阶子式的行列式 $-1$。因而该 Selberg 证书一般不具备 Delsarte 对偶所需的谱正性。

## 3　试运行 (ii)

**目标。** [已知定理+出处] $S$ 是由 $N$ 个连续整数组成的区间的子集。对每个素数 $q\le Q$，假设 $S\bmod q$ 避开指定的 $\nu_q$ 个余类。设 $k_q=q-\nu_q$。取 $P=P(Q)$，则

$$
 |S|\le\frac{N+Q^2}{L(Q)},\qquad
 L(Q)=\sum_{\substack{d\mid P\\d\le Q}}\prod_{q\mid d}\frac{\nu_q}{k_q}.
 \tag{18}
$$

若某 $k_q=0$ 则 $S=\varnothing$，单独处理。$d=1$ 的空乘积是 1。若预先定了较小的筛素数集，只在相应的 $P$ 上求和，相当于其余 $\nu_q=0$。[Montgomery–Vaughan，定理 1 与 (2.7)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

**用窗内观测引理的核重证（草稿，待独立审稿）。** 写 $Z=|S|$，$\mathcal E_d=\mathcal E_d(\mathbf1_S)$。含 $\nu_q=0$ 的 $d$ 只需 $\mathcal E_d\ge0$。对其余 $d$，在全部允许的余类乘积 $A=\prod_{q\mid d}A_q$ 上写计数向量 $h$（空格填零）。和 (10)–(11) 同一个核给出

$$
 \mathcal E_d=h^*Kh,\qquad K=\bigotimes_{q\mid d}(qI_{k_q}-J_{k_q}).
$$

每个因子在常数方向上的特征值是 $\nu_q$，在垂直方向是 $q$。写 $h=(Z/|A|)\mathbf1+h_0$ 且 $\mathbf1^*h_0=0$，故有精确余量

$$
 \mathcal E_d=Z^2\prod_{q\mid d}\frac{\nu_q}{k_q}+h_0^*Kh_0 .
 \tag{19}
$$

余量非负，且在这些导子上取等号的充要条件是余类计数在整个 $A$ 上为常数。将 (19) 的下界对 $d\le Q,\ d\mid P$ 相加，用 (16) 以及 $\sum|\mathbf1_S|^2=Z$，得 $Z^2L(Q)\le(N+Q^2)Z$。$Z=0$ 时显然，否则约去 $Z$。证毕。

同一正交分解对任意复权给出 $K-(\prod_{q\mid d}\nu_q/k_q)J_{|A|}\succeq0$。这把算术大筛中的漏类步骤定位为允许支撑上的核正性，频率采样步骤则使用 (16)。

**直接证明作对照。** 对 $\nu_q>0$，作均值零函数 $\psi_q$，在允许类上等于 1，在禁类上等于 $-k_q/\nu_q$。其均方为 $k_q/\nu_q$。乘积 $\psi=\prod_{q\mid d}\psi_q$ 在 $S$ 上为 1，各局部常数 Fourier 分量为零，故展开只含精确阶 $d$ 的字符。用归一 Fourier 系数，Parseval 给 $\sum^*|\widehat\psi(a)|^2=\prod k_q/\nu_q$。于是

$$
 Z^2=\left|\sum_{n\in S}\psi(n)\right|^2
 \le\left(\prod_{q\mid d} k_q/\nu_q\right)\mathcal E_d .
$$

无漏类的素因子及 $d=1$ 同上处理。其后仍对 $d$ 求和、用解析大筛、约去 $Z$，即得 (18)。这补出了原论文在 (2.7) 处引用的局部不等式。

| 证明动作 | 直接证明 | 窗内方案证明 |
|---|---|---|
| 1. 编码漏类 | 每个 $q$ 写均值零的 $\psi_q$ 与其均方 | 每个 $q$ 写 $qI_{k_q}-J_{k_q}$ 及其两个特征值 |
| 2. 得到单个 $d$ 的下界 | CRT 相乘，Parseval 和一次 Cauchy–Schwarz | CRT 取张量积，拆常数方向与正定余量 |
| 3. 控制所有 $d$ 的能量和 | Farey 间隔加 Montgomery–Vaughan | 同一间隔、同一定理，由 (16) 输入 |
| 4. 读出 $\lvert S\rvert$ | 求和并约去 $Z$ | 同一次求和与除法 |

**无压缩力。** 两种证明各需一个局部计算、一次张量化后的能量比较和同一个解析输入。式 (19) 保留了舍去的余量。重证 (18) 并未省掉任何一步。窗内引理的额外结论在于可以判哪些逐字条目从给定本原列唯一决定。
