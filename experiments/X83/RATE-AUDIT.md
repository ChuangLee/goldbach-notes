# T2 逆向审计与显式常数

2026-12-16 [B]。状态为推过。原稿保留在 [RATE.md](RATE.md)，数值独立见 [RATE-CHECKS.md](RATE-CHECKS.md)。本稿从终点反查，统一以 $\mathcal F_n=\sigma(C_n)$ 记累积信息。下标 $U_i$ 指实际叶 $F$ 上固定的一位获胜者，平局按最小编号打破。所有期望对 $g$、逐层随机消息及必要的后验副本取。下面的 $L=\lceil\log_2(2mB)\rceil$，$d=\lceil\log_2(mB^3)\rceil+1$，$\kappa=(1-2^{-1/2})^{-1}$。

## 1　终点要求的两个量

给定 $\mathcal F_n$，抽独立同分布的 $F,F'$，这可理解为原叶与重新抽取的交叉叶。写
\[
 a=\langle v_{i,U_i(F)}, F-p_n\rangle,\qquad
 b=\langle v_{i,U_i(F)}, F'-p_n\rangle .
\]
在 $Z_i(F)>Z_i(F')$ 时，差值至多 $a-b$，因为 $F'$ 至少可用 $U_i(F)$。给定 $(\mathcal F_n,F)$，$b$ 的条件期望为零。因此
\[
 \operatorname{Var}(Z_i\mid\mathcal F_n)
 =E[(Z_i(F)-Z_i(F'))_+^2\mid\mathcal F_n]
 \le E[a^2+b^2\mid\mathcal F_n].\tag{R1}
\]
这一写法无需把终叶标签当作在中途可预测。对本叶先在固定的整个样本路径上分解 $F-p_n=\sum_{j>n}\Delta_j$，乘同一个 $v_{i,U_i(F)}$ 后，几何卷积给
\[
 \sum_{n\ge0}2^n a_n^2
 \le\kappa^2\sum_{n\ge0}2^n
       |\langle v_{i,U_i(F)},\Delta_{n+1}\rangle|^2.
\]
先用 $p_J$ 代替 $F$ 且保留同一个 $U_i(F)$，再取 $J\to\infty$ 即可。有限维有界鞅收敛及 T4–T5 后验方差趋于零保证 $p_J\to F$。交叉叶无需跨尺度耦合。每个 $n$ 先条件于 $(\mathcal F_n,F)$，对 $F'$ 应用二阶矩界后得到含同一个 $U_i(F)$ 的可预测费用。

设 $z_n=E[Z\mid\mathcal F_n]$，$z_{-1}=EZ$。正交增量与 $\sum_{n=0}^{j-1}2^n=2^j-1$ 给出精确等式
\[
 \sum_{n\ge0}2^n E\|z_n-z_{n-1}\|^2
 = E\|Z-EZ\|^2+\sum_{n\ge0}2^n E\|Z-z_n\|^2.
\]
每行 $Z_i$ 取值的直径至多二，首项至多 $s$。因此 T2 只需以上两种误差在行上平均后为 $O(L\log(2m))$。

## 2　高部和中部的同一获胜者

记 $S_n$ 为某个固定 $i,u$ 上的 $D_n$ 或某个剩余类 $n\bmod d$ 上的 $\sigma_n$。两者均满足 $0\le S_n\le1$，在本序列任一时刻，后续和的条件均值至多一。对 $\sigma$，由 $V_n^-\subseteq V^+_{n+d}$、加权正交分解、后续投影可选当前 $P_n^-v$ 得
\[
 E[r_{n+d}\mid\mathcal F_n]\le r_n-\sigma_n .
\]
对 $D_n$，利用 $q_{n-1}$ 在新的高谱空间内，
\[
 r_n+\|q_n-q_{n-1}\|_{w_n}^2=\|v-q_{n-1}\|_{w_n}^2,\qquad
 E[r_n+D_n\mid\mathcal F_{n-1}]\le r_{n-1}\quad(n\ge1).
\]
这里需要的是**权的鞅性**和**高谱空间单调**，无须投影矩阵本身是鞅。

对有限截断，将 $p$ 次幂按指标非降排列。给定倒数第二项，最后一项若同下标则可用逐项界一，若严格在后则总条件期望至多一。递推得 $E(\sum S_n)^p\le 2^p p!$，所以 $E\exp(\sum S_n/4)\le2$。逐个剩余类并合 $m$ 个标签后相加给出
\[
 E\max_u\sum_n \sigma_n \le4d\log(2m),\qquad
 E\max_u\sum_n D_n \le4\log(2m).\tag{R2}
\]
若先取逐层最大值则没有该结论，[RATE-CHECKS.md](RATE-CHECKS.md) 给出明确的 Walsh 反例。

审查高部截断时，两次带权投影各有 $\|q_j\|^2\le2B$。若 $D_n=1$，普通差的平方至多 $8B$。若 $D_n<1$，普通差的平方至多 $2BD_n$。故恒有 $\|q_n-q_{n-1}\|^2\le8BD_n$。谱阈值 $B\tau_n$ 使 $\tau_n\|G^{-1/2}q_n\|^2=H_n\le 2$，且
\[
 E\max_u\sum_n H_n\le 8\kappa^2 E\max_u\sum_nD_n.
\]
设 $Y_n=\langle q_n,\Delta_{n+1}\rangle/\sqrt{\tau_n}$。条件次高斯代理 $H_n$ 加一个独立标准高斯积分给
\[
 E[e^{Y_n^2/8}\mid\mathcal F_n]\le(1-H_n/4)^{-1/2}\le e^{H_n/4}.
\]
所以 $E\max_u\sum_n Y_n^2\le 2E\max_u\sum_n H_n+8\log m$。交叉叶高部用 $H_n$，中部用 $2\sigma_n$。给定中途信息，先固定候选估计全部条件矩，再对终叶随机下标作路径最大值，顺序始终一致。

## 3　投影单坐标很大时的 T13

所有期望均条件于 $\mathcal F_n$。按原稿写 $W,X,Z_*=\min(|W|,|X|)$ 和 $\sigma=\|R\|^2_{w_n}$。由列边缘的熵共轭、Hoeffding 引理及条件 Jensen，
\[
 P(|W|>x)\le2e^{-x^2/2},\quad E X^2\le 2\sigma,\quad
 \log E e^{tX}\le 2t^2\sigma\quad
       (|t|\sqrt{\tau_n}\|R\|_\infty\le1).
\]
第三式可在未中心化坐标上用 $e^x\le1+x+x^2$（$|x|\le1$），再取对数减去均值。T12 的核恒等式直接由 $G=(smB)^{-1}\sum v_{iu}\otimes v_{iu}$ 的普通谱分解得到，非均匀列律下也成立。核对角按测度 $\nu$ 写，若在标准欧氏坐标先乘 $\sqrt{\nu(y)}$，取核对角时需再除以 $\nu(y)$。

取 $R_0=2mB$。$\sigma=0$ 时不需要切分。其余置 $T^2=16\log(2/\sigma)$。下式给出 T13 可直接代入的常数
\[
 E[e^{Z_*^2/(256L)}-1]\ \le\frac{10\sigma}{256L} .\tag{R3}
\]
证明只需界 $E[Z_*^2e^{Z_*^2/(256L)}]$。在 $Z_*>T$ 处，用 $Z_*\le|W|$ 和 $1/(256L)\le1/16$ 对尾积分，得上界
\[
 2e^{-7T^2/16}
 \left[T^2+\frac{16}{7}(1+T^2/16)+\frac{16}{49}\right]\le\sigma.
\]
最后一步用 $\sigma=2e^{-T^2/16}$，去比值后剩下的函数在 $T^2\ge16\log2$ 上递减，左端点小于一。

若 $\sigma\ge R_0^{-12}$，则 $T^2/(256L)\le(13/16)\log2$，剩余部分至多 $2 E X^2\le4\sigma$。

若 $\sigma<R_0^{-12}$，由 T12，
\[
 T^2\tau_n \|R\|_\infty^2\le 8R_0^2\sigma\log(2/\sigma)
 \le 8R_0^{-10}\log(2R_0^{12})<1,
\quad T^2\sigma<0.036.
\]
故 $E[\cosh(TX)-1]\le e^{2T^2\sigma}-1\le3T^2\sigma$。对实数 $\xi$，
$\xi^2 e^{|\xi|/16}\le3(\cosh\xi-1)$，可在 $|\xi|\le2$ 处用 $\cosh\xi-1\ge\xi^2/2$，其余用 $\cosh\xi-1\ge e^{|\xi|}/3$ 检查。于 $Z_*\le T$ 处，$Z_*^2\le T Z_*$ 且 $Z_*\le|X|$，因此
\[
 Z_*^2 e^{Z_*^2/(256L)}
 \le 3(\cosh(TX)-1)/T^2.
\]
这部分期望至多 $9\sigma$。两部分相加，用 $e^x-1\le x e^x$ 得 R3。于是
\[
 E\max_u\sum_n Z_{*,iu,n}^2
 \le 10 E\max_u\sum_n\sigma_{iu,n}+256L\log m .
\]
这里先对每个固定标签把 $e^{(Z_*^2-10\sigma)/(256L)}$ 的条件期望界为一，再迭代，最后一次并合。每个截断都有统一上界，单调收敛处理无限和。完成对大投影的检查。

## 4　低谱正交与费用

将低部的对偶映射明确为 $M_n=(I-P_n^-)^*$，星号对普通 $H$。带权自伴性给出 $M_nz=w_n(I-P_n^-)(z/w_n)$。普通谱低部上 $M_nz=z$，而所有向量经 $M_n$ 后都在普通谱低部。故行均的所有标签总和至多 $2\|z\|^2$，对本叶增量求和至多二。交叉叶以 $z=F'-p_n$ 分成 $z_{<t_n}+z_{\ge t_n}$，平方拆分至多多付两倍。

* 第一向量的跨层总和在拆分乘子前至多 $2/B$，用 $M_n z_{<t_n}=z_{<t_n}$ 和 $\sum_{n:\lambda<t_n}mB\lambda/\tau_n\le 2/B$，此处求和下标为满足条件的尺度 $n$，特征值固定。
* 第二向量用 $2E\|z_{\ge t_n}\|^2$。每一固定特征方向处于 $t_n\le\lambda\le\tau_n$ 的尺度至多 $1+\log_2(mB^2)$，无条件后验方差至多该方向的原二阶矩。$\lambda>\tau_n$ 时 $\sum_n\tau_n^2/\lambda\le4\lambda/3$，此处只计 $\tau_n<\lambda$。求和后在拆分乘子前至多 $2(1+\log_2(mB^2)+4/3)$。

合并 R1–R3，T8 的均方加权总和为 $O(s L\log(2m))$。再用 $\sum_n\tau_n I(F;C_n)\le 2\log B+9$ 得 T2。

## 5　余下前提

- T3 在输出支撑可能有无限失真的情形，给定输出的后验删去了所有该失真为无穷的叶。把后验比值扩回全先验时只加非负项。T4 的共轭最大点限制在 $p$ 的支撑面，非零坐标上的熵导数使最大点在相对内部。Hilbert 情形可把环境先扩为有限策略与所有固定行向量的联合线性张成，免去奇异方向歧义。
- 条件编码在每个已发生的码字下重新优化。新消息给定 $(F,C_{n-1})$ 与 $g$ 条件独立，因此 $I(g;C_n)=I(F;C_n)$。T6 用前一层 T4 付当层高谱费用。$\lambda>\tau_n$ 迫 $n\ge1$，起始码无须假设 T4。
- 允许任意固定偏置时只主张带符号单边宽度。若需要绝对值，须有共同零输出或先减去某个固定基准。A1 里列端已有零动作，故两个符号的上确界都非负。
- 对有限策略表取上确界后，$\ell_2$ 单位球的全部相关方向由有限个 $v_{iu}$ 张成。投影到该空间后可取越来越细的有限网，目标函数连续，增量受 $2\sum|g_i|$ 控制。一般列概率域为有限个紧单纯形的积，同理可取有限近似。

本轮核对的是 [RATE.md](RATE.md) 的 T1、T2 与 A1 代换，未将任意 Lipschitz 多变量读出、逐层重挑动作、一般未经优化的后验通道放入结论。
