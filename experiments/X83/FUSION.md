# X80　混合谱与后验概率突增

2026-12-16 [B]。状态为推过。依赖 [DYNAMIC.md](DYNAMIC.md) 及 [RATE.md](RATE.md)、[RATE-AUDIT.md](RATE-AUDIT.md)。记 $L=\lceil\log_2(2mB)\rceil$。在 RATE T2 相同条件下，若 $\log(2m)\asymp L$，可得
\[
 E\sup_f\sum_i g_i Z_i(f)
 \lesssim
 \sqrt{s\,\log(2mB)\log(2m)\,\frac{L}{\log(2L)}} .
 \tag{F1}
\]
此式适合 $m$ 与 $B$ 同阶或其对数同阶的部分。更准确的估计见 F6。单独令 $B$ 很小时用 RATE 原界或 Hilbert T1。$B=1$ 单边期望为零。

## 1　同时用两个二次项

用 DYNAMIC 的坐标，$F_j=\nu(y)f_y(a)$，$q_{iu,n}=P(U_i=u|C_n)/s$。在 DYNAMIC 的 B 节失真上加回 RATE 原来的静态二次项，即二次型为
\[
 G_n=V^*Q_{n-1} V + \frac1{smB}V^*V.
\]
普通空间变换至 RATE 的 $H=L^2(\nu;\ell_2^B)$ 后，后一项正是该文的固定算子。两个项半正定，因此 T4、T5 的后验矩上界可分别使用任一项或仅熵。B1 对这一选择仍成立。B2 新增的费用用 RATE T6 原来处理静态谱的方式支付，普通空间 $\Delta f_n$ 仍为平方可和的鞅差。所以
\[
 \sum_n\tau_n I(F;C_n)\lesssim L,\qquad
 \sum_n E\sum_{iu}q_{iu,n}W_{iu,n}^2\lesssim L,
 \quad W_{iu,n}=\langle v_{iu},p_{n+1}-p_n\rangle/\sqrt{\tau_n}.
 \tag{F2}
\]

## 2　极端尾部不必付尺度数

对静态谱使用 RATE T10–T13 的划分，按其原定义写低、中、高投影增量除以 $\sqrt{\tau_n}$ 后的读数 $A,X,Y$，$W=A+X+Y$，$Z_*=\min(|W|,|X|)$。把 $\sigma$ 记作中部投影在权 $(p_n+\text{均匀})/2$ 下的平方范数。这里的权按每列归一，故 RATE 中的 $p_n(y,a)$ 等于 DYNAMIC 坐标中的 $p_n(y,a)/\nu(y)$。固定 $i,u,n$，条件于 $C_n$。有绝对常数 $c,C>0$ 满足
\[
 E\!\left[e^{c Z_*^2}-1\mid C_n\right]\le e^{CL}\sigma.
 \tag{F3}
\]
确实，若 $\sigma\ge (2mB)^{-12}$，用 $Z_*\le |W|$ 及其标准次高斯上界即可。若 $\sigma<(2mB)^{-12}$，RATE-AUDIT 第 3 节的极小能量证明可把分母 $256L$ 换成 $16$。该段用到的两处条件分别是尾部积分的指数系数至多 $1/16$，以及 $Z_*^2\le T Z_*$ 于 $Z_*\le T$ 成立。两者均保持。此时所得上界甚至是 $C_0\sigma$。$\sigma=0$ 单独取零。

从 F3 直接推出，对某个充分大绝对常数 $R$，
\[
 E\!\left[(e^{c Z_*^2/2}-1)1_{\{ Z_*^2>RL\}}\mid C_n\right]
 \le e^{-2L}\sigma .\tag{F4}
\]
因为 $(e^{v/2}-1)/(e^v-1)\le e^{-v/2}$。而按 RATE T11，
\[
 \sum_n E\sum_{iu}q_{iu,n}\sigma_{iu,n}
 =\frac1s\sum_i E\sum_n\sigma_{i,U_i,n}
 \lesssim L\log(2m).
\]
该等号使用 $\sigma_n$ 在 $C_n$ 可预测。终叶 $U_i$ 始终固定。

## 3　同一层揭示标签和得分

缩写 $q=q_n$，$q'=q_{n+1}$。DYNAMIC 的 C 节与 D 节表明，除 F2 和 $\log m$ 已付的部分外，只需估计
\[
 T=\sum_n E\sum_{iu} q'_{iu} W_{iu,n}^2.
\]
高、低两部的费用在 $q'$ 下总计 $O(\log(2m))$。确实对任意当前层增量的非负函数 $D_{iu,n}$，只要它对 $C_{n+1}$ 可测，就有
$E\sum q'_{iu}D_{iu,n}=s^{-1}\sum_i E D_{i,U_i,n}$。低谱按所有标签付费用 T10，高谱用 RATE T11 的单次并合。又 $|W|\le Z_*+|A|+|Y|$。

任取 $K\ge e^2$。分成以下三类。

- $q'_{iu}\le Kq_{iu}$ 时直接对 $W^2$ 使用 F2，总费用 $O(KL)$。
- $q'_{iu}>Kq_{iu}$ 且 $Z_*^2\le RL$ 时，对中部保留量 $Z_*^2$ 使用 $x\log(x/y)-x+y\ge x(\log K-1)$，求和至多
  $RL\sum_n E D(q'\|q)/(\log K-1)\lesssim L\log m/\log K$。
- $Z_*^2>RL$ 时以 $b_{iu}=(c/2) Z_*^2 1_{\{Z_*^2>RL\}}$ 作熵变分。随机检验 $b$ 在每条路径上都满足
\[
 \sum q'_{iu} b_{iu}\le D(q'\|q)+\sum q_{iu}(e^{b_{iu}}-1).
\]
取期望用 F4，全部层费用 $O(\log m+e^{-2L}L\log(2m))$。此步绝无将 $q'$ 放进条件下固定系数的操作。

因此
\[
 T\lesssim KL+\frac{L\log(2m)}{\log K}.\tag{F5}
\]
取 $r=\log(2m)$，$K=\max(e^2,r/\log(2+r))$，即可得更精确的
\[
 E\sup_f\sum_i g_i Z_i(f)\lesssim
 \sqrt{s\,L^2\,\frac{\log(2m)}{\log(2+\log(2m))}} .
 \tag{F6}
\]
当 $\log(2m)\asymp L$ 时这就是 F1。一般情形下本段只推出 F6，因为当 $m$ 固定而 $B$ 增大时不能把 $\log(2+\log(2m))$ 换成 $\log(2L)$。

## 4　共同变量样本

在 [APPLICATIONS.md](../X73/APPLICATIONS.md) 的 A1 中取 $B=1+2dm^{k-1}$。按其中的分母 $q^k$ 处理无放回共同样本。$d=1$ 时 F6 给出标量常概率绝对估值所需变量数
\[
 O\!\left(\frac{k^5 \log^3(2m)}{\epsilon^2\log(2+\log(2m))}\right).
\]
当所需变量多于总体时读取全体。此处没有改动极小极大、幽灵副本或共同标签取整的假设。
