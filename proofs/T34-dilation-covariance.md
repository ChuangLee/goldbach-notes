# T34 · Lin 的同标签计数与伸缩协方差

## 1　陈述

**[猜想]（完整证明草稿，待独立审稿）** 设 $R(p)$ 为独立均匀符号，$Z(p)$ 为独立的圆周 Haar 随机变量，各自完全乘性延拓。无平方因子模型是 $R_{\rm sf}(n)=\mu^2(n)R(n)$。所有加法分解都有序，两项均为正整数。写 $C_f(M)=\sum_{x+y=M} f(x)f(y)$，期望只对素位随机变量取。

给定任意互素正整数 $a,b$、整数 $N\ge2$，置 $A=aN,\ B=bN,\ H=\max(A,B)$。对任意确定性权 $|w(n)|\le1$，写
\[
 W_M(x)=w(x)w(M-x),\quad V_M=\sum_{0<x<M}|W_M(x)|^2,\quad
 T=\sum_{j=1}^{N-1}W_A(aj)\overline{W_B(bj)}.
\]
令 $J$ 在 $N$ 奇时为零，在 $N$ 偶时为 $W_A(A/2)\overline{W_B(B/2)}$。精确的几何对角项为 $D=2T-J$。特别地，$w=1$ 时 $D=2(N-1)-\mathbf1_{2\mid N}$。以下界对每个 $\varepsilon>0$、每个这样的 $a,b,N,w$ 成立，绝对误差常数仅依赖 $\varepsilon$。

1. 令 $f=wR$。则 $K_{a,b}=\mathbb E[C_f(A)\overline{C_f(B)}]=D+O_\varepsilon(H^{2/3+\varepsilon})$。若 $w$ 支撑在无平方因子数上，误差改为 $O_\varepsilon(H^\varepsilon)$。两式对中心化协方差也成立。
2. 固定 $a,b,c>0$，其中 $a,b$ 为上述整数。对所有充分大且满足 $V_A,V_B\ge cN$ 的 $N$，原始二阶矩除以两行二阶矩的几何平均，或中心化协方差除以两行标准差之积，均得到
\[
 \rho_{a,b}=\frac{T}{\sqrt{V_A V_B}}+
 \begin{cases}
 O_{a,b,c,\varepsilon}(N^{-1/3+\varepsilon}) & \text{完全乘性符号加权},\\
 O_{a,b,c,\varepsilon}(N^{-1+\varepsilon}) & \text{无平方因子支撑}.
 \end{cases}                                                     \tag{1}
\]
若 $w$ 完全乘性且单位模，主项等于 $(w(a)\overline{w(b)})^2(N-1)/\sqrt{(A-1)(B-1)}$，极限为 $(w(a)\overline{w(b)})^2/\sqrt{ab}$。无平方因子模型取 $w=\mu^2$，其随 $N$ 的局部因子和零项见[局部密度证明](T34-local-densities.md)。
3. 令 $f=g_0 Z$，其中 $g_0$ 是任意固定的完全乘性单位模函数。对 $A=B=M$ 有 $K=2(M-1)-\mathbf1_{2\mid M}$。对 $A\ne B$ 有 $0\le K\le2\tau(|A^2-B^2|)$。故对固定 $a\ne b$，归一化相关为 $O_{a,b,\varepsilon}(N^{-1+\varepsilon})$，极限为零。

任意有限个固定正整数伸缩量组成的矩阵均可逐项套用。两伸缩量 $i,j$ 有公因子时取 $d=(i,j)$，以 $(a,b,N')=(i/d,j/d,dN)$ 代入。完全乘性无权实符号的极限矩阵元为 $(i,j)/\sqrt{ij}$。复 Haar 模型的极限矩阵为单位矩阵。平方自由支撑时式 (1) 给出逐点近似，矩阵元可随 $N$ 的剩余类变化。

## 2　Lin 的平方差分解

**[已知定理+出处]** Lin 引理 4.3 的第二项仅计同一二倍区间内两个不同目标上**保留的位置**，上界为 $2(i,k)+X^{1/5+o(1)}$。其证明把同标签条件分成两条直线与一个非零整数的因子分解。下面沿用这个分解，自行估计全部位置，包括相等的目标和任意伸缩比。[Lin，引理 4.1、4.3 及其证明，读到原文](https://arxiv.org/html/2611.29521v1#S4)

**[猜想]（完整证明草稿，待独立审稿）** 以下记号对任何 $A,B\ge2$ 都适用。对每一行 $M$ 定义 $Q_M(x)=x(M-x)=t z^2$，$t$ 是无平方因子正整数，称为标签。两个位置 $x,u$ 给出平方乘积当且仅当标签相同。令其平方部分的平方根分别为 $z,w'$。写 $X_1=2x-A,\ X_2=2u-B$。等标签蕴含
\[
 (w'X_1-zX_2)(w'X_1+zX_2)=w'^2 A^2-z^2 B^2.                  \tag{2}
\]
若右边非零，固定 $z,w'$ 后，两个整数因子决定 $X_1,X_2$，从而决定 $x,u$。右边绝对值 $\le 2H^4$，有 $O_\varepsilon(H^\varepsilon)$ 组带符号因子。这里及下文使用 $\tau(n)\ll_\eta n^\eta$ 对任意 $\eta>0$ 成立。由素因子分解，大素数满足 $e+1\le 2^e\le p^{\eta e}$，有限个小素数各吸收一个常数即可。有限次相乘时可预先缩小 $\eta$。

若右边为零，则 $w'A=zB$，且 $X_1/A=\pm X_2/B$。即 $x/A=u/B$ 或 $x/A=1-u/B$。代入 $A=aN,B=bN,(a,b)=1$，第一条线上的位置是 $(x,u)=(aj,bj)$，第二条是 $(aj,b(N-j))$，$1\le j<N$。反过来这两条线均给出平方乘积。交点仅可能是偶 $N$ 的中点。因 $W_B(u)=W_B(B-u)$，两条线的权和恰是 $D$。

## 3　还原所有位置的计数

**[猜想]（完整证明草稿，待独立审稿）** 一行 $M$ 内，任何给定标签的重数为 $O_\varepsilon(M^\varepsilon)$，常数与标签无关。证明如下。置 $d=(x,M)$，$x=du,\ M-x=dv$，则 $(u,v)=1$。给定标签 $t$ 后必有
\[
 u=e r^2,\quad v=h s^2,\quad eh=t,\qquad er^2+hs^2=L=M/d .
\]
$d\mid M$ 与 $e\mid t$ 的选择各有 $O_\varepsilon(M^\varepsilon)$ 种（$t\le M^2$）。因 $(u,v)=1$，$e,h,r,s$ 都与 $L$ 互素，且 $(r,s)=1$。模 $L$ 的 $r/s$ 满足 $e(r/s)^2\equiv-h$。单位的平方根在每个奇素数幂上至多两个，在 $2$ 的幂上至多四个。事实上两个根的差与和的乘积被该素数幂整除，二者的公因子在该素位至多含一个 $2$。由中国剩余定理有至多 $2^{\omega(L)+1}$ 个根类。若两组解给出同一类，则 $L\mid r_1s_2-r_2s_1$，而两个正乘积都严格小于 $L/\sqrt{eh}\le L$。行列式只能为零，互素性迫使 $(r_1,s_1)=(r_2,s_2)$。合并这些除数界即得所述重数界。

写 $s_0(n)^2$ 为 $n$ 的最大平方因子，故 $z=d\,s_0(u)s_0(v)$。取 $Y=H^{1/3}$。现估计一行中 $s_0(u)s_0(v)>Y$ 的位置数。

- 固定 $d\mid M$ 后，若 $s_0(u)>Y$ 或 $s_0(v)>Y$，有至多 $2\sum_{r>Y}\lfloor L/r^2\rfloor\ll L/Y$ 个位置。
- 余下设 $r=s_0(u)\le Y,\ s=s_0(v)\le Y,\ rs>Y$。因 $(r,s)=1$，条件 $r^2\mid u,\ s^2\mid L-u$ 限定模 $r^2s^2$ 的唯一剩余类。位置数因此至多
\[
 \sum_{\substack{r,s\le Y\\rs>Y}}\left(\frac{L}{r^2s^2}+1\right)
 \ll L\,\frac{\log(2Y)}{Y}+Y^2.
\]
最后一步对每个 $r\le Y$ 使用 $\sum_{s>Y/r}s^{-2}\ll r/Y$。对 $d\mid M$ 求和，坏位置共有 $O_\varepsilon(H^{2/3+\varepsilon})$ 个。对每个坏位置，另一行同标签的伙伴至多 $O_\varepsilon(H^\varepsilon)$ 个。把两行任一位置为坏的所有配对加回，仍为 $O_\varepsilon(H^{2/3+\varepsilon})$。

在其余位置，$z=d j$，$d\mid A,\ 1\le j\le Y$，另一行同理。因此 $z,w'$ 各有 $O_\varepsilon(YH^\varepsilon)$ 种可能。由 (2) 的非零分支，好位置的非对角配对共有 $O_\varepsilon(Y^2H^\varepsilon)$ 个。两部分相加给出全部非对角数的 $O_\varepsilon(H^{2/3+\varepsilon})$ 界。

若四个加数均平方自由，则 $u,v$ 也平方自由且互素，直接有 $z=d\mid A,\ w'\mid B$。此时 (2) 的非零分支总共只有 $O_\varepsilon(H^\varepsilon)$ 个解。这个分支的证明只用整数因子分解。

## 4　从计数到协方差

**[猜想]（完整证明草稿，待独立审稿）** 展开两个有序和。素位独立及 $\mathbb E R(p)^j=\mathbf1_{2\mid j}$ 给出精确公式
\[
 K_{a,b}=\sum_{\substack{0<x<A,\ 0<u<B\\Q_A(x)Q_B(u)=\square}}
              W_A(x)\overline{W_B(u)} .
\]
两条线上逐项求和得 $2T-J$，其余权的模至多 $1$，故 §3 的纯计数界直接给出 §1 的两个误差。均值 $\mathbb E C_f(M)$ 仅含标签 $1$，由重数界其模为 $O_\varepsilon(M^\varepsilon)$。无平方因子支撑时，乘积为平方的两个平方自由数必相等，只有中点可能贡献。扣除均值乘积不改变上述误差阶。

在同一行用 $(a,b,N)=(1,1,M)$，得 $\mathbb E|C_f(M)|^2=2V_M+O_\varepsilon(M^{\theta+\varepsilon})$，其中 $\theta=2/3$ 或 $0$，中点已吸收。若 $V_A,V_B\ge cN$，各分母平方根的相对展开误差为 $O_{a,b,c,\varepsilon}(N^{\theta-1+\varepsilon})$（先取足够小的 $\varepsilon$）。又 $|T|\le\sqrt{V_A V_B}$，由对角求和上的 Cauchy–Schwarz 即得。分子分母中的 $2$ 抵消，得到 (1)，中心化同理。对于固定的完全乘性单位模权，$W_A(aj)\overline{W_B(bj)}=(w(a)\overline{w(b)})^2$，故相位及误差均如 §1。

## 5　Steinhaus 正交性与反例

**[已证伪]** 「给普通 Steinhaus 模型乘固定单位模扭曲后，非平凡伸缩的归一化协方差有模 $1/\sqrt{ab}$ 的极限。」事实上对于每一对固定互素 $a\ne b$，该极限为零。在每个素位对整数次幂作圆周积分得到 $\mathbb E Z(m)\overline{Z(n)}=\mathbf1_{m=n}$。权 $g_0(xy)\overline{g_0(uv)}$ 在 $xy=uv$ 时恒为 $1$。所以 $K$ 等于 $Q_A(x)=Q_B(u)$ 的解数。它等价于
\[
 (X_1-X_2)(X_1+X_2)=A^2-B^2 .
\]
若 $A\ne B$，每个带符号因子对至多产生一组解，得 §1 的除数界。若 $A=B$，解恰为 $u=x,A-x$，中点只计一次，得精确二阶矩。对 $M>2$，$\mathbb E C_f(M)=0$，因为 $x(M-x)>1$。例如 $a=2,b=1,g_0=1$ 时，分子至多 $2\tau(3N^2)$，而分母与 $2\sqrt2\,N$ 等价，已反驳 $1/\sqrt2$ 的极限。固定单位模扭曲在每个素位都保持 Haar 律。在几何伸缩线上，随机相位是 $Z(a)^2\overline{Z(b)^2}$，当 $a\ne b$ 时其期望为零。通常的 Dirichlet 特征在与模数不互素的整数处取零，需另计支撑。

**[猜想]（完整证明草稿，待独立审稿）** 若观测量含伸缩相位，可写一条精确恒等式。对任意上述确定性权 $w$，
\[
 \mathbb E\!\left[\overline{Z(a)^2}Z(b)^2
 C_{wZ}(aN)\overline{C_{wZ}(bN)}\right]=2T-J .
\]
此时正交性要求 $b^2xy=a^2uv$。两对数 $(bx,by),(au,av)$ 有相同的和与积，故无序相等，恰给 §2 两条线。单位模完全乘性 $w$ 给出同一个确定相位 $(w(a)\overline{w(b)})^2$。这个恒等式明确了乘法等式中的附加因子来自哪一个观测量。

## 6　试运行 · Pylaiev 的方差主项

**[已知定理+出处]** Pylaiev 定理 1.13 中的 $S(M)$ 统计 $x,M-x$ 均平方自由的有序位置。其证明用引理 4.2 和 4.4 得出半区间的非平凡二阶配对数 $O_\varepsilon(M^\varepsilon)$，再恢复中点与反射，方差主项为 $2S(M)$。[Pylaiev，定理 1.13、备注 4.1 与 §4.1，读到原文](https://arxiv.org/pdf/2611.14579v1#page=40)

**[猜想]（该方差步骤的短证，完整证明草稿，待独立审稿）** 取 $w=\mu^2$。在 §1 取两行皆为 $M$，便有 $T=S(M)$、$J=\delta_M$，其中 $\delta_M$ 是 $M$ 偶且 $M/2$ 平方自由的指示数。均值恰为 $\delta_M$。故
\[
 \operatorname{Var} C_{R_{\rm sf}}(M)
 = 2S(M)-2\delta_M+O_\varepsilon(M^\varepsilon)
 \sim 2S(M).
\]
由式 (1) 的局部密度估计可知 $S(M)\gg M$。[局部密度证明 §1](T34-local-densities.md)

单独从头证明这个方差界也很短。平方自由性给出 $z\mid M,\ w'\mid M$。离开反射和恒等线时 $z\ne w'$，式 (2) 分解非零整数 $(w'^2-z^2)M^2$。对两个约数及其有符号因子求和即得 $O_\varepsilon(M^\varepsilon)$。这样省掉了原文引理 4.4 平方比情形中引入互素坐标再恢复公因子的步骤。中心极限定理另需四阶估计。

---
## 裁决与勘误（Levent 第 22 轮，2026-12-11，依据独立审稿 codex-tasks/R15-report.md）
**升级**：§1 第 1–3 条（Rademacher 完全乘性带任意确定权的对角律，非对角 $O_\varepsilon(H^{2/3+\varepsilon})$；平方自由支撑时 $O_\varepsilon(H^\varepsilon)$；Steinhaus 型 $g_0Z$ 的反例）、平方差分解、方差短证 → `[本工程已证，证明在 proofs/]`。R15 独立穷举 1,272,384 对有序位置与 5,056 组平方模同余，无不符。**适用范围只是随机模型**；对真 λ、μ 没有任何结论。
**勘误**（原文不删，以此为准）：
1. 第 12 行「对每个 $N$」只适用于未归一化的协方差界；归一化相关须「充分大 $N$」（反例：$a=b=1,N=2,w=1$，中心化相关为 $0/0$）。
2. 第 26 行「复 Haar 模型的极限矩阵为单位矩阵」须加「尺度两两不同」；允许重复时矩阵元为 $\mathbf 1_{k_r=k_s}$。
