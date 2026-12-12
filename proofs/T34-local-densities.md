# T34 · 对角项的局部密度与样本外预言

## 1　平方自由支撑

**[猜想]（完整证明草稿，待独立审稿）** 对固定平方自由整数 $Q\ge1$ 和任意 $M\ge2$，令
\[
 S_Q(M)=\sum_{x=1}^{M-1}\mu^2(x)\mu^2(M-x)\mathbf1_{(x(M-x),Q)=1},
 \qquad \nu_m(M)=|\{0,M\bmod m\}|.
\]
对每个 $\varepsilon>0$，逐点有
\[
 S_Q(M)=M L_Q(M)+O_{Q,\varepsilon}(M^{2/3+\varepsilon}),\qquad
 L_Q(M)=\prod_{p\mid Q}\left(1-\frac{\nu_p(M)}p\right)
         \prod_{p\nmid Q}\left(1-\frac{\nu_{p^2}(M)}{p^2}\right).       \tag{1}
\]
若 $2\mid Q$ 而 $M$ 奇，$S_Q(M)=0$。在其余 $M$ 上 $L_Q(M)\gg_Q1$，因为无穷积至少为 $\prod_p(1-2/p^2)>0$，有限个非零因子有一致正下界。

证明。取 $Y=M^{1/3}$。在 $(x(M-x),Q)=1$ 上分别用 $\mu^2(n)=\sum_{r^2\mid n}\mu(r)$ 展开两个因子，截到 $r,s\le Y$。舍去项的总绝对值为 $O_\varepsilon(M^\varepsilon\sum_{r>Y}\lfloor M/r^2\rfloor)=O_\varepsilon(M^{1+\varepsilon}/Y)$，其中另一变量的平方约数个数用除数界，交换两变量再计一次即可。

在截断和内 $(rs,Q)=1$。同余 $x\equiv0\bmod r^2,\ x\equiv M\bmod s^2$ 可解当且仅当 $(r,s)^2\mid M$，可解时占模 $[r,s]^2$ 的一个类。在模 $Q$ 的每个素位又须避开 $0,M$，允许的比例为 $c_Q=\prod_{p\mid Q}(1-\nu_p(M)/p)$。由中国剩余定理，区间内的位置数为 $M c_Q/[r,s]^2+O(Q)$。所有边界误差为 $O_Q(Y^2)$。

主和延到无穷的绝对尾和，除去因子 $M$ 后，为 $O(\log(2Y)/Y)$。事实上写 $r=d i,\ s=d j,\ (i,j)=1$，则 $[r,s]=dij$，放宽互素及 $d^2\mid M$ 条件后，尾和至多
\[
 \sum_{d\ge1}d^{-2}\!\!\sum_{\max(i,j)>Y/d}(ij)^{-2}
 \ll \sum_{d\le Y}\frac{1}{dY}+\sum_{d>Y}\frac1{d^2}.
\]
这也给出绝对收敛性。按素数展开延长的和，在 $p\nmid Q$ 处两个单边选择各给 $-1/p^2$，双边选择给 $\mathbf1_{p^2\mid M}/p^2$，便得 (1)。

**[已知定理+出处]** $Q=1$ 时 $S_1(M)$ 是 Pylaiev 定理 1.13 中的 $S(M)$，备注 1.15 给出同一乘积与误差。这里写出附带有限个避同余条件时的证明。[Pylaiev，备注 1.15，读到原文](https://arxiv.org/pdf/2611.14579v1#page=6)

**[猜想]（完整证明草稿，待独立审稿）** 沿用[主证明](T34-dilation-covariance.md)的 $a,b,N,T,V,D$，对 $R_{\rm sf}$ 取 $w=\mu^2$。则 $V_M=S_1(M)$，且
\[
 T=\mu^2(ab)\,S_{\operatorname{rad}(ab)}(N).
\]
这里 $\operatorname{rad}(m)$ 是 $m$ 的不同素因子之积。若 $p^2\mid ab$，每个对角位置至少有一个加数含 $p^2$。否则 $ax,bx$ 同时平方自由当且仅当 $x$ 平方自由且 $(x,ab)=1$，对 $N-x$ 同理。这证明了等式。对固定互素 $a,b$ 和所有充分大的 $N$，中心化或原始相关遂有两个精度不同的表达式
\[
\begin{aligned}
 \rho_{a,b}
 &=\frac{\mu^2(ab) S_{\operatorname{rad}(ab)}(N)}
         {\sqrt{S_1(aN) S_1(bN)}}+O_{a,b,\varepsilon}(N^{-1+\varepsilon})\\
 &=\frac{\mu^2(ab)}{\sqrt{ab}}\prod_{p\mid ab}
 \frac{1-\nu_p(N)/p}{
 \sqrt{(1-\nu_{p^2}(aN)/p^2)(1-\nu_{p^2}(bN)/p^2)}}
       +O_{a,b,\varepsilon}(N^{-1/3+\varepsilon}).
\end{aligned}                                                         \tag{2}
\]
第二行由 (1) 代入，$p\nmid ab$ 的局部因子逐项消去。对 $\mu^2(ab)=1$ 且满足 $2\nmid ab$、$2\mid N$ 两条件之一的 $N$，有 $D\gg_{a,b}N$（$N$ 充分大），原始矩的相对误差为 $O_{a,b,\varepsilon}(N^{-1+\varepsilon})$。若某个 $p^2\mid ab$，或 $2\mid ab$ 且 $N$ 奇，则 $D=0$，分子以绝对误差 $O_{a,b,\varepsilon}(N^\varepsilon)$ 控制。特别地尺度对 $(p^2,1)$ 的相关趋于零。有限 $N$ 上仍可有非对角项，例如 $32=2+30,\ 8=3+5$ 的四个加数均平方自由，乘积为 $30^2$。取 $(a,b)=(2,1)$，$N$ 奇、$N\equiv2\bmod4$、$4\mid N$ 三列的极限分别为 $0,1/\sqrt3,\sqrt2/3$。一般固定 $a,b$ 时 (2) 的主项由有限个模 $p^2$ 的剩余类决定。

若以模 $q$ 的 Dirichlet 特征 $\chi$ 扭曲 $R_{\rm sf}$，只需在 $w$ 中再乘 $\chi$。分母中的 $V_M=S_{\operatorname{rad}(q)}(M)$，当 $(ab,q)=1$ 时
\[
 T=(\chi(a)\overline{\chi(b)})^2\,\mu^2(ab)\,S_{\operatorname{rad}(qab)}(N),
\]
当 $(ab,q)>1$ 时 $T=0$。这是因为在四个加数均与 $q$ 互素的对角位置上，两行的特征值乘积恰差上述固定相位。式 (1) 也判定哪些行的方差尺度为零。

## 2　一般乘性权的局部因子

**[猜想]（完整证明草稿，待独立审稿）** [主证明](T34-dilation-covariance.md)的有限和 $T,V$ 对任何 $|w|\le1$ 都适用。下面给出一类具有 Euler 乘积的权。设 $w$ 为乘性函数，$w(1)=1$，且
$\sum_p(1-|w(p)|^2)/p<\infty$。对固定 $a,b$ 写
\[
 B_p(t)=w(p^{v_p(a)+v_p(t)})\overline{w(p^{v_p(b)+v_p(t)})},\qquad
 U_p(t)=|w(p^{v_p(t)})|^2 .
\]
对 $\mathbb Z_p$ 取概率 Haar 测度，$t=0$ 处的值任定。则对整数 $N,M\to\infty$，逐点有
\[
 T/N=\prod_p\int_{\mathbb Z_p} B_p(t)B_p(N-t)\,dt+o_{w,a,b}(1),\qquad
 V_M/M=\prod_p\int_{\mathbb Z_p} U_p(t)U_p(M-t)\,dt+o_w(1).
\]
证明。取 $P\ge ab$。在 $p>P$ 处 $B_p=U_p\in[0,1]$。舍去这些因子对区间平均造成的误差至多
\[
 2\sum_{p>P}\left((1-|w(p)|^2)/p+1/p^2\right).
\]
这是把乘积差逐项展开，并在 $0<t<N$ 上用 $p\mid t$ 和 $p^2\mid t$ 的频率上界 $1/p,1/p^2$，再对 $N-t$ 做同样的事。局部积分乘积的尾部有同一上界。对 $p\le P$ 将赋值封顶于 $j$，只会改变满足 $p^j\mid t$ 或 $p^j\mid N-t$ 的项。平均改变量 $\ll\sum_{p\le P}p^{-j}$。固定 $P,j$ 后函数以 $\prod_{p\le P}p^j$ 为周期，整周期平均由中国剩余定理精确分解，截取区间只有 $O_{P,j}(1/N)$ 误差。先令 $N$ 趋无穷，再令 $j,P$ 依次趋无穷即得第一式。取 $a=b=1,\ N=M$ 即给出第二式。对于完全乘性单位模权，$B_p$ 恒定，所有相位的乘积为 $(w(a)\overline{w(b)})^2$。一般乘性权在 $p\mid ab$ 处还涉及高次素数幂上的取值。

## 3　两个确定性世界的预言

**[猜想]（随机模型的计算有完整证明草稿，向确定性序列的外推待检验）** 定义 $z(M)=C_f(M)/\sqrt M$，采用 $z(kN)\overline{z(N)}$ 的方向。以 $R$ 模拟 $\lambda$，以 $R_{\rm sf}$ 模拟 $\mu$。这里的窗口预言是先对各行的模型二阶矩取窗口平均，再用两个平均能量的几何平均归一化。

1. 模 $7$ 取六阶特征 $\chi(3)=e^{i\pi/3}$。在 $R\chi$ 中令 $B(M)$ 数 $7\nmid x(M-x)$ 的位置，模 $7$ 计数得 $B(M)=M(1-\nu_7(M)/7)+O(1)$。若 $7\nmid k$，$T=\chi(k)^2 B(N)$，两行的密度相等，故逐点及偶数窗口的预言均为 $\chi(k)^2/\sqrt{k}$。若 $7\mid k$，$T=0$ 且两行能量仍为正阶，预言为零。$\lambda(k)^2=1$。单位剩余类 $1,6$ 给相位 $0^\circ$，$3,4$ 给 $+120^\circ$，$2,5$ 给 $-120^\circ$。
2. 在 $R_{\rm sf}\chi_4$ 中只取偶数 $N$，奇数行的卷积恒为零。$2\mid k$ 或 $p^2\mid k$ 时 $T=0$。其余 $k$ 为奇平方自由数，$\chi_4(k)^2=1$。式 (1) 中 $p=2$ 的因子在三个和里都是 $1/2$。对偶数 $N\in[Y,2Y)$ 取平均并令 $Y\to\infty$。各有限组奇素位由中国剩余定理联合均匀分布，尾积的一致误差为 $O(\sum_{p>P}p^{-2})$。对 $p\mid k$，分子中模 $p$ 避开两位置的平均因子为 $(1-1/p)^2$，基准方差的平均因子为 $(1-1/p^2)^2$，伸缩方差的为 $1-2/p^2+1/p^3$（$p^2\mid kN$ 的频率为 $1/p$）。其他奇素位的三个平均因子相同。把 $z$ 的平方根尺度计入，故预言为
\[
 \prod_{p\mid k}\frac{p-1}{(p+1)\sqrt{p(1-2/p^2+1/p^3)}}.
\]
例如 $k=3$ 且限定 $3\nmid N,\ 3\parallel N,\ 9\mid N$ 时，直接套用式 (2) 的单个素位，得到 $0.24744,\ 0.46291,\ 0.43301$。

在这些窗口，对模型作整窗去均值也给相同的平均二阶矩极限。事实上，由主证明的统一计数，$M,L\asymp Y$ 时 $|\mathbb E C_f(M)\overline{C_f(L)}|\ll_\varepsilon (M,L)+Y^{2/3+\varepsilon}$（此界也适用公因子 $1$，此时两对角线没有内点）。又 $\sum_{M,L\ll Y}(M,L)\ll\sum_{d\ll Y}d(Y/d)^2\ll Y^2\log(2Y)$。因此任一上述正密度窗口中 $z$ 的样本均值的模型二阶矩为 $O_\varepsilon(Y^{-1/3+\varepsilon}+\log(2Y)/Y)$。由 Cauchy–Schwarz，去均值对期望分子的修正也趋零。这里没有用模型二阶矩推出单个确定性函数的极限定理。

**[数值证据]** 两个确定性函数在预先指定窗口中的实测复相关、平方自由支撑的零项和分层数据见[实验结果](../experiments/T34-diagonal-law/RESULTS.md)。

---
## 裁决与勘误（Levent 第 22 轮，2026-12-11，依据独立审稿 codex-tasks/R15-report.md）
**升级**：平方模计数、Euler 乘积、$p=2,3$ 分层值、窗口模型极限、「平方自由支撑下两行目标一奇一偶时协方差精确为零」→ `[本工程已证，证明在 proofs/]`（随机模型内）。
**缺口**（以此为准）：
1. 第 53 行的判零只对渐近方差尺度成立；有限行须另查（R15 例：$q=3,M=4$，局部密度为正而方差为零）。
2. 第 87 行的确定性实测表不在审稿范围内，保持 `[数值证据]`，不随本次升级。
