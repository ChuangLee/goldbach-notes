# X80　随实际最优标签改变的谱

2026-12-16 [B]。状态为推过。本稿给出两个已闭合的预算和一个待解的同层问题。独立于 [RATE.md](RATE.md) 的 T8–T13。把 $s$ 行、每行 $m$ 个候选和 $B$ 个列动作下的过程写成
\[
 Z_i(F)=\max_{u\le m}(c_{iu}+\langle v_{iu},F\rangle),\qquad |v_{iu,j}|\le1 .
\]
把列与动作的组合记作 $j=(y,a)$，$F_j=\nu(y)f_y(a)$，作为一个总质量一的概率向量。令 $V$ 以 $(i,u)$ 编行，$j$ 编列，元素为 $v_{iu,j}$。$U_i$ 始终为终叶 $F$ 上的某一最优动作，选择同分时取最小下标。取有限个策略 $F$ 的任意先验，$C_n$ 是累积码，$p_n=E[F|C_n]$，$q_{iu,n}=P(U_i=u|C_n)/s$。以下用向量记号 $p,q$ 表示概率，用 $P,Q$ 表示相应对角矩阵。$n=-1$ 表示无消息。

## A　移动谱的代价

取任意两个概率向量鞅 $p_n,q_n$，不假设独立。规定 $\tau_n=2^{-n}$，矩阵 $M_n=\sqrt{Q_n}V\sqrt{P_n}$。其奇异值平方记为 $\lambda$，含重数，$\sum\lambda\le1$。设
\[
 B_n=\sum_{\lambda>\tau_n}\tau_n+\sum_{\lambda\le\tau_n}\frac{\lambda^2}{\tau_n}.
\]
则
\[
 \sum_n E B_n\lesssim 1+
 \sum_n E[D(p_n\|p_{n-1})+D(q_n\|q_{n-1})]. \tag{A1}
\]
这一结论也允许两个鞅使用相同 $n$ 的前后相邻层，例如 $M_n=\sqrt{Q_{n-1}}V\sqrt{P_n}$。此时不能直接把错位的两者视为联合鞅，见下文修正。

**同步证明。** 用光滑谱费用
\[
 \Phi_t(M)=\sum_\lambda \frac{t\lambda}{t+\lambda}.
\]
有 $\Phi_t(M)-\Phi_{t/2}(M)=\sum_\lambda t\lambda^2/((t+\lambda)(t+2\lambda))$，故 $B_n\le6(\Phi_{\tau_n}-\Phi_{\tau_n/2})$。又
\[
 \Phi_t(M)=\min_R\big\{\|M(I-R)\|_{\rm HS}^2+t\|R\|_{\rm HS}^2\big\},
 \quad I-R=t(tI+M^*M)^{-1}=A .
\]
在新点使用旧点的最优 $R$，得到
\[
 \Phi_t(M')-\Phi_t(M)
 \le 2\langle M A^2,M'-M\rangle+\|M'-M\|_{\rm HS}^2.
\]
矩阵 $N=MA^2$ 既是 $M$ 乘右收缩又是左收缩乘 $M$。$N$ 的第 $k$ 行范数至多 $\sqrt{q_k}$，第 $j$ 列范数至多 $\sqrt{p_j}$。令
$h_p=\sum(\sqrt{p'_j}-\sqrt{p_j})^2$，$h_q$ 类似。最后一项不超过 $2(h_p+h_q)$。展开
\[
 M'-M=\sqrt Q V(\sqrt {P'}-\sqrt P)+
 (\sqrt {Q'}-\sqrt Q)V\sqrt P+
 (\sqrt {Q'}-\sqrt Q)V(\sqrt {P'}-\sqrt P).
\]
第三项与 $N$ 的内积绝对值至多 $\sqrt{h_p h_q}$。前两项的条件期望用鞅性逐坐标给出
\[
 E[\sqrt{p'_j}-\sqrt{p_j}\mid C_n]
 =-\frac{E[(\sqrt{p'_j}-\sqrt{p_j})^2\mid C_n]}{2\sqrt{p_j}} .
\]
零坐标在未来保持为零，直接略去。由对应列和行的范数界，两项合计条件绝对均值至多 $E[h_p+h_q\mid C_n]/2$，这里取的是**先求条件期望再取绝对值**。从而 $E(\Phi_t(M')-\Phi_t(M))\le4E(h_p+h_q)$。$h_p\le D(p'\|p)$，$h_q$ 同理。对 $n$ 求和望远镜即得 A1。

**错位修正。** 对错位矩阵 $\widehat M_n=\sqrt{Q_{n-1}}V\sqrt{P_n}$，和同步矩阵的平方距离 $\|\widehat M_n-M_n\|_{\rm HS}^2\le h_q$。奇异值的平方距离和不超过矩阵的平方距离。后者不等式可从实对称矩阵的特征值排序不等式作用到 $\left(\begin{smallmatrix}0&M\\M^*&0\end{smallmatrix}\right)$ 得出，或把奇异向量的交叠平方展开为双随机阵。函数 $x\mapsto\min(\sqrt{t},x^2/\sqrt{t})$ 在 $x\ge0$ 上是 2-Lipschitz，因此逐个奇异值平方后求和给
\[
 \widehat B_n\le2 B_n+8\|\widehat M_n-M_n\|_{\rm HS}^2 .
\]
这一步免除错位鞅的假设。对实际的 $p,q$，两类增量的 KL 费用总和至多 $\log B+\log m$，由熵的望远镜和固定的列、行边缘得到。

## B　可预测平方响应

在每个上一层码字下，取 [RATE.md](RATE.md) T3 的最优通道，失真改为
\[
 d_n(f,p)=\tau_n^{-1}D(f\|p)+\frac1{2\tau_n^2}\|\sqrt{Q_{n-1}}V(f-p)\|^2.
\]
第二项由上一层选择，在本次优化中固定。T4、T5 仍成立。写 $\Delta p=p_{n+1}-p_n$。则
\[
 \sum_{n\ge0}\frac1{\tau_n} E\sum_{iu}q_{iu,n}
                  |\langle v_{iu},\Delta p\rangle|^2
 \lesssim 1+\log B+\log m . \tag{B1}
\]

**证明。** 先取 $q=q_{n-1}$，$p=p_n$，$t=\tau_n$，条件于 $C_n$。按 $\widehat M_n\widehat M_n^*$ 谱的 $\lambda>t$ 与 $\lambda\le t$ 分解响应 $u=\sqrt Q V\Delta p$。高部由 T4 给 $E[uu^*\mid C_n]\preceq t^2 I$，除以 $t$ 后费用至多 $t$ 乘高谱维数。

低部投影记为 $\Pi$，$K=V^*\sqrt Q\Pi\sqrt Q V$，逐个矩阵元素绝对值至多一。令 $h=K\Delta p$。对每个已实现的 $p'=p_{n+1}$，熵变分给
\[
 \frac{\|\Pi u\|^2}t=\langle p'-p,h/t\rangle
 \le D(p'\|p)+\sum_j p_j(e^{h_j/t}-1-h_j/t).
\]
此处 $h$ 可依赖 $p'$。取条件期望时，$h_j$ 是在 $C_n$ 下已经固定的有界方向 $K_{j,*}$ 对 $\Delta p$ 的读数，故由 T5
\[
 \log E[e^{h_j/t}\mid C_n]\le t^{-1}\sum_l p_l K_{jl}^2=:a_j.
\]
若 $w_j=\sqrt Q V e_j$，则
$a_j=w_j^*\Pi\widehat M_n\widehat M_n^*\Pi w_j/t\le1$，从而 $e^{a_j}-1\le2a_j$。又 $E[h_j\mid C_n]=0$，并且
$\sum p_j a_j=t^{-1}\operatorname{Tr}(\Pi\widehat M_n\widehat M_n^*)^2$，此处平方在迹内，即 $t^{-1}\sum_{\lambda\le t}\lambda^2$。这就把全部低部付给 A1 和 $D(p'\|p)$。

最后把 $q_{n-1}$ 换回 $q_n$。在 $q_{k,n}\le2 q_{k,n-1}$ 处乘二即可。在剩余位置用 $\sum_{k:q_{k,n}>2q_{k,n-1}}q_{k,n}\le(\log 2-1/2)^{-1}D(q_n\|q_{n-1})$，以及每个固定行的条件二阶矩不超过 $t$。前一不等式由 $x\log(x/y)-x+y\ge(\log2-1/2)x$ 在 $x\ge2y$ 时成立得到。特别注意 $q_n$ 已在条件信息中。全部求和得 B1。

与不发消息比较，最优通道满足
\[
 \tau_n I(F;C_n\mid C_{n-1})\le
 E D(p_n\|p_{n-1})+(2\tau_n)^{-1}E\|\sqrt{Q_{n-1}} V (p_n-p_{n-1})\|^2.
\]
$n=0$ 的第二项至多二。后续由 B1 收费，故
\[
 \sum_n \tau_n I(F;C_n)\lesssim 1+\log B+\log m .\tag{B2}
\]

## C　后验最优值与后验均值上最优值

置 $z_{i,n}=E[Z_i(F)|C_n]$，
$x_{i,n}=Z_i(p_n)$，$a_{i,n}=\sum_u s q_{iu,n}v_{iu}$，
$\beta_{i,n}=E[\langle v_{i,U_i},F-p_n\rangle|C_n]$。则
\[
 0\le z_{i,n}-x_{i,n}\le\beta_{i,n},\qquad
 \sum_{n\ge0} \tau_n^{-1} E\beta_{i,n}^2\lesssim\log m . \tag{C1}
\]
第一条由极大值的凸性和以 $q_{iu,n}$ 给出的混合策略可行。对任意 $j\ge n$，写 $b_{i,j}=E[\langle v_{i,U_i},p_{j+1}-p_j\rangle|C_j]$。逐个 $U_i$ 用 T5 的次高斯熵变分式，再 Jensen，
\[
 b_{i,j}^2
 \le 2\tau_j I(U_i;C_{j+1}\mid C_j=\text{当前码}).
\]
故 $\beta_{i,n}=\sum_{j\ge n}E[b_{i,j}|C_n]$。以尺度 $2^{-j/2}$ 对 $L^2$ 范数作几何卷积，信息按链式求和至多 $H(U_i)\le\log m$。等式与收敛可先对有限末端用 $p_J$ 替代 $F$，再由方向后验方差趋零得到。

## D　尚未由上文解决的步骤

每行的 $z$ 增量满足
\[
 -\beta_{i,n}+\langle a_{i,n},\Delta p\rangle
 \le z_{i,n+1}-z_{i,n}
 \le \beta_{i,n+1}+\langle a_{i,n+1},\Delta p\rangle .
\]
左侧和右侧第一项已闭合。右侧的 $q_{n+1}$ 与 $\Delta p=p_{n+1}-p_n$ 在同一步揭示，不能把 B1 的已知条件替换为下一层。若右侧线性项的跨层平方和亦有 $O(\log(2mB))$ 上界，则由 B2 及 RATE T7 得目标 $O(\sqrt{s}\log(2mB))$。
