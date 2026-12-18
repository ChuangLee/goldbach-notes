# [B] X127　只用每个模数自己的均值

[推过] 取偶数 $N$，$P(n)=1_{\mathbb P}(n)\log n$ 限在 $1\le n<N$。$G=\sum_nP(n)P(N-n)$，有序，含对角。给每个模数 $q$ 一张有符号的偏差表

$$
 E_q(a)=\sum_{n\equiv a\ (q)}P(n)-\frac{N}{\varphi(q)}1_{(a,q)=1},\quad
 C_q=\sum_{a\bmod q}E_q(a)E_q(N-a),\quad U_q=\sum_a E_q(a)^2 .
$$

平均线表示 $Q<q\le Q+H$ 上除以 $H$，$Q,H$ 为整数，$\sqrt N\le Q<N$，$1\le H\le Q$。设
$$
 h_t(d)=\frac{\mu^2(d)c_d(t)}{\varphi(d)^2},\qquad
 S_m(t)=\sum_{d\mid m}h_t(d),\qquad \mathfrak S(N)=\sum_{d\ge1}h_N(d),
$$
$c_d$ 为 Ramanujan 和。计算时只需 $S_m(t)=\prod_{p\mid m}(1+h_t(p))$，其中 $h_t(p)$ 在 $p\mid t$ 时为 $1/(p-1)$，否则为 $-1/(p-1)^2$。$S_m(t)/m$ 等于两次独立均匀抽取模 $m$ 单位，和为 $t$ 的概率，逐素数幂计数即得。

**[推过，用 Dirichlet GRH]** 对任意固定 $\epsilon>0$，
$$
 \overline C = G-N\mathfrak S(N)
  +O_\epsilon\left(N^\epsilon\left(Q+\frac{N^{3/2}}Q+\frac{N^2}{QH}\right)\right). \tag{1}
$$
特别地，固定 $\eta>0$，$N^{1/2+\eta}\le Q\le N^{1-\eta}$，$N^{1+\eta}/Q\le H\le Q$ 时，误差 $o(N)$，且
$$
 \overline U = N\log Q+O(N).
 \tag{2}
$$
无表示将使**每一段**的 $\overline C$ 为 $-N\mathfrak S(N)+o(N)$。$E_q$ 对反射 $a\mapsto N-a$ 的对称与反对称投影，能量分别为 $(U_q+C_q)/2$ 与 $(U_q-C_q)/2$。两者之差只占总量约 $\mathfrak S(N)/\log Q$。把这两项加在一起就丢掉了符号。在 §3 还给出无条件、每格容纳越来越多整数的版本。

## 1　先剥离每段共同的原件

记 $x=N/q$，定义可直接计算的有限修正
$$
 D_q(t)=xS_q(t)-2\sum_{1\le k<x}(1-k/x)S_k(t).
$$
更贴近有限输入的等式为
$$
 \overline C=G-N\overline{D_q(N)}
       +O_\epsilon\left(N^\epsilon\left(\frac{N^{3/2}}Q+\frac{N^2}{QH}\right)\right),\qquad
 \overline U=\sum_n P(n)^2-N\overline{D_q(0)}
       +O_\epsilon\left(N^\epsilon\left(\frac{N^{3/2}}Q+\frac{N^2}{QH}\right)\right).                 \tag{3}
$$

**展开。** 原两列各扣均值。交叉项之一为
$$
 \frac{N}{\varphi(q)}\sum_{(N-n,q)=1}P(n)
 =N^2 S_q(N)/q+O_\epsilon(N^{3/2+\epsilon}/q).
$$
对 $d\mid q$ 容斥后逐进程用 GRH，主项就是在单位类上用均匀表。两个交叉项合并加回均值乘积，净扣一次主项。差方向把 $N-n$ 改为 $n$，用 $S_q(0)$。

**离开原行。** 未扣均值的双和中，$n+m=N$ 在每个 $q$ 上恰好重复一次。余下写成 $n+m=N\pm kq$，$k\le N/Q$。固定 $k$，用
$$
 u_k(n)=\frac{k}{\varphi(k)}1_{(n,k)=1},\qquad g_k=P-u_k
$$
同样限在 $[1,N)$。展开 $P P$。

* $u_k u_k$ 按区间计数，每个符号每个 $q$ 给 $(N-kq)_+ S_k(N)+O_\epsilon(N^\epsilon)$。两次容斥只有 $\tau(k)^2$ 项，端点差一并入误差。
* $g_k u_k$ 对 $n$ 的权是 $k/\varphi(k)$ 乘 $1_{(N-n,k)=1}$，再乘使 $1\le N\pm kq-n<N$ 的 $q$ 的数目。后者在区间内单调且至多 $H$。容斥和 GRH 逐前缀给 $O_\epsilon(H\sqrt N\,N^\epsilon)$。另一项同样。
* $g_k g_k$ 总量至多
$$
 \int_{\mathbb T}|\widehat g_k(\alpha)|^2
       \min(H,1/(2\|k\alpha\|))\,d\alpha\ll N\log^C(2N)
$$
对每个 $k$ 和每个符号成立。这里的总量是整段求和后取绝对值。[Droll 命题 2.5(2)](https://hexagonmath.org/pdf/2611.01394v1#page=9) 的步窗估计给 $\|k\alpha\|\le w$ 上的质量 $\ll N\log^4(2N)\max(w,k/N)$。$H=1$ 直接用 Parseval，$H\ge2$ 取 $w=1/H$ 再向外二倍分段，$kH\le N$。从 $\Lambda$ 换到 $P$ 的素数幂总质量 $O(\sqrt N\log^2 N)$，在弧上代价 $\ll Nw\log^4 N$。也可从 [Goldston–Vaughan 引理 2，(4.2)、(4.4)](https://personal.science.psu.edu/rcv4/personal/Publications/MONHOOE.pdf#page=7) 直接得出，见下段。

**步窗复核。** 在 $b/k+\beta$ 处按 $b$ 平均平方，单位类经乘法特征 Parseval 化成模 $k$ 的特征平均。各特征用 [Goldston–Vaughan 第 13–14 页](https://personal.science.psu.edu/rcv4/personal/Publications/MONHOOE.pdf#page=13) 的 Gallagher 短和，和长 $1/(2D)$，得 $|\beta|\le D$ 的积分 $\ll ND\log^4 N$，$1/N\le D\le 1/2$。这里 $\widehat u_k$ 的共振主项正是 $\mu(s)/\varphi(s)$ 乘完整区间几何和，$s$ 为 $b/k$ 约分后分母。其他频率距中心至少 $1/k$，$|\beta|\le1/(2k)$ 时贡献 $O(k\log(2k))$，因 $k\le\sqrt N$ 可吸收。取 $D=\max(w/k,1/N)$，再乘 $k$。当 $w\le 1/2$ 且 $N$ 充分大时 $D\le 1/(2k)$。非单位类的素数总质量至多 $\log k$。这样连同 [另一条推导](prime/RESULTS.md) 共用的输入只需 Dirichlet GRH。

加完至多 $N/Q$ 个 $k$，除以 $H$，得到 (3)。差方向写 $n-m=\pm kq$，同一核、同一估计，$S_k$ 改取 $t=0$。两次处理正负位移时都保留区间边界。

## 2　一个离散边界项

令 $\Phi(y)=1-\{y\}(1-\{y\})/y$，$y>0$。$0<y\le1$ 时 $\Phi(y)=y$。逐个 $d$ 把三角权在整数倍上求和，
$$
 2\sum_{j\ge1}(1-j/y)_+=y-\Phi(y),
 \quad
 D_q(t)=\sum_{d\ge1} h_t(d)\Phi(x/d)
       +x\left(S_q(t)-\sum_{d\ge1}h_t(d)/d\right).                       \tag{4}
$$
第二项在段内平均为 $O_\epsilon(N^\epsilon N/(QH))$。对 $d\le2Q$ 用 $\sum_{Q<q\le Q+H}(1_{d\mid q}-1/d)/q=O(1/Q)$，由分部求和得。两种 $t$ 都满足 $|h_t(d)|\le\mu^2(d)/\varphi(d)$，到 $2Q$ 总量 $O(\log(2Q))$，再除 $d$ 的尾和 $O(1/Q)$。这里用 $\sum_{d\le z}\mu^2(d)/\varphi(d)=\log z+O(1)$，把其 Dirichlet 级数除以 $\zeta(s+1)$，余积在 $\Re s>-1/2$ 绝对收敛即可。

$t=0$ 时第一项为 $\log x+O(1)$（$1/2\le x$），配合 $\sum P(n)^2=N\log N+O(N)$ 得 (2)。$t=N$ 时用
$$
 |h_N(d)|\ll_\epsilon (N,d)d^{-2+\epsilon},\quad
 \sum_{d\le x}d|h_N(d)|+x\sum_{d>x}|h_N(d)|\ll_\epsilon N^\epsilon
 \quad(1/2\le x\le N).
$$
后一式按 $(N,d)$ 分组后用除数界，先在前一式取更小的指数。故第一项为 $\mathfrak S(N)+O_\epsilon(N^\epsilon/x)$，给 (1)。

## 3　无条件版本

[推过] 固定 $0<B\le C$，$N/(\log N)^B\le Q$，$N/(\log N)^C\le H\le Q$，且 $Q=o(N)$。则
$$
 \overline C=G-N\,\overline{\,\sum_{d\ge1}h_N(d)\Phi(N/(qd))\,}+o(N),
 \qquad \overline U=N\log Q+O(N).
 \tag{5}
$$
此处不把有限尺度的修正强换成无穷奇异级数。补除数 $k$ 至多 $(\log N)^B$，按 $n\bmod k$ 固定，再对 $m$ 在 $N\pm kQ$ 与 $N\pm k(Q+H)$ 移出的进程区间用 [Siegel–Walfisz](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)。逐前缀误差 $O_A(N/\log^A N)$ 对任意固定 $A$ 成立。对 $n$ 以同样的定理部分求和，区间长度权至多 $kH$、总变差至多 $2kH$。两次主项给每个符号 $S_k(N)\int_Q^{Q+H}(N-ku)_+du$。换回整数和的误差每个 $k$ 至多 $N S_k(N)$。差方向同理。

大模交叉项的容斥在 $d\le(\log N)^T$ 用同一定理，大 $d$ 逐项用 $O((N/d+1)\log^2 N)$。每个 $d$ 出现至多 $H/d+1$ 次，外系数 $N/\varphi(q)\ll(\log N)^{B+1}$。先取 $T>B+5$，再把 $A$ 取到超过 $2T+2B+2C+10$。总代价除以 $H$ 后为 $o(N)$。式 (4) 的第二项平均也可用其中的对数界直接消掉。

**缺口没有随放大缩小。** 写 $d=ab$，$a\mid N,(b,N)=1$，只计平方自由项。固定 $a$，记 $y=x/a$。$\Phi(y)\ge(3/4)\min(1,y)$，而所有 $b>1$ 的系数绝对值之和至多
$$
 \prod_{p>2}(1+1/(p-1)^2)-1\le\exp(\pi^2/24)-1<3/4 .
$$
故每组非负。只留 $a=1,2$，当 $N/Q\to\infty$，由绝对收敛、一致控制 $b$ 的尾部，这两组给出的下界为
$$
 2\prod_{p>2}(1-1/(p-1)^2)-o(1)=1.32032\ldots-o(1).
$$
于是无条件下，空行同样要求整段有一个至少常数乘 $N$ 的负偏差。无条件的这几个尺度每个余类容纳约 $N/q$ 个整数。单个 $q$ 很大带来的近乎精确定位与幂尺度的混合程度不同。

**[推过] 有限修正与完整级数可以差一个数量级以上。** 令 $N=\prod_{p\le y}p$，$H=Q=\lfloor N/\log\log N\rfloor$，$x=N/q\asymp\log\log N$。对 $d\le y$ 有 $h_N(d)=h_0(d)$，余项差至多 $2x\sum_{d>y}\mu^2(d)/(d\varphi(d))\ll x/y$。因此 (5) 的修正为 $\log\log\log N+O(1)$，完整的 $\mathfrak S(N)\sim e^\gamma\log\log N$，后者由 Mertens 乘积和 $\log N\sim y$。例如 [one.json](one.json) 取 $541$ 的素数阶乘、单点 $x=\log\log N$，两者约为 4.0092、11.2647。数值用到 200000 的乘积截断。
