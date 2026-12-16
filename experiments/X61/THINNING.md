# X65　余因子图的随机稀释，临界尺度及其下界

2026-12-16　[证过] 本文数量级比较无须 GRH。只有将原图的混合误差替换成 $o(1)$ 时才接入 X63 的前件。哈希版本见 HASH.md。本题的随机标记可由两侧所有矩形测试同时读取。把标记改成素性需要另一个推理步骤。

## 1　无须算素因子的矩阵恒等量级

对 $m\times n$ 实矩阵 $A$ 记
$$
 \mathcal V(A)=\max_{s_i,t_j=\pm1}\sum_{ij} s_i t_j A_{ij}.
$$
这是 $\ell^\infty\to\ell^1$ 范数，普通绝对矩形割范数介于它的 $1/4$ 与本身之间。令 $u_i,v_j$ 是独立非负随机数、期望均为 1，写 $A'=D_u A D_v$、$D_u=\operatorname{diag}(u_i)$。有
$$
 \begin{split}
 J&=\sum_i\mathbb E_v\Big(\sum_j A_{ij}^2 v_j^2\Big)^{1/2}
   +\sum_j\mathbb E_u\Big(\sum_i A_{ij}^2 u_i^2\Big)^{1/2},\\
 \max(\mathcal V(A),J/(2\sqrt3))&\le\mathbb E\mathcal V(A')
 \le\mathcal V(A)+2J.                                                   \tag{P1}
 \end{split}
$$
下界由 Jensen 和逐行取独立列符号，实数符号和的一阶绝对矩至少为二阶矩根的 $1/\sqrt3$，再转置。上界逐边对称化。从 $\sup_t\sum_i u_i|\sum_j A_{ij}v_jt_j|$ 开始，先固定 $v$ 去掉 $u_i$ 的波动，独立副本、行交换及标量收缩后代价至多 $2\sum_j\mathbb E v_j \mathbb E_{r,u}|\sum_i r_i u_i A_{ij}|$。转置去掉 $v$ 波动。若同一批顶点共用一份标记且 $A_{ii}=0$，由 HAUSDORFF (H5) 单向估计把右端常数 2 换成 3 即可，下界保持。

对 Bernoulli 稀释 $u_i,v_j\in\{0,1/\alpha\}$，保留概率 $\alpha$。$J$ 每一行或列至多为其 $\ell^1$ 范数与 $\alpha^{-1/2}$ 倍 $\ell^2$ 范数的较小者。若该行非零格数 $\le1/(2\alpha)$，仅计恰一格保留已给至少 $\ell^1$ 范数的一半。故稀薄行向低度过渡时，不能把二阶矩尺度一直外推。经典对照为 [Rudelson–Vershynin，Theorem 1.5，第 4 页](https://arxiv.org/pdf/math/0503442#page=4)，其归一化后的上界使用整体 $\alpha^{-1/2}$ 倍行、列二范数和，另计对角。本文保留稀释后的每行列范数期望并给每张表的反向界。

## 2　同一组残余标签上的真图和比较图

令 $L=\log N,\ H=\log L$，假设 $H=o(B)$ 且 $B\le L^{1/10}$。X63 的 $B=5L^{.09}$ 为一例。取
$$
 \mathcal P=\{p:L^{83}<p<e^B,\ p\nmid N\},\quad
 D(n)=\prod_{p\in\mathcal P}p^{v_p(n)},\quad R(n)=n/D(n),\quad
 M=N\lfloor\sqrt H\rfloor ! .
$$
以 $1\le n<N$ 均匀抽样，真图 $P$ 为 $(x,y)=(R(n),R(N-n))$ 的概率表。比较图 $Q$ 先从原表读出 $(d_1,d_2)=((n,M),(N-n,M))$，再给定各自的 $d_i$ 独立抽取 $1\le a_i<N,\ (a_i,M)=d_i$，输出 $(R(a_1),R(a_2))$。两图有完全相同的两侧边际，记单侧为 $\mu$。因 $D$ 与 $M$ 互素，$d_i$ 在每端由 $x$ 或 $y$ 自身可读。设 $A=P-Q$，$\delta=\mathcal V(A)$，$A'$ 为 (P1) 用两边独立 Bernoulli 标记、同一标记同步作用在 $P,Q$ 上的结果。

对所有 $0<\alpha\le1$，绝对常数下有
$$
 \boxed{\displaystyle\mathbb E\mathcal V(A')
  \asymp \delta+\min\left(1,\frac{H+\log(1/\alpha)}B\right).}             \tag{P2}
$$
也可把左边改成常规绝对矩形割范数。两端保留概率不同，则将 $\alpha$ 换成两者的较小值。特别是若已知 $\delta=o(1)$，当且仅当 $\log(1/\alpha)=o(B)$ 时，稀释后的两图在所有自适应矩形上仍按期望混合。$\alpha=1/\log N$ 时产生的附加尺度为 $H/B$。$\alpha=\exp(-cB)$，$c>0$ 固定时，归一化后误差有固定正下界。只假设 $B\le L^{1/10}$ 的理由是保持表的绝大多数格极轻。

每格用保留概率的乘积归一化。对于 $\log(1/\alpha)=o(L)$，上述两边比较也以趋于 1 的概率成立。极端稀释下只陈述期望，空表概率可能接近 1。

## 3　有多少低度行

对所有 $2\le Z\le e^B$ 有
$$
 \mu\{x>N/Z\}\asymp\min\left(1,\frac{H+\log Z}{B}\right).                \tag{P3}
$$
上界因 $D(n)<Z$，从而 $n$ 无 $\mathcal P$ 中超过 $Z$ 的素因子。下界用 $n>N/2$，只需 $D(n)\le Z/2$。取 $w=\max(L^{83},Z^{1/100})$，先禁去 $\mathcal P$ 中大于 $w$ 的素数，保留质量
$$
 (1/2+o(1))\prod_{p\in\mathcal P,\ p>w}(1-1/p)\asymp (\log w)/B .
$$
若 $w=L^{83}$，余下 $D=1$。否则在保留样本上 $\log D$ 的条件期望至多 $(1+o(1))\log w+O(1)$，故按 Markov 去掉 $D>Z/2$ 后仍有固定比例。

这里的筛法可直接按偶、奇两种截断的容斥式计算。对 $p\le e^B$ 的禁素集合，倒数和 $O(H)$，截在 $k\asymp L^{1/3}$，主项尾 $\le\sum_{j\ge k}(O(H))^j/j!$，取整总误差 $\le\exp(O(k B))$。对长度 $\ge N^{1/2}$ 的区间归一后误差小于任意固定 $L^{-A}$。计算条件期望时，对允许的 $p^j\le N^{1/4}$ 先除去 $p^j$ 仍可套用。取整误差即使求和也可用 $\exp(O(kB)+O(B))=N^{o(1)}$ 控住，主项用 $\sum_{p\le w}\log p/(p-1)=\log w+O(1)$。超过 $N^{1/4}$ 的幂，倒数和 $\ll e^B/N^{1/4}$，取整也可忽略。禁素乘积用 Mertens，删去 $p\mid N,\ p>L^{83}$ 的影响为 $1+o(1)$。上界同理。$Z>e^B$ 时下界由单调性延续。

## 4　绝大多数格上没有重边

仅保留
$$
 T=\{x:x\ge N^{.9},\ (x,M)\le N^{.05}\}.
$$
丢掉的边际 $\mu(T^c)=O((B+H)/L)+O(N^{-.05})=o(H/B)$。的确 $\mathbb E\log D(n)\ll B$，$\mathbb E\log(n,M)\ll H$，后者可将 $\sum_{p\mid M}\log p/(p-1)$ 在 $p=L$ 处分开，两段分别为 $O(H)$ 和 $O(1)$。再丢 $n<N^{.95}$。

若 $x,y\in T$，真边满足 $xD+yD'=N$，其中 $D,D'\le N^{.1}$。$\gcd(x,y)\mid N$，故 $\gcd(x,y)\le N^{.05}$。两份不同解的 $D$ 相差至少 $y/\gcd(x,y)\ge N^{.85}$，不可能。因此
$$
 P_{xy}\le 1/(N-1),\qquad Q_{xy}\le N^{-1.6}                              \tag{P4}
$$
对充分大 $N$ 成立。第二式用
$\#\{1\le n<N:(n,M)=d\}=(N/d)\varphi(M/d)/(M/d)+O(\tau(M)+1)$，
对 $d\le N^{.05}$ 至少 $N^{.9}$。固定 $x$ 在所在组里最多有 $N^{.1}$ 个原像，两侧相乘即得。于是真图支撑上的比较图总质量在 $T^2$ 中至多 $N^{-.6}$。

## 5　合并两尺度

上界令 $Z=2(B+1)^2/\alpha$。若 $Z>e^B$，平凡界 $\mathbb E\sum|A'_{xy}|\le2$ 即够。否则只留 $T$ 中 $x,y\le N/Z$ 的格，记结果为 $A_0$。两图被删质量由 (P3)、(P4) 前的边际估计控制，且稀释后期望损失完全相同。剩余不超过 $N/Z$ 行，$\sum_{xy} |(A_0)_{xy}|^2\ll1/N$，故 (P1) 的两项 $J$ 分别 $\ll1/\sqrt{\alpha Z}$。$\mathcal V(A_0)\le\delta$，于是得上界。

下界先用 Jensen 得 $\delta$。再取 $Z=\max(2,\min(e^B,1/(2\alpha)))$，保留 $T$ 中 $x>N/Z$ 的行。其真图邻点数至多 $\lceil Z\rceil-1$，因为每个可能的 $D$ 满足 $1\le D<Z$。若 $Z=2$，每行至多一个邻点。其余情形每行至多 $1/(2\alpha)$ 个邻点。在 (P1) 的行范数下界只计这些真边所在的格。按 $v_j$ 恰一格保留计数，得到至少一半的真图行质量减去该支撑上的比较图质量。由 (P3)、(P4) 得所需下界。这里使用每格平均的原概率，未把随机标记当作先验可见的额外矩形检验。

对于 $\log(1/\alpha)=o(L)$ 的概率版本，限制在 $T^2$ 时每行或列绝对质量 $\ll N^{-.9}$，因为对应的 $x$ 有至多 $N^{.1}$ 个原像。替换一个标记使读数变化至多 $\alpha^{-2}$ 倍该质量。各变化界平方和 $\ll\alpha^{-4}N^{-.9}$，故有界差给出 $o(H/B)$ 的涨落。被删掉的质量在期望中即为 $o(H/B)$，再用 Markov 即可。

## 6　与真素数的距离

$\delta$ 是原始确定性失配，不被随机标记消去。尤其 $\alpha=1$ 时 (P2) 已蕴含 $\delta\gg H/B$。真实素数 $n$ 都在 $D(n)=1$ 这一低度端。若改为 $R(n)$ 为素数，则还允许 $n=D(n)p$，其中真正的素数端仍只是 $D=1$。以上结论允许挑取两侧任意集合，包括依据标记选择的集合，却没有把随机标记识别成素性。更尖锐的固定行反例与决定性条件见 HASH.md。
