# X53　反射谱顶档的精确重数和位移

[B] [推过]　记号、编号沿用 [TRANSFER](TRANSFER.md)。令 $v(j)$ 为 $j$ 的素数指数向量。下文只用原文 (2)、(3)、高低交叉界和已核的标准筛估计。

## 1　先消去其他高段

固定 $a>0$。取充分大的固定 $M=M(a)$，以 $B/M$ 为界分低高段。低段由 (3) 的限制证明有 $Q_J\le(a/4)Q_0$，各低段 $\theta_r<a/4$。在低段用 $Q_0/B$ 作内积，高段用 $x_r=\sqrt{m_r}u_r$ 作坐标。令
$$
 E_a=\{r:\theta_r=a\},\quad
 w_r(z)=\sum_{j:N-jr\in J}v(j)-z\sum_{j\le m_r}v(j)
 \quad(r>B/M).
$$
两和中 $j\ge1$，第一和自动有 $B<jr<2B$。$w_r(z)$ 只涉及 $p\le2M$。矩阵 $Q_J-z Q_0$ 的每一高段列与低段的交叉读数是 $w_r(z)\cdot u_-/\sqrt{m_r}$。

按两个块各自的 $Q_0$ 归一，原文的高低交叉范数为 $O_M(L^{-1/2})$。所有高段 $\theta_r$ 是固定有限集中的数。对 $z$ 在 $a$ 足够小的固定邻域，消去 $r\notin E_a$ 的高段，低段只受 $O_a(1/L)$ 的扰动，仍一致负定。写剩下的低段为 $-B P_z$，其中 $P_z$ 按低段内积表示，有
$$
 P_z=zI-T_-+O_a(1/L),\qquad
 \langle T_-u_-,u_-\rangle=Q_J(u_-)/B,\qquad c_a I\le P_z\le C_a I .
$$
令 $W_z$ 的列为 $w_r(z)/\sqrt{m_r}$，$r\in E_a$，$R u_-$ 为 $p\le2M$ 的素坐标读数，$R^*$ 取低段内积的伴随。再消去低段，$E_a$ 留下
$$
 (a-z)I+B^{-1} W_z^* R P_z^{-1} R^* W_z . \tag{A}
$$
由 (2)，$\|R\|\ll_M1$。$R$ 满射，故在 $z=a$，剩下的秩为 $d_a=\operatorname{rank} W_a\le\pi(2M)$。由惯性可精确读出
$$
 \#\{i:\lambda_i>a\}=\#\{r:\theta_r>a\}+d_a,\qquad
 \#\{i:\lambda_i=a\}=|E_a|-d_a .
$$
(A) 同时给出这一档所有位移满足 $0\le\lambda_i-a\ll_a |E_a|/B$。对 $a\ge\epsilon$，可取同一 $M(\epsilon)$，剩下只用有限多个常数。每个 $r\in E_a$ 使 $r,N-jr$ 同素，其中 $j\le2M$。由 [GCD](GCD.md) 所核 [Green–Tao 定理 1.1](https://arxiv.org/pdf/math/0405581#page=4) 对两式 $n,N-jn$ 的一致筛上界，坏模仅除 $jN$，得 $|E_a|\ll_\epsilon Bt/L^2$。因此 (4) 可改为
$$
 0\le\lambda_i-\theta_i^*\ll_\epsilon t/L^2\qquad(\max(\lambda_i,\theta_i^*)\ge\epsilon).
$$
由 (3) 可先把所需档限制在 $a\ge\epsilon/2$。有限个候选值的固定间隔保证编号对应。

## 2　固定素坐标的对偶矩阵

记 $D=\operatorname{diag}((p-1)^2/p)_{p\le2M}$。一致有
$$
 R P_z^{-1}R^* = z^{-1}D+O_a(\sqrt{t/L}). \tag{B}
$$
以下所有期望与协方差按 $[1,B]$ 均匀测度。对固定 $p$，
$$
 \operatorname{Var} v_p=p/(p-1)^2+O_p(L^2/B),\qquad
 \sum_{q\ne p,\ q\le B} q\operatorname{Cov}(v_p,v_q)^2\ll_p1/L.
$$
第一式按几何尾求和。第二式固定 $q^b\le B$，比较 $\lfloor B/(p^i q^b)\rfloor/B$ 与两项楼层均值的积。$p^i q^b\le B$ 的每项差 $O(1/B)$，大于 $B$ 的尾合计 $O_p(1/B)$。故对该 $b$ 的总差 $O_p((1+\log(B/q^b))/B)$。$q\le\sqrt B$ 时逐个 $q$ 得 $O_p(L^2/B)$，其平方加权和 $O_p(L^4/B)$。$q>\sqrt B$ 时只剩 $b=1$，按 $B/2^{j+1}<q\le B/2^j$ 用素数个数上界，得 $\ll_p\sum_{j\ge0}(1+j)^2 4^{-j}/L$。

由 (2) 的 $S\ll tV$ 和 Cauchy，低段上
$$
 \big\langle g_-,D_{pp}(v_p-\mathbb E v_p)\big\rangle
 =u_p+O_M(\sqrt{t/L}\,\|g_-\|_2).
$$
常数 1 在低段的近似物取 $k(n)=L^{-1}\sum_{q\le B/M}v_q(n)\log q$。由 $\|1-\log n/L\|_2\ll1/L$ 及含高素数的整数密度 $\ll_M1/L$，有 $\|1-k\|_2\ll_M L^{-1/2}$。所以 $R^*e_p$ 的加性函数与 $b_p=D_{pp}(v_p-(\mathbb E v_p)k)$ 之差在低段范数下为 $O_M(\sqrt{t/L})$。由协方差公式，$RR^*=D+O_M(\sqrt{t/L})$。

又 $|k(n)|\le2$ 于 $n\le2B$，$|J|\ll B/L$，固定 $p$ 的 $\sum_{s\in J}v_p(N-s)^2\ll_p B/L$ 由原文 $b(p^i)$ 对 $p^i\le\sqrt B$ 求和并平凡估计尾部。故 $Q_J(b_p)/B\ll_M1/L$，再用 $0\le T_-\ll_a I$，得 $\|T_-R^*\|\ll_a\sqrt{t/L}$。从 $P_z=zI-T_-+O_a(1/L)$ 左乘其有界的逆即得 (B)。

## 3　顶档最多两个特征值严格超过 1

令 $A,C$ 为原文 (5) 两类素数的计数。第一类 $w_r(z)=e_3$，$m_r=1$，第二类 $w_r(z)=e_3+e_5-z e_2$，$m_r=2$。故超过 1 的特征值恰有 $\mathbf1_{A>0}+\mathbf1_{C>0}$ 个。将重复列合并后，$z=1$ 处的主矩阵为
$$
 K=\frac1B
 \begin{pmatrix}
 4A/3&4\sqrt{AC}/(3\sqrt2)\\
 4\sqrt{AC}/(3\sqrt2)&151C/60
 \end{pmatrix}.
$$
若 $\mu_i$ 是 $K$ 递减排列的正特征值，则
$$
 \lambda_i-1=(1+O(\sqrt{t/L}))\mu_i .
$$
确实只需在 $0< z-1\ll(A+C)/B\ll1/L$ 内比较。去掉空类和同类内和为零的子空间，(A) 的第二项由 (B) 得到，按二次型夹在 $(1\pm O(\sqrt{t/L}))K$ 之间。两类计数相差任意倍数仍成立，因为先比较固定两列 $e_3,(e_3+e_5-ze_2)/\sqrt2$ 的正定 Gram 矩阵，再作同一对角合同变换 $\operatorname{diag}(\sqrt{A/B},\sqrt{C/B})$。最后比较 $z$ 两侧的正惯性。这里 $151/60=(4/3+16/5+1/2)/2$。

## 4　原文核查

* (4) 的 Schur 符号正确。原 $b(d)$ 所引讲义只覆盖 $d<B^{1-\epsilon}$。改引 [Montgomery–Vaughan，The large sieve (1973)，第 121 页定理 2 式 (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)，取 $x=1,y=4B,k=d,l=N$，$d\le2B$ 且至多两种素因子给 $\phi(d)\ge d/3$，非互素时单列。对照表 switched 分为素数集合的三个平移 $\delta=0,\pm2$ 后同样成立，剩余类换成 $N-\delta$。
* (11) 的光滑数范围与 [Hildebrand–Tenenbaum 定理 1.1 式 (1.8)–(1.10)](https://tenenb.perso.math.cnrs.fr/PPP/Survey_friables.pdf#page=5) 相符。分母替换代价 $O(t^3\sigma)=o(1)$。$u>t^2$ 时可用 $u\rho(u)\le\rho(u-1)$ 迭代得 $\rho(u)\le1/\lfloor u\rfloor!$。峰值用 65 位精度、139 项独立求得 $u_*=2.188611747084374364808\ldots$，$F(u_*)=.317350505503976619006\ldots$。原 energy.py 的有理区间端点异号和高度夹逼均正确。

## 5　位移相对误差还可改为 $O(1/L)$

在 §2 的楼层估计中，按同样的分段可得
$$
 \sum_{q\ne p,\ q\le B}|\operatorname{Cov}(v_p,v_q)|\log q
 \ll_p L^3/\sqrt B + \sum_{j\ge0}(1+j)2^{-j}\ll_p1.
$$
应用 (2) 时把 $u_q$ 写成残差与 $\lambda\log q$ 之和。残差对偶误差 $O_M(1/\sqrt L)$，斜率项误差 $O_M(\sqrt t/L)$，均按单位低段范数计。于是 $\|R^*e_p-b_p\|_2\ll_M1/\sqrt L$。令 $H$ 的列为 $b_p$，有
$$
 RR^*=RH+(RH)^*-H^*H+(R^*-H)^*(R^*-H)=D+O_M(1/L).
$$
这里 $RH=D+O_M(1/L)$ 直接由素坐标读出。$H^*H=D+O_M(1/L)$ 用到 $\mathbb E[(1+v_p)(1-k)]\ll_M1/L$。确实 $\log(B/n)/L$ 部分用 Cauchy，含高素数的整数密度 $O_M(1/L)$ 且这些整数的 $v_p$ 有界，因为余因子至多 $M$。

又 $RT_-R^*=O_M(1/L)$，由 $Q_J(b_p)/B\ll_M1/L$ 和上面的平方误差得到。以 $P_z=zI-T_-+O_a(1/L)$ 和一致谱隙比较逆，丢去 $O_a(1/L)$ 扰动后用
$$
 0\le (zI-T_-)^{-1}-z^{-1}I\ll_a T_- .
$$
故 (B) 及 §3 位移公式中的 $O(\sqrt{t/L})$ 均可改为 $O(1/L)$。

同样适用于每个固定正档。记 $\mu_{a,i}$ 为 $(aB)^{-1}W_a^*D W_a$ 的递减正特征值，$k_a=\#\{r:\theta_r>a\}$。则
$$
 \lambda_{k_a+i}-a=(1+O_a(1/L))\mu_{a,i},\qquad 1\le i\le d_a .
$$
在 (A) 中以 $z^{-1}D$ 替换中间矩阵，二次型相对误差 $O_a(1/L)$。再将 $z^{-1}W_z^*D W_z/B$ 换到 $a$，算子范数代价 $O_a(|z-a|\,|E_a|/B)\ll_a|z-a|/L$，吸收到第一项 $(a-z)I$。比较正惯性即可，允许 $W_a$ 有核。非零特征值还可改在固定阶的 $(aB)^{-1}D^{1/2}W_aW_a^*D^{1/2}$ 上读取。
