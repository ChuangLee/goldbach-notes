# X83　极大仿射过程的双对数界与稠密 CSP 的共同样本

2026-12-16 [B]。状态为推过。主结论是字母表的**平方对数样本数**。下面的证明自包含，最后用已经写出的共同变量归约。按自然对数计互信息，所有未注明的常数绝对。本文替代 [FUSION.md](FUSION.md) 的一般上界。预报部分的前身见 [DYNAMIC.md](DYNAMIC.md)。

## 1　问题与结论

给定 $s$ 行，每行 $m$ 个选择，列 $y$ 服从有限概率 $\nu$，每列有 $B$ 个动作。所有列策略 $f_y$ 都是概率向量。令 $j=(y,a)$，$F_j=\nu(y)f_y(a)$，故 $F$ 是总质量一的概率向量。令 $k=(i,u)$ 为行及其候选的组合，$V=(v_{kj})$ 为任意绝对值至多一的实矩阵。偏置 $c_{iu}$ 任意固定。记
\[
 Z_i(F)=\max_{u\le m}\left(c_{iu}+\sum_j v_{(i,u),j}F_j\right),
 \qquad L=\log(2mB).
\]
若 $g_i$ 是独立标准实高斯或独立公平符号，则
\[
 \boxed{\quad E\sup_F\sum_{i=1}^s g_i Z_i(F)\ \lesssim\ \sqrt s\,L .\quad} \tag{1}
\]
上确界允许限制到任意非空的固定子集。单边期望不受逐行加常数影响。若需绝对值而不减基准，须另控固定偏置。$B=1$ 时策略唯一，左端为零。

## 2　逐层编码

先对有限策略表取极大，打破平局后选 $F=F(g)$。令 $U_i(F)$ 是第 $i$ 行在终叶 $F$ 的一个最优动作，规定同分取下标最小者。把所有行动记为一个概率向量
\[
 \rho_{iu}=s^{-1}1_{\{U_i=u\}}.
\]
累积消息为 $C_n$，$n\ge0$，$C_{-1}$ 为空。写 $p_n=E[F|C_n]$，$q_n=E[\rho|C_n]$，对角矩阵用大写 $P_n,Q_n$。初值下标为 $-1$。记 $t_n=2^{-n}$，$D$ 是 KL 散度。

给定任一 $C_{n-1}$，在当前有限先验上，取使 $I(F;Y)+E d_n((F,\rho),Y)$ 最小的通道。附加随机性给定 $F$ 和先前消息后与 $g$ 无关。$Y=(p,q)$ 的域取两个有限概率单纯形之积，更新后的 $C_n$ 包含全部先前消息和 $Y$。失真为
\[
 d_n((f,r),(p,q))
 =\frac{D(f\|p)+D(r\|q)}{t_n}
  +\frac{\|\sqrt{Q_{n-1}}V(f-p)\|_2^2}{2t_n^2}.                \tag{2}
\]
二次项使用上一层的权，优化时固定。

**最优性细节。** 以 $X=(F,\rho)$ 记输入，在当前先验下对输出参考律 $M$ 最大化
$E_X\log Z_X$，$Z_x=\int e^{-d(x,y)}\,dM(y)$。约定无穷失真的指数为零。全部核值向量的凸包在有限维紧，且可同时使每个正概率输入的积分为正，故可取有限支撑的最优 $M$。向任一点 $z$ 的单侧变分给出
\[
 E_X[e^{-d(X,z)}/Z_X]\le1,
\]
在输出支撑上为等号。取转移概率 $M(y)e^{-d(x,y)}/Z_x$，输出边缘为 $M$，目标值为 $-E\log Z_X$。其他通道以自身输出边缘为参考用 KL 非负，证明此构造最优。给定每个输出，把重构改为两个后验均值，信息不增，Bregman 条件均值恒等式使平均失真下降两个点间的相同散度，故本来就有 $Y=(p_n,q_n)$。在这个输出下
\[
 E[e^{d(X,Y)-d(X,z)}\mid C_n]\le1 .
\]
给定输出后只剩有限失真的叶，扩回原先验至多加非负项。取 $\langle h,z-Y\rangle-d(z,Y)$ 的最大点，Bregman 三点恒等式给
\[
 \log E[e^{\langle h,X-Y\rangle}\mid C_n]
 \le \sup_z\{\langle h,z-Y\rangle-d(z,Y)\}.                  \tag{3}
\]
分别限制到 $p_n,q_n$ 的支撑面。熵的一阶导数保证最大点在该面的相对内部，一阶条件允许相差垂直于面平行空间的向量。由条件 Jensen，(3) 对下一层的均值增量亦成立。

以下固定层 $n$，简写 $t=t_n$，$p=p_n,q=q_n,p'=p_{n+1},q'=q_{n+1}$，$\Delta=p'-p$，$\mathcal C=C_n$。凡在当前码下使用的约束都在每一个有正概率的码字下成立。由 (3) 舍去二次项得
\[
 \log E[e^{\langle b,\Delta\rangle/t}\mid\mathcal C]
 \le t^{-1}\log \sum_j p_j e^{b_j-\sum_\ell p_\ell b_\ell}.       \tag{4}
\]
特别地，若 $|b_j|\le1$，右端至多 $t^{-1}\sum p_j b_j^2$，只需先对未减均值的坐标用 $e^x\le1+x+x^2$。对任意向量 $v$ 有
\[
 E[\langle v,\Delta\rangle^2\mid\mathcal C]\le t\sum p_j v_j^2.
\]
若 $|v_j|\le1$，则 $\langle v,\Delta\rangle/\sqrt t$ 有标准次高斯代理。舍去 (2) 中两个熵项也给出
\[
 E[\sqrt{Q_{n-1}}V\Delta\Delta^*V^*\sqrt{Q_{n-1}}\mid\mathcal C]
 \preceq t^2 I.                                             \tag{5}
\]
任意方向上只需对二次型的像向量做无约束优化。有限维下，(4) 的同一方差界对 $F-p_n$ 成立，故 $p_n\to F$ 于均方。$F$ 取有限多个值，所以 $Z(F)$ 的条件均值也收敛至本身。

**辅助观测。** 在当前码下，让 $D_1$ 记下一层的消息，$p',q'$ 都由它决定。可再从 $D_1$ 随机生成任意观测 $S$。只要新增随机性给定 $D_1,\mathcal C$ 后与终叶独立，由 (3) 的 $q$ 部分及熵变分，有
\[
 E[D(E[q'\mid S,\mathcal C]\|q)\mid\mathcal C]
 \le t I(D_1;S\mid\mathcal C=\text{当前码}).                    \tag{6}
\]
具体地，对每个观测结果，把 $D_1$ 的条件分布与原分布比较，用 (4) 的 $q$ 版得
$\langle b,E[q'|S,\mathcal C]\rangle-\log\sum q_k e^{b_k}\le t D(P_{D_1|S,\mathcal C}\|P_{D_1|\mathcal C})$，上确界即 KL。故任意由 $S,\mathcal C$ 确定的零一检验向量 $J$ 都满足
\[
 E[q'\cdot J\mid\mathcal C]\le
 2E[q\cdot J\mid\mathcal C]+ C t I(D_1;S\mid\mathcal C=\text{当前码}).       \tag{7}
\]
这里用 $x\le2y+C(x\log(x/y)-x+y)$。这一辅助观测只用于证明，不加入累积码。

## 3　随两侧边缘改变的谱

令 $M_n=\sqrt{Q_n}V\sqrt{P_n}$，奇异值平方记作 $\lambda$，含重数。$\sum\lambda\le1$。对任意固定 $A>0$，
\[
 \sum_{n\ge0} E\sum_{\lambda=\lambda(M_n)}\min\{A t_n,\lambda^2/(A t_n)\}
 \lesssim L .                                                \tag{8}
\]
这一结论也适用于 $\widehat M_n=\sqrt{Q_{n-1}}V\sqrt{P_n}$。

证明。写 $\Phi_u(M)=\sum_\lambda u\lambda/(u+\lambda)$。则
$\Phi_u-\Phi_{u/2}=\sum u\lambda^2/((u+\lambda)(u+2\lambda))$，每项至少为上式对应最小值的六分之一。又
\[
 \Phi_u(M)=\min_R\{\|M(I-R)\|_{\rm HS}^2+u\|R\|_{\rm HS}^2\},
 \qquad I-R=u(uI+M^*M)^{-1}=T .
\]
在 $M'$ 使用 $M$ 的最优 $R$ 得
\[
 \Phi_u(M')-\Phi_u(M)
 \le 2\langle MT^2,M'-M\rangle+\|M'-M\|_{\rm HS}^2.
\]
$MT^2$ 是 $M$ 乘右收缩，亦可写成左收缩乘 $M$，所以各列范数至多 $\sqrt{p_j}$，各行范数至多 $\sqrt{q_k}$。令 $h_p=\sum_j(\sqrt{p'_j}-\sqrt{p_j})^2$，$h_q$ 类似。平方差项至多 $2(h_p+h_q)$。展开 $M'-M$ 为两个单边根号增量项及其乘积。乘积项的 HS 范数至多 $\sqrt{h_p h_q}$。单边项使用
\[
 E[\sqrt{p'_j}-\sqrt{p_j}\mid\mathcal C]
 =- E[(\sqrt{p'_j}-\sqrt{p_j})^2\mid\mathcal C]/(2\sqrt{p_j})
\]
及相应列范数上界，行侧相同。零坐标以后恒零。故在同一 $u$ 上期望增量至多 $4E(h_p+h_q)$。这两个平方根距离分别由对应 KL 控制。两个概率鞅的总费用为
\[
 \sum_{n\ge0} E[D(p_n\|p_{n-1})+D(q_n\|q_{n-1})]\le \log B+\log m,   \tag{9}
\]
由熵望远镜及固定的列、行边缘得出。于是跨层望远镜，起点费用至多一，得到 (8)。

错位情形使用 $x\mapsto\min(\sqrt u,x^2/\sqrt u)$ 在 $x\ge0$ 上为 2-Lipschitz，奇异值列的平方距离和至多矩阵的 HS 平方距离。后者由奇异值迹不等式或实对称扩张的特征值重排可得。故错位费用至多同步费用的两倍加 $8\|M_n-\widehat M_n\|_{\rm HS}^2$，后项总和由 (9) 支付。此处没有假设错位的两组边缘构成联合鞅。

两个推论供后面使用。令 $a_1,a_2$ 为正的绝对常数，$R\ge1$，同步矩阵满足
\[
 \begin{split}
 \sum_n E\sum_{t e^{-a_1R}\le\lambda\le t e^{a_2R}}\lambda
     &\lesssim (1+R)L,\\
 \sum_n E\, t\sum_{\lambda>t e^{a_2R}}(1+\log(\lambda/t))
     &\lesssim (1+R)e^{-a_2R}L .
 \end{split}                                                \tag{10}
\]
第一式按 $\lambda/t$ 的二进制区间逐个应用 (8)。第二式对 $2^j e^{a_2R}<\lambda/t\le2^{j+1}e^{a_2R}$ 用 (8) 的秩项，再求 $2^{-j}(1+j+R)$ 的几何和。

## 4　预报的平方费用与消息总量

写 $W_k=\langle v_k,\Delta\rangle/\sqrt t$。有
\[
 \sum_{n\ge0} E\sum_k q_{k,n} W_k^2\lesssim L,\qquad
 \sum_{n\ge0}t_n I(F;C_n)\lesssim L .                         \tag{11}
\]
先证用 $q_{n-1}$ 的第一条。以 $\widehat M_n\widehat M_n^*$ 的 $\lambda\le t$ 谱投影为 $\Pi$，高部直接用 (5)，除以 $t$ 的条件费用至多 $t$ 乘高部维数。低部置 $K=V^*\sqrt{Q_{n-1}}\Pi\sqrt{Q_{n-1}}V$。矩阵每一元素绝对值至多一。令 $h=K\Delta$，熵变分逐条路径给
\[
 t^{-1}\|\Pi\sqrt{Q_{n-1}}V\Delta\|^2
 \le D(p'\|p)+\sum_j p_j(e^{h_j/t}-1-h_j/t).
\]
尽管 $h$ 依赖 $\Delta$，其各坐标是已知方向。由 (4)，$\log E[e^{h_j/t}\mid\mathcal C]\le t^{-1}\sum_\ell p_\ell K_{j\ell}^2=:b_j\le1$。最后一步由 $\widehat M_n\widehat M_n^*$ 在 $\Pi$ 上至多为 $t$ 及 $\|\sqrt{Q_{n-1}}Ve_j\|\le1$。故余项条件均值的加权和至多 $2\sum p_j b_j=2t^{-1}\sum_{\lambda\le t}\lambda^2$。由 (8)、(9) 得所需。换成 $q_n$ 时只须在 $q_{k,n}>2q_{k,n-1}$ 处用 (4) 的条件方差及 $q_{k,n}\lesssim q_{k,n}\log(q_{k,n}/q_{k,n-1})-q_{k,n}+q_{k,n-1}$。其他位置至多乘二。

编码与不发消息比较，Bregman 均值恒等式给
\[
 t_n I(F;C_n|C_{n-1})\le
 E[D(p_n\|p_{n-1})+D(q_n\|q_{n-1})]+
 \frac{E\|\sqrt{Q_{n-1}}V(p_n-p_{n-1})\|^2}{2t_n}.
\]
最后一项 $n=0$ 至多二，后续由已证的第一条收费。由链式法和几何求和，第二条成立。


## 5　下一层权和同一步响应

关键结论是
\[
 \boxed{\qquad\sum_{n\ge0} E\sum_k q'_{k} W_k^2\lesssim L .\qquad}       \tag{12}
\]
这里 $q'$ 和 $W$ 在同一步揭示。以下只用 (4)、(7)、(9)–(11) 及初等抽样。辅助观测的条件律允许依赖当前码及下一层消息，检验只读观测和当前码。

### 5.1　分层与直接支付的情形

取 $\eta=10^{-4}$。以下 $R$ 遍历足够大固定的二次幂 $R_0$ 及以后各个二次幂。只考虑 $R\le4/t$，因为 $|W|\le2/\sqrt t$。记 $D_0=D(p'\|p)$，这是下一层消息的函数。

* $W_k^2<R_0$ 可由 (11) 加 $C R_0 D(q'\|q)$ 支付，逐项使用 $x\le2y+C(x\log(x/y)-x+y)$。
* $R\le W_k^2<2R$ 且 $q'_k>e^{\eta R}q_k$ 时，有 $R q'_k\lesssim q'_k\log(q'_k/q_k)-q'_k+q_k$。每个 $k$ 在每步只落一个这样的区间，故由 (9) 支付。
* 若 $D_0>\eta R/8$，整条路径这一档至多付 $2R$，对这些二次幂相加至多 $C D_0$。

以下只需在 $D_0\le\eta R/8$、$q'_k\le e^{\eta R}q_k$ 上估计 $R\,1_{\{|W_k|\ge\sqrt R\}}$ 的 $q'$ 加权费用。每档发明一个观测 $S$ 和一个检验 $J_k=J_k(S,\mathcal C)$，然后使用 (7)。所有绝对常数都可依赖已固定的 $\eta,R_0$。

### 5.2　两个分解

对 $M=\sqrt Q V\sqrt P$ 的右奇异向量按奇异值平方分为三部
\[
 \mathcal L=\{\lambda<t e^{-5\eta R}\},\quad
 \mathcal H=\{\lambda>t e^{8\eta R}\},\quad
 \mathcal M=\{\text{其余}\}.
\]
每个 $v_k$ 按 $p$ 加权正交投影到三部，记为 $v_k^l,v_k^h,v_k^m$，即对列向量 $\sqrt P\,v_k^*$ 先普通投影再除以 $\sqrt P$，只用 $p$ 的正支撑。令
\[
 \sigma_k=\sum_j p_j(v_{kj}^m)^2,\qquad
 \sum_k q_k\sigma_k=\sum_{\lambda\in\mathcal M}\lambda,\qquad
 t\|v_k^m\|_\infty^2\le e^{5\eta R}\sigma_k.                     \tag{13}
\]
最后一步由 $\sum_\ell \lambda_\ell |e_\ell(j)|^2=p_j\sum_k q_k v_{kj}^2\le p_j$ 和 Cauchy，这里 $e_\ell$ 为普通右奇异向量。

若 $\sigma_k>e^{-16\eta R}$，在 $q'_k\le e^{\eta R}q_k$ 下，直接用 (4) 的标准次高斯尾。条件费用至多
\[
 2R\,e^{-(1/2-17\eta)R}\sum_k q_k\sigma_k.
\]
对 $n,R$ 求和由 (10) 支付。其余称作可检验的行，检验在其余的补集上取零。

把增量 $\Delta$ 分为 $\delta+b$。当 $p'_j>e^{\eta R}p_j$ 时令 $\delta_j=p'_j-p_j$，其余为零。令 $\alpha=\sum\delta_j$，故 $\delta\ge0$。用 $x\log x-x+1$ 的线性下界和二阶导数 $1/x$ 得
\[
 \alpha\le\frac{2D_0}{\eta R},\qquad
 \sum_j b_j^2/p_j\le 2e^{\eta R}D_0,\qquad
 D(\delta/\alpha\|p)\le 2D_0/\alpha+\log(1/\alpha) \quad(\alpha>0).
                                                               \tag{14}
\]
第三条用 $\sum_{p'_j>e^{\eta R}p_j}p'_j\log(p'_j/p_j)\le2D_0$。在待估的分支上 $\alpha\le1/4$。精确恒等式为
\[
 W_k=\frac{\langle v_k^l,b\rangle+\langle v_k^m,\Delta\rangle}{\sqrt t}
      +\frac{\langle v_k,\delta\rangle-\langle v_k^m,\delta\rangle+
                    \langle v_k^h,b\rangle}{\sqrt t}.                \tag{15}
\]
前两项作为误差，后三项分别估计。中部需要两次出现，借此保留原始行的逐坐标有界性。

### 5.3　前两项作为误差

每项的容许误差为 $\sqrt R/12$。若低部超出该值，先用 Chebyshev 的确定性形式再对 $q$ 加权。即使乘 $e^{\eta R}$ 并乘 $R$ 仍至多
\[
 144e^{\eta R}t^{-1}\|\sqrt Q V^l b\|^2
 \le 288 e^{-3\eta R}D_0.                                        \tag{16}
\]
这里 $V^l$ 的行是 $v_k^l$。对每个可检验的行，写 $X=\langle v_k^m,\Delta\rangle/\sqrt t$。由 (13)，
$\sqrt{Rt}\|v_k^m\|_\infty\le\sqrt R\,e^{-11\eta R/2}\le1$。由 (4)
\[
 E[\cosh(\sqrt R X)-1\mid\mathcal C]\le e^{R\sigma_k}-1\le2R\sigma_k.
\]
故第二项超误差的条件概率至多 $C R e^{-R/12}\sigma_k$。乘 $R e^{\eta R}q_k$ 求和由 (10) 支付。

### 5.4　观测索引与原始行抽样

先传一个有限索引。若 $D_0>\eta R/8$，索引为停用，所有检验取零。否则若 $\alpha\le\sqrt{tR}/12$，索引为默认，直接用零估计 $\langle v_k,\delta\rangle/\sqrt t$。若 $\alpha>\sqrt{tR}/12$，索引给出二次幂 $A$ 满足 $\alpha\le A<2\alpha$。默认之外的索引个数至多 $C(n+1)$。

索引的信息费以系数 $tR$ 计算。可用在默认位置给质量 $1-t/2$、剩余位置均匀分配 $t/2$ 的参考律。故每条路径的上界为
\[
 C t R\big(t+(n+1)1_{\{\text{非默认}\}}\big).
\]
第一项在 $R\le4/t$ 上几何求和后再对 $n$ 求和为绝对常数。非默认时由 (14) 或停用条件均有 $D_0\ge c R\sqrt{tR}$，其中停用情形用 $\sqrt{tR}\le2$。第二项至多 $C(n+1)\sqrt t\,D_0/\sqrt R$。二次幂求和及 $\sup_n(n+1)\sqrt{t_n}<\infty$ 使其由 (9) 支付。

索引为 $A$ 时，抽取
\[
 h=\left\lceil \frac{C_* A^2\log(e/A)}{tR}\right\rceil
\]
个条件独立样本，单次在 $j$ 上取概率 $\delta_j/A$，另设空符号补足质量一。以 $v_{k,\varnothing}=0$，用这 $h$ 次行值的平均乘 $A/\sqrt t$。其均值正是所求，且由 Hoeffding，超误差的概率给定下一层消息后对每个 $k$ 至多 $C\alpha^2$，$C_*$ 取充分大的绝对常数。这个界在给定下一层消息后成立，故对 $q$ 或 $q'$ 直接平均，无须乘 $e^{\eta R}$。误差费用 $C R\alpha^2$ 在每条路径上对 $R$ 求和至多 $C D_0$。确实 $\alpha\le\min(1/4,2D_0/(\eta R))$，在 $R$ 比 $D_0$ 小和大时分别作几何求和。

以各坐标 $p_j/2$、空符号 $1/2$ 作单次参考律，KL 至多 $\log2+D(\delta/\alpha\|p)$。在此分支 $A^2/(tR)>1/144$，故取整只改绝对常数。乘 $tR$ 后本项信息费用至多
\[
 C\left[\alpha D_0\log(e/\alpha)+
             \alpha^2\log^2(e/\alpha)\right].                    \tag{17}
\]
在实际使用的档上 $R\ge8D_0/\eta$。对这些二次幂，
$\sum_R\alpha\log(e/\alpha)\lesssim1$，
$\sum_R\alpha^2\log^2(e/\alpha)\lesssim D_0$。例如第一项用 $x\log(e/x)\lesssim\sqrt x$，第二项用 $x^2\log^2(e/x)\lesssim x$，再代入 (14)。这给出可和费用。

### 5.5　中部稀疏增量另用一份抽样

这一份的单次概率为 $(p_j+\delta_j)/2$，空符号概率 $(1-\alpha)/2$，参考律仍是 $p_j/2$ 与 $1/2$。在稀疏坐标 $p_j+\delta_j=p'_j$，其余与 $p_j$ 相同，故单次 KL 至多 $D_0$，由 (14) 的证明即见。取三组独立样本，每组
\[
 h_m=\left\lceil e^{-\eta R}/t\right\rceil .
\]
单组以中部行值的平均乘二，减去 $\sum p_j v_{kj}^m$，再除以 $\sqrt t$。空符号值为零。三组估计的中位数用于 (15)。各组的条件均值是 $\langle v_k^m,\delta\rangle/\sqrt t$，条件方差至多
\[
 C e^{\eta R} B_k,\qquad B_k=\sum_j(p_j+p'_j)(v_{kj}^m)^2 .
\]
对固定的 $k$，在给定下一层消息后由独立性、Chebyshev 和三组中至少两组出错的条件，中位数超误差的概率至多 $C e^{2\eta R} B_k^2/R^2$。回到当前码，(4) 对方向 $(v_k^m)^2$ 的方差界和 (13) 给出
\[
 E[B_k^2\mid\mathcal C]\le 4\sigma_k^2+t\sum p_j(v_{kj}^m)^4
 \le (4+e^{5\eta R})\sigma_k^2 .
\]
在可检验的行上，乘 $R e^{\eta R}$ 后至多 $C e^{-8\eta R}\sigma_k/R$。按 $q_k$ 加权后由 (10) 求和。这一份的全部信息费用在每条路径上至多
\[
 C\sum_{R\le4/t} R(e^{-\eta R}+t)D_0\lesssim D_0 .             \tag{18}
\]
此处必须另用以 $p$ 作底的观测。直接把上一份的 $\delta/\alpha$ 样本用于所有中部坐标会引入小 $\alpha$ 时的额外代价。

### 5.6　高部的高斯观测

在高谱的每个右奇异方向 $e_\ell$，写
\[
 z_\ell=\langle P^{-1/2} b,e_\ell\rangle.
\]
独立给出 $z_\ell$ 加方差 $t^2/\lambda_\ell$ 的中心高斯噪声。将带噪数代入
$\sum_{\ell\in\mathcal H}\langle \sqrt P\,v_k^*,e_\ell\rangle z_\ell/\sqrt t$
估计最后一项。误差的平方对 $q$ 加权后，期望为 $t\,\#\mathcal H$。由 Chebyshev，即使乘 $R e^{\eta R}$，超误差事件的加权费用至多 $C e^{\eta R}t\,\#\mathcal H$。由 (10) 可和。

每坐标参考律取方差 $t e^{8\eta R}$ 的中心高斯。按正态 KL 公式和 (14)，本项信息费用乘 $tR$ 后至多
\[
 C R t\sum_{\lambda>t e^{8\eta R}}\log(\lambda/t)
       +C R e^{-7\eta R}D_0 .
\]
因为 $\log(\lambda/t)>8\eta R$，有界项也可被前项吸收。两项分别由 (10)、(9) 支付。

### 5.7　合并

这些观测按索引选择，给定下一层消息后独立抽取各部分。以同一索引下的各个参考律之积及上述索引参考律组成联合参考，停用和默认位置没有使用的部分取常量。$I(D_1;S\mid\mathcal C=\text{当前码})$ 至多是条件观测律对这一联合参考的 KL 均值。上面的估计因此给
\[
 \sum_n\sum_{R\le4/t}tR I(D_1;S\mid C_n)\lesssim L .           \tag{19}
\]
只需对各 $n,R$ 分别做观测，无须把它们构成同一组消息。

在未停用且可检验的行上，以三份估计按 (15) 的符号相加，绝对值达到 $\sqrt R/2$ 时取 $J_k=1$。其他情况取零。只要五项误差分别至多 $\sqrt R/12$，$|W_k|\ge\sqrt R$ 必给 $J_k=1$，而 $J_k=1$ 必有 $|W_k|\ge\sqrt R/12$。上面所有误差成本都同时覆盖 $q$ 加权和 $q'1_{\{q'\le e^{\eta R}q\}}$ 加权。对原行抽样直接给定下一层消息再平均，其余超误差项允许先付 $e^{\eta R}$ 倍的 $q$ 权。

故 (7) 与 (19) 把剩余的左侧费用转成
\[
 C\sum_n E\sum_k q_{k,n}
       \sum_{R\le4/t}R\,1_{\{|W_k|\ge\sqrt R/12\}}+O(L)
 \lesssim\sum_n E\sum_k q_{k,n}W_k^2+O(L).
\]
由 (11) 得 (12)。各项非负，有限截断后可直接取极限。


## 6　同一个终叶获胜者与随机链

写 $z_n=E[Z(F)|C_n]$，$z_{-1}=EZ(F)$。给定 $C_n$ 再抽独立同律的终叶 $F^\dagger$。以
\[
 a_i=\langle v_{i,U_i(F)},F-p_n\rangle,\qquad
 b_i=\langle v_{i,U_i(F)},F^\dagger-p_n\rangle
\]
记本叶及交叉叶。两个极大值之差为正时至多 $a_i-b_i$。$b_i$ 给定 $(F,C_n)$ 后均值为零。因此
\[
 \operatorname{Var}(Z_i(F)|C_n)
 =E[(Z_i(F)-Z_i(F^\dagger))_+^2|C_n]\le E[a_i^2+b_i^2|C_n].
\]
对本叶，在整条路径上把 $F-p_n$ 展成后续均值增量之和，乘的是**同一个**终叶获胜者向量。以 $2^{-j/2}$ 作 $\ell_1$ 卷积得
\[
 \frac1s\sum_n t_n^{-1} E\sum_i a_i^2
 \lesssim \sum_n E\sum_k q_{k,n+1}W_{k,n}^2\lesssim L.
\]
先用 $p_J$ 代替 $F$ 而保留原标签，再令 $J\to\infty$ 即可。右侧等式的权来自给定 $C_{n+1}$ 的终叶分布，这正是 (12) 中下一层权的用途。

交叉叶在固定方向上用正交鞅差。其总费用等于
\[
 \frac1s\sum_n t_n^{-1} E\sum_i b_i^2
 =\sum_n\sum_{j\ge n}2^{-(j-n)}
      E\sum_k q_{k,n} W_{k,j}^2 .
\]
给定 $C_j$，当 $q_{k,n}\le2q_{k,j}$ 时用 (11)。在反面用每个方向的条件二阶矩至多一，以及
$\sum_{q_{k,n}>2q_{k,j}}q_{k,n}\lesssim D(q_j\|q_n)$。后者由 $x\log(x/y)-x+y\gtrsim y$ 在 $0\le x\le y/2$ 成立。由熵望远镜 $E D(q_j\|q_n)=\sum_{\ell=n+1}^j E D(q_\ell\|q_{\ell-1})$。每个增量的总系数至多 $\sum_{h\ge1}h2^{-h}=2$，故交叉叶也是 $O(L)$。从而
\[
 \sum_n t_n^{-1}E\|Z(F)-z_n\|_2^2\lesssim s L .
\]
每个 $Z_i$ 的直径至多二。再以正交鞅差和 $\sum_{n<j}2^n=2^j-1$ 得
\[
 \sum_n t_n^{-1}E\|z_n-z_{n-1}\|_2^2
 = E\|Z(F)-EZ(F)\|_2^2+\sum_n t_n^{-1}E\|Z(F)-z_n\|_2^2
 \lesssim sL.
\]
每个消息 $C$ 满足 $E\|E[g|C]\|_2^2\le2I(g;C)$，由独立标准次高斯的矩母函数和熵变分可得。$F$ 是 $g$ 的函数，通道只依赖 $F$ 及先前码，故 $I(g;C_n)=I(F;C_n)$。望远镜和加权 Cauchy 给
\[
 E\langle g,Z(F)\rangle
 \le \sqrt{2\sum_n t_n I(F;C_n)}
       \sqrt{\sum_n t_n^{-1}E\|z_n-z_{n-1}\|_2^2}
 \lesssim\sqrt s\, L .
\]
这一随机链步骤亦见 [Zhou、Tian、Liu，Thm 3 (15)](https://arxiv.org/pdf/2201.12192#page=6)。由 (11) 得 (1)。最后对原策略集合取越来越细的有限近似。增量受 $2\sum_i |g_i|$ 控制，故可取极限。

## 7　无放回共同变量样本

以下把 $k$ 改用于元数，$q$ 改用于样本数。给定 $N$ 个变量、$m$ 个标签和每个有序互异 $k$ 元组上的独立指定报酬表，取值在 $[-1,1]^d$。元组内部有重复顶点时补零。对 $A\subseteq[N]$ 令 $P_A$ 为其均匀律，赋值 $f(x)$ 是 $m$ 上的概率向量，定义
\[
 H_A(f)=E_{\mathbf x\sim P_A^k}
      \sum_{\mathbf a} w(\mathbf x,\mathbf a)\prod_{\ell=1}^k f(x_\ell,a_\ell).
\]
令 $K_A$ 为所有分数赋值得到的向量集合，或所有纯赋值得到的向量集合。所有坐标和所有出现位置共用同一个赋值。取均匀无放回的 $q$ 个变量组成 $S$。若 $k\ge2$，$N\ge q\ge k$，则以 $\ell_\infty^d$ 计 Hausdorff 距离有
\[
 \boxed{\quad E d_H(K_S,K_{[N]})
 \lesssim \frac{k^{3/2}}{\sqrt q}
             \log\!\big(2m(1+2dm^{k-1})\big).\quad}                \tag{20}
\]
分数版本及标量单个最优值还可乘 $\sqrt{1-q/N}$。

**归约。** 以下复述 [APPLICATIONS.md](../X73/APPLICATIONS.md) 的 A1，代入本稿 (1)。写 $V_0=[N]$。逐槽把 $P_S f$ 换成 $P_{V_0}g$，其余位置依次使用已换与未换的一端。看第 $\ell$ 槽时令其余 $k-1$ 槽的标签分布任意独立选择，允许质量小于一。取任意对偶向量 $\|\lambda\|_1\le1$，把表与 $\lambda$ 配对，并把其余位置依样本或总体的相应均匀律和所选标签平均，得到函数 $h_\ell(x,a)$。取各槽可得函数集之和，再取凸包记作 $\mathcal H$，它关于取负对称。逐槽伸缩保证
\[
 \|H_S(f)-H_{V_0}(g)\|_\infty
 \le\sup_{h\in\mathcal H}
     \{P_S\langle f,h\rangle-P_{V_0}\langle g,h\rangle\}.
\]
给定 $f$ 先对 $g$ 极小化，有限维双线性极小极大允许交换，再对 $f$ 取上确界。反向用对称性同理。故分数值域的双向距离至多
$\sup_{h\in\mathcal H}|(P_S-P_{V_0})\max_a h|$。取凸包的是测试函数，所得结论保留原始非凸值域。

引入独立同律的 $S'$，用 Jensen 把 $P_{V_0}$ 在上述差内换成 $P_{S'}$，保持原测试族。令 $r=|S\setminus S'|$，$r=0$ 不产生误差。否则对两个差集均匀配对，抽 $s=\lceil r/k\rceil$ 对。原差是选中差之和的条件均值乘 $r/(q s)$。把上确界移入期望。原测试中用 $S$ 的每一槽都可扩大为 $S$ 加选中伙伴的集合，分母仍为 $q$，因允许零标签而包含原测试。给定各选中对的无向形式、其余对的方向与交集后，新域固定，选中对的方向是独立公平符号。这与 [Bender、Krauthgamer，Lemma 2.7](https://arxiv.org/pdf/2611.03205#page=12) 的独立副本增广思路相同。

扩大后的各槽重新归一，外乘因子至多 $(1+s/q)^{k-1}\le e^2$。于是 $h/(ke^2)$ 可写为 (1) 的一张表。列先均匀选槽编号，再按相应均匀律抽其余位置的顶点元组。列动作是坐标编号、正负号与其余 $k-1$ 个标签的组合，再加一个零动作，即 $B=1+2dm^{k-1}$。以 $|\lambda_j|$、标签概率乘积和对应的外乘因子除以 $e^2$ 之积作概率，余量给零动作。所有凸组合仍可表示。放宽到任意条件列标签概率只增加上界。两侧分别应用 (1)，绝对值拆为正负，零动作保证各上确界非负。得条件均值上界 $C r k \log(2mB)/(q\sqrt s)$。用 $r/\sqrt s\le\sqrt{kr}$ 和 $E r=q(1-q/N)$ 得分数版本。

给定任意分数赋值，各顶点独立取整。由于元组互异，各目标的期望保持不变。任一顶点改变至多影响每个目标 $2k/|A|$，由有界差分和并合界存在一个纯赋值在全部目标上同时相差 $O(k\sqrt{\log(2d)/|A|})$。两端各取整一次便得到 (20)。单个标量最优值在分数、纯版本完全相等，故仍有有限总体修正。

特别地 $d=1$，取任意固定成功概率大于 $1/2$ 且小于一，绝对精度 $0<\epsilon<1$ 时所需变量数为
\[
 q=\min\{N,\ \lceil C k^5\log^2(2m)/\epsilon^2\rceil\}.             \tag{21}
\]
若总体小于 $k$，报酬恒零。达到全体时直接读取全体。按总体大小的 $k$ 次方和样本大小的 $k$ 次方分别归一。若采用无序支撑的均匀平均，可将各个排列放同一约束，去掉 $(N)_k/N^k$ 与 $(q)_k/q^k$ 的有限总体因子。$N\ge q\ge2k^2$ 时两者都至少一半，相差 $O(k^2/q)$，不会改变 (21)。

## 8　下界口径

[AND.md](../X73/AND.md) D1–D5 给出一般布尔谓词、按触及的不同变量数计、允许自适应与任意后处理的 $\Omega((\log m)^2/\epsilon^2)$ 下界。其核心行标签是一对 Walsh 字符，列标签是同时回答的多个符号。对偶距离为检查总数的常比例，检查数为 $\Theta((\log m)^2)$。带噪检查的先验区分代价再乘 $\epsilon^{-2}$。该下界在足够大的总体、足够小的 $\epsilon$、增长的 $m$ 上成立。对固定 $k>2$，令额外槽标签全无作用，每个互异有序补全沿用头两槽的表。总体归一化最优值只乘 $(N-2)_{k-2}/N^{k-2}$，趋于一。任何 $k$ 元输入在已触及变量上的查询可由同一批变量上的二元输入模拟。因此固定元数时 (21) 的字母表和精度两项同时匹配该下界。尚未匹配 $k$ 本身的幂、任意 $d$ 的下界，或不平衡的两个字母表下的全部精细依赖。

固定 $k$ 的估值结果回应 [Bei、Wu 第 32 页 §8](https://arxiv.org/pdf/2611.03468#page=32) 的多对数字母表与平方精度问题。不同的原文归一化和先例定位见 [CSP-SOURCES.md](../X73/CSP-SOURCES.md)。本文的样本量按变量计，未限制读入样本后完成优化的计算时间。
