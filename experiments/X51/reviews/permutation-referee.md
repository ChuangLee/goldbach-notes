# [B] X51　置换反射命题的独立复核

[推过] 审查范围为 [permutation-prior](permutation-prior.md) 的式 (1) 和 [permutation-check](permutation-check.md) 的式 (2)–(7)，以及两式之间的量词。复核结果支持以下结论。对每个固定 $\varepsilon>0,A>0$，除 $O_{\varepsilon,A}(X/\log^A X)$ 个偶数外，$N\in[X,2X]$ 的真实窗口
$$
\mathcal R_N=\{N-p:p\in(N/4,N/3]\text{ 素},\ \mu^2(N-p)=1\}
$$
中存在不交的等势子集 $U,V$，每个正整数 $d\le N^{1-\varepsilon}$ 上的整除个数完全相同，而素数行数相差 $\gg_\varepsilon S(N)N/\log^2N$。$S(N)$ 按 [X50 §1](../../X50/RESULTS.md)。子集取无重数的真实地址。这里的存在性针对可任取子袋这一输入类。若公开全部原始地址，素数行数就已由地址确定。常数可不有效。

**主要处置。** KKL 命题 4.9 的明文范围比所引两个引理宽。下面对用到的最高次唯一情形给出独立证明，精确保留两次拼接的尺度。它允许多一枚重复方向。对 KKL 定理 1.10 的多重指标与差分支撑，改从命题 8.1、7.5 推出所需特例。素数输入专门对齐实零点阈值。未发现必须降低结论的障碍。[复核数据与原文地址](permutation-referee.json) 记录版本、定位和范围。

## 1　原文不能直接补写的一步

[KKL v3 pp.33–34](https://arxiv.org/pdf/2407.08636#page=33) 命题 4.9 写 $H,M\le T\delta^{-T}K$，在字面上确实允许 $H=M=K$。证明接着把引理 4.3 迭代后调用引理 4.4。[pp.25–27](https://arxiv.org/pdf/2407.08636#page=25) 的引理 4.3 实际要求 $H\le\delta^2 K/16$，引理 4.4 要求 $M\le\delta^{2^\ell}K/16^{2^\ell-1}$。迭代中各处的 $\delta$ 还有固定幂损失。[§9 pp.59–60](https://arxiv.org/pdf/2407.08636#page=59) 自己用的是 $H=M\asymp\delta^cK$。[期刊版 pp.44–45](https://ruj.uj.edu.pl/server/api/core/bitstreams/49eb2b2a-620b-47fc-a031-ed6d495a8c8f/content#page=44) 也保留了命题的宽范围。

**反例只针对强行放宽引理 4.4 的原方向数。** 记 $e(y)=\exp(2\pi i y)$，取 $P(t)=t$，$g(x)=1_{[L]}(x)e(x/(2K+1))$，$f_0=\bar g$，$K\to\infty$ 且 $K/L\to0$。则
$$
\left|\sum_x f_0(x)\mathbb E_{t\in[K]}g(x+t)\right|
=\left|L\mathbb E_{t\in[K]}e(t/(2K+1))\right|+O(K)
\sim (2/\pi)L.
$$
可是在 $M=K$ 时，$\sum_x|\mathbb E_{z\in[\pm K]}g(x+z)|^2=O(K)$，因为完整的 $2K+1$ 个连续角色之和为零。故不能把引理 4.4 的同一个一方向下界直接搬到此尺度。命题 4.9 允许改变方向数，以下保留这一自由度。

## 2　整数全步长的 PET，允许任意参数权

记 $[\pm K]=[-K,K]\cap\mathbb Z$，$\Delta_v g(x)=g(x)\overline{g(x+v)}$。$B(g;E_1,\dots,E_s)$ 表示以底点求和、方向各自取两个独立均匀元素之差的盒量，等于盒范数的 $2^s$ 次方。固定 $d\ge2$ 和初始项数。所有 $P_j$ 均为一元整系数多项式。$P_1$ 为唯一 $d$ 次项，首系数 $c\ne0$，其余各项次数较低。设绝对值至多 $1$ 的函数均支于各自长度至多 $L$ 的整数区间，$g=f_1$，$|w(t)|\le1$，且
$$
  \left|\sum_x f_0(x)\mathbb E_{t\in[K]}w(t)
           \prod_{j=1}^\ell f_j(x+P_j(t))\right|\ge\delta L,
  \qquad |c|d!K^d\le L . \tag{R1}
$$
允许低位系数任意大。则存在仅依 $d,\ell$ 有界的 $r,s$ 和 $s$ 个非零形式 $C_i\in\mathbb Z[h_1,\dots,h_r]$，每个形式为 $c\,d!$ 乘若干互异 $d-1$ 次无平方单项式之和，使
$$
 \mathbb E_{\mathbf h\in[\pm K]^r}
       B(g;C_1(\mathbf h)[\pm K],\dots,C_s(\mathbf h)[\pm K])
       \gg \delta^{O(1)}L .                                    \tag{R2}
$$
方向可重复。这里 $r\ge d-1$ 且 $s\ge2$。此节自证，形式规则与 [KKL 定义 4.1–4.2、4.5 和命题 4.7–4.8](https://arxiv.org/pdf/2407.08636#page=25) 对照。

### 2.1　形式下降和首项

将常数项平移入各函数，同一个形式下合并函数，常数多项式并入 $f_0$。之后始终把已经产生的 $\mathbf h$ 当作不定元，判断是否为零或相同一律在 $\mathbb Z[\mathbf h][t]$ 中进行。只对形式相同者合并，数值上碰巧相同的保留原编号。当前正规族记为 $Q_0=0,Q_1,\ldots,Q_a$，其中 $Q_1$ 是目标且次数最高，所有 $Q_j(0)=0$。非零成员互异。记 $D=\deg_t Q_1$。对 $j\ne1$，包括 $j=0$，以 $e_j=\deg_t(Q_1-Q_j)$ 表示差的次数。归纳不变量为
$$
 \operatorname{lc}_t(Q_1-Q_j)
   = c\,\frac{d!}{e_j!}\sum_{I\in\mathcal A_j}\prod_{i\in I} h_i,
 \qquad \varnothing\ne\mathcal A_j\subseteq
       \{I\subseteq[r]:|I|=d-e_j\}.                             \tag{R3}
$$
初始 $e_j=d$，$\mathcal A_j=\{\varnothing\}$。

若 $D>1$，从 **非零成员** 中取次数最低的枢轴 $Q_m$。若所有成员同次，优先选与 $Q_1$ 首系数不同者。若所有首系数也相同，可任选非零成员，仅有目标时可选目标。置 $u=h_{r+1}$，$\sigma_u Q(t)=Q(t+u)-Q(u)$，新族为
$$
 (\sigma_u Q_j-Q_m,\ Q_j-Q_m)_{1\le j\le a}.
$$
删零、合并相同形式，指定第一支 $\sigma_u Q_1-Q_m$ 为新目标。它与平移分支中其他成员的差是 $\sigma_u(Q_1-Q_j)$，故首项不变。与未平移分支的差为
$$
 (Q_1-Q_j)+(\sigma_u Q_1-Q_1).
$$
后一项次数 $D-1$，首系数为 $D u\operatorname{lc}_t Q_1$，适用旧式 (R3) 的 $j=0$。若 $j=1$ 仅余后一项。若两项同次，两组指标因是否含 $u$ 而不交。这也处理了 $j=m$ 即新零项。故 (R3) 保持，目标在形式上唯一，绝不会与别项合并。若枢轴低于 $D$ 或首系数不同，新目标仍为 $D$ 次。其余情形全部降为至多 $D-1$ 次，目标恰为 $D-1$ 次。

以各次的**不同首系数个数**从高次往低次排列。枢轴次数以上不变，在枢轴次数处所有首系数减去枢轴首系数并删零，减少一种。该非负整数向量严格按字典序下降。每一步成员数至多翻倍，所以步数有仅依 $d,\ell$ 的上界。具体地，向量的可能后继数有限，若深度无界则可逐次选仍有任意深后继的分支，得到无穷下降矛盾。停在 $D=1$。此时 $Q_j=b_j(\mathbf h)t$，且每个 $b_1-b_j$ 的形式都由 (R3) 给出，$b_0=0$。特别地，至少已有 $d-1$ 个新变量。

### 2.2　非线性阶段的精确展开

每一步对已固定的 $\mathbf h$，设当前和为
$$
 A_{\mathbf h}=\sum_x F_0(x)\mathbb E_{t\in[K]} w_{\mathbf h}(t)
                \prod_{j=1}^a F_j(x+Q_j(t)).
$$
所有函数可随 $\mathbf h$ 变化，目标始终是 $g$ 的平移。各函数仍支于某个长至多 $L$ 的区间，权绝对值至多一且在 $[K]$ 外为零。Cauchy–Schwarz 对 $x$ 消去 $F_0$。展开剩下的平方，取正本 $t+u$、共轭本 $t$，再以 $x-Q_m(t)$ 代替 $x$。归一化因子为 $(2K+1)/K\le3$。新权恰为 $w_{\mathbf h}(t+u)\overline{w_{\mathbf h}(t)}$，所有越界项已自动消失。把 $Q_j(u)$ 吸入新函数，原枢轴的未移分支成为新底点函数，支撑长度仍至多 $L$。得
$$
   |A_{\mathbf h}|^2\le 3L\,\mathbb E_{u\in[\pm K]}|A_{\mathbf h,u}|.
$$
对旧参数平均并用 Jensen，再按形式下降迭代，线性阶段有 $\mathbb E_{\mathbf h}|A_{\mathbf h}|\gg\delta^{O(1)}L$。这一步没有缩减 $K$，也没有把 $[K]$ 换成周期区间。


### 2.3　线性终局，额外一枚方向

固定 $\mathbf h$。此时
$$
 A=\mathbb E_{t\in[K]}w(t)\sum_x\prod_{i=0}^a F_i(x+b_i t).
$$
先对 $t$ 用 Cauchy–Schwarz 消去任意 $w$，取两底点之差为 $\tau$。由目标函数支撑知 $|\tau|\le L$，于是
$$
 \frac{|A|^2}{2L+1}\le
 \mathbb E_{\tau\in[\pm L]}\sum_x\mathbb E_{t\in[K]}
       \prod_{i=0}^a \Delta_\tau F_i(x+b_i t).                 \tag{R4}
$$
此处保持 $\tau$ 的完整平均。依次删去每个 $j\in\{0,\dots,a\}\setminus\{1\}$。每次在和内作 $x\mapsto x-b_j t$，使第 $j$ 项与 $t$ 无关。对 $(x,\tau,\text{已产生的增量})$ 一起作 Cauchy–Schwarz，去掉第 $j$ 项，代价至多 $L$，因为它仍含原 $F_j(x)$ 或其共轭。精确展开 $t,t+v_j\in[K]$，再移回 $x$，此时取正本 $t$、共轭本 $t+v_j$。每个幸存的第 $i$ 项多一层 $\Delta_{(b_i-b_j)v_j}$。$v_j$ 在 $[\pm K]$ 均匀平均，归一化代价 $\le3$。新边界权由旧边界权的两份乘积及区间指示组成，只依 $t,\mathbf v$，取值在 $[0,1]$。这里的起始边界权是 (R4) 的常数一。

删到仅余目标后作 $x\mapsto x-b_1t$。写 $J_*=\{0,\dots,a\}\setminus\{1\}$，
$$
 G_{\mathbf v}(x)=\left(\prod_{j\in J_*}\Delta_{(b_1-b_j)v_j}\right)F_1(x)
$$
其中乘积表示差分算子复合。$G_{\mathbf v}$ 仍支于原目标区间。故
$$
 \mathbb E_{\tau\in[\pm L]}\sum_x\Delta_\tau G_{\mathbf v}(x)
   =\frac{|\sum_xG_{\mathbf v}(x)|^2}{2L+1}\ge0 .
$$
对每个 $\mathbf v$ 可以放掉剩余边界权。由 (R4) 和每次平方的代价，
$$
 \mathbb E_{\mathbf v\in[\pm K]^{J_*}}\left|\sum_xG_{\mathbf v}(x)\right|^2
      \gg (|A|/L)^{2^{a+1}}L^2 .                               \tag{R5}
$$

由 (R3) 及 (R1)，$|b_1|K\ll L$，常数仅依 $d,\ell$。用平移不变性和 Cauchy–Schwarz 插入一枚额外的方向，
$$
 \left|\sum_xG_{\mathbf v}(x)\right|^2
 \le (L+2|b_1|K)\sum_x
    \left|\mathbb E_{z\in[\pm K]}G_{\mathbf v}(x+b_1 z)\right|^2.
$$
右端逐 $\mathbf v$ 非负。两个独立 $[\pm K]$ 变量之差的概率质量在 $|v|\le K$ 上至少是该区间均匀质量的一半。故逐坐标用差分分布支配原均匀分布，得到方向 $(b_1-b_j)[\pm K]$（$j\in J_*$）及额外 $b_1[\pm K]$ 的盒量下界。若某一方向数值为零仍合法。平移目标不改盒量，最后对 $\mathbf h$ 用 Jensen 即得 (R2)。整个论证没有要求所有中间形式在特定数值参数上仍互异。

### 2.4　缩小尺度的备选

若保留 prior §3.2 先消掉外部参数权，再按 KKL 两条小尺度引理重走，先固定反设的 $\delta=(\log X)^{-B_0}$，再选足够大的常数 $D_0$。把输出用的 $H=M$ 改成 $\lfloor K(\log X)^{-D_0}\rfloor$。有限轮迭代中，把前轮平均至少一半的贡献留给当前大值，故每次所需阈值都至少为某个固定负对数幂。非线性引理内部可取 $\lfloor H/2\rfloor$，其差分核支于 $[\pm H]$，点质量为 $O(1/H)$。线性阶段若调用要求斜率非零的版本，先删去某个 $b_i$（$i\ne0$）或 $b_i-b_j$（$i\ne j$）为零的参数。各式形式非零，逐变量数根给出 $O(1/H)$ 的损失。应用中中间函数支撑可共置于长 $O(X)$ 的区间，因所有 $t$ 参数的平移均在固定倍 $K$ 内，原平移乘积在该范围为 $O(X)$。

精确的缩步也可直接在 §2.2–2.3 做，仍保留原 $t$ 区间。对支于 $[K]$ 的被平均量 $J(t)$ 写 $K^{-1}\sum_{t=1-B}^{K+B}\mathbb E_{z\in[\pm B]}J(t+z)$。消去当前枢轴时把这个外层 $t$ 也放入 Cauchy 的外部，代价至多多乘 $(K+2B)/K\le3$。平方后以 $t+z'$ 为底变量重编号，增量为 $z-z'$，其余过程相同。非线性步取 $B=\lfloor H/2\rfloor$，取绝对值后用均匀 $[\pm H]$ 支配差分核。线性删项步取 $B=M$，正好产生所需的差分分布，额外方向也用 $M$。故可单独推出此小尺度版本。

应用时令 $Y=H^d$，仅将一个 $R_j$ 的未取整值额外乘 $(\log X)^{-dD_0}$，原有其余 $R_j$ 保持不变。则 $\prod R_j\asymp Y$，$d!\prod R_j\le Y$ 仍用常数余量保证。参数平移只会更短，重编号恒等式逐参数成立，每个 $R_j$ 仍有固定正幂长度。两次拼接后 $Y^2\asymp X/(\log X)^{2dD_0}$，在最后全局化时每个方向只多损 $O((\log X)^{2dD_0})$。全部误差仍能由任意对数幂的素数输入承担。


## 3　所用的齐次拼接，直接从 KKL 命题 8.1 导出

原文 [v3 p.7](https://arxiv.org/pdf/2407.08636#page=7)、[p.57](https://arxiv.org/pdf/2407.08636#page=57) 定理 1.10 输入为 $r$ 变量，最高次数 $d\le r$，输出 $E_j$ 的求和指标却为 $\{0,1\}^{d}$。[期刊版 pp.10、76](https://ruj.uj.edu.pl/server/api/core/bitstreams/49eb2b2a-620b-47fc-a031-ed6d495a8c8f/content#page=76) 也如此排印。[v3 pp.58–59，(56)–(57) 和 §9](https://arxiv.org/pdf/2407.08636#page=58) 以及 [期刊版 pp.77–79](https://ruj.uj.edu.pl/server/api/core/bitstreams/49eb2b2a-620b-47fc-a031-ed6d495a8c8f/content#page=77) 实用的是 $\{0,1\}^{r}$。另据 [v3 p.15](https://arxiv.org/pdf/2407.08636#page=15)，$\mu_M$ 为两个 $[\pm M]$ 变量之差，支撑是 $[\pm2M]$，在展开 (55) 时应包含这整段。以下直接处理这两处。只需 [v3 pp.56–57 命题 8.1](https://arxiv.org/pdf/2407.08636#page=56)，与 [期刊版 pp.74–75](https://ruj.uj.edu.pl/server/api/core/bitstreams/49eb2b2a-620b-47fc-a031-ed6d495a8c8f/content#page=74) 同。以下反集中论证是 [§7 式 (50)、引理 7.3、命题 7.5 和引理 7.8](https://arxiv.org/pdf/2407.08636#page=48) 在所需范围的重述与推导。

设 $H=M$，$1\le D\le r$，$Y=H^{D+1}$，$a$ 为非零整数且 $|a|Y\le L$。各方向
$$
 C_j(\mathbf h)=a\sum_{I\in\mathcal A_j}h_I,\qquad
 h_I=\prod_{i\in I}h_i,\qquad
 \varnothing\ne\mathcal A_j\subseteq\{I\subseteq[r]:|I|=D\}.
$$
已知 $\mathbb E_{\mathbf h\in[\pm H]^r}B(g;(C_j(\mathbf h)[\pm M])_{j\le s})\ge\lambda L$，$|g|\le1$，支于 $[L]$。只用 $\lambda$ 至少为固定负对数幂、$H$ 至少为固定正幂的范围。则有固定 $s'\ge2$ 使
$$
 B(g;\underbrace{a[\pm Y],\ldots,a[\pm Y]}_{s'})
         \gg \lambda^{O(1)}L .                                   \tag{R6}
$$

### 3.1　联合分布上界

在 KKL 命题 8.1 取环境维数 $1$，次数 $D$，系数界 $|a|$，目标长度 $L$，分枝数 $4$。要求 $H^D M|a|\le L$。得固定 $t_0\ge4$，及由每层在 $[t_0]$ 选递增四元组所构成的索引集 $\mathcal K$。用 $h_{l;k_1,\ldots,k_l}$ 表示第 $l$ 层各路径上的独立 $[\pm H]$ 均匀量。对 $\mathbf k\in\mathcal K$，简写
$$
 H_l(\mathbf i)=h_{l;k_{1,i_1},\ldots,k_{l,i_l}},
 \qquad \mathbf i=(i_1,\ldots,i_r)\in[4]^r .
$$
命题给出下界 $\gg\lambda^{O(1)}L$ 的量，是先在这些 $h$ 上平均的盒量，每个 $(j,\mathbf k)$ 对应一个方向多重集
$$
 \sum_{\mathbf i\in[4]^r} C_j(H_1(\mathbf i),\ldots,H_r(\mathbf i))[\pm M].
$$
固定 $\eta$ 为充分小的常数乘 $\lambda$ 的充分大固定幂。要求同层不同路径的 $h$ 两两相距至少 $\eta H$，三条不同路径的两个同基差的 gcd 至多 $\eta^{-1}$。每对第一种坏事件概率 $O(\eta+H^{-1})$，每组三条路径第二种的坏概率至多
$\sum_{\eta^{-1}<q\le2H}O((q^{-1}+H^{-1})^2)+O(H^{-1})=O(\eta+H^{-1})$。
路径数固定且 $H\gg\eta^{-1}$，故可舍去这些坏参数，盒量本身至多 $L$。

固定剩余的全部 $h$。展开各个方向，每个 $(j,\mathbf k,\mathbf i)$ 使用独立 $m_{j\mathbf k\mathbf i}$，即两个 $[\pm M]$ 均匀变量之差，点质量 $\le1/(2M+1)$，支于 $[\pm2M]$。对固定 $j,\mathbf k$，简记 $m_{\mathbf i}$。定义
$$
 n_I=\sum_{\mathbf i\in[4]^r}m_{\mathbf i}\prod_{l\in I}H_l(\mathbf i),
     \qquad I\subseteq[r].
$$
所有 $n_I$ 的**联合概率**由尺度 $O_r(H^{|I|}M)$ 的独立均匀分布的乘积支配，代价 $\eta^{-O(1)}$。证明可从最后一层往上合并四个子节点。若四个独立输入在 $O(B)$ 尺度且点质量各 $O(1/B)$，$B\ge H$，则
$$
 (x_1,\dots,x_4)\mapsto
 \left(\sum x_i,\sum h_i x_i\right)
$$
每对输出的概率至多 $O(\eta^{-2}/(HB^2))$。事实上固定 $x_4$，由第一式消去 $x_3$，剩余系数为 $h_1-h_3,h_2-h_3$。格线上可选的 $(x_1,x_2)$ 至多 $1+O(B/(\eta^2 H))$。合计 $O(B)$ 个 $x_4$，再乘 $O(B^{-4})$ 即得。因而输出可用 $O(B),O(HB)$ 两个尺度的独立均匀分布支配。起初 $B=M$，以后每多取一层 $h_i$ 就多一因子 $H$。在每个上移步骤中，先使用上一层的联合支配，在支配分布下同层分组使用不交的输入。有限次迭代即证。不同 $(j,\mathbf k)$ 虽可共享 $h$，但给定全部 $h$ 后输入 $m$ 互不相交。这正是联合支配可乘起来的原因。

### 3.2　从联合分布到同一步长盒

实际增量为 $a\,v_{j\mathbf k}$，$v_{j\mathbf k}=\sum_{I\in\mathcal A_j}n_I$。在上面的支配分布中，零系数坐标可全部积分掉，每个和至少含一个尺度 $Y$ 的独立变量，故这些 $v$ 由独立 $[\pm C Y]$ 均匀变量联合支配，$C$ 可取固定整数。先对底点和取绝对值再用此支配，得到
$$
 \mathbb E_{\mathbf v}\left|\sum_xF_{\mathbf v}(x)\right|
 \gg\lambda^{O(1)}L,\qquad
 F_{\mathbf v}=\left(\prod_{j,\mathbf k}\Delta_{a v_{j\mathbf k}}\right)g .
$$
平方后用 Jensen。逐 $\mathbf v$ 用
$$
 |\sum_xF_{\mathbf v}(x)|^2\le
     3L\sum_x|\mathbb E_{z\in[\pm Y]}F_{\mathbf v}(x+a z)|^2
$$
添加一枚方向。右侧逐 $\mathbf v$ 非负，故原 $\mathbf v$ 各坐标可由更大对称整数区间 $E$ 的差分分布支配。令 $|E|$ 为 $2Y+1$ 的足够大固定奇数倍，差分概率在 $[\pm CY]$ 上均 $\gg 1/Y$。得到盒方向为 $aE$ 和额外 $a[\pm Y]$ 的下界。将 $E$ 精确分成若干个 $[\pm Y]$ 的平移，对一个方向使用 $\sum_x|\mathbb E_{z\in E}F(x+az)|^2$ 的表达及 Jensen，这一方向换成 $[\pm Y]$ 只会增大盒量。逐方向做完即为 (R6)，方向数 $s'=s|\mathcal K|+1$。本证不将次数 $D$ 提高到变量数 $r$。


## 4　接回式 (1)，核对素数输入

**参数权与全局化。** 先望远镜，再用独立的底点相位对偶。固定目标 $e$ 后每个其他支持至少漏掉一枚目标坐标。依 [prior §3.1](permutation-prior.md) 设 $K=\lfloor X^{1/(2d)}\rfloor$、$Y=K^d$，取正整数 $u_j$ 使 $\sum_{j\in e}u_j=d$ 且 $|u_j-d\beta_j|\le1$，取足够小常数 $c_0$ 并令
$R_j=\lfloor c_0 X^{\beta_j-u_j/(2d)}\rfloor$。$d\ge2/b$ 保证每段有固定正幂长度。$\prod R_j\asymp Y$ 且 $d!\prod R_j\le Y$。逐 $\mathbf r,t$ 用整数平移 $q_j=z_j+r_jt^{u_j}$，权在原盒外取零。于是目标多项式次为 $d$，首系数为 $-\prod r_j$。其余至多 $d-1$ 次。$|\theta|\le1$ 且不依 $N$。

有了 (R1) 中的任意参数权，可略去 [prior §3.2](permutation-prior.md) 的首次消权。反设归一化相关 $\ge\delta$ 后，对 $\mathbf r$、$\mathbf z$ 和外部坐标使用三角不等式，至少 $\gg\delta$ 比例的 $\mathbf r$ 各能选一组其余参数，使固定后的绝对相关 $\gg\delta L$，$L\asymp X$。此时 $w(t)=\theta(\mathbf q(t))$ 有界，底点权并入 $f_0$，目标 $g=(\Lambda-\Lambda_Q)/(C\log X)$ 始终相同，常数平移不改盒量。取 $a=d!\prod r_j$，用 (R2) 及 (R6) 的 $H=M=K,D=d-1$，预算为 $aK^d\le Y^2\le L$。得 $a[\pm Y]$ 的盒量 $\gg\delta^{O(1)}L$。若保留原稿 §3.2，也可先得到一批好公共差 $h$，下述论证逐个施于 $g_h$，最后再对 $h$ 用全群递推。

盒方向数只有有限种，保留一种所占密度最大的即可。对所得固定盒量除以 $L$ 后写 $B_a\in[0,1]$。令 $k=|e|$，把 $d!$ 并入首因子即得步长重数至多 $\tau_k(a)$。由 $\tau_k^2\le\tau_{k^2}$ 及 Cauchy，
$$
 \delta^{O(1)}\ll Y^{-1}\sum_{a\le Y}\tau_k(a)B_a
 \ll (\log(2Y))^{(k^2-1)/2} (Y^{-1}\sum_{a\le Y}B_a)^{1/2}.
$$
扩到 $[\pm Y]$ 仍有固定负对数幂下界。再取 (R6) 的 $H=M=Y,D=r=1$、每个形式都是 $h_1$、系数 $1$，得到步幅区间 $[\pm Y^2]$。重复形式未受限制。取足够大固定倍数 $T\asymp L$ 的循环群，不会绕回。各 Fejér 密度的 Fourier 绝对和恰为 $T/(2Y^2+1)$。将增量角色拆至原点和相应顶点，用 Gowers–Cauchy–Schwarz，由于阶数 $s'\ge2$，各角色保持 $U^{s'}$ 范数。得到某固定阶 $g$ 的全局 Gowers 范数下界为固定负对数幂。群延零范数与区间范数差固定归一化常数。这与下段冲突。

**实零点、端点和版本。** [Leng v5 p.32 定理 7](https://arxiv.org/pdf/2312.10772v5#page=32) 给每个固定阶 $s\ge2$ 的 $\|\Lambda-\Lambda_{\rm Siegel}\|_{U^s[L]}\ll\exp(-(\log L)^{c_s})$，$Q=\exp((\log L)^{1/10})$，模型是 $\Lambda_Q(1-\chi(n)n^{\beta-1})$。[p.38 式 (5.12) 后](https://arxiv.org/pdf/2312.10772v5#page=38) 有一行把该模型另写成加号、漏角色并颠倒归一化，和 p.32 定义不合。这里只依 p.32 原定义，另用 [MTW v3 定义 4.3–4.4、命题 4.6](https://arxiv.org/pdf/2405.12190v3#page=10) 对照。后者直接在 $w=Q$ 给所需的实零点修正版并注明旧编号 6。MTW 命题 3.1 本身的首项和支撑范围不适于本题。

[Tao–Teräväinen p.7 定义 2.1、p.9 定理 2.5 (2.9)](https://arxiv.org/pdf/2107.02158#page=9) 给修正项 $O_s(q^{-c_s'})$，$q$ 为例外导子。若存在该例外零点，$q\gg_\eta(\log Q)^{1/\eta}$ 来自 $q^{-\eta}\ll_\eta1-\beta\ll1/\log Q$。这给任意负对数幂，常数不有效。若各文零点阈值常数不同，只需在 $1-\beta<c_*/\log Q$ 的共同小范围使用此式。其余修正量在 $n\ge\sqrt L$ 上逐点 $\ll(\log L)\exp(-c_*(\log L)^{9/10}/2)$，在 $n<\sqrt L$ 用稀疏支撑。一般地，支撑密度 $\rho$、点值 $\le B$ 的函数展开 $U^s$ 后仅看一顶点即得 $O_s(B\rho^{1/2^s})$。Tao–Teräväinen 采用 $q<Q$，其余可写 $q\le Q$。若 $Q$ 为整数，先在 $L+1$ 使用同一推导，因 $0<Q(L+1)-Q(L)<1$，新切点非整数。回到 $L$ 仅需删末点和至多一枚素数的筛因子，后者在倍数上的代价由密度 $O(1/Q)$ 控制，其他点的变化 $O(\log L/Q)$。故 [prior 式 (3)](permutation-prior.md) 的任意对数幂节省成立。

## 5　固定偶数后的主量与反例检查

以下 $\mathcal L=\log X$，$l=m!$，$w$ 为全部有向轮回数。逐段审 [check §§2–3](permutation-check.md) 的结果如下。

1. 对固定偶数 $N$ 的模型，素数坐标在模 $p<Q$ 的单位群中计。若 $p\mid N$，所有反射自动避零。否则每个反射等式概率 $1/(p-1)$，两式交概率恰为其平方，因彼此各有一枚私有坐标。小奇素数取 $a_C=\prod_{i\in C}z_i$，令 $\prod_i z_i\ne N$，所有反射同时可用。局部概率先允许坐标余类重合，后去掉真实素数重合，后者只损 $O(VX^{-b}\mathcal L^{O(1)})$。故模型奇异积一致可比于 $S(N)^l$，尾部 $p\ge Q$ 上 $p\mid N$ 的倒数和 $\le \log(2X)/(Q\log Q)$。
2. 令 $g(p)$ 为至少一条反射等式成立的单位概率。Bonferroni 深度 $h\asymp C\log\log X$ 的截断余项由 $(\sum_{p<Q}g(p))^{h+1}/(h+1)!$ 控制，可取任意负对数幂。所有出现的模数 $\le Q^{h+1}=X^{o(1)}$。每个坐标段规模 $W_C=X^{\beta_C}\ge X^b$，以 [Kumchev–Tolev pp.12–13 定理 8](https://arxiv.org/pdf/math/0412220#page=13) 的素数计数 $\pi$ 端点最大版，得 $\sum_d E_C(d)\ll_U W_C\mathcal L^{-U}$。余下坐标甚至只需粗界 $O(W_F/d)$，因 $d\ll W_F$，比 $Z_F/\varphi(d)$ 至多多一固定对数幂。单位禁元组数 $\le\varphi(d)^{w-1}\tau_l(d)$ 消掉全部其余分母。由 $E_C(d)\ll W_C/\varphi(d)$、$\sum_{d\le Q^{h+1}}\tau_l(d)^2/\varphi(d)\ll\mathcal L^{O_l(1)}$ 再作 Cauchy，任意精度仍成立。整个过程固定 $N$，故没有从总体主项偷换为逐目标主项。
3. 在每个固定网格、固定公共短目标块上，权仅依素数坐标。先取任意精度的 (1)，再 Markov，最后对 $O(\mathcal L^{m-1})$ 个网格及有限目标块取并。每个固定赋值上高次素数幂所占目标 $O_m(\sqrt X\mathcal L)$，用总权 $\ll_m V\sqrt X\mathcal L^{l+1}$ 再 Markov。好目标上每格真赋值 $\asymp S(N)^l V\mathcal L^{-w-l}$。选定 $m\ge2$ 且 $1/m<\varepsilon$，在 $\alpha_i$ 近 $1/m$ 处取有严格余量的固定小盒，则每格的 $V$ 完全相同，因每个标签属于相同数目的轮回。
4. 固定一行，设其含 $k$ 枚轮回素因子。唯一分解使标号数有界。由轮回覆盖的不交性，锁定 $k-1$ 个独立指数和后只剩 $O(\mathcal L^{m-k})$ 个相容网格。任何别的置换在删除锁定轮回后仍有非空自由支持，两不同置换不可能留下同一自由支持，否则缺失的标签只能由同一组锁定轮回填充。两条不同非空的 $0,1$ 行总有行列式 $\pm1$ 的二阶子式，因此即使自由支持互相包含、模 $p-1$ 为合数，两等式的联合概率仍精确为 $(p-1)^{-2}$。这里用的是幺模子式，在 $\mathbb Z/(p-1)\mathbb Z$ 上仍可逆。
5. 锁定轮回的素因子均大于 $X^{b/2}$。取 $D_0=X^{b/3}$、$z=D_0^{1/s_0}$，$s_0$ 固定充分大，令 $\kappa=w-k+l-1$。若某个小素数使局部通过概率为零，则该行没有可行补全。否则大素局部禁概率 $\le\kappa/p+O_m(p^{-2})$，有界小素数因候选有限可统一。故 [Tao 筛法讲义式 (22) 和推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) 所需的乘积比上界成立。可把整数向量任意一一编号，令事件为该向量某个待筛量被 $p$ 整除。$d$ 的禁元组数 $\le \kappa^{\omega(d)}d^{w-k-1}$，每类相对取整误差 $O_m(d/X^b)$，总余项 $\ll (V/X)X^{-b}D_0(1+\log D_0)^{\kappa-1}$。故每格占用 $\ll(V/X)S(N)^{l-1}\mathcal L^{-\kappa}$，跨格为 $\ll(V/X)S(N)^{l-1}\mathcal L^{m+1-w-l}$，与 $k$ 无关。
6. 全候选数 $\gg S(N)^l V\mathcal L^{m-1-w-l}$，每次删至多 $l$ 倍最大占用，所得无重复行的配置数 $\gg S(N)X/\mathcal L^2$。组内素数互异即够，组间只须整数行不重复。每个整除某行的 $d$ 锁定一组完整轮回。若只剩至多一个标签，$d\gg X^{1-\varepsilon+b}$，不在读数内。否则在剩余标签上换位，给出奇偶双射。$d=1$ 同样适用，非平方自由 $d$ 不命中。素数行全为单轮回，共 $(m-1)!$ 枚，符号统一。这里的等式逐个 $d$ 严格成立。

**最小边界。** $m=2$ 时一枚双轮回对两个单轮回，若 $\alpha_1=\alpha_2=\varepsilon=1/2$ 且取稿中 $0.71$ 的中心，单轮回坐标可小于 $\sqrt N$，则该素因子只命中合数一边。故尺度余量不能直接去掉。若允许 $\theta$ 依 $N$ 自由改变，则即使一坐标、一支持，也可在 $q\in[X/4,X/2]$、$N\in[X,2X]$ 取 $\theta_N(q)=1_{\mathbb P}(N-q)$，由素数定理得实权和为 $\asymp X$，而模型和 $O(X(\log X)^{-9/10})$。故 (1) 的分离权限定确有必要。这里的复核没有给出随 $X$ 变化的 $\varepsilon$，也没有把匿名子袋的不确定性转成全窗 Goldbach 命题。
