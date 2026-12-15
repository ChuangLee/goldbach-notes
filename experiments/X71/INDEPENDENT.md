# 依次记录量子条件边际，兼有一个全局可分态、熵与尖锐指数

2026-12-16 [B] 独立复核。主设想来自主线，以下给出每一步的条件、平方和版本、任意边权和下界。主定理、推论、下界的状态为证过。小矩阵复算为数值。原文位置见同目录 [QUANTUM-SOURCES.md](QUANTUM-SOURCES.md)。

## 一阶端点只测一个粒子

设 $Q_1,\dots,Q_N$ 各为 $\mathbf C^d$，全态 $\rho$ 任意，$\log$ 采用自然对数，$\|\cdot\|_1$ 是未除以二的迹范数。$d\ge2$。固定一套有限加权复射影二阶设计，投影 $P_z$ 秩一，权 $p_z$，满足
$$
 \sum_z p_zP_z^{\otimes2}=(I+F)/(d(d+1)).
$$
$F$ 交换两因子。Haar 平均由酉不变性及对称子空间的迹归一化给出此矩，有限化直接由 Carathéodory。用 $M_z=d p_zP_z$ 为 POVM。任意辅助系统 $S$，任意 $A$ 在 $Q_iS$ 上，置 $B_z=\operatorname{Tr}_i[(M_z\otimes I)A]$，二阶矩给
$$
 A=\sum_z((d+1)P_z-I)\otimes B_z.
$$
这里投影与被测的 $Q_i$ 同一基，系统间用交换子收缩。$A=\rho_{iS}-\rho_i\otimes\rho_S$ 时 $\sum B_z=0$，于是
$$
 \|A\|_1\le (d+1)\sum_z\|B_z\|_1
   \le (d+1)\sqrt{2 I(Z_i;Q_S)}. \tag{1}
$$
末步是两块对角态上的量子 Pinsker。式中 $Q_S$ 仍为量子系统。此步对任意条件态成立。

单独经 POVM 后再求迹距离这一步的维数至少线性。取 $A=F-I/d$，$\operatorname{Tr}_i A=0$，$\|A\|_1=d^2-1$。任意 POVM 有 $\sum_z\|M_z-\operatorname{Tr}(M_z)I/d\|_1\le2(d-1)$，由细化至秩一得到。故这类反演的常数至少 $(d+1)/2$。本例取足够小倍数加到 $I/d^2$ 即为物理态。它约束反演这一步，尚未约束最终的信息界。

## 同一轨迹的全局量子近似

依固定次序对所有粒子做上述局部测量。取前缀 $h=Z_{<i}$，保留测量第 $i$ 粒子前的真实单体条件态 $R_i(h)=\rho_{i|h}$。概率零历史可任取。定义
$$
 \sigma(Z)=\bigotimes_{i=1}^N R_i(Z_{<i}),\qquad \tau=\mathbb E_Z\sigma(Z).
$$
$\tau$ 全局可分，每一单体边际都等于原态的相应边际。构造仅使用 $\rho$ 和固定次序及 POVM，与后续指定的子集、哈密顿量、温度无关。

对 $i<\min S$，置
$$
 D_{i,S}(h)=\rho_{iS|h}-R_i(h)\otimes\rho_{S|h},
 \quad b_{i,S}=I(Z_i;Q_S\mid Z_{<i}).
$$
所有 $b_{i,S}$ 可在同一个只测 $\{1,\dots,\min S-1\}$ 的 cq 态上计算。式 (1) 与链式法则给
$$
 \mathbb E_h\|D_{i,S}(h)\|_1^2\le 2(d+1)^2 b_{i,S},\qquad
 \sum_{i<\min S} b_{i,S}\le S(\rho_S)\le |S|\log d . \tag{2}
$$
第二式是经典前缀关于 $Q_S$ 的 Holevo 信息上界。把 $Q_S$ 在定义联合轨迹时也测掉，不改变更早的经典前缀律。用 $Q_S$ 参与 (2) 时取的是尚未测量 $Q_S$ 的态。

取 $I=\{i_1<\cdots<i_k\}$，$S_r=\{i_{r+1},\ldots,i_k\}$。逐次替换得精确恒等式
$$
 \rho_I-\tau_I=
 \sum_{r=1}^{k-1}\mathbb E\left[
  \left(\bigotimes_{a<r}R_{i_a}(Z_{<i_a})\right)\otimes D_{i_r,S_r}(Z_{<i_r})\right]. \tag{3}
$$
因为替换后 $R_{i_r}$ 和前面的乘子在当前条件下已固定，$\rho_{S_r|Z_{<i_r}}$ 等于 $\rho_{S_r|Z_{<i_{r+1}}}$ 再对中间前缀求条件平均。局部非选择测量在远端无信号正给出这条塔式。$r=k$ 的差为零。式 (3) 外层期望不能去掉，也不能把所有 $R_i$ 各自平均再张量。

固定 $r$ 和 $s=k-r$。将第 $r$ 项迹范数平方对所有 $I$ 求和，先用 Jensen 和 (2)。同一 $i,S$ 的前缀重数是 $\binom{i-1}{r-1}$，最多为 $\binom{\min S-2}{r-1}$。只计 $\min S\ge2$，得到
$$
 \sum_{|I|=k}\mathbb E\|D_{i_r,S_r}\|_1^2
 \le 2(d+1)^2 s\log d\sum_{\substack{|S|=s\\\min S\ge2}}\binom{\min S-2}{r-1}
 =2(d+1)^2s\log d\binom{N-1}{k-1}.
$$
最后恰把 $[N-1]$ 的 $k-1$ 元集合分成前 $r-1$ 个和后 $s$ 个，后者为 $S-1$。由 (3) 和 Minkowski 可得同时对所有 $1\le k\le N$
$$
 \boxed{\left(\binom Nk^{-1}\sum_{|I|=k}\|\rho_I-\tau_I\|_1^2\right)^{1/2}
 \le (d+1)\sqrt{\frac{2k\log d}{N}}\sum_{s=1}^{k-1}\sqrt{s}.} \tag{4}
$$
可与平凡界 $2$ 取小。$k=1$ 右边为空和。

## 不齐边权与熵

对 $w_I\ge0$，取 $a_{i,S}=\sum_{P\subset[i-1],\ |P|=k-|S|-1}w_{P\cup\{i\}\cup S}$。按后缀分组用 (2) 给
$$
 \sum_Iw_I\|\rho_I-\tau_I\|_1\le
 (d+1)\sqrt{2\log d}\sum_{s=1}^{k-1}\sqrt{s}\sum_{|S|=s}
 \left(\sum_{i<\min S}a_{i,S}^2\right)^{1/2}. \tag{5}
$$
$k=2$ 即 $\sum_j(\sum_{i<j}w_{ij}^2)^{1/2}$ 乘维数常数，任意次序可选。星形图把中心排最后，代价仅为边数的平方根。$D$ 正则图按平均每边计由 Cauchy 给 $2(d+1)\sqrt{\log d/D}$。一般 $k$ 把 (4) 与 Cauchy 合用给
$$
 |\operatorname{Tr}(H(\rho-\tau))|
 \le(d+1)\sqrt{2\log d\,\binom{N-1}{k-1}}
 \left(\sum_{s<k}\sqrt{s}\right)
 \left(\sum_{|I|=k}\|H_I\|_\infty^2\right)^{1/2}. \tag{6}
$$
其中 $H=\sum_I H_I$，$H_I$ 每个无序支撑只放合并后的一项。不同阶可相加，单体、常数项无损。$m$ 个范数至多一的项给 $O_{k,d}(\sqrt{N^{k-1}m})$，特别 $m\asymp N^k$ 时为 $O_{k,d}(N^{k-1/2})$。

条件熵的数据处理给
$$
 \mathbb E_Z S(\sigma(Z))=\sum_i S(Q_i\mid Z_{<i})
 \ge \sum_i S(Q_i\mid Q_{<i})=S(\rho). \tag{7}
$$
取 $\rho$ 为 Gibbs 态，$\beta>0$，随机乘积态 $\sigma(Z)$ 的自由能期望至多为真实自由能加 (5) 或 (6)，故存在一个混合单体态的张量积达到此界。零温下极值可再选所有因子为纯态。若需要每个真边际同时接近，(4) 使用的是混合态 $\tau$。两项结论量词不同。


## 抽样指数

沿用 Bei–Wu §7 的 $k$ 阶规范。令 $P(H)$ 为乘积态最小能量，$E_0(H)$ 为最低本征值。固定 $d,k$，$N$ 粒子，逐无序支撑的局部项算子范数至多一。式 (6) 给
$$
 0\le P(H)-E_0(H)\le A_{d,k} N^{k-1/2}.
$$
对 $q$ 粒子的任意诱导子系统同理。均匀无放回取 $q$ 粒子的集合 $U$，Bei–Wu Lemma 7.1 (39) 以至少 $0.99$ 的概率给
$$
 |P(H_U)/q^k-P(H)/N^k|\le C_k d^{k/2}/\sqrt q .
$$
两个端点的乘积态误差均非负，取差至多为二者较大者。故相同事件上
$$
 |E_0(H_U)/q^k-E_0(H)/N^k|\le (C_kd^{k/2}+A_{d,k})/\sqrt q .
$$
若还有低阶项，逐支撑同规范，直接扰动多付 $O_k(1/q)$。取 $q=\min(N,\lceil C_{d,k}/\epsilon^2\rceil)$。这给出了 Bei–Wu §8 末提出的抽样幂次。附录 Corollary A.6 已给对角实例的样本数下界。这里下界说诱导变量数，与逐项查询次数是两个量。

## 随机公共前缀的另一版本

Brandão–Harrow Theorem 17 式 (20) 的条件是给定 $1\le t\le N-k$，选一个 $m\le t$，均匀取不交的有序 $m$ 元前缀 $J$ 和有序 $k$ 元集合 $I$，只测 $J$ 得 $x$，并在每个单体边际上使用同一历史。采用上述固定有限二阶设计，可得
$$
 \mathbb E_{J,I,x}\left\|\rho_{I|x}-\bigotimes_{i\in I}\rho_{i|x}\right\|_1^2
 \le \frac{2(d+1)^2\log d}{t}\left(\sum_{s=1}^{k-1}\sqrt s\right)^2. \tag{8}
$$
证明先让 $m$ 在 $0,\ldots,t-1$ 上均匀随机。对一个固定拆分位置 $r$，令 $S$ 为 $I$ 的后 $s=k-r$ 个位置，$i$ 是 $I$ 第 $r$ 位。给定有序 $S$ 后，$(J,i)$ 的边缘分布就是 $[N]\setminus S$ 随机排列的前 $m+1$ 位。对固定排列把 $m$ 处的条件互信息相加，至多为 $S(\rho_S)\le s\log d$。式 (1) 控制拆开 $i$ 与 $S$ 的平方误差。在同一公共历史下直接张量展开，Minkowski 求和，得到联合平均的 (8)，取一个不大于平均的 $m$ 即可。若要求 $m\ge1$，用 $1,\ldots,t$ 也成立，因为 $N-s\ge t+1$。二阶设计由 Carathéodory 可取至多 $[d(d+1)/2]^2\le d^4$ 个结果，且其乘积 POVM 反演已满足所需的单端估计。此结论回答原文第 17 页问及的多项式 $(d,k)$ 依赖。第 18 页关于 LO 范数下去掉维数幂的问题另列。

## 显式尖锐下界

取 $n=2^\ell$，$N=2n$，$J_{ij}=(-1)^{\langle i,j\rangle}$，二进制内积。$JJ^\top=nI$。左右各 $n$ 个量子位，Pauli 算子标为 $X_i,Y_i,Z_i$ 与带撇变量。最大化
$$
 H=\sum_{i,j} J_{ij} X_iX'_j+\sqrt n\sum_{v=1}^{2n} Z_v
  =\sum_{i,j} h_{ij},\quad
 h_{ij}=J_{ij}X_iX'_j+(Z_i+Z'_j)/\sqrt n .
$$
$\|h_{ij}\|_\infty\le1+2/\sqrt n\le3$。乘积态上令 $x_i=\langle X_i\rangle$，$x'_j$ 同理。$x^\top Jx'\le\sqrt n(\|x\|^2+\|x'\|^2)/2$，而 $\langle Z_i\rangle\le1-x_i^2/2$。故所有可分态上 $\operatorname{Tr}(H\tau)\le 2n^{3/2}$，等号由全零态实现。

令
$$
 |\psi\rangle=\exp\!\left(-\frac{\mathrm i\theta}{\sqrt n}\sum_{i,j} J_{ij}Y_iX'_j\right)|0^{2n}\rangle,
 \quad c=\cos(2\theta/\sqrt n),\quad u=\sin(2\theta/\sqrt n).
$$
生成项两两对易。共轭一个 $Z_v$ 时，只有以 $v$ 为端点的门有作用，选中任一正弦因子都会在不同邻点留下 $X$ 或 $Y$，相对全零态期望为零。故 $\langle Z_v\rangle=c^n$。共轭 $X_iX'_j$ 时只有第 $i$ 行起作用。唯有选中第 $j$ 列且其余都选余弦时，剩下的 Pauli 串是 $Z_i$，系数 $J_{ij} u c^{n-1}$。于是
$$
 \langle H\rangle/n^{3/2}=2c^n+\sqrt n\,u c^{n-1}
 \longrightarrow (2+2\theta)\exp(-2\theta^2)>2\quad(\theta=1/5).
$$
这对任一全局可分态都给 $\sum_{ij}\|\rho_{ij}-\tau_{ij}\|_1=\Omega(n^{3/2})$，故全体无序二元边际的平均迹距离、均方根距离及 $D=n$ 正则平均边误差均达反平方根量级。反号并除三得到最低能量、单位局部范数的同阶差。任意固定 $k\ge2$，每条跨边在其全部 $k$ 元超集上补恒等后相加，除以 $3\binom{k}{2}$，单项范数仍至多一，总能量差乘 $\binom{2n-2}{k-2}/(3\binom{k}{2})$，即 $\Omega_k(N^{k-1/2})$。任何 $d\ge2$ 可先把局部算子嵌入二维子空间，其余维度上令各 Pauli 算子为零并保留全空间恒等，乘积态上原布洛赫向量长度仍至多一。

## 重放与条件移除

在本目录运行 `python3 -B quantum_replay.py`，结果见 [quantum_replay.json](quantum_replay.json)。程序只用标准库。直接将所有门作用在 $2^{2n}$ 维向量，逐边内积与封闭式核对，$n=8$ 为 $2.217366178588$，极限 $2.215479231328$。移除符号正交性，$n=4$ 全一矩阵的同一试态只得 $2.219285865219$，有显式乘积态取 $x=\sqrt{1-1/n},z=1/\sqrt n$ 可得 $2.5$。迁移例在 $n=4$ 对行列改签并置换，另取 $\theta=1/8$，归一能量 $2.181866426462$。另穷举 $N\le16$ 的 680 组重数恒等式及辅助维二的所有 16 个矩阵单位、256 个坐标检验 Pauli 六态 POVM 反演。

用经典混合态 $(|+\rangle\langle+|^{\otimes N}+|-\rangle\langle-|^{\otimes N})/2$ 验证两个必要条件。全程测 $Z$ 时所有条件单体态都是 $I/2$，每对真边际与近似的迹距离均为一。改测 $X$ 时仅第一粒子被预报为 $I/2$，其余由第一次结果完全确定，按轨迹混合的平均迹距离 $2/N$。若把每个预报单独平均后才相乘，误差又为一。此例中的正确读轴依赖态，通用定理用固定信息完备测量。
