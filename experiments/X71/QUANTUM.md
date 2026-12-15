# X71　按时间先后保存局部态，控制全部边际

2026-12-16 [B]　[推过]。有限维，所有构造只用有限次测量。主估计的初等证明不使用去 Finetti 定理、不假设置换对称。先给一个同时逼近所有低阶边际的可分态，再推出量子哈密顿量的产品态误差和抽样结果。

## 1　命题

令 $\rho$ 为 $n$ 个有限维系统上的密度矩阵。$\rho_S$ 表示 $S\subset[n]$ 上的约化态，$\|X\|_2=(\operatorname{tr}X^*X)^{1/2}$，$\|X\|_1=\operatorname{tr}|X|$。固定任意顺序。存在同一个全可分态
$$
               \sigma=\mathbb E_{\omega}\bigotimes_{i=1}^n \sigma_i(\omega)
$$
满足以下所有不等式。取任意 $k\ge2$，任意 $k$ 元子集族 $\mathcal F$，将每组删去一元能得到的全部不同集合记为 $\partial\mathcal F$。则
$$
 \boxed{\qquad
   \left(\sum_{S\in\mathcal F}\|\rho_S-\sigma_S\|_2^2\right)^{1/2}
        \le \sqrt{3/2}\,(k-1)\sqrt{|\partial\mathcal F|}.
       \qquad}                                                       \tag{Q1}
$$
局部维数可以不同。单点完全相同，$\sigma_i$ 在无期望符号时指路径上的局部态，$\sigma_{\{i\}}=\rho_{\{i\}}$。整张 $k$ 元表上均方根上界为
$\sqrt{3/2}(k-1)\sqrt{k/(n-k+1)}$。若各维数至多 $d$，迹范数界可在右边乘 $d^{k/2}$，或用下文的熵版获得关于 $k,d$ 的多项式。

## 2　从一次测量的增量恢复关联

系统 $i$ 的维数为 $D$。对任意联合态 $\eta_{iJ}$，记 $\tau=\eta_i,\ B=\eta_J,\ C=\eta_{iJ}-\tau\otimes B$。取 $\tau$ 的一组标准正交本征向量，写 $\tau=\operatorname{diag}(\lambda_a)$，$C_{ab}$ 为相应的算子块。以下测量只依赖 $\tau$，与 $J$ 无关。每次输出包括使用的分支。设 $B_z$ 为观测到 $z$ 后 $J$ 的条件态。

* 概率 $1/3$，按本征基测量。此分支各结果的条件概率为 $\lambda_a$，$B_a-B=C_{aa}/\lambda_a$。零概率的项忽略，因半正定性该对角块为零。于是
$$
  \mathbb E_{\rm diag}\|B_a-B\|_2^2
    =\sum_{\lambda_a>0}\frac{\|C_{aa}\|_2^2}{\lambda_a}
    \ge \left(\sum_a\|C_{aa}\|_2\right)^2
    \ge 2\sum_a\|C_{aa}\|_2^2.
$$
最后一步来自 $\sum_a C_{aa}=0$，故任一范数至多为范数和的一半。
* 概率 $2/3$，令每个 $w_a$ 取三次单位根。对所有 $w$ 使用测量元 $3^{-D}|w\rangle\langle w|$，向量 $w$ 的模长为 $\sqrt D$。测量元之和为 $I$。因 $\tau$ 在所取基底对角化，每个结果的条件概率恰为 $3^{-D}$，并有
$$
       B_w-B=\sum_{a\ne b}\overline w_a w_b C_{ab},\qquad
       \mathbb E_{\rm phase}\|B_w-B\|_2^2=\sum_{a\ne b}\|C_{ab}\|_2^2 .
$$
有序对 $a\ne b$ 对应的字符在 $(\mathbb Z/3)^D$ 中互异。若改用两个实符号，$(a,b)$ 与 $(b,a)$ 会重合。

由这两项立即得到
$$
         \|C\|_2^2\le \tfrac32\,\mathbb E_z\|B_z-B\|_2^2.              \tag{Q2}
$$
同一测量作用于更大的未测量系统时，先取 $J$ 的偏迹或先测 $i$ 再取 $J$ 的偏迹相同。故对所有后缀子集 (Q2) 可以同时使用。

## 3　保存的时间决定可以求和的误差

按 $1,\ldots,n$ 依次处理系统。给定此前全部结果 $\omega_{<i}$，先保存尚未测量的 $i$ 上的条件边际
$$
                     \sigma_i(\omega)=\rho_{i\mid\omega_{<i}},
$$
随后才按 §2 测量该系统。最后在每条路径上把已保存的边际作张量积，按路径概率混合成 $\sigma$。这是关于密度矩阵的存在性构造。构造使用原态的条件分布，无须在物理上复制一个未知量子态。

对固定非空后缀子集 $J$，在 $0\le h<\min J$ 记 $B_h=\rho_{J\mid\omega_{\le h}}$。给定前缀，下一步测量的所有结果取平均，在仍未测量的系统上恰恢复此前的边际，因测量元之和为 $I$。因此 $B_h$ 是 Hilbert–Schmidt 空间中的鞅，$B_0=\rho_J$。对 $i<\min J$ 定义
$$
 C_{i,J}=\rho_{iJ\mid\omega_{<i}}-\sigma_i\otimes\rho_{J\mid\omega_{<i}} .
$$
由 (Q2) 和增量正交，
$$
 \sum_{i<\min J}\mathbb E\|C_{i,J}\|_2^2
 \le \tfrac32\sum_{i<\min J}\mathbb E\|B_i-B_{i-1}\|_2^2
 =\tfrac32\left(\mathbb E\|B_{\min J-1}\|_2^2-\|\rho_J\|_2^2\right)
 \le\tfrac32(1-\operatorname{tr}\rho_J^2).                             \tag{Q3}
$$

对 $S=\{i_1<\dots<i_k\}$，$J_t=\{i_{t+1},\ldots,i_k\}$，有**准确恒等式**
$$
 \rho_S-\sigma_S=
   \sum_{t=1}^{k-1}\mathbb E\left[
       \left(\bigotimes_{a<t}\sigma_{i_a}\right)\otimes C_{i_t,J_t}
                                  \right].                             \tag{Q4}
$$
逐步将余下的联合态换成下一枚保存的局部态乘剩余边际。余下边际可以从条件 $\omega_{<i_t}$ 推到 $\omega_{<i_{t+1}}$，因为至此乘在前面的所有 $\sigma_{i_a}$，包括 $\sigma_{i_t}$，在 $\omega_{<i_t}$ 下已定。取条件期望后新旧式相等。第一步前是 $\rho_S$，最后一步后是 $\sigma_S$，由此相消得到 (Q4)。若把保存时刻推迟至测量本系统以后，这个相消一般不成立。

固定位置 $t$。把同一删点集 $U=S\setminus\{i_t\}$ 的所有 $S$ 放在一起。按顺序 $U$ 的前 $t-1$ 项为前缀，余下的正是同一 $J_t$。可能插入的各个 $i_t$ 都小于 $\min J_t$。前缀积范数至多为 1，由 Jensen 和 (Q3)，此组中 (Q4) 第 $t$ 项的平方和至多为 $3/2$。各组相加，再在 $t$ 上用三角不等式，得到 (Q1)。保留 (Q3) 的纯度因子可按组改进常数。证明选态时没有读取 $\mathcal F$、$k$ 或目标哈密顿量。

## 4　迹范数的第二种估计

同一测量还能给不含 $d^{k/2}$ 的界。设 $D_{\mathrm{rel}}$ 使用自然对数，$S$ 表示 von Neumann 熵。对 §2 的 $C$，
$$
 C=\mathbb E_{\rm diag}|a\rangle\langle a|\otimes(B_a-B)
    +\mathbb E_{\rm phase}|w\rangle\langle w|\otimes(B_w-B).
$$
第二项仅复原非对角块，按同一字符正交即得。使用 $\||w\rangle\langle w|\|_1=D$ 和 Cauchy，
$$
 \|C\|_1^2\le(3+3D^2/2)\mathbb E_z\|B_z-B\|_1^2
 \le (6+3D^2)\mathbb E_z D_{\mathrm{rel}}(B_z\|B).
$$
最后一步用量子 Pinsker。对给定前缀，平均相对熵恰为
$S(B)-\mathbb E_z S(B_z)$。对 $i<\min J$ 求和后望远镜相消，至多 $S(\rho_J)\le |J|\log d$。将其代入 (Q4) 同样分组，得
$$
 \left(\sum_{S\in\mathcal F}\|\rho_S-\sigma_S\|_1^2\right)^{1/2}
 \le \sqrt{(6+3d^2)\log d}\left(\sum_{j=1}^{k-1}\sqrt j\right)
                                      \sqrt{|\partial\mathcal F|}.      \tag{Q5}
$$
若只求 (Q5)，对 $d\ge2$ 可改用概率 $1/(1+d)$ 的本征基分支，将 $6+3d^2$ 改成 $2(1+d)^2$。以下固定使用原先的同一个态。

## 5　加权形式、全部元组与能量

对顺序中的 $i$ 及非空 $J$（$i<\min J$），记
$$
       a_{i,J}=\sum_{\substack{S\in\mathcal F,\ i\in S\\
                                  S\cap(i,n]=J}} w_S,\qquad w_S\ge0 .
$$
在 (Q4) 上把所有相同 $i,J$ 的前缀直接合并上界，再用 (Q3) 和 Cauchy，得到
$$
 \sum_{S\in\mathcal F}w_S\|\rho_S-\sigma_S\|_2
 \le\sqrt{3/2}\sum_{J\ne\varnothing}
        \sqrt{1-\operatorname{tr}\rho_J^2}
        \left(\sum_{i<\min J}a_{i,J}^2\right)^{1/2}.                 \tag{Q6}
$$
允许混合不同阶数。迹范数版将前面的纯度因子连同常数换成 $\sqrt{(6+3d^2)S(\rho_J)}$。对于边图，右边只需按每个顶点 $j$ 上的前向邻边求二范数，权和是 $\sum_j(\sum_{i<j}w_{ij}^2)^{1/2}$。星形图把中心排在最后只付 $\sqrt{n-1}$。$D$ 正则图每条边权为 1 时付 $O(n\sqrt D)$，按总边数归一为 $O(D^{-1/2})$。

若 $\mathcal F$ 为全部 $k$ 元子集，可将 (Q1)、(Q5) 的 $|\partial\mathcal F|$ 换为 $\binom{n-1}{k-1}$。固定 $t$ 的删点集 $U$ 中，第 $t$ 个位置前必须存在至少一个可插入位置，即 $U_t\ge U_{t-1}+2$，约定 $U_0=0$。将 $U_t$ 起的后缀全部减 1，恰好得到 $[n-1]$ 上任意 $k-1$ 元子集。对一般族也可逐 $t$ 使用非空插入组数。因此整表的均方根可取 $\sqrt{3/2}(k-1)\sqrt{k/n}$。一个改进常数的例子是 $k=2$ 且局部为二能级系统，(Q3) 的纯度因子至多 $1/2$。

给定任意 Hermitian 作用项 $h_S$，写
$$
 H=\sum_{S\in\mathcal F}h_S,\quad E_0(H)=\lambda_{\min}(H),\qquad
 P(H)=\min_{\rho_1,\ldots,\rho_n}\operatorname{tr}
                       \left(H\bigotimes_i\rho_i\right).
$$
各项隐含其余位置的恒等，范数只取局部空间。对任意基态施行上述构造。混合物中的能量至少为 $P(H)$，故
$$
 0\le P(H)-E_0(H)\le
 \sqrt{3/2}(k-1)
      \sqrt{|\partial\mathcal F|\sum_{S\in\mathcal F}\|h_S\|_2^2}.     \tag{Q7}
$$
另有 (Q5) 乘 $\sqrt{\sum_S\|h_S\|_{\rm op}^2}$ 的界，以及 (Q6) 取 $w_S=\|h_S\|_2$ 的界。固定 $k,d$，$m$ 个算子范数不超过 1 的项，(Q7) 给 $O_{k,d}(\sqrt{m\,|\partial\mathcal F|})$。若只知道粒子数 $n$，可用 $|\partial\mathcal F|\le\binom n{k-1}$。这直接比较 [Bergamaschi，Theorem 3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol261-icalp2023/LIPIcs.ICALP.2023.20/LIPIcs.ICALP.2023.20.pdf#page=5) 的 $n^{(k-1)/3}m^{2/3}$ 级误差。

还得到温度无关的变分界。令 $F_T$ 为在全部态上极小化 $\operatorname{tr}(H\rho)-T S(\rho)$ 的值，$P_T$ 把域限制到乘积态，$T\ge0$。由条件熵的数据处理，
$$
 \mathbb E_\omega\sum_i S(\sigma_i(\omega))
  =\sum_i S(Q_i\mid Z_{<i})\ge\sum_i S(Q_i\mid Q_{<i})=S(\rho).
$$
$Z_{<i}$ 是此前测量的经典记录，整个自适应测量是只作用在 $Q_{<i}$ 的量子信道。取 $F_T$ 的最优态，沿每条路径用保存的乘积态求自由能，再取平均，$0\le P_T-F_T$ 仍受 (Q7) 及其两种替代界控制。这里只用**各路径熵的平均值**，混合物的熵增本身不足以保证存在好路径。

## 6　均匀无放回粒子抽样

取 [Bei–Wu §7](https://arxiv.org/pdf/2611.03468#page=28) 的设置。$r\ge2,d$ 固定，$n$ 个粒子，每个 $1\le |e|\le r$ 的子集至多一个作用项，$\|h_e\|_{\rm op}\le1$。对均匀不放回的 $q$ 元样本 $S$，保留所有 $e\subset S$ 的项得到 $H_S$。存在只依赖 $r$ 的常数 $C_r$，使得以至少 $0.99$ 的概率，
$$
  \boxed{\left|(n/q)^r E_0(H_S)-E_0(H)\right|
                  \le C_r d^{r/2} n^r/\sqrt q .}                    \tag{Q8}
$$
因此 $q=\min(n,\lceil C'_r d^r\epsilon^{-2}\rceil)$ 足以将误差压至 $\epsilon n^r$。这回答了 [该预印本第 32 页末段](https://arxiv.org/pdf/2611.03468#page=32) 关于精度指数的问题。证明使用文中的产品态输入，另一路见本目录中共享标签抽样的直接证明。

**推导。** 由 (Q7)，按实际阶数 $2\le k\le r$ 求和，同一个态同时可用。每阶至多 $\binom nk$ 个项，$\|h_e\|_2\le d^{k/2}$，一阶精确。对任意 $m$ 个粒子的实例 $K$ 因而有
$$
         0\le P(K)-E_0(K)\le c_r d^{r/2}m^{r-1/2}.
$$
若所用 [Bei–Wu 引理 7.1 式 (39)](https://arxiv.org/pdf/2611.03468#page=29) 只按恰好 $r$ 阶的版本读取，先删去全部低阶项，产品态或全态最优值改变至多 $O_r(m^{r-1})$，足够吸收。对原表和样本各付一次确定的乘积态误差，再用 (39) 一次，
$$
 \begin{split}
  \left|E_0(H)/n^r-E_0(H_S)/q^r\right|
   &\le c_r d^{r/2}(n^{-1/2}+q^{-1/2})
                    +|P(H)/n^r-P(H_S)/q^r| \\
   &\le C_r d^{r/2}/\sqrt q.
 \end{split}
$$
只有中间的产品态抽样使用了随机事件。$q=n$ 时两边原值相同，$q<r$ 可加大 $C_r$ 后用总范数界。该论断控制所需粒子样本量，不给求出样本基态的快速算法。

## 7　样本量下界

[Bei–Wu 推论 A.6](https://arxiv.org/pdf/2611.03468#page=36) 已给更广查询口径的下界。以下给标量短证。即使允许用任意函数处理抽出的全部局部项，只看这些项的模型也需要 $\Omega_r(\epsilon^{-2})$ 个粒子。取 $b_i\in\{-1,1\}$，每个 $r$ 元项取 $h_e=(\sum_{i\in e} b_i/r) I$，给算法额外看清样本中的 $b_i$ 也无妨。真实能量除以 $n^r$ 等于
$$
               c_{n,r}\,\bar b,\qquad c_{n,r}=\binom nr/n^r
                     \longrightarrow 1/r!.
$$
在两个实验中 $b_i$ 独立，均值各取 $\pm\delta$，$\delta=8r!\epsilon\le1/2$。取 $n$ 充分大使 $c_{n,r}\ge1/(2r!)$，且以至少 $0.99$ 的概率 $|\bar b-\mathbb E b_i|\le\delta/2$。则加性 $\epsilon$ 的成功估计可区分两种符号，若每个实例成功率至少 $0.99$，区分的平均成功率至少 $0.98$。样本在两种实验下的相对熵至多
$$
        q\delta\log((1+\delta)/(1-\delta))\le4q\delta^2 .
$$
无放回抽取的不同标签在该先验下仍独立。由 Pinsker，当 $q\le1/(32\delta^2)$ 时全变差至多 $1/4$，最优平均成功率至多 $5/8$，矛盾。这里比较的是相同的诱导子实例访问方式。
