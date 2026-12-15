# 双端标签的极大值过程，去掉样本量对数

2026-12-16 [B]。状态为推过。以下以有限集合陈述，连续参数情形用紧致近似。核心是后验均值在相隔若干尺度间的变化量。小变化用加权正交投影，记录每行实际胜者消耗的能量。大变化用总质量和列的投影能量，避免按列的总数付费。

## C0　目标

行 $i\in[s]$，行标签 $a\in[m]$，列 $y$ 服从有限分布 $\nu$，列标签 $b\in[B]$。$|W_{ia,yb}|\le1$。允许固定实偏置 $c_{ia}$。对每列任取概率向量 $f_y$，置
\[
 (Af)_{ia}=\mathbb E_y\sum_b W_{ia,yb} f_{yb},
 \qquad Z_i(f)=\max_{a\le m}\{c_{ia}+(Af)_{ia}\}.
\]
令 $L=\lceil\log_2(2mB)\rceil$。对独立公平符号或独立标准正态 $g_i$，有
\[
 \boxed{\mathbb E_g\sup_f\sum_{i=1}^s g_i Z_i(f)
       \ \lesssim\ \sqrt s\,L^3 .} \tag{C0}
\]
右侧无列数、行数的额外对数。双侧绝对值可先减去常量 $\max_a c_{ia}$，再用一步对称处理，或并入基点估计。为说明本文做法，先读 [单端 Hilbert 情形](CSP-HILBERT.md) 亦可，本文独立给出各部件。

约定 $H=L^2(\nu;\ell_2^B)$，$K=\ell_2(s;\ell_2^m)$，行索引以 $s^{-1}$ 平均，标签平方直接求和。$D=\ell_2(s;\ell_\infty^m)$。于是 $\|f\|_H\le1$，$\|A\|_{\rm HS}^2\le mB$，$\|\cdot\|_D\le\|\cdot\|_K$。单体输出 $Z$ 用 $\ell_2(s)$，逐行极大值由 $D$ 到 $\ell_2(s)$ 是一收缩。

## C1　只需在任意叶分布下编码

先把 $f$ 限在任意有限集合。对每个 $g$ 选达到上确界的 $f(g)$，令 $\pi$ 是其分布。$g$ 的分布给定后，$\pi$ 为确定的分布。目标是在每个整数尺度 $n\ge0$ 给出对数基数 $O(2^n)$ 的分区，令 $z_n(f)$ 是本单元某个真实输出，并证
\[
 \sum_{n\ge0}2^{n/2}\mathbb E_{f\sim\pi}\|Z(f)-z_n(f)\|_{\ell_2(s)}
      \lesssim L^3. \tag{C1}
\]
分区可依赖 $\pi$，其构造不读取当次 $g$。各层的代表点取为使单元平均距离最小的真点。只要界住同格两独立点的平均距离即够。

为何足够。对所有相邻代表点之差 $u$，$\sum_i g_i u_i$ 为尺度 $\sqrt{s}\|u\|_{\ell_2(s)}$ 的次高斯变量。各层可能的相邻差至多 $\exp(C2^n)$ 个。超过 $C'\sqrt s\,2^{n/2}\|u\|_{\ell_2(s)}$ 的正部取该层所有差的最大值，其期望为 $O(\sqrt s\,e^{-2^n})$，因为代表点任意两输出逐行差至多二，直接积分并合尾界即可。起点用固定输出，期望零。故望远镜后只付 (C1) 乘 $\sqrt s$ 加 $O(\sqrt s)$，无须所选点与随机符号独立。有限叶上也可在足够晚的尺度加入完整叶编号。最后取越来越密的有限参数网，连续性给 (C0)。

## C2　基本谱分区

把 $A$ 的非零奇异方向按奇异值递减编号。第 $j\ge0$ 带为 $2^j,\ldots,2^{j+1}-1$，尾带截短，空带置零。带内平方奇异值之和为 $E_j$，设 $D_j=E_{j-1}+E_j$，$E_{-1}=0$。令 $U_t$ 为 $j<t$ 的全部右奇异方向的张成空间，$P_t$ 为普通 $H$ 正交投影，$Q_t$ 为对应左奇异方向的 $K$ 正交投影。于是
\[
 \sum_j D_j\le 2mB,\qquad \lambda_{2^j}\le\sqrt{2D_j/2^j}.
\]
其中 $\lambda_k$ 为第 $k$ 个奇异值，不存在即为零。第二式从前一带平均平方奇异值读出。

可以取一列嵌套分区 $\mathcal P_t$、$\mathcal P_0$ 平凡，$\log|\mathcal P_t|=O(2^t)$，写 $p_t=\mathbb E_\pi[f\mid\mathcal P_t]$，使
\[
 \sum_{t\ge0}2^{t/2}\mathbb E_\pi\|A(f-p_t)\|_K\lesssim\sqrt{mB}. \tag{C2}
\]
构造如下。对各带 $f_j=(P_{j+1}-P_j)f$，令 $u_j$ 为向上二进制舍入的 $\max(\|f_j\|_H,2^{-j})$，$\sum_j u_j^2\lesssim1$。尺度 $t$ 对 $j<t$ 编码 $u_j$ 及半径 $2^{-(t-j)}u_j$ 的欧氏网，费用 $\sum_{j<t} O(2^j(1+t-j)+\log(j+2))=O(2^t)$。再保留前面各层的代码，总费用仍为 $O(2^t)$。同格两点在头带差至多两倍网半径，尾带差至多两点各自的 $u_j$ 之和。先对第二点取条件平均，再对 $t$ 求和，单带累计系数至多 $C\sqrt{D_j}$。于是左侧 $\lesssim\mathbb E\sum_j\sqrt{D_j}u_j\lesssim\sqrt{mB}$。

在尺度 $n$ 写
\[
 a=\max(0,n-L),\quad b=n+L,\qquad p=p_a,\quad p'=p_b,\quad \Delta=p'-p .
\]
本节中的 $a,b$ 是区间端点，下文将行标签、列标签临时写成 $u,v$。真正发给本尺度解码器的是 $\mathcal P_a$ 单元编号，因此 $p$ 已知，$p'$ 尚未发送。$A p$ 可直接读取，$A(f-p')$ 由 (C2) 忽略，各尺度加权期望代价 $O(2^{-L/2}\sqrt{mB})=O(1)$。只剩 $A\Delta$。

定义 $K_n=\mathbb E_y D_{\rm KL}(p'_y\|p_y)$，采用自然对数。给定正概率叶，$p'_{yv}>0$ 蕴含 $p_{yv}>0$。因后验是鞅，
\[
 \mathbb E_\pi K_n=\mathbb E_{\pi,y}\big[\mathcal H(p_y)-\mathcal H(p'_y)\big],
 \qquad\sum_n\mathbb E_\pi K_n\le 2L\log B . \tag{C3}
\]
$\mathcal H$ 为离散熵。每个一步下降在这些窗口中至多重复 $2L$ 次。

## C3　按似然比拆成两份

在 $p'_{yv}\le 2p_{yv}$ 的位置取 $\Delta^s=\Delta$，其余取零；余项 $\Delta^b=\Delta-\Delta^s$ 非负。令 $w=(p+\mathrm{unif}_B)/2$，$g=\Delta^s/w$，逐项相除。下文以 $\|h\|_w^2=\mathbb E_y\sum_v w_{yv} h_{yv}^2$ 为加权 Hilbert 范数。置 $t_n=\|g\|_w$，$\epsilon_n=\mathbb E_y\sum_v\Delta^b_{yv}$。则
\[
 t_n^2+\epsilon_n\lesssim K_n,\quad t_n^2\le2,\quad
 \epsilon_n\le1,\quad
 \|\Delta^b\|_H^2\le\epsilon_n. \tag{C4}
\]
这是由 $x\log x-x+1$ 在 $[0,2]$ 下界为常数乘 $(x-1)^2$，在 $[2,\infty)$ 下界为常数乘 $x$ 得到。分别将 $t_n,\epsilon_n$ 与 $2^{-n}$ 取大后向上二进制舍入，写 $T_n,\varepsilon_n$。两编号至多 $O(\log(n+2))$ 位。由 (C3)
\[
 \sum_n\mathbb E_\pi(T_n^2+\varepsilon_n)\lesssim 1+L\log B .
\]

后续有两类普通头尾，统一处理如下。头项为已知线性算子 $A M$ 作用于半径 $r_n$ 的 Hilbert 球，$\|M\|\le1$，$\operatorname{rank} M<2^a$。其奇异值逐个至多为 $\lambda_j$，直接由低秩逼近原算子得出。逐带编码 $j<a$ 的参数块，半径 $r_n2^{-(n-j)}$。费用 $O(\sum_{j<a}2^j(1+n-j))=O(2^n)$，在 $K$ 中的误差乘 $2^{n/2}$ 至多
\[
 C r_n \sum_{j<a}2^{-(n-j)/2}\sqrt{D_j}.
\]
尾项为 $A$ 作用在 $U_b^\perp$ 内的半径 $r_n$ 球，可直接忽略，乘 $2^{n/2}$ 的误差至多 $C r_n 2^{-L/2}\sqrt{D_b}$。由 Cauchy 和几何核的 $\ell^1$ 范数，两项对 $n$ 求和的期望
\[
 \lesssim 2^{-L/2}\sqrt{mB}\left(\sum_n\mathbb E_\pi r_n^2\right)^{1/2}. \tag{C5}
\]
$M$ 可依已发送的 $p$ 而定。下文两次使用，半径分别取 $T_n,\sqrt{\varepsilon_n}$。


## C4　小变化按每行实际胜者定价

记 $P_t^w$ 为加权内积下对同一确定子空间 $U_t$ 的正交投影。$g$ 拆成 $P_a^w g$、$(P_b^w-P_a^w)g$、$(I-P_b^w)g$。$h\mapsto wh$ 从加权空间到 $H$ 是收缩，且 $w(I-P_b^w)g\perp_H U_b$。因此 $A\Delta^s=A(wg)$ 的头尾适用 (C5)。

令 $v_{iu}$ 是原始行函数 $(y,v)\mapsto W_{iu,yv}$。中带用
\[
 v_{iu,n}=(P_b^w-P_a^w)v_{iu},\qquad \sigma_{iu,n}=\|v_{iu,n}\|_w^2.
\]
中带行值为 $\langle v_{iu,n},g\rangle_w$。这些向量只用已知粗编号和原始数据。对每个 $f$ 令 $u_i(f)$ 是完整 $Z_i(f)$ 的真实胜者，平局取最小标签。设
\[
 D_n'=\frac1s\sum_{iu}\sigma_{iu,n},\qquad
 \beta_n(f)=\max\left\{\frac1s\sum_i\sigma_{i,u_i(f),n},\ \frac{D_n'}{m^2}\right\}.
\]
编码 $\beta_n$ 向上二进制舍入所需至多 $O(1+\log L)$ 位，因 $D_n'$ 已知且最大值与最小值之比至多 $m^2$。为遵守每层 $O(2^n)$ 的预算，$2^n< L$ 的最初若干尺度只用一个固定代表点，总代价 $O(\sqrt L)$。$D_n'=0$ 则整带跳过。

**中带能量。** 有
\[
                  \sum_n\mathbb E_\pi\beta_n(f)\lesssim L\log(2m). \tag{C6}
\]
固定一条原始行 $v=v_{iu}$。记 $w_j=(p_j+\mathrm{unif}_B)/2$，
\[
 R_j=\inf_{h\in U_j}\|v-h\|_{w_j}^2\in[0,1].
\]
这是有界超鞅，因为 $w_j$ 为鞅，已选子空间增大，固定子空间的最小平方残差关于权重为凹函数。对 $n\ge L$ 更有
\[
 0\le\sigma_{iu,n}\le R_a-\mathbb E_\pi[R_{a+2L}\mid\mathcal P_a].
\]
理由是两项间的投影差平方恰为在当前 $w_a$ 下扩大空间前后的最小平方残差之差。按 $a\bmod 2L$ 分组。每组把这些非负可预测下降记作 $d_j$，从任意组内时刻起，后续总和包括本步的条件期望至多一。对任何有限组截断，展开 $p$ 次幂时按指标非降序排列，逐次对最后一个指标的全部允许取值求条件期望，得到 $\mathbb E(\sum d_j)^p\le p!$。故 $\mathbb E\exp(\sum d_j/2)\le2$。对同一行的 $m$ 个候选用并合或指数矩，期望最大和为 $O(\log(2m))$。各组相加，连同 $n<L$ 的至多 $L$ 个单位上界，得 $\mathbb E\max_u\sum_n\sigma_{iu,n}\lesssim L\log(2m)$。对每个终叶每行的胜者是固定的，故得到 (C6)，其下限项 $D_n'/m^2$ 也由同一估计吸收。

**中带编码。** 取 $p_*=\max(2,2\log(2m))$。在中带 Hilbert 空间定义半范数
\[
 \|h\|_*=\left(\frac1{s D_n'}\sum_{i,u:\sigma_{iu,n}>0}\sigma_{iu,n}
    \frac{|\langle v_{iu,n},h\rangle_w|^{p_*}}{\sigma_{iu,n}^{p_*/2}}\right)^{1/p_*}.
\]
标准高斯向量在此半范数下的期望为 $O(\sqrt{p_*})$，直接由逐坐标高斯矩和 $\sum_{i,u}\sigma_{iu,n}=s D_n'$ 得出。因此半径 $T_n$ 的 Hilbert 球有对数基数 $O(2^n)$、半范数半径 $O(T_n\sqrt{p_*/2^n})$ 的网。证明取一组间距为该半径的点，全部放大 $2^{n/2}/T_n$ 倍。半间距的对称球此时有标准高斯质量至少 $1/2$，由中心对称性，平移 $x$ 后质量至少乘 $e^{-\|x\|^2/2}$。这些平移球内部不交，因而基数符合要求。

对任一终叶的胜者序列，先把上式中的和限制在所选的每行一项，Hölder 对权重 $\sigma_{i,u_i(f),n}$ 给
\[
 \left(\frac1s\sum_i|\langle v_{i,u_i(f),n},h\rangle_w|^2\right)^{1/2}
 \le \beta_n(f)^{1/2-1/p_*}(D_n')^{1/p_*}\|h\|_*
 \lesssim \sqrt{\beta_n(f)}\|h\|_* .
\]
当两个点同码时，它们的中带向量属于同一 Hilbert 空间，$\beta_n$ 至多差两倍。逐行极大值的差以上、下两点各自的胜者作单侧线性比较，只用这两条真实胜者序列。故小变化中带对 (C1) 的总贡献至多
\[
 C\sqrt{p_*}\sum_n\mathbb E_\pi T_n\sqrt{\beta_n}
 \lesssim \sqrt{\log(2m)}\sqrt{1+L\log B}\sqrt{L\log(2m)}. \tag{C7}
\]

## C5　大变化按质量及列能量定价

设堆叠输出列 $W_{yv}=(W_{iu,yv})_{iu}\in K$，$Q=Q_b-Q_a$ 是普通左奇异中带投影。置
\[
 \omega_n(y)=\max_v\|QW_{yv}\|_K^2,\qquad \Omega_n=\mathbb E_y\omega_n(y).
\]
均是确定数据。每个方向在所有窗口中至多进入 $2L$ 次，故
\[
                 \sum_n\Omega_n\le2L\,mB. \tag{C8}
\]
按 $\omega_n(y)\ge1$ 与 $<1$ 分成重、轻两组，限制 $\Delta^b$ 到各组，对数基数均只付 $O(2^n)$。

**重组。** 这里编码整个 $A\Delta^b_{\rm heavy}$，保留原始有界列，无须投影。重组的列概率 $q$ 至多 $\Omega_n$。空组跳过。令 $\varepsilon=\varepsilon_n$，把 $\nu(y)\Delta^b_{yv}/\varepsilon$ 当作列原子的子概率，补一个零原子。每个原子取值矩阵的每个坐标至多一。固定共同提案分布，一半概率取零，另一半按 $\nu$ 在重组的条件分布取 $y$、再均匀取 $v$。任意所需子概率补齐后相对于此提案的密度至多
\[
                  2\max(1,Bq/\varepsilon)\le 2+2B\Omega_n/\varepsilon .
\]
设 $\ell_n=\log(2+2B\Omega_n/\varepsilon)$，从所需概率抽 $N=\lfloor2^n/\ell_n\rfloor$ 个样本。若 $N\ge1$，经验均值乘 $\varepsilon$ 在 $D$ 度量下误差以至少 $1/2$ 的概率至多
$C\varepsilon\sqrt{\log(2m)/N}$，由逐行 Hoeffding、合并 $m$ 个坐标、平均平方及 Markov 即得。改用共同提案后，此事件仍有概率至少 $\frac12 e^{-N\ell_n}$。任意两倍该半径分离集的各逼近事件互不相交，因此有对数基数 $O(2^n)$ 的网，半径
\[
             O\!\left(\varepsilon\sqrt{\ell_n\log(2m)/2^n}\right).
\]
若 $N=0$，取零即足够。网不向解码器逐个发送列地址。

**轻组。** 这组才对输出分成普通头、中、尾。头尾适用 (C5)。对中带 $QA\Delta^b_{\rm light}$ 用 $K$ 欧氏距离，已足以控制 $D$。令 $G$ 为 $K$ 的标准高斯向量，对每列 $y$，写 $X_y=\max_v|\langle G,QW_{yv}\rangle_K|$。$\omega_n(y)<1$，对 $u\ge2$ 有
\[
 \mathbb P(X_y>u)\le 2B\,e^{-u^2/(2\omega_n(y))}
 \le C B\,\omega_n(y)e^{-u^2/4}.
\]
零能量列直接删去。每个 $y$ 的非负子质量不超过一，总质量不超过 $\varepsilon$。因此中带集合的高斯宽度至多
\[
 \inf_{u\ge2}\left\{\varepsilon u+
          \mathbb E_{G,y}1_{\omega_n(y)<1}(X_y-u)_+\right\}
 \lesssim\varepsilon\sqrt{\ell_n}.
\]
取 $u$ 为足够大常数乘 $\sqrt{\ell_n}$ 即可。普通 Sudakov 下界给对数基数 $O(2^n)$ 的网，欧氏半径 $O(\varepsilon\sqrt{\ell_n/2^n})$。该下界对有限分离集直接由高斯比较得到，因为若距离至少 $r$，其线性高斯过程增量标准差至少 $r$，可和标准差 $r/\sqrt2$ 的独立高斯比较期望最大值。

由 (C8)，对所有尺度和叶子，以权重 $\varepsilon_n$ 作 Jensen，$S=\sum_n\mathbb E_\pi\varepsilon_n\lesssim1+L\log B$，可得
\[
 \sum_n\mathbb E_\pi\varepsilon_n\sqrt{\ell_n\log(2m)}
 \le S\sqrt{\log(2m)\log\left(2+2B\sum_n\Omega_n/S\right)}
 \lesssim L^3 . \tag{C9}
\]
最后一步也可用 $S\ge1$，这是舍入时加的 $2^{-n}$ 下限。若直接把重组全部列作为提案或在轻组使用无 $\omega_n$ 因子的尾界，最后会引入没有被控制的尺度总数。

## C6　闭合

各尺度合并粗分区、有限个舍入编号及上面的有限个网单元。对数基数是 $O(2^n)$。$2^n<L$ 时用固定输出即可。$A p$ 同码相同。忽略项 $A(f-p')$、两组头尾、重组与轻组中带的同格两点距离分别用 (C2)、(C5) 与 (C9) 控制。小变化中带用 (C7)，在同格的两点各自胜者处作单侧比较。即使同格内未编码的尾部大小不同，对独立同格两点取期望的两个尾部代价恰为同一个无条件平均的两倍。遂得 (C1) 和 (C0)。

这个证明在不同尺度上均保留同一终叶的实际胜者。若将全部行标签的最大坐标距离作为整体过程，(C6) 变成先在每带各自取最大再相加，不再有同一预算。
