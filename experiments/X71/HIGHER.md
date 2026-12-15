# 按两个端点轮换的高阶迹距离估计

2026-12-16 [B]。状态为推过。以下接 [DIMENSION.md](DIMENSION.md) 的 (D1)–(D9)，给出高阶的无对数候选证明。所有常数只依赖阶数。全程用固定有限复射影三阶设计，前缀轨迹在各粒子真正测量之前保存条件单体态，最后混合。本文的阈值、辅助投影和见证只用于证明，同一测量适用于所有查询。

## H1　加强命题及记号

对任意含 $i$ 的非空未测子集 $I$，当前条件态记为 $\eta$。在相应张量因子的自然顺序下写
$$
 C_{i;I}=\eta_I-\eta_i\otimes\eta_{I\setminus i},\qquad
 b_i(r;I)=\sup_{U=U^*,\ \|U\|_\infty\le1,\
      \|\operatorname{Tr}_i U^2\|_\infty\le r}
       |\operatorname{Tr}(U C_{i;I})|,\quad 1\le r\le d .
$$
单粒子维数至多 $d$。$r=d$ 时这是迹范数。规定 $b_i(r;I)$ 在 $r>d$ 时取 $r=d$ 的值。

按独立均匀排列逐粒子测量。每轮揭示下一粒子之前，剩余集合为 $D$，所见历史决定 $\eta$。对任意固定 $k$ 元子集族 $\mathcal F$，定义
$$
 B_k(\mathcal F,r)=\mathbb E\sum_{\rm steps}\frac1{|D|}
  \sum_{\substack{I\in\mathcal F\\I\subset D}}\sum_{i\in I}b_i(r;I)^2 .
$$
$\partial\mathcal F$ 为删去一个点后得到的不同集合。加强命题是存在 $c_k>0$，
$$
 B_k(\mathcal F,r)\ \lesssim_k\ d(r/d)^{c_k}|\partial\mathcal F|. \tag{H1}
$$
可取 $c_2=1/4,\ c_k=c_{k-1}^2/2$。辅助幂只用来收敛几何级数，最终 $r=d$ 不损失精度。

从 (H1) 到全局可分态。固定顺序用 [INDEPENDENT.md 式 (3)](INDEPENDENT.md) 展开，混合后用 Jensen。第 $t$ 个位置以前删去的前缀为 $P$，剩 $k-t+1$ 元。原式中的前缀单体积迹范数为一。去掉“$P$ 已先于余下各点出现”这一限制，只会增加非负平方和。因此第 $t$ 项对原族的平方和至多
$$
 \sum_{|P|=t-1} B_{k-t+1}(\mathcal F_{-P},d),\qquad
 \mathcal F_{-P}=\{I\setminus P:I\in\mathcal F,\ P\subset I\}.
$$
$\sum_{|P|=t-1}|\partial\mathcal F_{-P}|=\binom{k-1}{t-1}|\partial\mathcal F|$，逐个删点集选取其中的 $P$ 即可。有限次 Minkowski 得同一个全可分态 $\sigma$ 对所有 $k,\mathcal F$ 同时有
$$
 \boxed{\sum_{I\in\mathcal F}\|\rho_I-\sigma_I\|_1^2
      \lesssim_k d|\partial\mathcal F|.} \tag{H2}
$$
全表取平均，固定 $k$ 时均方根为 $O_k(\sqrt{d/N})$，与常数上界二取小。每 $d$ 点一个完全反对称态，各块张量相乘，抽中前两点在同一块时，交换算符给每个相应 $k$ 元组迹距离至少一。因此 $d\mid N$ 时全表均方根至少 $\sqrt{(d-1)/(N-1)}$，维数幂与粒子数幂均尖锐。若用哈密顿量逐无序支撑的算子范数，任意 $k$ 阶能量和自由能误差可取 $O_k(\sqrt{d|\partial\mathcal F|\sum_I\|h_I\|_\infty^2})$。

## H2　二元起点及两种求和

沿用 (D6)–(D8)。若见证 $U$ 的第一体满足 $\|\operatorname{Tr}_i U^2\|\le r$，在边际本征基中令
$x_{ia}=\sum_{jb}|U_{ia,jb}|^2$，此处 $i,j$ 暂代表第一体行列指标。$0\le x_{ia}\le1$，对每个 $a$ 有 $\sum_i x_{ia}\le r$。把 (D7) 的掩码换成 $\lambda_a\lambda_b\le\omega\mu_i\mu_j$。正向有
$$
 R_{\sqrt B}\le \omega^{1/4}
       \left(\sum_{ia}\lambda_a\mu_i^{1/3}x_{ia}\right)^{3/4}
       \le \omega^{1/4}\sqrt r .
$$
因 $\sum_i\mu_i^{1/3}x_{ia}\le (\sum_i\mu_i x_{ia})^{1/3}(\sum_i x_{ia})^{2/3}\le r^{2/3}$。反向取普通的 $\omega^{-1/4}\sqrt d$。令 $\omega=d/r$，两者都是 $(dr)^{1/4}$。掩码仍为列排序后逐行取前若干列，算子范数平方 $O((1+\log d)^2)=O((dr)^{1/4})$。故同一双向势能差控制 $b_i(r;I)^2$，系数 $O((dr)^{1/4})$。均匀排列求和时每单点的 $\operatorname{Tr}\sqrt{\rho_j}$ 至多 $\sqrt d$，(D9) 立即给 $c_2=1/4$。

以下固定原族 $\mathcal F$，约定所有局部量的“总平方”指按 $B_k$ 定义中同一测度求和。用到两种计数。

1. 若每个 $I,i$ 产生若干个低阶 $b_a(p;I\setminus j)$，其中 $a\ne j$ 可按当前方向选择，每个固定位置只出现 $O_k(1)$ 次。按 $j$ 分组，放宽至 $I\setminus j\subset D$，(H1) 的归纳假设给总平方 $O_k(d(p/d)^{c_{k-1}}|\partial\mathcal F|)$。理由是 $\sum_j|\partial\mathcal F_{-\{j\}}|=(k-1)|\partial\mathcal F|$。
2. 若每个有序选择 $a,b\in I$ 给目标 $J=I\setminus a$ 的某个非负凹势 $g_{J,b}$，取值在 $[0,1]$，本步测 $a$ 的期望降低记为 $\delta_{a;J,b}$。则
$$
 \mathbb E\sum_{\rm steps}|D|^{-1}
    \sum_{I\subset D,\ I\in\mathcal F}\sum_{a\ne b\in I}\delta_{a;I\setminus a,b}
 \le(k-1)|\partial\mathcal F|. \tag{H3}
$$
固定 $J,b$，真实下一位对所有候选点均匀，取非负和时可放宽至所有 $a\in D\setminus J$。首个落到 $J$ 内的粒子被测时不再记该势，剩余值非负，期望望远镜即得。这里关键是势只由 $J,b$ 和确定阈值指定，测量 $a$ 本身不用知道这些条件。

## H3　条件矩阵阈值

取两个不同的粒子 $i,j$，当前 $I=\{i,j\}\cup K$。本节测 $i$，目标为 $jK$。置
$$
 Y=\eta_{jK},\quad R=\eta_K,\quad Z=\alpha I_j\otimes R,\quad
 g_\alpha(Y)=\inf_{H=H^\dagger}\operatorname{Tr}\big[Y(I-H)^2+ZH^2\big],
 \qquad \alpha>0 .
$$
$Z$ 是 $Y$ 的线性函数，故 $g_\alpha$ 凹，且在零和一之间。最优 $H$ 满足
$$
 \{Y+Z,H\}=2Y,\qquad 0\le H\le I,\qquad
 \operatorname{Tr}_j H\le I_K/\alpha . \tag{H4}
$$
记 $\{X,Y\}=XY+YX$。在 $I_j\otimes\operatorname{supp}R$ 上 $Z$ 正定，解为 $H=2\int_0^\infty e^{-t(Y+Z)}Ye^{-t(Y+Z)}dt$，从 $Y\le Y+Z$ 得 $H\le I$。其余空间补零。偏迹估计的证明如下。任取 $v$，设 $x(t)=e^{-t(Y+Z)}v$，$w(t)=e^{-tZ}v-x(t)$。有 $w'=-Zw+Yx$，故对每个 $T$，
$$
 \int_0^T\operatorname{Re}\langle w,Yx\rangle\,dt
    =\tfrac12\|w(T)\|^2+\int_0^T\langle w,Zw\rangle\,dt\ge0.
$$
把 $x$ 改成 $x+w$，$Y$ 加权平方积分只会增加。因此
$H\le2\int_0^\infty e^{-tZ}Ye^{-tZ}\,dt$，对 $j$ 取偏迹即得 (H4)。

令 $L=I-H,\ P=1_{H>1/2},\ Q=I-P$，则
$\operatorname{Tr}_j P\le 2I/\alpha$。
测量 $i$ 后写 $Y_z,Z_z,H_z$，令 $\Delta Y=Y_z-Y,\Delta Z=Z_z-Z$。最优二次型的差给
$$
 \delta=g_\alpha(Y)-\mathbb E g_\alpha(Y_z)
 =\mathbb E\operatorname{Tr}(Y_z+Z_z)(H_z-H)^2,
 \quad
 \{L,\Delta Y\}-\{H,\Delta Z\}=\{Y_z+Z_z,H_z-H\}. \tag{H5}
$$
对支撑改变时，$H_z$ 用相同补零约定可直接检验上式。

## H4　单层拆分

$P,H,L,Q$ 作用于 $jK$，在含 $i$ 的式子中隐含第一体恒等。取 Hermitian 收缩 $V$，设
$$
 \|\operatorname{Tr}_i V^2\|\lesssim p,\quad
 \|\operatorname{Tr}_j V^2\|\lesssim q,\quad
 \|\operatorname{Tr}_{ij}V^2\|\lesssim pq,\quad
 p,q\ge1,\quad \alpha q\gtrsim1 . \tag{H6}
$$
本节无下标范数指算子范数。精确地把见证写成
$$
 V=PVP+\{L,X\},\qquad
 X=\int_0^\infty e^{-tL}(V-PVP)e^{-tL}\,dt . \tag{H7}
$$
因为 $Q$ 子空间上 $L\ge1/2$，被积项拆成
$FVG$ 两项，$(F,G)$ 分别为
$(e^{-tL}Q,e^{-tL})$ 和 $(e^{-tL}P,Qe^{-tL})$。每项一个因子范数至多 $e^{-t/2}$。每个因子可写成 $aI+F'$，相应地
$$
 |a|+\|F'\|+\sqrt{\alpha}\,\|\operatorname{Tr}_j(F')^2\|^{1/2}
 \lesssim (1+t)e^{-\epsilon t/2}
$$
其中含 $Q$ 则 $\epsilon=1$，否则为零。取 $a=f(0)$，用 $|f(h)-f(0)|\lesssim(1+t)e^{-\epsilon t/2}\sqrt h$ 与 (H4) 即得。因每一项至少一边有指数衰减，下文逐项估计可暂除去这些可积系数。

$X$ 的范数为 $O(1)$，满足 (H6) 的相同三个上界。检验时用 $\operatorname{Tr}_i(FVGG^\dagger VF^\dagger)\lesssim p FF^\dagger$。对 $\operatorname{Tr}_j$ 写 $F=aI+F'$，两项分别用 $O(q)$ 和 $O(1/\alpha)$，对 $\operatorname{Tr}_{ij}$ 则分别为 $O(pq)$ 和 $O(p/\alpha)$。反向估计交换 $F,G$。这里按矩阵因子平方范数求和，无须二者对易。积分时 $\|\operatorname{Tr}_A TT^\dagger\|^{1/2}$ 是范数，由偏迹块行拼接即见，故可使用三角不等式。

定义低阶见证
$$
 W=\alpha\operatorname{Tr}_j\{H,X\}\quad\text{作用于 }iK .
$$
则
$$
 \left|\operatorname{Tr}(V C_{i;I})
 -\operatorname{Tr}(PVP\, C_{i;I})
 -\operatorname{Tr}(W C_{i;iK})\right|
 \ \lesssim\ \sqrt{p(1+\alpha q)\,\delta}. \tag{H8}
$$
证明置 $m=\dim i$，$\bar X=X-I_i\otimes\operatorname{Tr}_i X/m$。对 $\{L,X\}$ 和 $W$ 同时应用 (D2) 并用 (H5)，上式左侧等于
$$
 (m+1)\left|\mathbb E_z\operatorname{Tr}\bar X_{P_z}
                 \{Y_z+Z_z,H_z-H\}\right| .
$$
这里 $P_z$ 是测量的秩一投影，和阈值 $P$ 有别。两项 Cauchy 给上界
$2(m+1)\sqrt{\delta\cdot\mathbb E_z\operatorname{Tr}(Y_z+Z_z)\bar X_{P_z}^2}$。
在 (D3) 取 $G=I$，对非归一正矩阵
$\widetilde\eta=\eta_I+\alpha I_j\otimes\eta_{iK}$ 取迹。由线性性，
$$
 (m+1)^2\mathbb E_z\operatorname{Tr}(Y_z+Z_z)\bar X_{P_z}^2
 \le 2\operatorname{Tr}[(Y+Z)\operatorname{Tr}_i\bar X^2]
       +\operatorname{Tr}(\widetilde\eta\,\bar X^2)
 \lesssim p+\alpha pq+1+\alpha q .
$$
中心化后 $\operatorname{Tr}_i\bar X^2\le\operatorname{Tr}_i X^2$，且
$\|\operatorname{Tr}_j\bar X^2\|\le4\|\operatorname{Tr}_j X^2\|$，用归一化偏迹对平方的 Kadison 不等式即得。因此总估计不按 $\operatorname{Tr} Z=\alpha\dim j$ 直接放大。


## H5　低阶见证的两种偏迹

对 (H7) 展开的单项，用 $A=\alpha\operatorname{Tr}_j H F V G$，$W$ 由这些 $A+A^\dagger$ 积分而得。仍略去前述可积系数。偏迹 Cauchy 记作
$$
 (\operatorname{Tr}_j MN)^\dagger(\operatorname{Tr}_j MN)
 \le\|\operatorname{Tr}_j MM^\dagger\|\operatorname{Tr}_j N^\dagger N ,
 \tag{H9}
$$
由块 Gram 矩阵正性。取 $M=HF,N=VG$，因 $\operatorname{Tr}_j H^2\le I/\alpha$，得
$$
 \|A\|^2\lesssim\alpha q,\qquad
 \|\operatorname{Tr}_i A^\dagger A\|\lesssim\alpha pq .
$$
对第二式用 $\operatorname{Tr}_i V^2\lesssim pI$ 和 $G=aI+G'$，其中标量项改用 $\operatorname{Tr}_{ij}V^2\lesssim pqI$。

还要估计 $\operatorname{Tr}_i AA^\dagger$。将 $G$ 分两部分。

* 余项 $G'$。反向使用 (H9)，
$$
 AA^\dagger\le\alpha^2\|\operatorname{Tr}_j(G')^\dagger G'\|
       \operatorname{Tr}_j H F V^2 F^\dagger H .
$$
再取 $\operatorname{Tr}_i$，右边范数为 $O(p)$，因为 $1/\alpha\lesssim q$，这也在 $O(\alpha pq)$ 内。
* 标量项取 $G=I$。当 $q=d$ 时上式原样用 $\|\operatorname{Tr}_j I\|\le d$，给 $O(\alpha pq)$。后续层利用结构
$$
 V=P_i P_j U P_j P_i,\quad
 P_i=P_i(iK),\quad P_j=P_j(jK),\quad
 \|\operatorname{Tr}_iP_i\|\lesssim p,\quad
 \|\operatorname{Tr}_jP_j\|\lesssim q,\quad \|U\|\le1. \tag{H10}
$$
$P_i,P_j$ 是各自层的正交投影，共用 $K$ 而未要求彼此对易。最右的 $P_i$ 可移到偏迹外，故 $A=\alpha(\operatorname{Tr}_j H F P_iP_j U P_j)P_i$。计算 $AA^\dagger$ 时先以上界 $I$ 替掉最外移的 $P_i$，然后把紧靠 $U$ 右侧的 $P_j$ 作为 (H9) 的右因子。得到
$$
 AA^\dagger\le\alpha^2\|\operatorname{Tr}_jP_j\|
        \operatorname{Tr}_j H F P_i F^\dagger H .
$$
对 $i$ 再取偏迹，得到 $O(\alpha pq)$。因此首层和满足 (H10) 的每层都有
$$
 \|W\|^2\lesssim\alpha q,\quad
 \|\operatorname{Tr}_i W^2\|\lesssim\alpha pq . \tag{H11}
$$
* 仅剩第二次拆分，尚无两枚历史投影。这时已压过一次的 $V$ 具有 $\|\operatorname{Tr}_j V^2\|\le r$，这里 $j$ 指当前目标，正是最初受限的测量端。对标量项 $G=I$ 直接用 (H9)，得到 $\|A\|^2\lesssim\alpha r$。于是本次 $W$ 为满足 (H11) 的部分加一个算子范数 $O(\sqrt{\alpha r})$ 的部分，后者可按普通低阶 $b_i(d;iK)$ 计费。

## H6　轮换与结层

给定起点 $I,i$，任选另一粒子 $j$，$K=I\setminus\{i,j\}$ 固定。在以下层中 $i,j$ 交替担任测量端和目标端。每一层用当时的这两个字母表示其角色。整个层计算都在同一个未实际测量的前缀状态上，使用 (H3) 时才平均真正的测量结果。

置 $x=r/d,\ c=c_{k-1},\ \eta_*=c/2,\ R_0=d x^{\eta_*}$。阈值 $\alpha_l=2^l/R_0$，从 $l=0$ 至第一个 $\alpha_M\ge2$，记 $s_l=\max(1,1/\alpha_l)$。从 $V_0=U$ 开始，在层 $l$ 按 (H7) 拆分，并保留 $V_{l+1}=P V_l P$，所有 $V_l$ 都为 Hermitian 收缩。

首层的 (H6) 取 $p=r,q=d$。第二次拆分 $l=1$ 时 $V_1$ 是一次压缩，测量端的偏迹至多 $2R_0 I$，目标端因投影与该端局部代数对易而至多 $r I$，双偏迹至多 $2R_0 r I$。所以 (H6) 可取 $p=q=s_1$，常数至多绝对倍数。$l\ge2$ 时前两次压缩给 (H10) 且 $p=q=s_l$，因为前两阈值与本阈值仅差二或四倍。双偏迹可由
$$
 V_l^2\le P_i P_j P_i,\qquad
 \operatorname{Tr}_j(P_iP_jP_i)=P_i(\operatorname{Tr}_jP_j)P_i\lesssim q P_i
$$
得到。故所有后续层 (H6) 都适用。

层间换测量端时的代价只涉及低阶项，
$$
 C_{i;I}-C_{j;I}
   =\eta_j\otimes C_{i;iK}-\eta_i\otimes C_{j;jK}.
$$
与 $V_{l+1}$ 配对时，分别在 $j$ 和 $i$ 上以对应单体态求期望，得到两个收缩。因正归一映射满足平方的 Kadison 不等式，二者在余下测量端的平方偏迹依次为 $O(p)$ 和 $O(s_l)$。这里
$\operatorname{Tr}_i V_{l+1}^2\le P(\operatorname{Tr}_i V_l^2)P$，
$\operatorname{Tr}_jV_{l+1}^2\le\operatorname{Tr}_j P\le2I/\alpha_l$。

最后层无需再换。以 $P$ 乘 (H4) 后取迹，利用 $P$ 与 $H$ 对易，有
$$
 \operatorname{Tr}(P Y)
   =\operatorname{Tr}(P H(Y+Z))\ge\tfrac12\operatorname{Tr}(P(Y+Z))
   \ \Longrightarrow\
 \operatorname{Tr}(P Y)\ge\operatorname{Tr}(P Z)
       \ge2\operatorname{Tr}[P(\eta_j\otimes R)] .
$$
因此 $|\operatorname{Tr}(P V_M P C_{i;I})|\le 2\operatorname{Tr}(P Y)
\le4\operatorname{Tr}(P C_{j;jK})$。这一项是低阶 $b_j(1;jK)$，因 $\operatorname{Tr}_jP\le2 I/\alpha_M\le I$。此处在投影上取低阶差很重要，直接取全部低阶迹范数会丢失辅助幂。

## H7　几何求和

以下各行均为对 (H1) 的计数测度取 $L^2$ 范数后，再除以 $\sqrt{d|\partial\mathcal F|}$ 的界。常数只依赖于阶数，$0<x\le1$。

| 来源 | 归一后上界 | 依据 |
| --- | --- | --- |
| 首层 (H8) 的势能差 | $O_k(x^{(1-\eta_*)/2})$ | $p=r,\ 1+\alpha_0q\le2x^{-\eta_*}$ 及 (H3) |
| 后续各层势能差之和 | $O_k(\sum_{l=1}^M\sqrt{s_l/d})=O_k(x^{\eta_*/2})$ | (H3)，每层 $\alpha_l s_l\le4$ |
| 首层低阶 $W$ | $O_k(x^{(c-\eta_*)/2})$ | (H11) 归一后偏迹 $O(r)$，原范数 $O(x^{-\eta_*/2})$ |
| 第二次拆分的额外标量项 | $O_k(x^{(1-\eta_*)/2})$ | $\alpha_1r=2x^{1-\eta_*}$ |
| 其余低阶 $W$、全部换向和末投影 | $O_k(\sum_{l=0}^M(s_l/d)^{c/2})=O_k(x^{\eta_* c/2})$ | (H11)、H6 及 H2 的删点计数 |

阈值序列只在末两项把低于一的 $1/\alpha_l$ 截为一，几何级数常数仅依赖 $c$。每项上界对所有初始允许见证成立，先取局部上确界，再在计数测度中用 Minkowski 即可。取 $\eta_*=c/2$，上表均为 $O_k(x^{c^2/4})$。平方得 $c_k=c^2/2$，由二元起点闭合 (H1)，继而得到 (H2)。

## H8　范围

归纳常数随 $k$ 增大很快。若需要对增长的 $k$ 显式控制，保留 (D10) 的含 $\log d$ 多项式版本。此处只处理固定阶下联合的均方迹距离、相应能量和自由能。此构造需要条件真态。仅从局部项估计能量的算法应另用抽样定理。三阶测量的外部前例见 [QUANTUM-SOURCES.md](QUANTUM-SOURCES.md)，尤其第 7 条。关键偏迹运算和跨尺度重放见 [复核](REVIEW.md)。
