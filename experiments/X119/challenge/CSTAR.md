# 一份新工具与其余旧副本能否共同识别条件期望

[B] 交叉复核。旧标签全排列的方案已见主解。以下用其最高外幂思路处理矩阵和有限直和。[推过]

## 判据

取有限维复含幺 C* 代数的保幺单射 *-同态 $\iota:A\to B$。自伴部取递增实子空间 $A_j,B_j$，成本 $j$ 非负整数，$A_0=\mathbb R1$，某层起 $A_j=A_{\rm sa}$，且 $\iota(A_j)\subseteq B_j$。副本用空间张量积，成本 $\le p$ 的自伴式是各份自伴元素的纯张量中成本和 $\le p$ 者的实线性张成。误差为算子范数。单份的乘法封闭性未用到。

令 $N=\dim_{\mathbb C} A$。两边各自选忠实迹 $\tau_A,\tau_B$，可用各直和块普通迹相加，张量上取乘积迹。取 $A_{\rm sa}$ 一组按层扩充的 $\tau_A$ 正交归一基 $e_1,\ldots,e_N$，进入成本为 $d_1=0,d_2,\ldots,d_N$。定义
$$
 T=\sum_i d_i,\qquad
 Q=\sum_{\sigma\in S_N}\operatorname{sgn}(\sigma)
 e_{\sigma(1)}\otimes\cdots\otimes e_{\sigma(N)},\qquad
 H=\operatorname{sgn}Q .
$$
这里在零谱取零。换适配基仅会引起 $H$ 整体变号。记 $\iota_1=\iota\otimes{\rm id}^{\otimes(N-1)}$。

以下等价。

1. 有保幺完全正映射 $J:B\to A$，$J\iota={\rm id}$，同时 $J(B_j)\subseteq A_j$。
2. 任意副本数、任意成本、任意旧自伴目标，把若干份换为新工具都保持旧误差。
3. 仅第一份换新时，成本 $T-1$ 逼近 $\iota_1(H)$ 的误差仍为 $1$。

因 $Q^3$ 仍在一维最高外幂中，$Q^3=\|Q\|^2 Q$，故 $H=Q/\|Q\|$ 也在价格 $T$ 精确可得。定量压缩与直接生成见 [COMPRESS](../COMPRESS.md)，另有[全空间反例](../prior/BOUNDARY.md)。

若 $A=\mathbb C$，负成本空间取零，任意状态给出 $J$。以下设 $N\ge2$。只要求单份自伴目标无增益一般不够，交换例见 [两份原件](CHALLENGE.md)。

## 证明

保幺完全正映射与恒等映射作张量后仍收缩，给出 1 到 2。旧测试 3 的误差为 1，因为 $Q$ 与每个总成本低于 $T$ 的纯张量配对为零。展开到适配基后，没有一项含齐全部基。$Q/\tau_A^{\otimes N}(|Q|)$ 在 $H$ 上取值 1，零式给上界。因此 2 推出 3。

**取等强制支撑。** 设 3 成立。在 $B\otimes A^{\otimes(N-1)}$ 用迹 $\tau=\tau_B\otimes\tau_A^{\otimes(N-1)}$ 表示实对偶。取自伴 $D$ 消去成本 $\le T-1$ 的新式，并且
$$
 \tau(|D|)=\tau(D\,\iota_1(H))=1.
$$
按后 $N-1$ 份排列带符号平均，仍得这些性质，因为目标随排列变号，迹范数不增。$D$ 的正负部各支撑在 $\iota_1(H)$ 的 $+1,-1$ 谱空间，由 $\tau(D_\pm(1\mp\iota_1(H)))=0$ 及忠实性可见。因此 $D$ 支撑于 $\iota_1(Q)$ 的支撑内，且 $\iota_1(H)D=|D|$。此处用到零谱取零。

**从交错张量取回双模映射。** 展开 $Q=\sum_i e_i\otimes q_i$，其中 $q_i$ 为含第一槽符号的删基余子式。它们构成 $\bigwedge^{N-1}A$ 的基，故唯一存在保自伴复线性映射 $L:A\to B$ 使 $D=(L\otimes{\rm id}^{\otimes(N-1)})Q$。对 $u\in U(A)$，左乘和右乘是 $A$ 上的复线性算子，均有行列式
$$
 \chi(u)=\prod_\alpha\det(u_\alpha)^{n_\alpha},
 \quad A=\bigoplus_\alpha M_{n_\alpha}.
$$
所以 $u^{\otimes N}Q=Qu^{\otimes N}=\chi(u)Q$。这是分别左、右乘的恒等式。仅有共轭不变性不足以得到下一步。$\iota_1(u^{\otimes N})$ 在 $\iota_1(Q)$ 的支撑上为 $\chi(u)$，于是对 $D$ 同样有左右乘恒等式。比较两边的 $q_i$ 系数得
$$
 \iota(u)L(a)=L(ua),\qquad L(a)\iota(u)=L(au).
$$
酉元线性张成 $A$，从而 $L(a)=\iota(a)C$，$C=L(1)=C^*\in\iota(A)'\cap B$。取等又给出
$$
 (C\otimes1)|\iota_1(Q)|=\iota_1(H)D=|D|\ge0.
$$
若 $C$ 的负谱投影 $p\ne0$，由交换性知 $(p\otimes1)\iota_1(Q)=0$，逐项比较 $q_i$ 得 $p\iota(e_i)=0$ 对每个 $i$ 成立，违反 $p\iota(1)=p$。故 $C\ge0$。

**用删基余子式还原成本。** 以实际选用的两份迹定义 $\iota^\dagger$，使 $\tau_A(a\,\iota^\dagger(b))=\tau_B(\iota(a)b)$。此映射完全正，因为各矩阵层放大后仍为保正映射对相应乘积迹的伴随，正锥在该配对下自对偶。令
$$
 J_0(b)=\iota^\dagger(C^{1/2}bC^{1/2}).
$$
它为完全正 $A$-双模映射，并有 $\tau_A(aJ_0(b))=\tau_B(L(a)b)$。对 $b\in B_j$，若 $d_i>j$，则 $b\otimes q_i$ 的成本是至多 $j+T-d_i\le T-1$，故
$$
 0=\tau(D(b\otimes q_i))=(N-1)!\,\tau_A(e_i J_0(b)).
$$
所以 $J_0(B_j)\subseteq A_j$。先用 $b=1$ 知 $J_0(1)=c1$，且 $c=\tau_B(C)/\tau_A(1)>0$。取 $J=J_0/c$ 即得 1。这里不要求 $\iota$ 保迹，也不把 $J$ 预设为保迹条件期望。

## 与强前例的关系

- [Buscemi，命题 5](https://arxiv.org/pdf/1004.3794#page=18) 用一个完备辅助模型上的全体决策比较刻画量子模型充分性。[Jenčová，定理 1](https://arxiv.org/pdf/1512.07016#page=14) 用带辅助系统的态系综判别刻画通道可模拟性。用辅助系统暴露共用操作的逻辑已有。
- [Huber 与 Procesi，命题 8](https://arxiv.org/pdf/2011.04362#page=4) 已给全维交错矩阵张量的行列式因子。上述左右乘公式是最高外幂的直接应用。
- [Peterson 讲义，定理 6.2.1–2](https://math.vanderbilt.edu/peters10/teaching/spring2013/vonNeumannAlgebras.pdf#page=98) 给 Tomiyama 的收缩投影判据与 Umegaki 的保迹条件期望。这里需要同一个条件期望同时守住各成本，保迹条件本身无此保证。
- [Jenčová，一般比较定理 2](https://arxiv.org/pdf/2002.04240#page=6) 已在凸操作框架内由所有正测试逐个成功推出可模拟性。[Augusiak 等的通用观测量](https://arxiv.org/pdf/quant-ph/0604109#page=3) 已用四份同一两比特态和行列式判纠缠。交错张量 $H$ 在同一输入态的独立重复上期望为零，本判据用算子范数对全体输入比较，允许各份不同。
- 要进一步查重的是这一具体组合。一次由旧代数决定的固定自伴目标，按各层维数收取一个总成本，第一份开启扩张，其余全是旧副本，无增益即推出同时守成本的条件期望。
