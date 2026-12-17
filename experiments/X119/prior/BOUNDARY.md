# 交错测试在矩阵代数上的阈值与误差

[B] X119 独立复核 · 已见 ORIENTATION 和 CSTAR · [推过]

## 最高外幂目标无需谱函数增价

沿用 CSTAR 记号。$A$ 为有限维复含幺 C* 代数，$N=\dim_{\mathbb C} A$。取自伴部的分层适配正交归一实基 $e_i$，令
$$
 Q=\sum_{\sigma\in S_N}\operatorname{sgn}(\sigma)
       e_{\sigma(1)}\otimes\cdots\otimes e_{\sigma(N)} .
$$
槽位置换为星自同构，故 $Q^3$ 也按符号变换。交错空间 $\bigwedge^N A$ 为一维，所以 $Q^3=cQ$。$Q$ 非零且自伴，代入任一非零谱值便得 $c=\|Q\|^2>0$。于是零谱取零时
$$
 \operatorname{sgn}Q=Q/\|Q\|.
$$
旧工具能在 $T=\sum d_i$ 精确构造该目标，低一层由 $Q$ 的对偶证书给误差 1。

**左右乘核对。** 写 $Q=\sum e_i\otimes q_i$，后 $N-1$ 槽交错的对偶元写成 $D=(L\otimes I)Q$。距离取等使 $D$ 双边支撑于 $\iota_1(Q)$ 的支撑。若 $M_u$ 是酉 $u\in A$ 的左乘，$R=M_u^{\otimes(N-1)}$，则
$$
  (M_{\iota(u)}L\otimes R)Q
  =\det(M_u)(L\otimes I)Q
  =(LM_u\otimes R)Q .
$$
第一步用 $\iota_1(u^{\otimes N})$ 在支撑上标量作用。第二步用最高外幂。由 $R$ 可逆、$q_i$ 独立，得 $M_{\iota(u)}L=LM_u$，右乘亦同。于是 $L(a)=\iota(a)C=C\iota(a)$。取等给 $(C\otimes1)|\iota_1(Q)|\ge0$。若 $p$ 为 $C$ 的负谱投影，它与第一槽旧代数对易，故 $(p\otimes1)\iota_1(Q)=0$。比较余子式给 $p\iota(e_i)=0$，与 $p\ne0$ 矛盾。

**迹与归一。** 用各自的忠实迹取 $\iota^\dagger$，任意放大层用普通矩阵迹各张量对应的原迹，所以 $\iota^\dagger$ 在每层仍保正。$J_0(b)=\iota^\dagger(C^{1/2}b C^{1/2})$ 为双模完全正映射。预算为零的 $b=1$ 使 $J_0(1)\in A_0=\mathbb R1$。比例 $\tau_B(C)/\tau_A(1)>0$，因 $D\ne0$ 给 $C\ne0$。此处没有 $\tau_B\iota=\tau_A$ 的前提。

## 在全空间计误差时，两个直接推广都失效

以下取全空间算子范数。ORIENTATION 的式 (2) 在排列承诺上计误差，矩阵版对应把输入压到 $P=\operatorname{supp}\iota_1(Q)$，见末节。

取 $A\subset B=M_2(\mathbb C)$ 为对角子代数，嵌入为自然包含，$X,Y,Z$ 为 Pauli 矩阵。以下空间都取自伴部。
$$
 A_0=B_0=\mathbb RI,\qquad A_1=\mathbb RI,\qquad A_2=A_{\rm sa},
 \qquad B_1=\operatorname{span}_{\mathbb R}\{I,Z+X\},\qquad B_2=B_{\rm sa}.
$$
$N=2$，进入成本为 $0,2$，故 $T=2$。取基顺序使
$$
 H=(Z\otimes I-I\otimes Z)/2.
$$
只把第一份升为 $B$。价格 1 的全部候选是 $(aI+c(Z+X))\otimes I$。按第二槽 $Z$ 的两个本征值分块，误差为
$$
 \max_{\pm}|a\pm\tfrac12|+\sqrt{(\tfrac12-c)^2+c^2}
 =\tfrac12+|a|+\sqrt{(\tfrac12-c)^2+c^2}.
$$
$a=0,c=1/4$ 取到最小值 $e=\tfrac12+\tfrac1{2\sqrt2}$。

**若要求带符号模拟仍按双模作用。** 任意 $A$-双模线性左逆 $J$ 对 $i\ne j$ 有 $J(E_{ij})=E_{ii}J(E_{ij})E_{jj}=0$。故只能是取对角，必将 $Z+X$ 送到 $Z\notin A_1$。无解取倒数零，与 $e>0$ 冲突。完全正保幺左逆自动满足双模条件，此例仍符合 CSTAR 的误差一判据。

**若允许任意保持分层的线性左逆。** 必有 $J(X)=\eta I-Z$。设输出两个对角元对应的泛函为 $\varphi_\pm$，则 $\varphi_\pm(Z)=\pm1$，$\varphi_\pm(X)=\eta\mp1$。至少一个 $\operatorname{Re}\varphi_\pm(X)$ 的绝对值不小于 1。在 $\|aX+bZ\|=\sqrt{a^2+b^2}$ 的实平面上测试，得 $\|J\|\ge\sqrt2$。取
$$
 \varphi_\pm(b)=\operatorname{Tr}\!\left(\frac{I\pm(Z-X)}2 b\right),\qquad
 J(b)=\operatorname{diag}(\varphi_+(b),\varphi_-(b)).
$$
它是保层线性左逆，代表两个泛函的自伴矩阵各有谱 $(1\pm\sqrt2)/2$，迹范数均为 $\sqrt2$。谱分解将每个泛函写成态的带符号和，所以每个放大层也有同一上界。于是最小普通范数和完全有界范数均为 $\sqrt2$，倒数 $1/\sqrt2$ 仍不等于 $e$。两行范数相同，若改按行代价平均，结论也不变，因凸性给
$$
 \tfrac12\sum_{\pm}\sqrt{1+(\operatorname{Re}\eta\mp1)^2}\ge\sqrt2 .
$$

该例区分两种陈述。全空间误差恰为一时，取等迫使双边支撑，从而恢复同一个条件期望。全空间误差严格小于一时，经典排列承诺上的带符号权公式没有以上两种直接推广。

## 区分承诺与全空间

在上例压到 $P$，两槽旧标签相反，只有 $(+,-),(-,+)$。有 $P(X\otimes I)P=0$ 与 $P(Z\otimes I)P=H$，价格 1 的 $(Z+X)\otimes I$ 在压缩后能够精确作答。因此压缩误差为零，符合没有带符号双模模拟。

此差别在全交换时已经出现。旧标签 $y=\pm1$，每个纤维内可取 $z=y$ 或 $2y$。旧层次如上，第一槽新增成本 1 的 $z$，目标 $(y_1-y_2)/2$。整体反号可消去常数项。排列承诺下误差是 $\min_c\max(|1-c|,|1-2c|)=1/3$。全空间要再照顾 $y_1=y_2$，因而误差是 $\min_c\{\tfrac12+\max(|1/2-c|,|1/2-2c|)\}=2/3$。

## 压到支撑的独立核对

改取 $\tau_A=\sum_\alpha n_\alpha\operatorname{Tr}_\alpha$，其中 $A=\bigoplus_\alpha M_{n_\alpha}$。有 $\tau_A(1)=N$ 及 $\sum e_i^2=1$，后式在一块内用归一化矩阵单位与对偶单位计算即可。把 $P$ 角代数的迹对偶元延为 $D=PDP$，按后槽交错仍满足此支撑限制。第一节的左右乘论证使 $D=(C\otimes1)\iota_1(Q)$，$C=C^*\in\iota(A)'\cap B$，此时无需正性。令 $J_C(b)=\iota^\dagger(Cb)$，它是保自伴双模映射。

对偶消去总成本 $T-1$ 等价于 $J_C(B_j)\subseteq A_j$。正向用 $b\otimes q_i$。反向将 $J_C$ 作用在任一纯积的第一槽，即得到旧测试行列式为零的配对。反之任一保自伴双模映射的迹伴随亦为双模映射，故由上述 $C$ 给出。

由 $|\iota_1(Q)|=\iota_1(Q^2)/\|Q\|$，收缩后 $N-1$ 槽的迹，得
$$
 \tau(|D|)=\frac{(N-1)!}{\|Q\|}\tau_B(|C|),\qquad
 \tau(D\,\iota_1(H))=\frac{(N-1)!}{\|Q\|}\tau_B(C).
$$
配对非零就归一为 $\tau_B(C)=N$，此时 $J_C(1)=1$。故压缩误差为 $\min \tau_B(|C|)/N$ 的倒数，最小化取所有保幺保层的上述双模映射，无解时误差零。令 $E$ 为按 $\iota(U(A))$ 共轭取 Haar 平均，则另有
$$
 e_P=\operatorname{dist}_{\rm op}\!\left(1,\sum_i E(\iota(A_i^\perp)B_i)\right).
$$
这里垂直取 $\tau_A$ 配对。$E(\iota(a)b)=E(b\iota(a))$ 可由和任意相对交换子元素配对验证，故实线性张成为自伴空间。其在相对交换子内的湮灭条件恰为 $J_C$ 保层，取对偶即得等式。

## 非交换中间值

取 $A=M_2$，$B=M_2\otimes M_2$，$\iota(a)=a\otimes I$。两边成本 0 仅常数，$A_1=\mathbb RI$，成本 2 均为自伴全表，$B_1=\operatorname{span}_{\mathbb R}\{I,b\}$，其中
$$
 b=Z\otimes D_0+X\otimes X+Y\otimes Y,\qquad D_0=\operatorname{diag}(1,2).
$$
所有保幺保自伴双模左逆写为 $\mathrm{id}\otimes\operatorname{Tr}(\rho\,\cdot)$，$\rho=\rho^*$，$\operatorname{Tr}\rho=1$。保层要求 $\operatorname{Tr}(\rho D_0)=\operatorname{Tr}(\rho X)=\operatorname{Tr}(\rho Y)=0$，唯一解 $\rho=\operatorname{diag}(2,-1)$。取 $\tau_B$ 为普通迹，$C=2 I\otimes\rho$，$\tau_B(|C|)/N=3$，故 $e_P=1/3$。

还能直接检查上界。对单块 $A=M_d$ 有
$$
 P(e_j\otimes q_i)P=\delta_{ij}\,Q/N
$$
（式中暂用全旧副本上的 $P$）。的确，$e_j\otimes q_i=(L\otimes I)Q$，其中 $L$ 把 $e_i$ 送到 $e_j$，其余基元素送零。在左右乘酉群 $a\mapsto uav^*$ 下共轭 $L$，压缩后不变，因为 $P$ 上两边都是相应行列式因子，恰相消。此表示不可约，可由左右乘矩阵单位生成所有线性映射看出，平均 $L$ 因而是 $\delta_{ij}I/N$。取基 $I/2,X/2,Y/2,Z/2$，价格 $T-1=5$ 的 $4b\otimes q_Z/(3\|Q\|)$ 在压缩后为 $H\otimes(2D_0/3)$，已将额外因子移至末尾。误差恰为 $1/3$。

运行 `python3 -B boundary.py` 可核对未归一的 $16Q$ 的三次关系、支撑秩 2、16 项余子式压缩、234 个低价纯积和中间值 $1/3$。

## 和完全有界范数的关系

写 $J_C=\bigoplus_\alpha J_{C,\alpha}$。$J_{|C|}(1)$ 为中心元，第 $\alpha$ 块为 $r_\alpha I$。把 $C$ 拆成正负部后，两完全正映射在每块的范数及所有放大范数均由它们在 1 上的值控制，故 $\|J_{C,\alpha}\|_{\rm cb}\le r_\alpha$。代入 $b=\operatorname{sgn} C$ 就达到 $r_\alpha$。因此
$$
 \frac{\tau_B(|C|)}N
 =\sum_\alpha\frac{n_\alpha^2}{N}\|J_{C,\alpha}\|_{\rm cb},
 \qquad
 \|J_C\|_{\rm cb}=\max_\alpha \|J_{C,\alpha}\|_{\rm cb}.
$$
单块时两者相等。对矩阵代数上固定的保自伴保幺映射取预伴随，[Regula、Takagi、Gu 定理 3 式 (18)](https://arxiv.org/pdf/2102.07773#page=6) 把钻石范数等同于用两条量子通道作带符号分解的最小权重之和。这里在保持各层的双模左逆上再最小化。正负分解的两项各自可以不保持这些层。
