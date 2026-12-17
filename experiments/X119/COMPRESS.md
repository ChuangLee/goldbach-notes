# 把整项排列检验压回原代数

[B] X119 · 2026-12-17 · [推过] · [一般判据](challenge/CSTAR.md) · [全空间反例](prior/BOUNDARY.md) · [四个矩阵位置的核对](matrix.py)

## 1　同一机制，三个空间

用 [CSTAR](challenge/CSTAR.md) 的有限维含幺星单射 $\iota:A\to B$、自伴实分层、适配基 $e_i$ 和总价 $T$。$A_0=\mathbb R1,\ \iota(A_j)\subseteq B_j$。记 $N=\dim_{\mathbb C} A\ge2$。在 $A=\bigoplus_\alpha M_{n_\alpha}$ 上取左正则迹 $\tau_A=\sum n_\alpha\operatorname{Tr}_\alpha$，因此 $\tau_A(1)=N$，$\sum_i e_i^2=1$。后一式可改用矩阵单位除以 $\sqrt{n_\alpha}$ 核对 $\sum e_i e_i^*$，它与正交归一基的选取无关。在 $B$ 上取任意忠实迹 $\tau_B$。

* **旧工具的失效。** $K_i=A_i^\perp$，用相应迹内积，限制在自伴部。
* **剩下的自由度。** $D=\iota(A)'\cap B$，即同时与所有旧元素交换的部分。$E_D$ 是关于 $\tau_B$ 的正交投影。
* **用新读数乘旧失效。** 一次生成
$$
 \mathcal S=\sum_{i\ge0}\operatorname{span}_{\mathbb R}
  \{ E_D(b\,\iota(k)): b\in B_i,\ k\in K_i\}\subseteq D_{\rm sa}. \tag{1}
$$
对 $c\in D$ 测迹即可看出 $E_D(b\iota(k))=E_D(\iota(k)b)$，故投影后自伴。交换代数上 $D=B$，(1) 就是 [ORIENTATION 式 (1)](ORIENTATION.md)。

令 $Q=\sum_j e_j\otimes q_j$ 为所有基向量的未归一交错张量，$q_j$ 带第一槽的余子式符号。$q=\|Q\|$，$\widetilde Q=(\iota\otimes{\rm id})Q$，$H=\widetilde Q/q$，$P=H^2$。因 $Q^3$ 也交错，最高外幂一维给 $Q^3=q^2Q$，所以 $P$ 是投影。以 $\mathcal L$ 记仅第一槽升级、总价至多 $T-1$ 的空间。限制到 $P$ 上表示只对支撑在这里的输入态评分。在交换情形它正是标签互异的承诺。

**结论。**
$$
 \boxed{\quad
 e=\inf_{R\in\mathcal L}\|P(H-R)P\|
  =\operatorname{dist}_{D}(1,\mathcal S)
  =\left(\min_C\frac{\tau_B(|C|)}{N}\right)^{-1}.\quad} \tag{2}
$$
最小化遍历 $C=C^*\in D$ 且
$$
 \tau_A(aJ_C(b))=\tau_B(\iota(a)Cb),\qquad
 J_C(1)=1,\quad J_C(B_i)\subseteq A_i\quad(\text{所有 }i). \tag{3}
$$
无可行解时倒数取零。这些 $J_C$ 正是保自伴、保旧乘法左右作用、保持各层的含幺左逆。左逆允许带符号。$e=1$ 恰在其中有完全正解时成立。撤去 $P$，误差是否为 1 仍等价，具体误差则可不同。

## 2　一条可直接运行的替换公式

对 $b=b^*\in B$ 有
$$
 P(b\otimes q_j)P=(E_D(b\,\iota(e_j))\otimes1)\widetilde Q . \tag{4}
$$
先看所有后 $N-1$ 槽交错、双边支撑在 $P$ 内的自伴张量 $Z$。它们恰为 $(c\otimes1)\widetilde Q,\ c=c^*\in D$。一边由交换性直接得出。另一边展开 $Z=(L\otimes{\rm id})Q$。对任意酉 $u\in A$，左乘在 $A$ 上的行列式为 $\chi(u)=\prod_\alpha\det(u_\alpha)^{n_\alpha}$，右乘相同。因此 $\iota(u)\otimes u^{\otimes(N-1)}$ 在 $P$ 上作用为 $\chi(u)$。若 $M_u$ 表左乘，$R_u=M_u^{\otimes(N-1)}$，则
$$
 (M_{\iota(u)} L\otimes R_u)Q
   =\chi(u)(L\otimes{\rm id})Q=(LM_u\otimes R_u)Q .
$$
$R_u$ 可逆，$q_i$ 独立，故 $M_{\iota(u)} L=LM_u$。右乘同理。酉元张成 $A$，取 $c=L(1)$ 便得所述形式。

(4) 左侧满足该交错与支撑条件，因为后槽置换保持 $P$。分别与所有 $(d\otimes1)\widetilde Q$ 作迹配对，用
$\langle q_i,q_j\rangle=(N-1)!\delta_{ij}$。左边得 $(N-1)!\tau_B(d\iota(e_j)b)$，右边用 $\sum_i e_i^2=1$ 得同一数，故 (4) 成立。映射 $c\mapsto(c\otimes1)H$ 在自伴部上等距。每个非零谱投影 $p$ 都满足 $(p\otimes1)\widetilde Q\ne0$，否则从全部 $p\iota(e_i)=0$ 推出 $p=0$。

对逼近式在后槽带符号平均，误差不增。旧槽按适配基展开，留存的 $N-1$ 个不同基向量必缺一个 $e_j$，其余价格为 $T-d_j$。于是只需用
$$
 R=q^{-1}\sum_j b_j\otimes q_j,\qquad b_j\in B_{d_j-1},\quad B_{-1}=0 .
$$
反向任取这些 $b_j$ 都可用。$K_i$ 恰由 $d_j>i$ 的 $e_j$ 张成。代入 (4) 得到 (2) 的第一个等号，还能用每个分解直接合成 $R$。因此实际寻找式子时只须处理 $D$ 中的小空间，不必构造 $N!$ 项。

## 3　取对偶，复用，撤掉承诺

$\operatorname{dist}(1,\mathcal S)$ 的对偶在 $C=C^*\in D$、$\tau_B|C|\le1$、$C\perp\mathcal S$ 上最大化 $\tau_B C$。正交性恰为 (3) 的保层条件。因 $1\in B_0$，$J_C(1)$ 必为常数，故对偶有正配对即可重标至 $\tau_B C=N$ 和 $J_C(1)=1$。反向归一即得 (2)。任一保自伴双模映射 $J$ 的 $\tau_A J$ 给唯一自伴密度 $C$，双模性与迹的循环性强制 $C\in D$ 并给出 (3)。含幺双模映射自动为左逆。$\tau_B|C|\ge\tau_B C$ 取等恰为 $C\ge0$。此时 $J_C=\iota^\dagger(C^{1/2}\,\cdot\, C^{1/2})$ 完全正，后者的迹伴随在每个矩阵层都保正。含幺完全正左逆在 $\iota(A)$ 上取乘法等号，因此双模，亦见 [Tomiyama 投影判据](https://math.vanderbilt.edu/peters10/teaching/spring2013/vonNeumannAlgebras.pdf#page=98)。

**两个独立系统。** 正则迹作张量仍是正则迹。直乘嵌入的相对交换子及其迹投影都分解为张量积，可按矩阵系数先后与两侧交换来验。价格相加，两个可行 $C$ 的乘积给 $e_{12}\ge e_1e_2$。若 $S_i\in\mathcal S_i$，则 $S_1\otimes1,1\otimes S_2,S_1\otimes S_2$ 都在新空间 (1) 内，因 $K_i^1\otimes K_j^2$ 消去第 $i+j$ 层。用 $1-(1-S_1)\otimes(1-S_2)$ 得反向界。故式 (2) 乘性成立，包括不可行的情形。

**撤去承诺。** 若 $e<1$，由 (4) 生成 $R$，使 $PRP=(S\otimes1)H$ 且 $S\ge a1$，$a>0$。令 $m=\|R\|\ge a$。对单位向量分解 $v=p+w$，$p=Pv$，则
$$
 \|(H-tR)v\|^2
 \le(1-ta)\|p\|^2+(tm^2/a)\|w\|^2+t^2m^2 .
$$
这里用 $2m\|p\|\|w\|\le a\|p\|^2+(m^2/a)\|w\|^2$。取 $t=a/(2m^2)$ 后至多 $1-a^2/(4m^2)<1$。若 $e=1$，压缩已给全空间下界。故是否严格改进在有无承诺时相同。对照 [两个误差不同的小例](prior/BOUNDARY.md)。这给出 [CSTAR](challenge/CSTAR.md) 之外直接制造新式的证明。

## 4　真正的矩阵例子

$A=M_2,\ B=M_2\otimes M_2,\ \iota(a)=a\otimes I$。旧第一层只有常数，第二层全表。新第一层另加
$$
 b=Z\otimes\operatorname{diag}(1,2)+X\otimes X+Y\otimes Y
$$
一次，第二层全表。$X,Y,Z$ 为 Pauli 矩阵。$T=6$。含幺双模左逆必为 $\operatorname{id}\otimes\operatorname{Tr}(\rho\,\cdot)$，$\rho$ 自伴，迹为一。守层强制它与 $\operatorname{diag}(1,2),X,Y$ 都正交，故唯一解为 $\operatorname{diag}(2,-1)$。式 (2) 的代价正是 $\|\rho\|_1=3$。在 (4) 用 $e_Z=Z/2$ 和 $b_Z=4b/3$，其余为零。$S=I\otimes(2/3)\operatorname{diag}(1,2)$，故成本 5 的误差恰为 $1/3$。

[程序](matrix.py) 用普通矩阵乘法检验 $Q^3$、余子式、压缩后误差与非正解，保留合法概率、带符号、不可解三个控制。四个位置允许独立张量取值。若输入态只允许 $\rho_0^{\otimes N}$，交错目标的期望恒为零。这里刻画的是算子空间的逼近能力，未把任意线性组合折算成一次物理测量。
