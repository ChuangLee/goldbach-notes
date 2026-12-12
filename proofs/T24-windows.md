# T24 · 共同窗上的乘法与四次试运行

以下自行推导均为 **[草稿，待独立审稿]**。$\Phi_A(b)=p_Ab|_{V_A}$ 是 $V_A$ 上的算子，矩阵为 $b[A,A]$。行列式都在对应窗的空间内取，空窗的行列式为一。每次比较按写出的概念步骤计，同一步内的移项、取转置、换指标不另计。两种证明共用题目的符号和初等线性代数。

## 1　压缩的正确方向

**[草稿，待独立审稿]** 记 $p=p_A,q=1-p$。在 $V_A$ 上有

$$
\Phi_A(lb)-\Phi_A(l)\Phi_A(b)=plqbp|_{V_A}. \tag{1}
$$

只需在 $lb$ 中间插入 $1=p+q$。如果 $bV_A\subseteq V_A$，则 $qbp=0$。如果 $lV_{A^c}\subseteq V_{A^c}$，则 $plq=0$。两条中任何一条都给矩阵乘法精确，取行列式便得

$$
\det (lb)[A,A]=\det l[A,A]\,\det b[A,A]. \tag{2}
$$

具体地，$A\in\mathcal L\cap\mathcal M$ 时，$\Phi_A$ 在 $\operatorname{Alg}(\mathcal L)$ 和 $\operatorname{Alg}(\mathcal M)$ 上各自都是保单位代数同态，因为右因子保持 $V_A$，且全空间的单位压到 $V_A$ 的单位。对 $a=lu$，同向约定 $l\in\operatorname{Alg}(\mathcal L),\ u\in\operatorname{Alg}(\mathcal M)$ 给出 (2)。混合约定可以取

$$
l^T\in\operatorname{Alg}(\mathcal L),\qquad u\in\operatorname{Alg}(\mathcal M).
$$

此时 $l$ 保持 $V_{A^c}$，$u$ 保持 $V_A$，两条都适用。若这两个因子可逆，各自的压缩也可逆（前者是在商 $V/V_{A^c}$ 上的诱导，后者是限制），故 $a[A,A]$ 的秩为 $|A|$。即使有一个因子奇异，(1)、(2) 仍然成立。同向可逆时还有全部交秩 $d_a(A,B)=|A\cap B|$，其逆命题见[置换胞腔判据](T24-cells.md)。

若把转置改放到右边，取 $A=\{1\}$、两格同为二点的前缀链，令

$$
l=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
u=\begin{pmatrix}1&0\\1&1\end{pmatrix}.
$$

确有 $l,u^T$ 保持 $V_A$，但 $(lu)_{11}=2$ 而 $l_{11}u_{11}=1$，特征二时分别是 $0,1$。因此该转置方向不能保证 (2)。

## 2　试运行 (i)　互补的三个读数

**[已知定理+出处]** 拟阵对偶秩见 Oxley 命题 2.1.9。逆矩阵互补块零度定理见 Strang–Nguyen 正文的 Nullity Theorem，Gustafson 1984 和 Fiedler–Markham 1986 两篇首发原文未核。线性码的穿孔缩短对偶见 Lin–Pryadko §II.A 式 (2) 前的陈述。[Oxley](https://www.math.ens.psl.eu/~benoist/refs/Oxley.pdf) · [Strang–Nguyen](https://math.mit.edu/~gs/papers/bands.pdf#page=8) · [Lin–Pryadko](https://link.aps.org/accepted/10.1103/PhysRevA.109.022407)

**[草稿，待独立审稿] 共同换算。** 给定 $C\subseteq k^X$，$c=\dim C$。将 $C$ 的一组基补全，写成 $C=aV_B$，于是 $C^\perp=a^{-T}V_{B^c}$。设 $h_C(S)=\dim(C\cap V_S)$，$\pi_S$ 保留 $S$ 坐标，$r_C(S)=\dim\pi_SC=c-h_C(S^c)$。把[对偶公式 (3)](T24-profile.md) 用在 $A=S^c$，得到

$$
h_{C^\perp}(S)=|S|-c+h_C(S^c)=|S|-r_C(S). \tag{3}
$$

1. **拟阵。** 取以 $C$ 为行空间的生成矩阵，列拟阵的秩就是 $r_C$。由 (3) 在 $S^c$ 取值可得
   $r_{C^\perp}(S)=(n-c)-h_{C^\perp}(S^c)=|S|-c+r_C(S^c)$。
   若 $|S|=n-c$，等号 $r_{C^\perp}(S)=n-c$ 等价于 $r_C(S^c)=c$，故两列拟阵的基互为补集。这就确定前者确为后者的对偶，得到 $r^*(S)=|S|-r(X)+r(S^c)$。
2. **零度。** 右零度记 $\nu(T)=\dim\ker T$。由核的读法，$\nu(a[I,J])=d_a(I^c,J)$。对偶公式给
   $d_{a^{-T}}(I,J^c)=d_a(I^c,J)+|I|-|J|$。左边又是 $n-|J|-\operatorname{rk}a^{-1}[J^c,I^c]$，移项得到
   $\nu(a[I,J])=n-|I|-\operatorname{rk}a^{-1}[J^c,I^c]=\nu(a^{-1}[J^c,I^c])$。任意矩形块均适用。
3. **线性码。** 穿孔删除 $S^c$ 得 $\pi_S C$。把 $C^\perp$ 中在 $S^c$ 为零的字保留 $S$ 坐标，得缩短码 $\pi_S(C^\perp\cap V_S)$。将缩短字补零后同 $C$ 配对可知该缩短码包含于 $(\pi_S C)^\perp$。由 (3) 两边维数都是 $|S|-r_C(S)$，得到子空间等式。此处需要包含关系，单有维数相等不够。

**逐步比较。**

| 结论 | 通过对偶秩式，另共享上面一次换算 | 通常的直接证明 |
|---|---|---|
| 对偶拟阵秩 | ① 对补集用 (3) 换成投影秩。② 以互补基识别对偶。 | ① 用对偶基 $X\setminus D$，写 $r^*(S)=\max_D\lvert S\setminus D\rvert$。② 化为 $\lvert S\rvert-r(X)+\max_D\lvert D\cap S^c\rvert$，最后一项为 $r(S^c)$，因为 $S^c$ 的基可扩为全基。 |
| 块零度 | ① 将原块核写成交维数。② 对偶并将转置块的秩换回逆矩阵。 | ① $x\mapsto ax$ 双射两核。两边分别是满足 $x\in V_J,\ ax\in V_{I^c}$ 的 $x$，及满足 $y\in V_{I^c},\ a^{-1}y\in V_J$ 的 $y$。 |
| 穿孔的对偶 | ① 补零得包含。② 用 (3) 比维数。 | ① 对 $z\in k^S$，$z\perp\pi_S C$ 当且仅当它的补零向量垂直 $C$，逐字就是所求的缩短条件。 |

三个线性结论共用同一个互补等式。逐条与直接法比较，分别为 2 对 2、2 对 1、2 对 1，尚未把公共换算计入左侧。**就证明长度而言，无压缩力。** 第一个直接证明还适用于不可表示拟阵，给全体抽象拟阵的公式补上了线性推导不能覆盖的部分。

## 3　试运行 (ii)　Smith 行列式

**[已知定理+出处]** 因子封闭集上的 Smith 公式是有限交半格行列式的特例。在 Altınışık–Sagan–Tuğlu 定理 3.1 中取函数只依赖第一变量即可。H. J. S. Smith 原作正文未核。[Altınışık–Sagan–Tuğlu，定理 3.1 及其后说明](https://users.math.msu.edu/users/bsagan/Papers/Old/gcd.pdf) · [Smith 原作书目](https://doi.org/10.1112/plms/s1-7.1.208)

**[草稿，待独立审稿]** 取有限因子封闭集 $S\subset\mathbb Z_{>0}$，选 $m$ 使 $S\subseteq [1,m]$。令 $Z_{id}=\mathbf1_{d\mid i}$，$g=f*\mu$，即 $g(d)=\sum_{b\mid d}f(b)\mu(d/b)$，$D=\operatorname{diag}(g(d))$。系数可取任意域。由 $\sum_{e\mid h}\mu(e)=\mathbf1_{h=1}$，交换有限和得 $f(h)=\sum_{d\mid h}g(d)$。于是全窗上逐项有

$$
[f(\gcd(i,j))]_{1\le i,j\le m}=Z D Z^T .
$$

$Z^T e_i=\sum_{d\mid i}e_d$，保持所有整除下集。$D$ 保持所有坐标窗。依 §1 的混合约定取左因子 $Z$、右因子 $DZ^T$，并在右因子内再用同态，得到窗上矩阵 $Z_S D_S Z_S^T$，下标表示取主块。按自然数递增排列 $S$，$Z_S$ 为对角元全一的下三角矩阵。因此

$$
\det[f(\gcd(i,j))]_{i,j\in S}=\prod_{d\in S}(f*\mu)(d),\qquad
\operatorname{rk}[f(\gcd(i,j))]_{i,j\in S}=\#\{d\in S:g(d)\ne0\}.
$$

这个推导允许 $D$ 奇异。

| 步骤 | 从窗同态出发 | 在 $S$ 内直接证明 |
|---|---|---|
| 1 | Möbius 反演得 $g$ 和除数和。 | 同一步。 |
| 2 | 在 $[1,m]$ 写 $Z D Z^T$。 | 每个 $i\in S$ 的因子已在 $S$，直接在 $S$ 写 $Z_S D_S Z_S^T$。 |
| 3 | 验证 $Z^T,D$ 保窗，应用 (1)。 | $Z_S$ 单位下三角，取行列式。 |
| 4 | $Z_S$ 单位下三角，取行列式。 | 完毕。 |

4 对 3。窗同态解释了同一分解为何对每个下集精确，单证 Smith 公式**无压缩力**。

## 4　试运行 (iii)　Bruhat 置换的唯一性

**[已知定理+出处]** 全旗的交维数由置换矩阵的矩形前缀秩给出。[Billey–Vakil，§2](https://math.stanford.edu/~vakil/files/flagsjul29.pdf)

**[草稿，待独立审稿]** 两格均取全链，以两侧各自的链次序编号。假定两个分解的置换为 $w,v$。① 秩型不变性给出所有 $d_w(A_i,B_j)=d_v(A_i,B_j)$。② 作相邻行列的四项差，分别得到 $\mathbf1_{w(j)=i}$ 与 $\mathbf1_{v(j)=i}$，故 $w=v$。存在性已在[主证明](T24-cells.md)由链的模性给出，这里只计唯一性。

直接证明同样是两步。① 上三角的左右因子在 $V/V_{A_i}$ 和 $V_{B_j}$ 上各诱导可逆变换，因而原矩阵从后 $n-i$ 行、前 $j$ 列截得的块秩不变。② 在置换阵上这个块秩等于 $j-\#\{h\le j:w(h)\le i\}$，相邻四项差恢复每个位置。2 对 2，**无压缩力**。

## 5　试运行 (iv)　循环群上的有限式与极限

**[已知定理+出处]** 互补主子式公式是 Jacobi 恒等式。Böttcher 在有限截面上使用它，再经迹范数极限得到 Fredholm 形式。其 Toeplitz 公式另有 Wiener–Hopf 分解假设。[Böttcher，math/0101008，式 (8) 及其后证明](https://arxiv.org/pdf/math/0101008) · [Böttcher，math/0012200，式 (1)、(2)、(5)](https://arxiv.org/pdf/math/0012200)

**[草稿，待独立审稿]** 取 $X=\mathbb Z/M$，$a$ 为可逆卷积矩阵，$I$ 为区间。将行列同时按 $I,I^c$ 排列。把矩阵 $D$ 的 $I$ 列取为 $a$ 的相应列，$I^c$ 列取为相应标准基向量。① $D$ 块下三角，有 $\det D=\det a[I,I]$。② $a^{-1}D$ 块上三角，其行列式为 $\det a^{-1}[I^c,I^c]$。故

$$
\det a[I,I]=\det a\,\det a^{-1}[I^c,I^c].
$$

该证明对任何有限可逆矩阵和任意坐标窗都有效，允许主块奇异。若从秩对偶出发，只能得到两互补主块零度相等。要取回数值还须另做上面的两步。比如在 $\mathbb R$ 上 $a=\lambda I$ 的秩型与非零 $\lambda$ 无关，窗行列式却为 $\lambda^{|I|}$。和直接法的两步相比，**无压缩力**。

**极限在哪一步中断。** 即便在复数域固定 $|I|=n$ 且符号恒为 $2$，有限式右端两因子也分别为 $2^M$、$2^{-(M-n)}$，无法逐因子取极限。Böttcher 式 (1) 的无限维行列式作用在半轴上。文中假设符号 $\alpha$ 在相应 Krein 类内有左右规范 Wiener–Hopf 分解 $\alpha=u_-u_+=v_+v_-$，取 $b=v_-u_+^{-1}$、$c=u_-^{-1}v_+$，得到迹类 $K=H(b)H(\widetilde c)$ 且 $1-K$ 可逆。对 $P_mKP_m\to K$ 的**迹范数**收敛应用有限 Jacobi，才给出

$$
\det\big(P_n(1-K)^{-1}P_n|_{\operatorname{im}P_n}\big)
=\frac{\det(1-Q_nKQ_n)}{\det(1-K)},\qquad Q_n=1-P_n .
$$

再用三角因子把左边认成 $G(\alpha)^{-n}\det T_n(\alpha)$，即所问式 (1)。任意循环卷积矩阵族与上述 $1-P_mKP_m$ 之间的识别、归一化及迹范数控制，从有限互补式本身均推不出。[Böttcher，式 (8) 的有限逼近及其后一段](https://arxiv.org/pdf/math/0101008)
