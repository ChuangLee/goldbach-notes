# 31 · 受限 bimatroid 相对秩能识别哪些双陪集

**[草稿，待独立审稿]** 设 $G_{\mathcal L}=\operatorname{Alg}(\mathcal L)^\times$。对任意域、任意两套有限预序、任意置换 $w$（$we_x=e_{w(x)}$），都有

$$
\boxed{\quad d_a=d_w\ \Longleftrightarrow\ a\in G_{\mathcal L}wG_{\mathcal M},\qquad
d_w(A,B)=|A\cap w(B)|.\quad}
$$

取 $w=1$ 就回答了恒等胞腔问题。更强的是，一个可实现秩型来自某个置换，当且仅当它固定任何一侧、在另一侧都满足模等式。对未给定置换的输入，也能只读至多 $4rs+2r$ 个秩值判定，其中 $r,s$ 是左右预序的等价类数。置换胞腔以外，同一张秩表可以容纳一个交比参数。[判据、构造与反例的证明](../proofs/T24-cells.md)

## 1　为什么一定能拼出两个三角因子

**[草稿，待独立审稿]** 取左边的一个等价块 $X_p$，记它的主下集为 $D_p$，删去该块的严格下集为 $D_p^-$。将右边等价块作线性扩张，令 $S_j$ 为前 $j$ 块之并。交空间 $k^{D_p}\cap ak^{S_j}$ 投到 $k^{D_p}/k^{D_p^-}$ 的像维数恰为

$$
h_{pj}=d(D_p,S_j)-d(D_p^-,S_j).
$$

右窗加进第 $j$ 块时，模等式保证该像中新出现的向量都能从这**一块的主下集**提升。左窗的模等式又给 $\sum_ph_{pj}=|S_j|$。于是在每个 $(p,j)$ 中各选 $h_{pj}-h_{p,j-1}$ 个提升向量。按左块排列，它们组成对角块可逆的三角基矩阵。按右块计数，属于任一下集 $B$ 的向量就在 $ak^B$ 内，恰有 $|B|$ 个，故也构成它的基。这是同一组适配两套窗的基。

若 $d=d_w$，各块间的向量数就是 $|X_p\cap w(Y_j)|$，故能按指定的 $w$ 标号，直接得到 $a=lwu$。证明中只用了主下集、去掉本块的主下集、以及一条前缀链，而完整输入可能有指数多个下集。这是本次得到的压缩力。例如两侧都是 $n$ 个孤立点时，原表有 $4^n$ 项，通用判据至多读 $4n^2+2n$ 项。这里衡量识别置换胞腔的查询数，未对一般秩型纤维给出这样的查询上界。[等式、取基步骤与查询计数](../proofs/T24-cells.md)

## 2　各类预序与连续模

**[草稿，待独立审稿]** 下表的“全部”指每个可实现秩型都唯一确定双陪集。Boole 对应反链，其单位群是对角群。链一行含跳层链，全链指每次只增一个坐标。

| 两侧结构 | 恒等及所有置换胞腔 | 对其余双陪集能说什么 |
|---|---|---|
| 链 × 链 | 每个置换型均为一轨道 | 全部。全旗的标签为置换，部分旗的标签为指定边际的非负整数表。 |
| 全链 × Boole（或倒序） | 同上 | $n\le2$ 时全部。$n=3$ 时恰在二元、三元域上全部，$n\ge4$ 时恰在二元域上全部。跳层链也适用置换胞腔判据。 |
| Boole × Boole | 同上 | $n\ge2$ 时恰在二元、三元域上全部。三元域里无弦偶圈的两个交替乘积之比由该子式是否为零确定。 |
| 森林序 × 森林序 | 同上，不限树的方向或连通性 | 四点上取两条二元链，两侧相同，任意域已有同秩异轨的两个显式矩阵。无限域上两侧取同一棵三点有根树就已有一参数族。 |

Boole × 全链还有一个可以直接读的交比。取四行 Vandermonde 矩阵，节点为 $0,1,c,t$ 且两两不同。每个前 $j$ 列对任意行集都达最大可能秩，整表恒定。前两列定义的四个有标号的射影点却保留交比 $(t-c)/(c(t-1))$，逐行缩放或改变旗的适配基都不能改变它。连续模由此出现在非置换秩型中。[各域的分类与交比计算](../proofs/T24-cells.md)

## 3　可实现性和两个方向约定

**[草稿，待独立审稿]** 交维数的读法为 $d_a(A,B)=|B|-\operatorname{rk}a[A^c,B]$。它在乘积格上单调、超模，在每一侧分别也是超模。等号意味着相应交空间的和张成并窗的交空间。若给出的是任意数表，则 $|A|+|B|-d(A,B)$ 须能延拓为两份有标号基上的 $k$-可表示拟阵秩，反过来这也足够。链×链可直接用非负四项差及边际刻画。[基本性质与实现证明](../proofs/T24-profile.md)

- **平凡格。** 按题设，$\mathcal L=\{\varnothing,X\}$ 时，$d(\varnothing,B)=0,\ d(X,B)=|B|$，只可能有一张表。若另加一个固定非平凡窗 $A$，中行才恰为 $|B|-r(B)$，其中 $r$ 遍历秩为 $n-|A|$ 的 $k$-可表示拟阵。$U_{2,4}$ 在二元域上的反例说明抽象秩公理还不够。[逐项公理及补行构造](../proofs/T24-profile.md)
- **取补。** $d_{a^{-T}}(A^c,B^c)=d_a(A,B)+n-|A|-|B|$。左式使用两套反预序的下集。证明是取 $(k^A+ak^B)^\perp$。[对偶证明](../proofs/T24-profile.md)
- **乘法。** 在共同窗 $A$ 上，两三角代数分别压缩为 $k^A$ 上的代数同态。$a=lu$ 时，若右因子保持 $k^A$ 或左因子保持 $k^{A^c}$，就有 $\det a[A,A]=\det l[A,A]\det u[A,A]$。混合转置约定可用 $l^T\in\operatorname{Alg}(\mathcal L),\ u\in\operatorname{Alg}(\mathcal M)$。把转置移到右边，二阶矩阵已能令分解失效。[压缩证明与反例](../proofs/T24-windows.md)

## 4　已有的名字与本题的判据

**[已知定理+出处]** Schrijver 在 *Matroids and Linking Systems* §2 定义 linking function，矩阵的可逆方块就是 linked pairs。Kung 1978 称之为 bimatroid（其论文摘要已核，正文未核）。Röhrle–Ulirsch 例 2.3 给出 $[I\mid a]$ 的扩充拟阵，§2.2 称子矩阵的秩为 relative rank。于是本题的数表在换算后**就是可表示 bimatroid 的相对秩在 $\mathcal L^c\times\mathcal M$ 上的限制**。此外 Schrijver 的同名专著 §4b 定理 4.3 已给出非奇异 linking system 的逆秩 $\rho_{a^{-1}}(J,I)=\rho_a(I^c,J^c)+|I|+|J|-n$，也就是本题互补公式的块秩版本。[Schrijver 论文](https://ir.cwi.nl/pub/9901/9901D.pdf) · [Schrijver 专著 §4b](https://ir.cwi.nl/pub/13108/13108D.pdf) · [Kung](https://doi.org/10.1016/0001-8708%2878%2990038-5) · [Röhrle–Ulirsch](https://arxiv.org/pdf/2402.15317)

**[已知定理+出处]** Bolognini–Sentinelli 的 *P-flag spaces and incidence stratifications* 定理 3.9 将偏序旗空间写成 $\mathrm{GL}/I^*(P)$，定义 3.17 逐字把一个置换旗的 $I^*(Q)$ 轨道称为 $(Q,P)$-cell，定理 3.23 给出它的齐性空间描述。本题在普通偏序上沿用这个胞腔，等价块允许大于一个坐标时使用相应的块群。Klyachko §2.2.2 已把多族滤过存在共同坐标基与其生成子空间格的分配性联系起来。[Bolognini–Sentinelli，§3](https://arxiv.org/pdf/1907.09047) · [Klyachko，§2.2.2](https://www.mathnet.ru/eng/im1285)

**[草稿，待独立审稿]** 本文给的是在**输入的两族窗**上用数值等式识别该胞腔的办法，连同 $4rs+2r$ 个条目的证书。对这两组有限窗口等式及该界的同文陈述，**未查到**。完整 bimatroid 已经包含这里使用的全部数值信息，所加的是指定预序下的轨道判读。

**[草稿，待独立审稿]** 上述 P-旗论文 arXiv v3 命题 3.16 声称实域上双商有限当且仅当两侧都是链。照其表述，二点反链作用在二点全链旗空间 $\mathbb{RP}^1$ 上就是反例。两个坐标轴各为一个轨道，所有两坐标均非零的直线构成第三个轨道。故不能凭该命题把每个非链情形都判为具有连续模。[Bolognini–Sentinelli，v3 命题 3.16](https://arxiv.org/pdf/1907.09047v3)

**[已知定理+出处]** Barnabei–Nicoletti–Pezzoli 在原文摘要中以对取子理想封闭及增广的独立理想族定义 poset matroid（distributive supermatroid）。Berggren–Martin–Samper 另定义了 U-matroid 及其在 accessible 分配子格上的限制，见定义 3.2、4.3。[Barnabei–Nicoletti–Pezzoli](https://www.mat.univie.ac.at/~slc/opapers/s31barn.html) · [Berggren–Martin–Samper](https://jlmartin.ku.edu/~jlmartin/papers/UnboundedMatroids.pdf)

**[草稿，待独立审稿]** 限制矩阵秩可能失去独立理想的增广解释。例如在右链 $x<y$ 上，取 $a=1,A=\{x\}$，投影列的秩沿三个理想依次为 $0,0,1$。若来自上述独立理想族，要在全集达到秩一就必须有大小一的独立理想，而唯一这样的候选 $\{x\}$ 秩为零。两边均为偏序时，$[I\mid a]$ 的秩限制到 $J(P\sqcup Q)$ 正是一个 U-matroid 格限制，给 $|A|+|B|-d(A,B)$。有多点等价块时，原带标号底集的格可能不能逐点添加，不能直接套其 accessible 假设。

**[已知定理+出处]** Kim–Mémoli 定义 3.2、3.5 以连通子图表的极限到余极限的自然映射的像定义广义秩。在三顶点箭图 $V_A\hookrightarrow V\hookleftarrow aV_B$ 上，极限是纤维积，余极限是 $V$，该像恰为 $V_A\cap aV_B$。因此每个表项就是这类叉形子图表的广义秩。Gel'fand–Serganova 在 Grassmannian 上已经区分了环面轨道与由可表示拟阵给出的分层，这也解释了为什么交比可在同一秩型内改变。[Kim–Mémoli](https://arxiv.org/pdf/1810.11517) · [Gel'fand–Serganova](https://www.mathnet.ru/eng/rm2427)

## 5　试运行与穷举

**[草稿，待独立审稿]** 四次试运行逐步与直接证明并排比较。互补式同时给出可表示拟阵的对偶秩、逆矩阵矩形块的零度、穿孔与缩短的维数换算。线性码的子空间等式另用补零配对，抽象拟阵另用基扩张。单项证明步数依次为 2 对 2、2 对 1、2 对 1，左边尚有共享换算。Smith 行列式为 4 对 3，Bruhat 唯一性为 2 对 2。有限循环卷积的互补主子式是两步 Jacobi，秩型不能读出行列式的数值。**就这四条经典证明的长度而言，无压缩力。** Böttcher 式 (1) 还需要 Wiener–Hopf 分解后的迹类行列式，有限循环式没有提供这个极限。Connes–van Suijlekom 的定义 2.39 和命题 4.2、4.6 涉及算子系统的传播数及完全序对偶，本题的双陪集判据没有使用这些结论。[四次证明及对照](../proofs/T24-windows.md) · [Böttcher 式 (1)](../refs/boettcher-math0012200.txt) · [Böttcher 式 (8)](../refs/boettcher-math0101008.txt) · [Connes–van Suijlekom 原文抽取](../refs/connes-suijlekom-2004.14115.txt)

**[数值证据]** 在二元、三元域上各穷举 14 对指定结构，最大 $n=6$。四点 Boole × 全链在三元域有 400 个双陪集、397 个秩型。两条二元链组成的四点森林在二元域有 1314 个双陪集、1294 个秩型，在三元域有 2867 个双陪集、2240 个秩型。所有置换型均只占一轨道。附注中的三个反射都由 $A=B=\{1\}$ 排除在恒等胞腔外，任意两个下集条目之差也有二循环计数判据。[全表、复算方法与反射附注](../experiments/T24-profile/RESULTS.md)
