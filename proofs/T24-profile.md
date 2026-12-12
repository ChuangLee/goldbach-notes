# T24 · 受限 bimatroid 相对秩的基本性质与可实现性

写 $n=|X|$，$V=k^X$，$V_A=\langle e_i:i\in A\rangle$，$A^c=X\setminus A$。矩阵作用于列向量，$a[I,J]$ 的行集为 $I$，列集为 $J$。以下自行推导均为 **[草稿，待独立审稿]**。

## 1　预序、核与对偶

**[草稿，待独立审稿]** 由子格 $\mathcal L$ 定义 $i\preceq j$ 当且仅当每个包含 $j$ 的窗也包含 $i$。这关系自反、传递。点 $j$ 的主下集是所有包含 $j$ 的窗的交，因 $X$ 有限而属于 $\mathcal L$。每个下集都是其所含主下集之并，空并为 $\varnothing$，故格中恰好有全部下集。反过来每个预序的下集对交、并封闭，且从它恢复出的预序就是原预序（用主下集检验）。坐标不可被窗区分的点正是互为 $\preceq$ 的点。

矩阵 $b$ 保持全部 $V_A$ 当且仅当 $b_{ij}\ne0$ 蕴含 $i\preceq j$，逐列测试主下集即得。若这样的 $b$ 在 $V$ 上可逆，则 $bV_A\subseteq V_A$ 两边同维，所以逐窗取等，逆也保持这些窗。这就说明 $G_{\mathcal L}=\operatorname{Alg}(\mathcal L)^\times$ 恰是逐窗稳定子。

核的维数和两子空间的和分别给出可逆 $a$ 的两个表达式

$$
\begin{aligned}
d_a(A,B)&=\dim(aV_B\cap V_A)
          =|B|-\operatorname{rk}a[A^c,B], \tag{1}\\
d_a(A,B)&=|A|+|B|-\operatorname{rk}[\,e_i\ (i\in A)\mid ae_j\ (j\in B)\,]. \tag{2}
\end{aligned}
$$

第一式由 $V_B\xrightarrow{a}V\to V/V_A$ 的核得到，$a$ 将此核同构到所求交空间。第二式由 $V_A+aV_B$ 的维数公式得到。对 $l\in G_{\mathcal L},u\in G_{\mathcal M}$，有
$(lau)V_B\cap V_A=l(aV_B\cap V_A)$，即 $d_{lau}=d_a$。同理，$a^{-1}$ 给出 $d_{a^{-1}}(B,A)=d_a(A,B)$，两格交换。

**[草稿，待独立审稿] 互补对偶。** 在 $V$ 与其坐标对偶之间用标准非退化双线性配对，记 $a^{-T}=(a^{-1})^T$。则 $V_A^\perp=V_{A^c}$，$(aV_B)^\perp=a^{-T}V_{B^c}$。取和空间的湮灭子得到

$$
d_{a^{-T}}(A^c,B^c)
=\dim(V_A+aV_B)^\perp
=n-|A|-|B|+d_a(A,B). \tag{3}
$$

左边所在的格是 $\mathcal L^c=\{A^c:A\in\mathcal L\}$ 和 $\mathcal M^c$，也就是两个反预序的下集格。上述配对在特征二也非退化，自对偶识别不要求内积正定。

**[已知定理+出处]** 对矩阵的 linking function $\rho_a(I,J)=\operatorname{rk}a[I,J]$，Schrijver 的逆 linking system 公式为 $\rho_{a^{-1}}(J,I)=\rho_a(I^c,J^c)+|I|+|J|-n$。以 (1) 换回交维数即为 (3)。[Schrijver，《Matroids and Linking Systems》，§4b 定理 4.3 及其矩阵解释](https://ir.cwi.nl/pub/13108/13108D.pdf)

## 2　不等式及等号

**[草稿，待独立审稿]** $d$ 在两变量都递增（弱单调）。它在乘积格上**超模**。写 $H_i=V_{A_i}\cap aV_{B_i}$，则

$$
d(A_1,B_1)+d(A_2,B_2)
\le d(A_1\cap A_2,B_1\cap B_2)+d(A_1\cup A_2,B_1\cup B_2). \tag{4}
$$

单调性来自包含。式 (4) 中，两个 $H_i$ 的交恰为右侧第一项的交空间，它们的和包含于第二项的交空间。代入维数公式即得，且等号当且仅当后一包含是等号。固定任一变量就得到另一个变量的超模不等式。取 $(A',B),(A,B')$ 且 $A\subseteq A', B\subseteq B'$，还得到矩形四项差 $d(A',B')-d(A,B')-d(A',B)+d(A,B)\ge0$。

例如 $n=2$，取 $a e_1=e_1+e_2,\ a e_2=e_2$，$B=\{1\}$。两个单点左窗的值均为零，其并的值为一。因此单变量次模不等式一般不成立。取逆并交换两格给出另一变量的例子。而投影秩 $|B|-d(A,B)$ 固定 $A$ 时对 $B$ **次模**，由 (4) 减去模函数 $|B|$ 可见。

四条边是 $d(\varnothing,B)=d(A,\varnothing)=0$、$d(X,B)=|B|$、$d(A,X)=|A|$。维数公式及包含还给出
$\max(0,|A|+|B|-n)\le d(A,B)\le\min(|A|,|B|)$。单变量从 $A$ 增到 $A'$ 的增量至多 $|A'\setminus A|$，因为两个交空间之商单射到 $V_{A'}/V_A$。右窗同理，用 $aV_{B'}/aV_B$。

## 3　一般的延拓刻画

**[已知定理+出处]** 矩阵的所有非奇异方块给出可表示的 linking system（bimatroid），其相对秩是允许行、列内的最大非奇异方块阶数，即相应子矩阵的秩。加上单位阵列得到其在不交并上的扩充拟阵。[Schrijver，§2](https://ir.cwi.nl/pub/9901/9901D.pdf) · [Röhrle–Ulirsch，例 2.3、§2.2](https://arxiv.org/pdf/2402.15317)

**[草稿，待独立审稿]** 函数 $d$ 可实现，当且仅当存在一个 $k$-可表示、秩为 $n$ 的拟阵，底集是两份有标号的 $X_L\sqcup X_R$，两份各自为基，且其秩 $r$ 满足

$$
r(A_L\sqcup B_R)=|A|+|B|-d(A,B)\quad(A\in\mathcal L,\ B\in\mathcal M). \tag{5}
$$

必要性用 $[I\mid a]$ 及 (2)。反过来，取该拟阵的一个表示，以左基为坐标基，右基的列就给出一个可逆 $a$，由 (2) 得原表。因此这是一个在指定域上的秩延拓条件。以相对秩的语言，按 (1) 把表转成 $\rho(A^c,B)=|B|-d(A,B)$，恰为满秩可表示 bimatroid 在 $\mathcal L^c\times\mathcal M$ 上的限制。Boole×Boole 给出所有子矩阵的秩。对一般格，(5) 没有消去延拓或可表示性的要求。

## 4　链×链的完全数值刻画

**[已知定理+出处]** 两个全旗的相对位置由交维数的置换秩矩阵描述。Billey–Vakil 的置换标签倒排一侧的列，此处用 $we_j=e_{w(j)}$。[Billey–Vakil，《Intersections of Schubert varieties and other permutation array schemes》，§2](https://math.stanford.edu/~vakil/files/flagsjul29.pdf)

**[草稿，待独立审稿]** 一般链写作 $\varnothing=A_0\subsetneq\cdots\subsetneq A_r=X$ 和 $\varnothing=B_0\subsetneq\cdots\subsetneq B_s=X$。$D_{ij}$ 可实现的充要条件为上面的四条边成立，且所有

$$
c_{ij}=D_{ij}-D_{i-1,j}-D_{i,j-1}+D_{i-1,j-1}\quad(i,j\ge1)
$$

都是非负整数。必要性是 (4)。反过来，边界给出 $c$ 的行和 $|A_i\setminus A_{i-1}|$ 和列和 $|B_j\setminus B_{j-1}|$。把第 $j$ 个列块分为大小 $c_{ij}$ 的各批，再一一送入第 $i$ 个行块中相同大小的各批，便得到置换 $w$。其交维数是左上矩形 $\sum_{h\le i,k\le j}c_{hk}=D_{ij}$。全链的各边际都是一，所以 $c$ 是置换矩阵，反之每个置换矩阵的矩形前缀和都可实现。跳层链则是有指定边际的非负整数表。[置换胞腔判据](T24-cells.md) 还证明每个这样的可实现表只含一个双陪集。

## 5　平凡格与单个非平凡窗

**[草稿，待独立审稿]** 若“平凡”指 $\mathcal L=\{\varnothing,X\}$，右侧即使是 Boole，也只有一个表，$d(\varnothing,B)=0,\ d(X,B)=|B|$，由单位矩阵实现。其两条投影秩分别是自由拟阵和全环元拟阵的秩。左单位群是整个 $\mathrm{GL}(V)$，也只有一个双陪集。

若保留一个非平凡窗，即 $\mathcal L=\{\varnothing,A,X\}$ 且 $\mathcal M=2^X$，两条边如上，中行的精确刻画是

$$
d(A,B)=|B|-r(B),\qquad r\text{ 是 }X\text{ 上一个 }k\text{-可表示拟阵的秩},\quad r(X)=n-|A|. \tag{6}
$$

由 (1)，$r$ 是 $a[A^c,X]$ 的列秩，整块的行满秩。反过来，把给定拟阵的表示写成一个有 $n-|A|$ 行的满行秩矩阵，放到行集 $A^c$，把这些行在 $k^X$ 中补成一组基，置于剩余行。得到的 $a$ 可逆且逐 $B$ 满足 (6)。更多左窗构成链时，各中行来自同一个矩阵的嵌套行空间，不能忽略共同表示的条件。

**[已知定理+出处]** 抽象拟阵的秩公理可写为 $r(\varnothing)=0$，逐点加入的增量是 $0$ 或 $1$，且 $r(S)+r(T)\ge r(S\cap T)+r(S\cup T)$。[Oxley，《Matroid Theory》，第 2 版 §1.3](https://www.math.ens.psl.eu/~benoist/refs/Oxley.pdf)

**[草稿，待独立审稿] 核对公理。** 向量列的张成维数满足前两条，两个张成空间的交包含交集列的张成空间，故满足次模性。对抽象拟阵，先取 $S\cap T$ 的基，扩成 $S$ 的基，再用 $T$ 中的元素扩成 $S\cup T$ 的基。新添元素同原交集基一起在 $T$ 内独立，数目至多 $r(T)-r(S\cap T)$，即得次模性。其余两条由独立集的基数定义得到。

反过来，满足上述公理时令 $I$ 独立当且仅当 $r(I)=|I|$。逐点增长上界给出遗传性。次模性给出边际递减，故若独立的 $I,J$ 满足 $|I|<|J|$，且 $J\setminus I$ 中每个点加到 $I$ 都零增长，则依次加入它们后仍零增长，与 $r(I\cup J)\ge r(J)>r(I)$ 矛盾。这给出增广。对任意 $B$，从空集逐次选取使秩增加的点，停止时同一边际论证给出秩已达 $r(B)$，故所定义拟阵的秩正是 $r$。

固定域后，公理还要加上可表示性。例如 $U_{2,4}$ 的 $r(B)=\min(2,|B|)$ 满足全部公理，但 $\mathbb F_2^2$ 只有三个一维方向，不能放入四个两两独立的列。在四元底集取 $|A|=2$ 时，由此得到满足数值公理却不能在 $\mathbb F_2$ 实现的中行。这说明字面平凡格、单个非平凡窗、抽象拟阵三者的精确适用范围。
