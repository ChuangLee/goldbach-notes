# 名次图的两个尺度，有限星、整块交叉和稀疏真图

[B] X132 · 推过。已见主路的无团猜断，独立验算其量词。§§1、3 的无穷判据不用筛。§§2、4 只需固定素数组上界。§5 使用 [X131 的逐行替补构造](../../X131/ORDER.md)。[来源卡](rank-sources.jsonl)。

在奇素数名单 $A$ 上取 $p<q$。记 $\mathbb N=\{1,2,\ldots\}$，
\[
 F_q=\mathbb P-q,\quad R_q=F_q\cap\mathbb N,\quad
 L_q=(-F_q)\cap\mathbb N,\quad S_q=L_q\cap R_q,\quad
 C(p,q)=L_p\cap R_q .
\]
按较小加数递增排列 $p+q$ 的无序素数分解，抢在 $(p,q)$ 前面的恰为
$(p-d,q+d)$，$d\in C(p,q)$。故 $G_k$ 的边即 $|C(p,q)|<k$，$k\ge1$。对每个 $p$，$L_p\subset[1,p]$ 是有限集。以下始终以全体素数测试分解，名单只限制所选顶点。

## 1. 无团强迫哪一侧有许多小移位

**逐行充要条件。** $A$ 含无穷团当且仅当存在 $R\subseteq\mathbb N$，使对每个整数 $B\ge1$ 都有 $p\in A$ 满足
\[
 p>B,\qquad R_p\cap[1,B]=R\cap[1,B],\qquad |L_p\cap R|<k. \tag{1}
\]
顺推取递增团中右侧记录逐位收敛的子列。固定其中的 $p$，更晚的 $q$ 只须在 $L_p$ 上收敛，故末项成立。逆推每次取 $B$ 大过已取全部点，新的 $R_q$ 就在每个旧 $L_p$ 上与 $R$ 一致。把末项换成 $L_p\cap R=D$，同一证明判定所有点对的 $C(p,q)$ 恰为同一给定 $D$。

**有限窗结论。** 若 $A$ 不含无穷团，则对每个正整数 $M$ 存在 $B=B(A,k,M)$，使每个 $q\in A$ 满足至少一项
\[
 |S_q\cap[1,B]|\ge k,\qquad |R_q\cap[1,B]|\ge M . \tag{2}
\]
否则依次取 $B\to\infty$ 的坏点 $q_B$。每个固定 $q$ 都有无穷多个右位，故 $q_B\to\infty$。取右侧记录逐位收敛的子列，极限 $R$ 最多有 $M-1$ 个元素。于是最终 $R\subset R_{q_B}\cap[1,B]$，遂有 $|L_{q_B}\cap R|<k$。套用 (1) 即矛盾。这里 $L_{q_B}$ 无需一致有界。$M\le k$ 也成立。

对 $k$ 元集 $D\subset\mathbb N$ 令 $Z_D=\{q\text{ 奇素}:D\subset S_q\}$。它是独立集，因为不同中心 $p<q$ 总有 $D\subset C(p,q)$。有限多个这样的中心集的并也不含无穷团。不能全删 (2) 中的右侧备选，也不能任意换成左侧，见 §5。

## 2. 上厚度的双向转移

对固定有限集 $H\subset\mathbb Z$ 及 $Y\ge3$，有
\[
 \sup_{x\ge0}\#\{x<n\le x+Y:n+H\subset\mathbb P\}
       \ll_H Y/(\log Y)^{|H|}.                                    \tag{3}
\]
若模某素数 $\ell$ 覆盖全部余类，则某个 $n+h=\ell$，至多 $|H|$ 个例外。其余情形把区间移到 $1,\ldots,\lceil Y\rceil$，每个小素数模禁去平移后的 $-H$ 各类。类数在 $\ell>\max H-\min H$ 后恒为 $|H|$，与平移无关。应用 [Tao, 254A Notes 4 定理 32 (37)–(38) 与习题 34 (39)](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，另计 $n+h\le\sqrt{\lceil Y\rceil}$ 为素的 $O_H(\sqrt Y)$ 个例外。空集 $H$ 直接计数。

记 $E_B=A\setminus\bigcup_{D\subset[1,B],\ |D|=k}Z_D$。由 (2) 对 $H=\{0\}\cup T$，$T\subset[1,B]$、$|T|=M$ 求和，有
\[
 \sup_x|E_B\cap(x,x+Y]|\ll_{B,M}Y/(\log Y)^{M+1}.                 \tag{4}
\]
若只问充分大的 $Y$，可先对 $M+1$ 找窗，再吸收一个对数，起点依赖名单。若连窗也要对所有无团名单统一，任意有限素数初段都不含无穷团，(2) 统一即会覆盖全部奇素。由 (3) 及素数定理这不可能。

对实数 $\alpha\ge0$ 置
\[
 g(Y)=Y/(\log Y)^\alpha,\qquad
 h(A)=\limsup_{Y\to\infty}\ \sup_{x\ge0}|A\cap(x,x+Y]|/g(Y).
\]
厚指 $h(A)>0$，允许 $+\infty$。固定 $x=0$ 的版本也成立。取 $M+1>\alpha$，有限并的次可加性给出
\[
 \exists A\ \text{厚且不含无穷团}
 \quad\Longleftrightarrow\quad
 \exists |D|=k,\ h(Z_D)>0 .                                      \tag{5}
\]
更精确地，左侧给定名单时，右侧能取 $h(A\cap Z_D)>0$。右侧反推只断言有一份厚独立子名单。上极限不能靠有限抽屉直接换成下极限。由 (3)，$\alpha<2k+1$ 时所有厚名单都有无穷团。$\alpha=2k+1$ 时不同 $Z_D$ 交集至少要求 $2k+3$ 个固定位，故无团名单的计数可在同一实区间上写成有限个 $A\cap Z_D$ 计数之和，误差 $O_{A,k}(Y/\log^{2k+3}Y)$，只须 (4) 取 $M=2k+2$。这里没有用固定三项等差素数组的下界。

## 3. 给任意逐行禁型的无筛公式

每个 $p$ 任给允许表 $\mathcal U_p\subseteq 2^{L_p}$。在长度 $Y_i\to\infty$ 的区间 $I_i$ 中取非空有限块 $B_i\subseteq I_i\cap A$，$\max B_i<\min B_{i+1}$。只要求不同块间
\[
       i<j,\ p\in B_i,\ q\in B_j\quad\Longrightarrow\quad
                      C(p,q)\in\mathcal U_p .                    \tag{6}
\]
记 $T$ 为 $\liminf_i |B_i|/g(Y_i)$ 的可达上确界，无列时取零。本节只需 $g(Y)>0$ 且 $g(Y)\to\infty$。

对非空紧族 $K\subseteq2^{\mathbb N}$ 写 $\pi_b R=R\cap[1,b]$，令
\[
 V_b(K)=\{p\in A:\pi_b R_p\in\pi_b K,\
             \forall R\in K,\ L_p\cap R\in\mathcal U_p\}.
\]
则
\[
                     T=\sup_K\inf_{b\ge1} h(V_b(K)).               \tag{7}
\]
从块列出发，取 $K=\bigcap_m\overline{\bigcup_{i\ge m}\{R_q:q\in B_i\}}$。每个旧 $p$ 在全部晚块上满足 (6)，它只读有限个位，对极限也成立。固定 $b$，若任意晚块还出现不在 $\pi_bK$ 的投影，抽子列会得到这样的极限，矛盾。故所有充分晚块整块落入 $V_b(K)$。反过来固定 $K$，若右侧内值大于 $c>0$，令 $b$ 逐次越过全部旧点，用 $V_b(K)$ 在任意长尺度中择出计数超过 $c g(Y)$ 的块，有限个旧点以下的位置可舍掉。于是每个新点的右记录在全部旧 $L_p$ 上等于某个 $R\in K$，即得 (6)。

固定 $C(p,q)=D$ 时记为 $T_D$。这时紧族还可压成一份集合
\[
 T_D=\sup_{R\supseteq D}\inf_b h\{p\in A:L_p\cap R=D,\
                 D\subseteq R_p,\ \pi_bR_p\subseteq R\}.           \tag{8}
\]
必要性取 $R$ 为在无穷多块各至少出现一次的所有右位。除首块外 $D\subseteq R_p$。固定旧点 $p$，若 $d\in L_p\cap R$，取有该右位的晚块即知 $d\in D$，反向显然。固定 $b$ 后其余右位最终全不见。充分性照 (7) 选块，旧点的全部左位都在新窗中。(7) 还允许每个 $p$ 自定预算、任意指定允许的替补身份和非单调的禁型。

## 4. 对数尺度上，精确偏移能保住多少

回到 §2 的 $g$。对有限 $D$ 及有限 $H\subset\mathbb Z$，令 $S(H)=H\cap(-H)\cap\mathbb N$，
\[
 W_b(H,D)=\{q\in A:\{\pm d:d\in D\}\subset F_q,\
                      F_q\cap[-b,b]\subset H\}.
\]
则
\[
       T_D=\sup_{0\in H,\ S(H)=D,\ |H|<\infty}
                              \inf_b h(W_b(H,D)).                 \tag{9}
\]
充分性固定 $H$，每次窗口覆盖 $H$ 及全部旧点。若 $p<q$ 分在先后两块，$d\in C(p,q)$ 则 $d\le p$，故 $d\in H$，再用旧块自身的窗得 $-d\in H$。反向由 $\pm D$ 已被要求。

必要性固定 $0<c<T_D$，从一列达成更高下界的块中逐块截取 $\lfloor c g(Y_i)\rfloor$ 个点，按这些点的 $F_q$ 在 $2^\mathbb Z$ 上取经验概率的弱子极限 $\mu$。任意给定的 $r$ 个不同位置同时为真的概率在 $r>\alpha$ 时由 (3) 趋零。这样的位组只有可数个，故 $\mu$ 几乎处处集中在 $|F|\le\lfloor\alpha\rfloor$ 的有限图案上，必为可数个原子的和。对任意两个正质量原子 $F,G$，包括它们相等时，都有
\[
                 (-F)\cap G\cap\mathbb N=D .                     \tag{10}
\]
事实上每个固定窗在所有充分晚的截取块上都有相应样本，取先后两块即可逐位验 (10)。把总质量至少 $1-\varepsilon$ 的有限多个原子取并为 $H$，由 (10) 得 $S(H)=D$。每个固定窗内这些原子的投影并集有质量至少 $1-\varepsilon$，所以 $\inf_b h(W_b(H,D))\ge c(1-\varepsilon)$。令 $\varepsilon\downarrow0$ 即得 (9)。取并有用，多个单向图案可相容地共存。

**任意逐行禁型也能用有限表取上确界。** 在 (7) 中用同一截取法。只保留总质量至少 $1-\varepsilon$ 的有限批整轴原子，把它们的右侧记录列成 $K'$。每条记录至多有 $\lfloor\alpha\rfloor-1$ 个位置，因为 $0$ 必在整轴图案中。它们都是原块列的右侧聚点，故每个旧 $p$ 对 $K'$ 的全部许可都已满足，哪怕许可依赖于 $p$。任一固定窗内这些投影的并又保住至少 $1-\varepsilon$ 的质量，遂有 $\inf_b h(V_b(K'))\ge c(1-\varepsilon)$。故 $\alpha\ge1$ 时 (7) 只须对这种有限表取上确界。$\alpha<1$ 时 (3) 已使所有值为零。

**只问正厚度时的精确等价。**
\[
 T_D>0\quad\Longleftrightarrow\quad
 \inf_{b\ge\max(D\cup\{1\})}h\{q\in A:S_q\cap[1,b]=D\}>0 .         \tag{11}
\]
必要性由 (9)。充分性取严格较小的统一正常数 $c$。令 $b\to\infty$，逐窗取 $Y_b\to\infty$ 的见证区间和其中 $\lfloor c g(Y_b)\rfloor$ 个合格点。如上取弱极限，它集中于有限图案且逐位满足 $S(F)=D$。任选一枚正质量原子 $H$，则 $\inf_b h(W_b(H,D))\ge c\mu(\{H\})>0$。相同办法将 (11) 右侧换成 $\inf_b h(E_b)>0$，恰等价于存在某个 $|D|<k$ 且 $T_D>0$。这里只用统一正下界。

若每个 $h(E_b)>0$ 却没有统一下界，仍可得一列单点，使所有 $C(p,q)$ 完全相同且名次至多 $k$。在紧空间 $2^\mathbb Z$ 中，对每个 $b$ 取闭集，要求 $|S(F)\cap[1,b]|<k$ 且 $F$ 的每个有限窗在 $A$ 中都厚。非空性由 $E_b$ 逐次有限分割、保留厚子类给出。其交中任一点由 (3) 必为有限图案。取每个新点时令其窗覆盖此图案及全部旧点即可。每步都可以从厚类中选，厚度常数允许下降。

**尺度代价。** 固定名次每个和至多取一对，故 $|B_i||B_j|\le (Y_i+Y_j)/2+1$。当 $Y_j\ge Y_i$ 且两块各至少 $c g(Y)$ 时，$\alpha>0$ 给 $\log Y_j\gg_{c,\alpha}g(Y_i)^{1/\alpha}$。单个 $G_k$ 团在长度 $Y$ 内的点数至多 $O(\sqrt{kY}+1)$，由每个偶和至多 $k$ 对直接计数。厚块列只对跨块作要求。

## 5. 固定星全消失后，一张真表仍可判任意树的无穷枝

在 $\mathbb N^{<\omega}$ 上按前缀可比连边，另插入无穷个孤立点。枚举这张图，用 [X131 式 (1) 及拼合段](../../X131/ORDER.md) 取 $b_i=i$，边取 $T_{ij}=\varnothing$，非边取全体 $[i]$。所得单一奇素数列 $p_{i+1}>10p_i$ 有三条性质。

* 对每个固定 $k$，删去头 $k-1$ 个点后，$G_k$ 恰为所给图的尾部。边的 $C$ 全空，非边的 $C$ 恰有 $i$ 项。
* 每个固定 $b$，最终 $S_{p_i}\cap[1,b]=\varnothing$，且 $|L_{p_i}\cap[1,b]|$ 最终有一个与 $b$ 无关的上界。因为 X131 取 $p_i=n_i+a$，越来越大的整窗上 $\mathbb P-n_i$ 包含于同一正整数集 $H$，$a\in H$ 且 $H$ 不含三项非平凡等差。可用上界 $|H\cap[1,a-1]|$。
* 任给 $M$，存在 $b$ 使所有充分晚点都有至少 $M$ 个 $[1,b]$ 内的右位。取 $M$ 个已造孤立点 $p_t$，各给固定 $d_t=p_t-r_{t,1}\in(p_t/10,p_t/2)$。它们因尺度分离而互异，并且每个后续点都真有这批右位。

仅留孤立点就给 (2) 的反例测试。它们的充分晚尾部是 $G_k$ 独立集，却无法靠任何有界对称窗覆盖，也无法把第二项改成左位数。

固定整张真表，输入树 $U$，保留所有孤立点和所有属于 $U$ 的串所对应的点。逐点开关给出连续映射。对所有 $k\ge1$ 同时，名单有 $G_k$ 无穷团恰当 $U$ 有无穷枝。无穷可比链的并就是枝，有限首段不改变判定。由 [Miller 命题 1.4.28，印页 17](https://glimmeffros.github.io/seminars/descriptive.pdf#page=23)，有无穷团的输入集合为 $\boldsymbol\Sigma^1_1$ 完全，上界用存在递增顶点列且逐对满足邻接给出。连指定每条边 $C=\varnothing$ 也同样完全。这些名单在长 $Y$ 区间上一致只有 $O(\log(2+Y))$ 个点。因而 (2) 的全套窗口结论无法倒推无团，(4) 的任意对数幂精度也无法判定稀疏部分。

## 6. 单点列与正厚块列的判定复杂度分开

固定 $\alpha\ge1$ 和允许表 $(\mathcal U_p)$，只把名单 $A$ 当成二进制输入。存在正厚块列，即 $T>0$，是 $\boldsymbol\Sigma^0_3$ 条件。对第一名以及任意给定的前 $k$ 名，这个条件都是 $\boldsymbol\Sigma^0_3$ **完全**。比较 §5，连同为第一名，单点列的存在性就可以是解析完全的。

上界用 (7) 和 §4 的有限表化。只须
\[
 \exists K\text{ 有限表},\ r\in\mathbb Q_{>0}\quad
 \forall b,N\quad \exists Y\ge\max(N,3),\ x\ge0\quad
       |V_b(K)\cap(x,x+Y]|>r g(Y).                              \tag{12}
\]
区间可取整数端点，取整不改上极限。表的每项是有限集，可选表可数。固定区间的判据只读有限多个名单位，故 (12) 是可数个 $G_\delta$ 集之并。末项的严格不等式只能保证上极限至少为 $r$，足以判正。

下界从二进制矩阵是否有一行含无穷多个 $1$ 连续归约，矩阵行列从零编号。该问题已是 $\boldsymbol\Sigma^0_3$ 完全的。事实上在 Baire 空间中把任意该类集合写成 $\bigcup_i\bigcap_j U_{ij}$，其中 $U_{ij}$ 开。对输入 $u$，令 $m_i(n)$ 为使长度 $n$ 前缀的整个柱集落入 $\bigcap_{j<m}U_{ij}$ 的最大 $m\le n$。第 $i$ 行只在 $m_i(n)$ 增加时写 $1$。每位连续，且该行有无穷多个 $1$ 恰当 $u\in\bigcap_j U_{ij}$。

把矩阵各位枚举成 $s=1,2,\ldots$，第 $s$ 位的行号为 $i_s\ge0$。预先取整数 $Y_s>10Y_{s-1}$ 充分大，使
\[
 Q_s=\{q\in(Y_s,2Y_s]\text{ 奇素}:R_q\cap[1,s]=\varnothing\},
 \qquad |Q_s|\ge Y_s/(2\log Y_s).
\]
每次固定 $s$ 用素数定理和 (3) 的二点上界即可。若该位为 $1$，在递增的 $Q_s$ 中每隔
$a_s=\lceil(i_s+1)(\log Y_s)^{\alpha-1}\rceil$
个保留一个，即保留第 $a_s,2a_s,\ldots$ 项。为 $0$ 则不取。输出并集 $A$ 的每一位最多读一个输入位。对每个 $b$，除了有限个点外皆有 $R_q\cap[1,b]=\varnothing$，故 (8) 取 $R=D=\varnothing$ 得 $T_\varnothing=h(A)$，允许前 $k$ 名的 $T$ 也等于它。

若某行有无穷多个 $1$，在该行选中的区间上归一化计数下界为正常数。反之给定 $M$，除有限多个块外，所有选中的块都有 $i_s+1\ge M$。任给长度 $Y$ 的区间，所有 $Y_s\le Y$ 的这类块合计至多
$O_\alpha(\sum_{Y_s\le Y} g(Y_s)/M)=O_\alpha(g(Y)/M)$，因可预先令 $g(Y_s)$ 至少翻倍。$Y_s>Y$ 的块至多碰到一块，按 (3) 及等距抽取，其中至多有
\[
 O\!\left(1+\frac{Y}{a_s\log Y}\right)=O(1+g(Y)/M)
\]
个点。有限初段除以 $g(Y)$ 后消失。令 $M\to\infty$ 得 $h(A)=0$。这一步同时控制所有平移，完成归约。

还可在每份输出中一律并上同一列相邻比大于十的第一名无穷团。每步从 $Q_s$ 取一点，并先令 $s$ 大过已有全部点即可。它的上厚度为零，且仍逐窗最终没有右位。这样即使预知名单已有第一名无穷团，正厚块列的判定下界仍然存在。

## 前例范围

[Granville、van de Lune、te Riele 印页 423](https://dms.umontreal.ca/~andrew/PDF/Goldbach1.pdf#page=1) 的最小分解和固定小加数计数对应第一名和单行问题。[Kra、Moreira、Richter、Robertson 定理 1.1](https://arxiv.org/pdf/2504.06424#page=2) 从正上 Banach 密度得到平移后的有限层无穷和集，此处测试给定端点对在其和中的分解名次，且名单的通常上 Banach 密度为零。[普通 Banach 密度零理想的 Borel 分类，式 (1)](https://www.cambridge.org/core/journals/journal-of-symbolic-logic/article/borel-complexity-of-sets-of-ideal-limit-points/9BCD4191F334958151631B6A5C0CBD03) 处理以区间长度归一的计数。§6 还要先化去不可数个右侧记录族，才能回到同一层级。§5 的描述集合论结论是 X131 与无穷枝完全性的直接推论。前述对照只界定所用结果的范围。
