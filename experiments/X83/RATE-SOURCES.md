# 率失真、随机链与极大值过程的前例

2026-12-16 [B]。连接 [RATE.md](RATE.md)、[RATE-AUDIT.md](RATE-AUDIT.md) 与既有 [CSP-SOURCES.md](../X73/CSP-SOURCES.md)。页码以公开 PDF 第一页为 1。所列范围为实际抽读的公式、定义、结论和邻近说明，未按整页或整篇通读计数。

## 1　最优通道与均值重构

1. [Victoria Kostina、Sergio Verdú，Fixed-length lossy compression in the finite blocklength regime，arXiv:1102.3944v3](https://arxiv.org/pdf/1102.3944v3#page=2)。核题名与版本，摘读第 2–3 页限制 (a)–(c)、Definition 6、Properties 1–2、(12)–(19) 与 Remark 1。按自然对数吸收斜率乘子，原文 (15)、(19) 即以最优输出边缘 $Q$ 为参考的条件
\[
 E_X\frac{e^{-\lambda d(X,z)}}{E_{Y\sim Q}e^{-\lambda d(X,Y)}}\le1,
\]
在 $Q$ 几乎处处取等号。结合 (17) 的信息密度，得到有限失真情形的 T3。该段原文取可微率失真函数、唯一最优通道和有限值失真。T3 直接在有限输入、紧输出、固定斜率的目标上做方向导数，处理了零概率和无限失真。本文不归属这条标准最优性原理的新颖性。

2. [Banerjee、Merugu、Dhillon、Ghosh，Clustering with Bregman Divergences，JMLR 6 (2005)](https://www.jmlr.org/papers/volume6/banerjee05b/banerjee05b.pdf#page=6)。核题名及第 6 页 §3.1 Proposition 1 和证明开头、[第 28–29 页 §6.1，(21)–(23) 与固定指派、固定支撑两种优化](https://www.jmlr.org/papers/volume6/banerjee05b/banerjee05b.pdf#page=28)。给定有限正权输入，均值在相对内部时，Bregman 散度对右端重构的平均值有唯一最小点，即均值。固定支撑的率失真优化与自由选支撑大小受限的非凸问题有所区别。T3 取紧凸域上任意输出边缘，有限支撑由指数核值向量的有限维凸包得到。零概率时将后验局限到所在面。更早的 [ICML 2004 PDF](https://www.ideal.ece.utexas.edu/papers/icml04breg.pdf) 的网页文本编码混乱，本轮未据其核定具体定理，代以 JMLR 全文。

## 2　逐层信息不等式

3. [Asadi、Abbe、Verdú，Chaining Mutual Information and Tightening Generalization Bounds](https://arxiv.org/pdf/1806.03803#page=5)。核题名与第 5 页 Theorems 3、4 特别是 (17)–(18)，第 6 页开头的说明。原文对有界度量空间的可分次高斯过程取细化分割，各层以直径乘离散索引与过程的互信息平方根。使用任意随机后验码时，这一固定几何分割的假设不能直接满足。

4. [Zhou、Tian、Liu，Stochastic Chaining and Strengthened Information-Theoretic Generalization Bounds](https://arxiv.org/pdf/2201.12192#page=5)。摘读第 1 页摘要，第 4 页过程定义，第 5–6 页 Definition 4、Theorems 1–3、[特别是 Theorem 3 (14)–(15)](https://arxiv.org/pdf/2201.12192#page=6)、Corollary 1 (16)，第 7–8 页随机链与几何分割的比较和高斯噪声示例所在段。其随机链方法借用了逐次细化信源编码。**T7 可以视为其 (15) 的加权 Cauchy 推论。** 具体把索引集合扩大到策略终叶及各层所有带历史的码。终叶贴向量 $Z(f)$，各层码贴 $z_n(C_n)$，起点贴 $EZ$。过程为 $X_t=\langle g,\mathrm{vector}(t)\rangle$。索引距离取向量之间的欧氏距离，如有重合索引可加 $\delta 2^{-\mathrm{depth}(t)}$ 的独立坐标扰动后令 $\delta\downarrow0$，每个有限深度处的码均有限，$I(g;C_n)\le H(F)$。码含有完整早期历史，给定 $F$ 独立生成，故 $X_\mathcal T\leftrightarrow F\leftrightarrow C_n\leftrightarrow C_{n-1}$。而 $E X_{C_n}\to E X_F$。式 (15) 给出的各层项为
\[
 \sqrt{E\|z_n-z_{n-1}\|^2}\,\sqrt{2I(X_{\mathcal T};C_n)} .
\]
信息项可用 $I(g;C_n)=I(F;C_n)$ 界住，乘除 $\sqrt{\tau_n}$ 再 Cauchy 即 T7。正文直接证明同一步，便于检查每个条件独立关系。这里没有要求同一信源在预定的全部失真层次同时达到各自无条件最优率。

5. [Sefidgaran、Gohari、Richard、Şimşekli，Rate-Distortion Theoretic Generalization Bounds for Stochastic Learning Algorithms，COLT 2022](https://proceedings.mlr.press/v178/sefidgaran22a/sefidgaran22a.pdf#page=14)。核第 1 页题名与摘要、第 14 页 §5 Conclusion，尤其最后的研究方向 (v)。该段提出将信息论覆盖与 chaining 结合。这里只把它作为研究方向的前例。没有把其一般压缩定理当作 T2 的推导来源。

## 3　T1 的学习论用途

6. [Arash Behboodi、Gabriele Cesa，On the Sample Complexity of One Hidden Layer Networks with Equivariance, Locality and Weight Sharing](https://arxiv.org/pdf/2411.14288#page=3)。摘读第 1 页摘要、第 3–5 页 (2)–(4) 的结构与范数、第 6、12 页关于 max pooling 的概述和结尾、第 25–27 页 [§C.3 Theorem C.2、C.4 与各证明开头](https://arxiv.org/pdf/2411.14288#page=25)、第 29–30 页 [§C.4 Theorem C.7 及 $M_{2,X}^{\max}$ 的定义](https://arxiv.org/pdf/2411.14288#page=29)。C.2 的单通道最大池化含样本量的额外对数，C.4 多通道还含通道数平方根。C.7 消去显式通道数，保留对各样本独立选群平移后 Gram 矩阵最坏算子范数的依赖。该范数在所有样本相等、平移也相同时可为 $s b_x^2$。本文不以最坏情形结论比较常数。

**T1 的直接推论，状态为推过。** 每个样本 $i$ 给出不超过 $m$ 个共享位置向量 $v_{iu}$，范数至多 $b_x$。对每个通道 $j$ 取内积、逐坐标施以非降、正齐次、1-Lipschitz 激活 $\phi$，作最大池化后由 $a$ 线性组合。假设 $\|a\|_2\le M_1$，$\sum_j\|w_j\|^2\le M_2^2$。则经验 Rademacher 复杂度至多
\[
 C b_xM_1M_2\sqrt{\log(2m)/s}.
\]
证明。单调性使 $\phi$ 与极大值交换。齐次性和两次 Cauchy 给
\[
 \left|\sum_i\epsilon_i\sum_j a_j\max_u\phi(\langle w_j,v_{iu}\rangle)\right|
 \le M_1M_2\sup_{\|w\|\le1}
       \left|\sum_i\epsilon_i\phi(\max_u\langle w,v_{iu}\rangle)\right|.
\]
右侧含零函数，绝对值拆正负至多乘二。逐坐标使用通常的标量 Rademacher 收缩，再用 T1。若直接检验收缩，可固定其余符号与候选的其他项 $A_t$，对最后一符号求平均，所得
$\frac12\sup_{t,t'}(A_t+A_{t'}+\phi(t_i)-\phi(t'_i))$
至多换成 $\frac12\sup_{t,t'}(A_t+A_{t'}+|t_i-t'_i|)$。交换 $t,t'$ 后恰为原始坐标的符号平均。逐次代回即得。取 $m=|G|$ 和 $v_{iu}=\Pi_u x_i$ 的拼接通道向量就覆盖上述群卷积结构。此推论只涉及给定范数定义的经验复杂度，未转移任意位置字典的 T1 下界到受限制的群平移轨道。

7. 另见 [CSP-SOURCES.md 第 4 节](../X73/CSP-SOURCES.md) 的 Sabato–Tishby 与 Vardi–Shamir–Srebro，前者允许一般包函数，后者的最大池化与 T1 的共同权向量结构相近。T1 依赖极大值的获胜者，不能据此替换任意多元 Lipschitz 读出。CSP 样本和下界的来源见同文件前三节。

## 4　检索边界

用过的网络关键词包括 “rate distortion Shannon mutual information Gaussian width generic chaining”, “chaining rate-distortion stochastic process”, “optimal test channel Bregman posterior subgaussian”, “stochastic chaining strengthened information-theoretic generalization bounds”, “sharp max pooling Rademacher complexity dimension-independent”, “multiple instance learning bag size optimal logarithm” 和 “Rademacher max of linear functions Hilbert”。对命中的 PDF 搜索 Definition、Theorem、Property、max pooling、rate distortion、chaining 等。实际采用的条目与页码如上。

这一轮能定位到 T3 的常规最优性、后验均值原理、随机链 (15) 和结合率失真与链方法的方向。此次核过的段落中未见以熵和同一固定谱二次型配合构造嵌套条件最优通道，配合终叶获胜者、不同权下双谱投影和极小能量尾界推出 T1、T2 的等价结论。未穷尽无限维率失真理论、随机链所有引文、非英文文献、未公开讲义、2026 年末更新与可能隐含本结论的更一般 Banach 空间不等式。以上定位不承担全球首创性的证明。
