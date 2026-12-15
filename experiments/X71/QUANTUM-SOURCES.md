# 量子态与抽样的查新地址

2026-12-16 [B]。以下仅记实际读到的定理、论证位置、可迁移条件。公式编号引用同目录 [INDEPENDENT.md](INDEPENDENT.md) 与 [DIMENSION.md](DIMENSION.md)。网址使用 PDF 页序，论文内印页码可能差一页。

## 直接对照

1. [Xiaohui Bei、Wenhao Wu，The Optimizer’s Windfall，arXiv:2611.03468](https://arxiv.org/abs/2611.03468)。读摘要、主定理 1–3 与 6、量子部分、末段问题、附录下界。固定局部维数与阶数，[Theorem 6，PDF 第 8 页](https://arxiv.org/pdf/2611.03468#page=8) 用 $q=\min(n,\lceil C\epsilon^{-3}\rceil)$ 个无放回粒子估最低能量，成功率 $0.99$，容差 $\epsilon n^r$。[§7 第 29 页 Lemma 7.1 (39)](https://arxiv.org/pdf/2611.03468#page=29) 已给乘积态最小能量 $C_r d^{r/2} n^r/\sqrt q$ 误差。第 30–31 页经 Bergamaschi 的非负乘积态差 (43) 转给真基态并吸收低阶项。[第 32 页最后一段](https://arxiv.org/pdf/2611.03468#page=32) 提出能否把指数 3 改到 2。[附录第 36 页 Corollary A.6](https://arxiv.org/pdf/2611.03468#page=36) 对任何访问局部项的算法给出考察粒子数 $\Omega_r(\epsilon^{-2})$。那里对角哈密顿量由布尔 CSP 取负编码，局部每支撑一项且算子范数至多一。本文只调用 (39)，未重做其一般随机限制定理和图查询下界。精度更高的强假设版本不在此次对照内。

2. [Fernando G. S. L. Brandão、Aram W. Harrow，Product-state Approximations to Quantum Ground States，arXiv:1310.0017](https://arxiv.org/pdf/1310.0017#page=6)。读 §2.1 Theorem 3、Corollary 4、定理 6 附近、去 Finetti 讨论与第 17–18 页。[Theorem 3 式 (6)](https://arxiv.org/pdf/1310.0017#page=6) 对 $D$ 正则图、任意全态给一个全局可分态，平均二元迹距离至多 $12(d^2\ln d/D)^{1/3}$。这里的任意次序估计给同一量的 $O_d(D^{-1/2})$，还控制均方和单体边际。[Lemma 16、Theorem 17 式 (20)](https://arxiv.org/pdf/1310.0017#page=17) 使用随机公共测量前缀，对条件边际与相同条件的单体态之积给均方迹距离 $4\ln d\,(18d)^k k^2/t$。第 17 页末提出将 $(18d)^k$ 降为关于 $d,k$ 的多项式。式 (8) 正是此量词，可取固定有限 POVM，测量数 $m\le t$。原文印刷式 (20) 的乘积因子按语义取被抽中的 $i_1,\ldots,i_k$ 各单体。其后第 18 页的 LO 范数去维数幂问题独立。未重做原文其他算法及稀疏图全部版本。

3. [Thiago Bergamaschi，Improved Product-State Approximation Algorithms for Quantum Local Hamiltonians，ICALP 2023 论文第 5 页 Theorem 3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol261-icalp2023/LIPIcs.ICALP.2023.20/LIPIcs.ICALP.2023.20.pdf#page=5)。读该定理及引言说明。[扩充稿 arXiv:2210.08680 第 6 页 Theorems 2.1–2.2](https://arxiv.org/pdf/2210.08680#page=6) 同时给基态和任意逆温下乘积态自由能差 $O_{k,d}(n^{(k-1)/3}m^{2/3})$。读 [§4 第 19–20 页](https://arxiv.org/pdf/2210.08680#page=19) 测量集与未测集熵分离、Lemmas 4.2–4.3。本文 (7) 用各轨迹熵的直接平均，(6) 对应 $O_{k,d}(n^{(k-1)/2}m^{1/2})$。未逐项比较原文算法的运行时间、阈值秩及图次式。

4. [Approximation theorems for fermionic Gaussian states，arXiv:2610.01860 第 7–8 页 §III Theorem III.1](https://arxiv.org/pdf/2610.01860#page=7)。读摘要、引言与定理所在页。二次费米子在高次正则图上已有 $O(\sqrt{\log d_{\rm loc}/D})$ 基态、自由能同阶估计，利用 Majorana 协方差。此模型给出真实的反平方根先例，未给出任意张量积量子系统、任意局部项和同一组全部低阶边际的推论。

5. [Beyond Product State Approximations for a Quantum Analogue of Max Cut，TQC 2020 第 11–12 页 §3 Lemma 8 附近](https://drops.dagstuhl.de/storage/00lipics/lipics-vol158-tqc2020/LIPIcs.TQC.2020.7/LIPIcs.TQC.2020.7.pdf#page=11)。读 degree 关键词段落。量子割低度正则图上以对易门超越乘积态有前例。本文 Hadamard 符号和场分摊给完全二部图上的 $n^{3/2}$ 差距。未穷查 QAOA 或随机量子自旋玻璃的所有下界。

## 维数与测量

6. [Open Quantum Problems PE6](https://openquantumproblems.com/np/PE6) 于 2026-11-27 列出 squashed entanglement 的迹距离维数问题。[Agentic Information Theory 的该题页](https://www.gokhanmergen.com/agentic-information-theory/problems/quantum-squashed-entanglement-faithfulness.html) “What is known” 已标更新至 2026 年 12 月。网页说第一项常数有 Lean 证明，较好常数另有数学稿。本文未运行其 Lean。

7. [2026-12-03 Codex attack，固定提交 a371129](https://github.com/gokhanmergen/agentic-information-theory/blob/a371129883e322271c724a97304bbce1ddf54378/attempts/quantum-squashed-entanglement-faithfulness/2026-12-03-codex-attack-squashed.md)。GitHub 接口读取，稿头标 status unverified。其 Claims 1、2 已使用球面测量、任意观测量估计分数二阶矩及两分布混合路径的相对熵曲率，给出 $M_d=2d-1+2(d-1)/(d(d+2))$ 的精确统一二阶矩上界。故三阶矩和这条熵比较均有直接强先例。本文独立推出后才定位该稿，保留中心化短证，并另用两个方向和根号势能去掉二元平均的对数。附 [Zhi Li，arXiv:2608.06308](https://arxiv.org/pdf/2608.06308#page=3)，读 Theorems 1.1–1.3、版本说明及一向 LOCC 段落，现版主要为测量可辨识范数比较，未从其归纳本文的熵命题。

## 复查空白

检索使用普通网页查询、arXiv PDF 原文和 GitHub 固定提交。专业文献检索接口回 403，本轮以普通检索和引文表补充。查过的关键词组包括 “quantum product-state approximation D-regular Brandao Harrow additive error degree”, “correlation rounding quantum mean field Bergamaschi”, “Theorem 17 Brandão Harrow de Finetti without symmetry conditional informationally complete”, “Hadamard tensor product energy gap transverse field bipartite QAOA”, “one-way LOCC data hiding relative entropy Werner”, “squashed entanglement trace distance faithfulness dimension”。不把搜索空白作为新颖性证明。所读范围中未定位逐次保留不同历史态构造的同阶全局结论。与该结论不同的共同前缀版本、固定图平均、同一个最优态的能量和同一估计器的二阶矩分别记录。
