# X100 · 独立路线实际阅读的前例

2026-12-16 [B]。题面和主解之外，以下按具体用途列出原文入口。标明章节或段落的条目仅使用所列部分。

## 分解与阶提取

* [Cogentic 确定性分解稿，第 31–38 页](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=31) 的引理 7.3–7.5 及 8.1。核对了非首一多项式的极点偏移、全实单位格、局部化、真实 Gram 矩阵、列求解、根二分和基 \(m\) 修正。原文的目标是完全分裂素数。[单锚结果](ramified.md) 的全分歧处、同格处理和双原点常数构造在此另证。[Google 的原稿范围说明](https://github.com/google-research/google-research/blob/master/cogentic_research_papers/deterministic_factoring_l34/README.md) 用于核对原确定性复杂度。
* [植入单个光滑标记](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-planted-mark-separation.md)，文件对象 `7e36fd22cdbe1dfad0ad3abadaf3a62763ecce70`。读了前两节的定值、双自由系数、保护行和末尾重新添列的论证。这里固定值为 \(\ell,1\)，没有普通素因子需要保护。该稿的单标记估计不能直接替代双原点的全部解析矩。
* [固定参数版](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-deterministic-two-thirds.md)、[光滑窗](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-dirichlet-smooth-windows.md)、[可计算得分](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-conditional-score.md)、[有限测试族](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-universal-score-sampler.md) 用于对齐尺寸、投影和布尔测试。没有重建完整解析证明。
* [齐次标记](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-homogeneous-marks.md)、[投影核格](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-projective-kernel.md)、[有理标记的确定性选系数](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-projective-selection.md)、[变倍数格](https://github.com/gldanoob/int-fac/blob/main/research/cogentic-variable-multiple-lattice.md) 用于早期有理侧试探和反向核格复核。有理侧选材所设想的新常数没有完成证明。
* [Hermes 几乎处处的确定性分解](https://hexagonmath.org/pdf/2612.00954v1) 的摘要、定理与例外规模用于查重。该结论容许例外集。

## 单位与高度

* [Calegari 讲义合集，第 168 页](https://www.math.uchicago.edu/~fcale/papers/blog.pdf#page=168) 给 Ankeny–Brauer–Chowla 型多项式与显式单位关系的背景。
* [Thue Equations Associated with Ankeny-Brauer-Chowla Number Fields，第 2 节](https://www.researchgate.net/publication/243127487_Thue_Equations_Associated_with_Ankeny-Brauer-Chowla_Number_Fields) 的假设 A、B1、B2 和引理 2.2 已有虚二次共轭因子及单位独立性。本文 [单位提升](unit-lift.md) 另用整数结式控制近根，最后的次数和高度下界以分歧赋值、平面分离、Mahler 测度直接推出。
* [Units in parametrized p-adatropic number fields，第 1 页](https://matwbn.icm.edu.pl/ksiazki/aa/aa51/aa5114.pdf#page=1) 讨论在连续整数上取单素数幂的构造，作为插值路线的相邻前例。

## 收缩与组合

* [OpenAI 定量收缩源码](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex)，文件对象 `51ba54efc29f51bbc0426f848003030da484f354`。对照 [复核稿](tensor-audit.md) 的逐行索引。第 114–171 行给 [熵下界](entropy.md) 的填充与翻向假设。
* [Limits and Constants of OpenAI’s Claimed ETH Refutation](https://arxiv.org/abs/2611.00517) 的范围及 §4 涉及原算法常数。[Entropy production in nonlinear recombination models，第 4 页](https://projecteuclid.org/journals/bernoulli/volume-24/issue-4B/Entropy-production-in-nonlinear-recombination-models/10.3150/17-BEJ959.pdf#page=4) 讨论交叉重组和相对熵。均作相邻前例，装包下界在本页所链稿件内自证。
* [OpenAI 算术张量几何原稿](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) 查阅摘要、压缩和共享指标章节定位，其几何代价下界与本次翻向装包模型不同，未直接调用。
