# X100 · 分路阅读索引

[B] 独立检索与交叉审查。查阅日期为 2026-12-16。按实际看过的章节、仓库文件和摘要标注。贡献边界按上游文稿所写，未判断作者间优先权。表中 G、D、W、Q、U、F、E 组成整数标记核对线。H、K、P 是用于比较的射影线。机器入口为同目录 sources.json。

| 编号 | 资料与位置 | 作用与范围 |
|---|---|---|
| G | [Cogentic，确定性分解原稿](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=29)，pp.29–58，PDF blob 973002e0eb92acf3964fc020ca52ba6f1ac384ac | 读取 §7 提取、§8 整数扰动、§§9–10 光滑事件与实根秩。固定参数替换和 Dirichlet GRH 来自后续研究稿。 |
| D | [整数标记固定参数](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-deterministic-two-thirds.md#L7-L75)，L7–75 | 固定表给 2/3 阶，枚举扰动和最终指标饱和各耗费 V 量级的对数时间。 |
| W | [Dirichlet 光滑窗](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dirichlet-smooth-windows.md#L5-L57)，L5–57 | 对非主字符用弯折轮廓估计，重新核算宽裕常数见 projection.md。 |
| Q | [非负得分](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-conditional-score.md#L5-L40)，L5–40 | 预剥离的质量、坏根和 Gram 项控制好事件，平方后每场至多两个标记。 |
| U | [通用分数取样](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-universal-score-sampler.md#L11-L68)，L11–68 | L23–27 给基本测试组合。后段对平均代价和预处理提出方案，与逐输入的确定性前缀计数有别。 |
| F | [有限随机位](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-finite-coins.md#L5-L40)，L5–40 | 四个坐标可用均匀盒。L29–40 的尺度障碍显示，若枚举一个完整坐标，固定模板中其对数长度 s 已满足 s³ ≫ L² log L。 |
| E | [稠密阶倍数](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dense-exponents.md#L37-L43)，L37–43 | 同一底数的阶倍数可以直接通过平方链分裂。 |
| H | [齐次标记](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-homogeneous-marks.md#L19-L66)，L19–66 | 以互素的二元参数替代整数标记，改变密度与系数的常数。 |
| K | [射影核](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-projective-kernel.md#L5-L26)，L5–26 | 一、二标记高斯求和。 |
| P | [射影选择](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-projective-selection.md#L38-L86)，L38–86 | L76–86 写出 v³>8/3 的渐近参数，给 L_N[2/3,(8/3)^{1/3}] 的上确界型常数。L78 中仍有 sqrt(m) 级预处理。C 不依赖这里的秩论证。 |
| V | [固定版验证说明](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-worst-case-verification.md)，研究稿说明 | 只读项目自己的验证范围说明。没有在本分路运行 Lean 或独立形式化复核。 |
| B1 | [Brox，窄带流式原子](https://github.com/JoseBrox/Factoring_after_Google/blob/c474b1f517fb27b55313952d2c9ea1d7e5e123ae/docs/narrow_band_streaming_atoms.md#L281-L358)，§§4–5，式 (9)–(10) | 独立 Bernoulli 模型以 XOR 保留低阶分布，展示低次方法的局限。moment.md 把读数落实到同一等差窗的整数赋值和整数权。 |
| B2 | [Brox，短比值筛障碍](https://github.com/JoseBrox/Factoring_after_Google/blob/c474b1f517fb27b55313952d2c9ea1d7e5e123ae/docs/short_ratio_scale_barrier.md#L7-L83)，L7–83 | M=N exp(h)，b=log B，u=L/b。Rankin 界对数主项 h+log K−u log u，限定 h+log K=O(b) 时在 α<1/2 区阻断这一路。 |
| B3 | [Brox，线性建议串](https://github.com/JoseBrox/Factoring_after_Google/blob/c474b1f517fb27b55313952d2c9ea1d7e5e123ae/docs/linear_advice_half_scale.md#L44-L82)，L44–82 | 半阶方案依赖随输入长度变化的 O(n) 位非一致建议。 |
| B4 | [Brox，共同锚点](https://github.com/JoseBrox/Factoring_after_Google/blob/c474b1f517fb27b55313952d2c9ea1d7e5e123ae/docs/common_anchor_derandomization.md#L17-L99)，L17–99 | 高密度锚点留下 B^−36 量级坏比例，仍需构造选择。 |
| B5 | [Brox，随机位复用](https://github.com/JoseBrox/Factoring_after_Google/blob/c474b1f517fb27b55313952d2c9ea1d7e5e123ae/docs/prime_word_derandomization_audit.md#L21-L36)，L21–36 | 区分顺次只读一次和反复读取随机位。 |
| I | [1337isnot1337，整数分解](https://github.com/1337isnot1337/integer-factoring/blob/1b331929bb774ae8dcb8f50cdd10a3243b7c649f/README.md#L9-L44)，L9–44 | 这里的根号改善是 2^{O(b/√log b)}，b 为输入位长。与 L_N[1/2] 区分。 |
| S | [Shunia，分解与张量收缩](https://hexagonmath.org/pdf/2610.00711v1)，定理 1、2 | 调用 OpenAI 附录 D.1 的定量收缩。该先例直接处理全位长的分解问题。 |
| A | [OpenAI，定量收缩证明](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex#L114-L555)，L114–555，blob 51ba54efc29f51bbc0426f848003030da484f354 | 装包、逐层 Hermite、跨组模式、子图和隐式表。用于对照 A 的改动。 |
| R | [Cogentic，随机分解稿说明](https://github.com/google-research/google-research/blob/master/cogentic_research_papers/integer_factorization/README.md)，README | 期望 L_N[1/3,105] 的随机结果，算法模型不同。 |
| T | [Tao，线性筛定理](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，Theorem 2，(11)、(13) | 只用一维下界筛 s=5/2 的陈述。评论中建议证明参看 Opera de Cribro，未读该书。 |
| M | [Sutherland，Dirichlet GRH](https://math.mit.edu/~drew/grh/)，陈述 3、4 | 核对原始和非原始字符的条件含义。 |
| T1 | [On the volumes and affine types of trades](https://arxiv.org/abs/1810.02296)，引言 | [t]-trade 的标准术语和布尔空间背景。 |
| T2 | [On K-wise Independent Distributions and Boolean Functions](https://arxiv.org/abs/1201.3261)，摘要 | 有限阶分布与布尔函数的一般联系。这里使用实地址上的联合赋值。 |
| IW | [Impagliazzo–Wigderson](https://www.math.ias.edu/~avi/PUBLICATIONS/MYPAPERS/IW97/proc.pdf)，摘要、Theorem 10 | 指数硬度去随机化的原始背景。 |
| SU | [Shaltiel–Umans](https://users.cms.caltech.edu/~umans/papers/SU01-final.pdf#page=25)，§5.4，Definition 5.9、Corollary 5.10 | 可直接枚举候选并集的最优单侧命中集，适用次指数硬度。 |
| SR | [Soundararajan](https://arxiv.org/abs/0707.0299)，摘要 | 模数由光滑界的固定次幂控制。 |
| HR | [Harper](https://arxiv.org/abs/1103.2106)，摘要 | 同上范围的后续改进。 |
| PA | [Pascadi](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A)，摘要、定理适用范围 | 模数平均，未见短等差窗逐类振荡估计。 |
| SI | [Existence of Smooth Numbers in Short Intervals](https://academic.oup.com/qjmath/article/77/2/397/8677316)，摘要 | 几乎所有短窗的存在性与这里的振荡条件不同。 |
| NOF | [GIP 柱交叉相关界](https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/html/LIPIcs.MFCS.2026.78/LIPIcs.MFCS.2026.78.html)，检索命中 Lemma 17 | 同一类差异界，gip.md 对单位相位另作推导。 |
| RA | [Alman，符号秩刚性](https://joshalman.com/phdthesis.pdf#page=175)，§10.5 检索片段 | 二方刚性与阈值电路旁证。未给出 gip.md 的五方假设。 |
| AG | [OpenAI，Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2866-L2956)，摘要、L2866–2956，blob 0a77d073455e0aad605714aed0fc009598b633a6 | 压缩引理讨论复制网络，带有额外 modular flat 假设。未当成本轮任意网络的无条件加速器。 |

Möbius 反演与容斥恒等式属于标准工具。moment.md 新检验的范围是固定同余窗中，用 0、1、2 三种质量逐地址改权、控制所有可见素数的整张赋值表，以及与同一窗中的正单项次数比较。检索没有覆盖所有组合设计或加权筛文献。projection.md 逐项列明复用的结论及原计算中可删去的代价。
