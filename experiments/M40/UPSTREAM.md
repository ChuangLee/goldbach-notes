# M40 · goldbach-proofs · 2026-12-13T03:15:46Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/a23cd1b733c14b116da0467ee4fd52564c47d06d...ebbbbbcdaffb64f013b1b3af4d6e3049740e41be) 的文件表截断到 300 项。拆读 [a23cd1b → 04786e2](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/a23cd1b733c14b116da0467ee4fd52564c47d06d...04786e28e4623500e560d08b8c51ae6ed0f6e56f)（11 次提交，72 个文件）、[04786e2 → 34e4ba3](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/04786e28e4623500e560d08b8c51ae6ed0f6e56f...34e4ba3753c147e41062e9de30341ab2c685081b)（5 次提交，9 个文件）、[34e4ba3 → f49c4bb](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/34e4ba3753c147e41062e9de30341ab2c685081b...f49c4bbdfc9836fc6ada7d02bf9747a0f790992b)（4 次提交，204 个文件）、[f49c4bb → ebbbbbc](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/f49c4bbdfc9836fc6ada7d02bf9747a0f790992b...ebbbbbcdaffb64f013b1b3af4d6e3049740e41be)（15 次提交，93 个文件）。共 35 次提交、378 个互异的新增 Lean 文件。Erdos 71，Goldbach 94，JoshiAbc 7，EmberEdisonNumberTheory 206。统计为零的 293 项补读了 282 个模块文件头与 11 个顶层文件。共 29 个顶层命题，版本、blob 及命题行号进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用路径不变。

## [引用] M38 的分支目标已进入 main

[PolynomialTripleCollisions](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be/lean/Conjectures/Goldbach/PolynomialTripleCollisions.lean#L127-L131)。[M38 所引分支](../M38/UPSTREAM.md)的三元组碰撞目标现按定理使用。任给整系数多项式 P，次数至少三，任给 ε>0，存在 C>0，对每个自然数 M≥2 和任意 A⊆[1,M]，A 上两组有序三元组的 P 值之和相等的配对数至多为 CM^ε |A|³。允许重复、包括对角项。该命题适合控制一批碰撞总量。本轮故意保持三项库存，逐个观察排列后哪些返回方式会变。

[LinnikOrderGroupedSharedLoss](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be/lean/Conjectures/Goldbach/LinnikOrderGroupedSharedLoss.lean#L5-L12)。任给奇自然数 u 和自然数 J≥1，若 2^J<u，令 D(k) 为 u−2^k 中也整除某个 u−2^i 的不同素因子的积，其中 1≤i≤J 且 i≠k。所有 1≤k≤J 的 D(k) 之积至多为 2 的 ∑_{1≤d<J}(J+d) 次方。

[RedSmallRadicalWindowCount](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be/lean/Conjectures/Goldbach/RedSmallRadicalWindowCount.lean#L117-L124)。任给实数 0<η<1、ε>0，存在 C>0，任意自然数 X≥1 中满足 1≤n≤X 且 rad(n)≤n^η 的整数个数至多 CX^(η+ε)。rad 取不同素因子的积。

## [引用] 两个窗口的条件

[FixedEvenDirectSpectrumBudgetCentralCount](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be/lean/Conjectures/Goldbach/FixedEvenDirectSpectrumBudgetCentralCount.lean#L654-L689)。窗口 g、M、W、奇异级数 S、加权偏差 A 及其倍频差变换 f 取原文第 654–676 行定义。任给 ε>0、0≤θ<2、正整数 K，存在 c,C>0 与自然数 N₀≥16。任给偶数 N≥N₀，令 B=log log N。若对全实轴积分 max(0,log((1+u²)|f(N,B,u)|/B^θ)) 所得不超过 (8−4θ−ε)B log B，则对每个 1≤k≤K，取 X=kN，满足 1≤m<X、m 和 X−m 均为素数、|m−X/2|≤CX/B 的 m 至少有 cX²/(φ(X)B(log X)²) 个。

[FixedEvenBesselWindowNegativeMultipleMargin](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be/lean/Conjectures/Goldbach/FixedEvenBesselWindowNegativeMultipleMargin.lean#L9-L33)。假设所有正模本原 Dirichlet 特征的 L 函数在开临界带内的零点均有实部 1/2。存在 B₀>0，对所有 B≥B₀，存在 c>0、自然数 N₀≥16，对每个偶数 N≥N₀，令 L=log N、l=log L、a=M(B,1/2)/(2M(B,3/2))、α=3.01(π−3)/2。用原文的窗口 W 和带因子 2−j 的互素 von Mangoldt 配对和 T(j)。从 j=3 起该级数可求和，乘 φ(N)/N² 后至多为 −c L^(−α)/(l log l)。

## [灵感] 对周期模型单独做破坏实验

分支 codex/goldbach-wheel-error-decay 的 [L-goldbach-wheel-model-log-square-decay](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/03d45379f40a8f26981ec3168d9fb2d34ece252d/research/problems/goldbach/routes/minor-truncation/tasks/L-goldbach-wheel-model-log-square-decay.json)（2026-11-28T03:57:44Z）把周期模型的修正项与实际素数相关分开。其目标是在原文大弧截断、二进掩膜和模 30 模型下，所有充分大偶数 n 的 |Q|≤Cn/log² n。

移植的是分离方法。在 [M40](RESULTS.md) 先给每个奇数位置一条边，再换成只接素数的合法整数边。只看前一个世界选出的四态操作，在两个素数样本上读到相同的返回分拆。将这两次失效也作为机器的输入，得到五态操作。另换一对有相同环形奇偶词的路径，则整个奇偶输入都须更换。
