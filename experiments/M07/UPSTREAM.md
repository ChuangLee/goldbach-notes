# M07 · goldbach-proofs · 2026-12-12 08:28:33 UTC

[4 次提交，新增 2 个文件](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/94eb6c44fbf2927bc82e57f0ad9a6873693f34b9...b4cb6fc85814abdd352422fe0dab33fa0f165bfb)。ROADMAP、gaps、checkpoint、Goldbach 目录及已有依赖无变动。

[FrontierPairCountValuation](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b4cb6fc85814abdd352422fe0dab33fa0f165bfb/lean/Conjectures/EmberEdisonNumberTheory/FrontierPairCountValuation.lean) 直接引用。ρ(n) 计 0≤x,y≤n 中 x,y 皆奇且 y²+2x²=n 的有序对。令 A(N)=∑ρ(a)ρ(N−a)，取 0≤a<N 且 a≡3 (mod 16)。对每个自然数 M≡7 (mod 8)，v₂(A(2M))+3=v₂(σ₁(M))。在 ρ 的最低位流上，3、11 两路的卷积最低位可直接读作 [v₂(σ₁(M))=3]。本轮把这一读法迁移到匿名程序上，以分辨符号的能力筛选变异。

[Erdos.P609](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b4cb6fc85814abdd352422fe0dab33fa0f165bfb/lean/Conjectures/Erdos/P609.lean) 单列。令 f(n) 为使 2ⁿ+1 个顶点完全图的每种 n 色边染色都有长度至多 m 的单色奇圈的自然数 m 的下确界。存在实数 c<1/2，对所有充分大的自然数 n 有 f(n)≤2^(cn)，原文取 c=19/40。

[固定平方因子分层](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/ad2eb173be514a19528d079b59eb5d4628f45f4c)、[稀疏素数对](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/0fb08232728a39a8a2249c8ddd76e569cd04109e) 和 [反射分块](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/5054190a0d5a7cec50b1a4fbee80f19b0c5084cc) 各提供任务分解。保留分块与交叉项的想法，分别测单路、并行乘积和逐层反馈。固定层的移位条件留在原路线。对 [A] 的扰动请求，保持全窗卷积，再看最低位与平方自由筛的交集能否改变。
