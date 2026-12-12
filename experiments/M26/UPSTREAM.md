# M26 · goldbach-proofs · 2026-12-12T18:51:15Z

[main 对比](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ade9e24b0e488c7f013110afd9c06d465dd0ac69...3f188efcddb7fa9a5d9a3537268d5eca10d017ca) 含 65 次提交，246 个新增 Lean 文件，其中 Goldbach 103、OddPerfect 128、Erdos 9、EmberEdisonNumberTheory 5、Vizing 1。比较中 183 个零行项逐个补读。56 个顶层命题按提交中的完整 ID、原文和行号加入[账本](../../x/goldbach-proofs.json)，Bequiv 取同名定理。ROADMAP、gaps、checkpoint 及已引用文件未变。

## [引用] 两个接点

[OaiDec12B04GeneralizedRiemannHypothesis](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3f188efcddb7fa9a5d9a3537268d5eca10d017ca/lean/Conjectures/Goldbach/OaiDec12B04GeneralizedRiemannHypothesis.lean#L17-L23)（[提交](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/c8ffa5c86d7152e6a7ed85783b2e17c7b7c7265c)）对任意非零自然数 q、本原 Dirichlet 特征 χ 和 χ.LFunction 的复零点 s，若 s 不属于下列整数集在复数中的像，则 Re s = 1/2。按原文以 n 遍历自然数。q=1 取 −2(n+1)，其余奇特征取 −2n−1，余者取 −2n。把开带 0<Re s<1 的部分直接接给 LiuSmooth 的 GRH 输入。

[LiuSmoothAbump](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3f188efcddb7fa9a5d9a3537268d5eca10d017ca/lean/Conjectures/Goldbach/LiuSmoothAbump.lean#L3-L10) 取从实数到复数的紧支撑 W，光滑阶数为 `(↑(⊤ : ENat) : WithTop ENat)`，拓扑支撑包含于 (0,1)。存在这样的 W 使 ∥∫₀¹ W(u)·conj(W(1−u)) du∥>0。与 [M25](../M25/UPSTREAM.md) 中 `⊤ : WithTop ENat` 的否定式分开调用。

沿用原文的 K、main、H、R、S、D，Good 将上述支撑范围放宽到正半轴，Small 保持 (0,1)。[LiuSmoothBequiv](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3f188efcddb7fa9a5d9a3537268d5eca10d017ca/lean/Conjectures/Goldbach/LiuSmoothBequiv.lean#L940-L969) 在 GRH 下给出 Edge ↔ Plus。Edge 对每个 Small 权和 ε>0，存在 C>0 和自然数 M，对所有非零自然数 n≥M，在 a=1 有 |K−main−H(W,n,n)|≤C n^(−1/2+ε)。Plus 对每个 Good 权和 ε>0，存在 C>0、实数 X₀，对所有实数 X≥X₀ 和正整数 h 有 |R(W,X,h)−X S(h)D(W,h/X)|≤C X^(1/2+ε)。

[LiuSmoothBgoldbach](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3f188efcddb7fa9a5d9a3537268d5eca10d017ca/lean/Conjectures/Goldbach/LiuSmoothBgoldbach.lean#L1362-L1390) 接受 GRH 和 FF。FF 对任意 Good 权、1≤b<2、ε>0，存在 C>0 和自然数 M，对所有非零自然数 n≥M、所有 1≤a≤b，令 X=n^a，有 |K(W,a,n)−main(W,a,n)−H(W,X,n)|≤C n^(a/2−1+ε)。结论为存在自然数 n₀，所有 n≥n₀ 的偶数均为两素数之和。FF 保留为输入。

## [灵感] 搭档去重

[2026-11-28 支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ed50b44a35bb57551104ae7f5f113d3a58020936/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-near-extremal-partner-count.json) 的 partner-count 任务把不同导子上的搭档提到共同模数，再按本原特征去重。可移植的是给不同读法提供同一组可操作的输入。地址不同的两对，生灭动作仍可能相同。M26 将每对在 63 个输入上的动作压成一个字。只在至多一端可动或两端同动时直接线性合成。把同一组动作分别按空间选取和时间展开，比较两种读法能否给出同一串。见 [实验](RESULTS.md)。
