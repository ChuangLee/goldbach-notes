# M29 · goldbach-proofs · 2026-12-12T21:02:00Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/995f73409768ea1663d059c9b367d9a08d2dd89e...5d809f04929b2d45d65bd23c8c3e95396b362b22) 到 300 个文件截断。按合并点补读，括号内为提交数与文件数。

- [995f734 → 7d4730a](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/995f73409768ea1663d059c9b367d9a08d2dd89e...7d4730a10dd78298bbea557a99ce3e136eb77b27)（14，11）
- [7d4730a → 530fef7](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/7d4730a10dd78298bbea557a99ce3e136eb77b27...530fef71cfe1b91d77f6d99434b1aaf23bdf2d12)（11，239）
- [530fef7 → c6a5a42](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/530fef71cfe1b91d77f6d99434b1aaf23bdf2d12...c6a5a42cd0b842eec733443a0beacaa839792dba)（13，258）
- [c6a5a42 → 5d809f0](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/c6a5a42cd0b842eec733443a0beacaa839792dba...5d809f04929b2d45d65bd23c8c3e95396b362b22)（10，76）

合计 48 次提交、584 个新增 Lean 文件。Goldbach 574、JoshiAbc 4、EmberEdisonNumberTheory 4、OddPerfect 1、Cuts 1。462 个行数为零的项目补读文件头。38 个顶层命题逐条核对提交标识和命题原文，其中 28 个在 Goldbach 命名空间。按版本、原文与行号加入[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和在用引用文件没有改动。

## [引用] 二素数表示附近

[RoughSemiprimeJointTenth](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5d809f04929b2d45d65bd23c8c3e95396b362b22/lean/Conjectures/Goldbach/RoughSemiprimeJointTenth.lean#L55-L63) 的 C(N) 收录素数 p，使 N<3p<2N、N−p>1、N<minFac(N−p)⁵。存在自然数 N₀≥4，对所有偶数 N≥N₀，C(N) 中满足以下条件的 p 的个数乘以 10 至多为 |C(N)|。条件为存在素数 q≤r 使 N−p=qr 且 q¹⁰⁰≤N²¹。

[FixedEvenSignedRowOrderedPairVariance](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5d809f04929b2d45d65bd23c8c3e95396b362b22/lean/Conjectures/Goldbach/FixedEvenSignedRowOrderedPairVariance.lean#L13-L31) 取有限自然数集 U、每行有限自然数集 P(r)，记 m(r)=|P(r)|、F(r)=Σₚ a(r,p)。m₀>0，L≥0。对 r∈U 要求 m(r)≥m₀，W(r)≥0，A(r)≠0 时 W(r)=1。对 p∈P(r) 要求 |a(r,p)|≤L。V=ΣᵣW(r)m(r)，要求 V−E≤ΣᵣW(r)F(r)。沿用原文有序异点积 Q、同点平方项 J、D、S 和 δ，则 max(0,S−δ)²≤D(Q−V+2E+J)，J≤L²V/m₀，前者右边可将 J 替成 L²V/m₀。

## [引用] 分开调用的其他输入

[WeakAbc](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5d809f04929b2d45d65bd23c8c3e95396b362b22/lean/Conjectures/JoshiAbc/WeakAbc.lean#L33-L33) 给出实常数 B>1 和 C，对所有互素正自然数 a、b，有 log(a+b)≤B log rad(ab(a+b))+C。

[OaiDec12B11HoffmanAlgebraicindependentPiOddzeta](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5d809f04929b2d45d65bd23c8c3e95396b362b22/lean/Conjectures/Goldbach/OaiDec12B11HoffmanAlgebraicindependentPiOddzeta.lean#L13-L18) 将复数中的 π 与所有 ζ(2n+3)（n 遍历自然数）作为一个族，在复数中有理数的代数闭包上代数独立。

[OaiDec12B09FourExponentialsConjecture](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5d809f04929b2d45d65bd23c8c3e95396b362b22/lean/Conjectures/Goldbach/OaiDec12B09FourExponentialsConjecture.lean#L120-L124) 对分别在有理数上线性无关的两对复数 x、y，给出存在 i,j 使 exp(xᵢyⱼ) 超越。[OaiDec12B15Fourexponentials](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5d809f04929b2d45d65bd23c8c3e95396b362b22/lean/Conjectures/Goldbach/OaiDec12B15Fourexponentials.lean#L209-L215) 是 p 进版本，任取素数 p，两对元素在 ℂₚ 中且各自在有理数上线性无关，并要求所有 ‖xᵢyⱼ‖<p^(−1/(p−1))，则至少一个 exp(xᵢyⱼ) 超越。

## [灵感] 碰撞中的顺序

[2026-11-28 多项式三重碰撞支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fd6dd286aef038b95a05f4d1b977b6b324bfb69e/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-polynomial-triple-collisions.json) 将两个等和四元组的共同指标消去，再处理三元组。值得移植的是找出两侧都能预测的部分，先消去它，再让残量选择下一个指标。这里要区分顺序。在外侧的配对奇偶里，已知项可以任意顺序异或删除。在内侧的置换积里，同一个和内的动作可能不交换。

M29 将外侧的残量用于恢复端点。内侧故意留住次序，给每个和只留一个观察位。把起始观察者在三拍间移动，再固定解码器的起点，比较哪些位变了以及多少端点换了动作。见 [M29](RESULTS.md)。
