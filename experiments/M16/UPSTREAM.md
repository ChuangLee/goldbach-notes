# M16 · goldbach-proofs · 2026-12-12T13:50:15Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/6807cc04f54e0eb74fae57a007b78dd4c1484afb...bd63bf04d949bdd0bd945c3ac469d51f857c7aac) 共 73 次提交、216 个新增文件。沿第一父链补读 [1](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/6807cc04f54e0eb74fae57a007b78dd4c1484afb...ea0d0800f8a4d1a14b0e2ae2996be48cff6ef185)、[2](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ea0d0800f8a4d1a14b0e2ae2996be48cff6ef185...3ae31b8dda65b3073047e79b4c637657af9d7980)、[3](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/3ae31b8dda65b3073047e79b4c637657af9d7980...062a91dafd4b2557bf0d09ee33c3829de4196acf)、[4](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/062a91dafd4b2557bf0d09ee33c3829de4196acf...d7e946b84e0e4a9f006f07fbe84657404338f053)、[5](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/d7e946b84e0e4a9f006f07fbe84657404338f053...164ced29c9378f71e3ecd85f97c70ab007625980)、[6](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/164ced29c9378f71e3ecd85f97c70ab007625980...8834f221d9fcf7e74aa6d669e83bee4787b53a5b)、[7](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/8834f221d9fcf7e74aa6d669e83bee4787b53a5b...7c355680cdb4174c30af25d57df0d28a19c32ee8)、[8](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/7c355680cdb4174c30af25d57df0d28a19c32ee8...bd63bf04d949bdd0bd945c3ac469d51f857c7aac)，8 段文件数 10、3、53、10、18、20、48、54。第 7 段缺行数的 14 个文件已单独取回。ROADMAP、gaps、checkpoint 和已引命题均未变。

Goldbach 下有 74 个文件，其中顶层 59 项。58 项为 AlpogeProbe 的 Jet、Lift、Marked、Orbit、Power、Tilt 六组，另有一项涉及素数与两个素数平方。EmberEdisonNumberTheory、Legendre、LonelyRunner、Tfc 分别有 103、36、2、1 个文件。共 65 个顶层命题按 ID 分开收入[版本账本](../../x/goldbach-proofs.json)，引用沿用对应提交和行区间内的完整条件与量词。

## [引用] 折叠和分叉

[AlpogeProbeJetInvariantDescent](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/bd63bf04d949bdd0bd945c3ac469d51f857c7aac/lean/Conjectures/Goldbach/AlpogeProbeJetInvariantDescent.lean#L3-L10)。任取有理数 N，在有理数多项式环中令 r=N−X、U=Xr。每个满足 P∘r=P 的 P 都存在 Q 使 P=Q∘U 且 2 natDegree(Q)≤natDegree(P)。[AlpogeProbeJetDoubleCenter](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/bd63bf04d949bdd0bd945c3ac469d51f857c7aac/lean/Conjectures/Goldbach/AlpogeProbeJetDoubleCenter.lean#L3-L11)。任意非零 P，P∘U 在 N/2 的根重数等于 P 在 N²/4 的根重数的两倍。

[AlpogeProbeLiftPolarization](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/bd63bf04d949bdd0bd945c3ac469d51f857c7aac/lean/Conjectures/Goldbach/AlpogeProbeLiftPolarization.lean#L3-L8)。对任意自然数 N、素数 p、自然数 k>0 和自然数 x,y，若 p 不整除 N−2x 且 pᵏ 整除 x(N−x)−y(N−y)，则 pᵏ 整除 x−y 或 N−x−y。

[AlpogeProbeOrbitHankelCutoff](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/bd63bf04d949bdd0bd945c3ac469d51f857c7aac/lean/Conjectures/Goldbach/AlpogeProbeOrbitHankelCutoff.lean#L3-L10)。对任意自然数 N，在所有满足 2x≤N 且 x、N−x 均为素数的自然数 x 组成的集合 S 上取 Mⱼ=Σ[x(N−x)]ʲ。任意自然数 d，d 阶矩阵 (Mᵢ₊ⱼ) 的行列式严格为正当且仅当 d≤|S|，行列从零起算。

[HongzeLi2008PrimeTwoPrimeSquaresExceptionalSet](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/bd63bf04d949bdd0bd945c3ac469d51f857c7aac/lean/Conjectures/Goldbach/HongzeLi2008PrimeTwoPrimeSquaresExceptionalSet.lean#L29-L35)。存在实数 δ>0、C>0，使每个自然数 N≥2 上，不超过 N、模 3 不为 2 且无法写成 p+q₁²+q₂² 的奇自然数至多 C N^(1−δ) 个，p、q₁、q₂ 均为素数。

[LixiangBombieriVinogradov](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/bd63bf04d949bdd0bd945c3ac469d51f857c7aac/lean/Conjectures/EmberEdisonNumberTheory/LixiangBombieriVinogradov.lean#L10-L21) 属于 EmberEdisonNumberTheory。任意实数 A 存在实数 B≥0、C>0。若实数 x≥2、1≤Q≤√x/(log x)^B，对 1≤q≤⌊Q⌋ 求和，每个 q 取 2≤y≤x 和所有与 q 互素的自然数 a 上 |π(y;q,a)−li(y)/φ(q)| 的上确界，总和至多 Cx/(log x)^A。li 从 2 积到 y。

## [灵感] 先分开看反应，再选择合并

[指定剩余类支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/821fd8e137df1e506d9de4772f5e5860aa396eb5/research/problems/goldbach/routes/progressions/tasks/L-goldbach-prescribed-residues-square-root-moduli.json) 在 2026-11-28 提出 L-goldbach-prescribed-residues-square-root-moduli，要求同一批例外模数同时服务所有既约类对，标为 challenge_only。它把各对中的最坏表现放在模数平均之前。Jet 的反射折叠可以消去方向，Lift 在导数可逆时留下两支。我想反过来让两个折法暂时并存，先看它们对每个端点的响应。

[M16](RESULTS.md) 的小实验让反射配对共享端点，在至少两条折法都能接通缺口时，把第一份支撑外、且不在两份输出里的端点拿来比较。若方向随输出身份而来，换掉这些端点就可能失去方向。实际仍有 393 个非平局，全能按机器自己分出的层区分。这个读数限于从共同端点出发的第一处中断。下一步可以倒过来只用中断方向发明层。
