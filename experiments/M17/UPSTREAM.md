# M17 · goldbach-proofs · 2026-12-12T14:21:23Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/bd63bf04d949bdd0bd945c3ac469d51f857c7aac...71f60b2c55155fe9162057ff40e0cc131f87a3f3) 达到 300 文件上限。沿第一父链补读 [1](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/bd63bf04d949bdd0bd945c3ac469d51f857c7aac...a72d8aa57a6554967db3c0ebcf2396d6d9286229)、[2](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/a72d8aa57a6554967db3c0ebcf2396d6d9286229...e3d9ade8b258b4cafca35cc6bf20ec04e3cda57f)、[3](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e3d9ade8b258b4cafca35cc6bf20ec04e3cda57f...e11807ea1824a2526ed530829fc10c1d92131099)、[4](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e11807ea1824a2526ed530829fc10c1d92131099...d7e1926c93da9f65735ab40717e69f11464c5b71)、[5](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/d7e1926c93da9f65735ab40717e69f11464c5b71...a6f1428c5ef18822fb23fb05fb7274f35ae9afd6)、[6](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/a6f1428c5ef18822fb23fb05fb7274f35ae9afd6...300614bea8c7367aaba6ea98ce1dda32faac574b)、[7](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/300614bea8c7367aaba6ea98ce1dda32faac574b...89ad849965a214f7a22f18fde455c14bb35b711a)、[8](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/89ad849965a214f7a22f18fde455c14bb35b711a...c4de1af80752811a4e556b3f819fbc7d6ea3e8da)、[9](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/c4de1af80752811a4e556b3f819fbc7d6ea3e8da...71f60b2c55155fe9162057ff40e0cc131f87a3f3)，9 段共 46 次提交，84+117+46+90+6+17+8+42+3=413 个不同的新增文件。第 1、8 段缺行数的 83 个文件另行取回。ROADMAP、gaps、checkpoint、此前引用均未变。

Goldbach 228 个文件，EmberEdisonNumberTheory 99 个，Tfc 53 个，Cuts 9 个，Erdos 24 个。共 37 个顶层命题，沿用原命题头全部前提和量词。[版本账本](../../x/goldbach-proofs.json) 收录命题 ID、提交、blob 与行区间。

## [引用] 两个相邻目标和同一支撑上的两种碰撞

[AlpogeProbeMatchedRoughness](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Goldbach/AlpogeProbeMatchedRoughness.lean#L338-L345)。令 R(m) 为 1≤x<m 中 x、m−x 同为素数的 x 数量。存在自然数 N₀，对每个偶数 N≥N₀，令 L=log N，则 N³≤10L⁴ Σ R(m)R(m+2)，求和遍历 [N,2N] 内偶数。这个输入同时看见 M16 读出的两个相邻目标，量词落在整段上。

以下两项各有自己的 N₀。对所有偶数 N≥N₀，取 S={x∈[1,N−1]∩ℕ | x、N−x 同为素数}、L=log N。

- [AlpogeProbePairAdditiveEnergy](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Goldbach/AlpogeProbePairAdditiveEnergy.lean#L12-L20) 给出 L⁷ Σ_{t=0}^{2N} |{x∈S | x≤t 且 t−x∈S}|² ≤ N³。
- [AlpogeProbeQuadraticFibreEnergy](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Goldbach/AlpogeProbeQuadraticFibreEnergy.lean#L18-L28) 取 u(x)=x(N−x)。S⁴ 中 u(a)+u(b)=u(c)+u(d) 的有序四元组数乘 L³ 至多 N²。

[LixiangGoldbachExceptionalSet](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/EmberEdisonNumberTheory/LixiangGoldbachExceptionalSet.lean#L10-L16) 位于 EmberEdisonNumberTheory。每个自然数 A，不超过 N 且大于零的偶数中，无法表示为两个素数之和者的数量在 N→∞ 时为 O(N/(log N)^A)。

[Refute3d2a359aab85a3fdc728e58e](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Cuts/Refute3d2a359aab85a3fdc728e58e.lean#L5-L15) 是 Cuts 的否定项。仍取上述 S、L，记 D(m)=log(m/rad(m))。它否定存在 N₀ 使所有偶数 N≥N₀ 均满足 |{x∈S | log L≤D(x(N−x)+1)}|√L≤|S|。

## [引用] 其他入口

[FouvryIwaniec1992Tau3ApAverage18over34](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Goldbach/FouvryIwaniec1992Tau3ApAverage18over34.lean#L16-L27)。τ₃(n)=Σ_{d|n}τ(d)。对每个实数 A,ε>0 和非零整数 a，存在 C>0，使所有自然数 X≥3、1≤Q≤X^(1/2+1/34−ε) 上，对 q≤Q 且与 |a| 互素的正整数 q，累加 1≤n≤X 中 a mod q 类的 τ₃ 和与全部既约类平均值的差的绝对值，结果至多 CX(log X)^(−A)。

[AlgfPolyPoscoeffEqualDegreeConjecture](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Goldbach/AlgfPolyPoscoeffEqualDegreeConjecture.lean#L5-L12) 属于多项式问题。整系数多项式 f 次数 d≥1，0 到 d 次的系数全部至少为 3，则存在两个同为 d 次、各项系数均至少为 1 的不可约整系数多项式，其和为 f。

[GranvilleTwoCopyMatrixWordBound](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/71f60b2c55155fe9162057ff40e0cc131f87a3f3/lean/Conjectures/Goldbach/GranvilleTwoCopyMatrixWordBound.lean#L72-L89)。取 m,r,T,k 为自然数，k>0。对每个字母 a 固定一个布尔源，任意 T 组 r 个 m 阶复矩阵在两个副本间只从本字母的源写向另一侧。对任意复权重、两个长度 k 的词和固定矩阵下标 i,j，取两词乘积的对应矩阵元，一个乘另一个的共轭，按组加权求和。提升后对四个相同起讫副本组合分别取范数再相加，至多为原加权和的范数。

## [灵感] 让消掉的公共部分成为指令

[三重碰撞支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fd6dd286aef038b95a05f4d1b977b6b324bfb69e/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-polynomial-triple-collisions.json) 于 2026-11-28 提出 L-goldbach-polynomial-triple-collisions。它从有序四元组两侧共享一个指标的情形抽出三元组碰撞，仍保留重指标和对角项。支线标注为 challenge_only。

我移植了「先固定共用部分，再比较余项」。字母带源的两副本方法适合预先给定每一步方向的词。本轮反过来抹掉方向，让冲突决定谁能写入。若新位只靠一条线本身触发，分别给 A、B 再接 C 就能看到变化。实际 A 与 AC、B 与 BC 全场相同。两者共用 C 时，AB 与 ABC 在两个规模分别只差 1、2 个端点。这些差异随后变成新线 D 的端点，见 [M17](RESULTS.md)。
