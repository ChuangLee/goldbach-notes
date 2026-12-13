# M38 · goldbach-proofs · 2026-12-13T02:10:43Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/317d15d1dc4d3af1ddc25056744a85ffe0efeae8...36cc0debf35e2aec2b02c74229cd0bd9ab32472a) 的文件表在第 300 个文件截断。分段读 [317d15d → e7f3893](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/317d15d1dc4d3af1ddc25056744a85ffe0efeae8...e7f38937924cdc005a59b6ca0b4a2bf9af7e8ed8)（12 次提交，142 个文件）、[e7f3893 → 36cc0de](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e7f38937924cdc005a59b6ca0b4a2bf9af7e8ed8...36cc0debf35e2aec2b02c74229cd0bd9ab32472a)（12 次提交，254 个文件）。24 次提交，396 个互异的新增 Lean 文件。EmberEdisonNumberTheory 93、Erdos 1、Goldbach 83、OddPerfect 1、Tfc 215、Cuts 1、Legendre 1、PlanarJacobian 1。统计为零的 300 个文件里，286 个模块补读文件头，14 个顶层文件取原文。共 18 条顶层引用，按 ID、blob、版本和命题行号加入[账本](../../x/goldbach-proofs.json)。原引用文件、ROADMAP、gaps、checkpoint 未动。

## [引用] Goldbach 的三个新命题

[SquareShiftDensityManyCentres](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/36cc0debf35e2aec2b02c74229cd0bd9ab32472a/lean/Conjectures/Goldbach/SquareShiftDensityManyCentres.lean#L323-L333)。令 H(n)=⌊√⌊√n⌋⌋，S(n) 是 [1,n−1] 内 x 和 n−x 同为素数的 x，T(n) 对 h 从 1 到 H(n) 累加 x 和 x+6h² 同在 S(n) 的 x 的个数。存在实数 c>0、自然数 A>5、X₀≥4，对每个自然数 X≥X₀，在 (X,2X] 至少有 cX 个偶数 n 满足 nH(n)≤(log n)^A T(n)。[上轮的反射稀疏模型](../M37/UPSTREAM.md)允许换掉 S，且只要求任意远处可以找到一个 n。这一条固定素数支撑，量词换成每个充分大尺度中正比例的中心。

[AlpogeResearchTraceLogTail](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/36cc0debf35e2aec2b02c74229cd0bd9ab32472a/lean/Conjectures/Goldbach/AlpogeResearchTraceLogTail.lean#L4-L13)。存在自然数 X₀，对一切自然数 X≥X₀ 和实数 |t|≤X，令 w(p) 为 [0,p) 内 z³≡z+1 (mod p) 的整数解数减 1。对 [24,X] 中 2p>X 的素数 p，累加 w(p) log p cos(t log p)/p。所得和的绝对值乘 √X 至多为 (log X)²。

[FixedEvenReflectedPrimesOnFixedFactorSimplex](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/36cc0debf35e2aec2b02c74229cd0bd9ab32472a/lean/Conjectures/Goldbach/FixedEvenReflectedPrimesOnFixedFactorSimplex.lean#L3-L32)。任给自然数 k≥1、m≥0，δ>0，在 k+1 个实坐标上取区域 S₀，满足每个坐标至少 δ，总和为 1，另有 m 个固定实线性不等式 Av≤c。要求 S₀ 在任意坐标置换下不变。用前 k 坐标参数化，末坐标为 1 减去前 k 项和。令 μ 为在该参数域上对所有 k+1 个坐标之积的倒数积分再除以 (k+1)!。

任给 ε>0，存在自然数 x₀≥2，对一切自然数 x≥x₀，取 N=2x，L=log x，Z=x/(2L)。在 (x/2,x] 取所有无平方因子的 n，要求 n 是 k+1 个互异素数之积，且各因子的 log p/log n 组成的向量在 S₀ 内，得到 I。取

- S 为 2 乘遍所有奇素数 ℓ 的因子 1−1/(ℓ−1)²，再乘遍 N 的奇素因子 ℓ 的因子 (ℓ−1)/(ℓ−2)。
- Y 为小于 ⌈exp(L^(1/10))⌉ 的素数集，C₀ 为其上 (1−1/ℓ)⁻¹ 的乘积。
- N−n 为素数时 a(n)=log(N−n)/S，否则为零。Y 中没有素数整除 N−n 时 b(n)=C₀/S，否则为零。

则 |I|/Z 和 I 上 b 的和除以 Z 各自与 μ 相差至多 ε，I 上 a 的和除以 Z 至多 4μ+ε。

同批 [Refute1faaf91a10bd9fd45b60a2e3](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/36cc0debf35e2aec2b02c74229cd0bd9ab32472a/lean/Conjectures/Cuts/Refute1faaf91a10bd9fd45b60a2e3.lean#L851-L852) 否定复平面有稠密子集使其中两两不同的点之间距离全为有理数。归入 Cuts。

## [灵感] 删除共同项时，后续操作能否保留

分支 codex/goldbach-polynomial-triple-collisions（2026-11-28T04:42:52Z）的 [L-goldbach-polynomial-triple-collisions](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fd6dd286aef038b95a05f4d1b977b6b324bfb69e/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-polynomial-triple-collisions.json) 给出目标。对次数至少三的固定整系数多项式 P 和任意 ε>0，存在 C>0，使每个自然数 M≥2 与任意 A⊆[1,M] 的两组有序三元组满足 P 值和相等的配对数至多 C M^ε |A|³，允许指标重复。它把两个四元组中相同的指标删去，将有重叠的碰撞交给短一阶的问题。

删去共同项在加法相等式里容易移植。对动作，两个状态的当前响应相等，删去相同动作后仍相等，后续响应却可能变化。[M38](RESULTS.md) 的四个状态都含 5、769。保留它们，四个状态能逐个选中。一起拿掉，当前四份响应又相等，原有读法只能分出两组。共同项本身控制了后续能区分多少种状态。
