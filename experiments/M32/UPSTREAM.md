# M32 · goldbach-proofs · 2026-12-12T22:49:51Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2...6e19901db9f24497b4ca988433f71cf64c686e4f) 在第 300 个文件处截断。按合并点补读，括号内为提交数与文件数。

- [cfa0398 → 410c493](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2...410c4930b3613d9190450bf4e352d77eee1fe59f)（5，10）
- [410c493 → ace09c9](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/410c4930b3613d9190450bf4e352d77eee1fe59f...ace09c90f7821434a117cf41af38b561e23d0810)（2，107）
- [ace09c9 → e42db61](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ace09c90f7821434a117cf41af38b561e23d0810...e42db615c240581853f961d986e356ce7cc0d911)（2，73）
- [e42db61 → 6e19901](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e42db615c240581853f961d986e356ce7cc0d911...6e19901db9f24497b4ca988433f71cf64c686e4f)（4，135）

合计 13 次提交，325 个新增 Lean 文件。Goldbach 255、EmberEdisonNumberTheory 69、Tfc 1。103 项行数为零，补读文件头。9 个顶层命题按提交 ID 对照原文，其中 5 个在 Goldbach 命名空间。在用引用、ROADMAP、gaps、checkpoint 无修订。精确的命题范围、版本和文件哈希见[账本](../../x/goldbach-proofs.json)。

## [引用] 两种不同的计数

以下 Θ(N) 为 N/(log N)² 乘上所有奇素数 ℓ 的 ∏(1−1/(ℓ−1)²)，再乘上整除 N 的奇素数 ℓ 的 ∏((ℓ−1)/(ℓ−2))。

[RefinedChenCount17693](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/Goldbach/RefinedChenCount17693.lean#L71-L79)。存在自然数 N₀≥4，对每个偶数 N≥N₀，至少 Θ(N)/2000 个不同的素数 p≤N 满足 N=p+r·q，其中 q 为素数，r 为 1 或素数，r^10000≤q^7693。

[PortWangSieveSbbSameBandPairLowerPremise](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/Goldbach/PortWangSieveSbbSameBandPairLowerPremise.lean#L17-L42)。对每个素数 p<N，要求 p 不整除 N，且 N−p 没有小于 N^(9/100) 并与 N 互素的奇素因子。从 N−p 在 [N^(31/200),N^(25/128)) 内的不同素因子中选出两个，按无序对计数。对所有符合要求的 p 求和再除以 Θ(N)。任给 ε>0，存在自然数 N₀，使所有偶数 N≥N₀ 上该量至少为 0.228061287264107−ε。

前一项按 p 去重，第二项保留每个 p 的内部选择。这一区分可以直接用于两个窗口里相同的字和它们各自的出现次数。

## [引用] 其他命题

- [FermatSeventeenthDistinctPrimeEnergy](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/Goldbach/FermatSeventeenthDistinctPrimeEnergy.lean#L328-L338)。对每个实数 ε>0，存在 C>0，使任意自然数 K≥2、(K,2K] 内的任意有限素数集 P 上，两个有序三元组的六项互异且左右十七次幂之和相同的有序组合数至多为 C·K^ε·|P|³。
- [FrontierTwistedMangoldtInteger](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/EmberEdisonNumberTheory/FrontierTwistedMangoldtInteger.lean#L12-L21)。存在绝对常数 K>0，对任意非零自然数 q、模 q 的原始特征 χ、正整数 N 和实数 t，从 ∑_{0≤n≤N} χ(n)Λ(n)exp(−it log n) 中，在 χ=1 时减去 N^(1−it)/(1−it)，其余情形减去 0。所得模长至多为 K√(N+1)·log²(4q(2|t|+(N+2)³+4))。零项沿用 Lean 的实对数约定。[FrontierTwistedMangoldtPrefix](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/EmberEdisonNumberTheory/FrontierTwistedMangoldtPrefix.lean#L15-L16) 给出原模块中定义的 TwistBound K，某个 K>0 存在。
- [OaiDec12B17TrdegGeRationalrank](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/Goldbach/OaiDec12B17TrdegGeRationalrank.lean#L250-L254)。任给素数 p 和有限列 zᵢ∈ℂₚ，若每项范数都严格小于 p^(−1/(p−1))，则 zᵢ 的有理线性秩至多为 ℚ(zᵢ,exp(zᵢ)) 在 ℚ 上的超越次数。
- [OaiDec12B18ExistsDerivationDiscrepancyEq](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/Goldbach/OaiDec12B18ExistsDerivationDiscrepancyEq.lean#L76-L79)。对任意加法同态 f 从 ℂ 到 ℂ，存在 ℚ 上的导子 δ 从 ℂ 到 ℂ，使每个复数 z 都满足 δ(z)−δ(exp z)/exp z=f(z)。
- [FrontierDs6CertificateD2ToD5](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/EmberEdisonNumberTheory/FrontierDs6CertificateD2ToD5.lean#L10-L18) 保留 n=1 至 4 的分片积分区间与 openType 条件下 residual3≤6。[Tf017](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6e19901db9f24497b4ca988433f71cf64c686e4f/lean/Conjectures/Tfc/Tf017.lean#L928-L951) 归到非局部方程，按原文的 admissible、ground 和参数窗口引用平移唯一性。

## [灵感 → 数值] 固定读头，移动窗口

[2026-11-28 支线的稀疏素数集目标](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/abfbf972138b0c5f6c737aa510c6132dbd6580e5/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-thin-prime-reservoir.json) 要求用同一个 B 同时服务所有充分大的 X 和 √X≤H≤X 的窗口。至 X 取 O(log X·log log X) 个素数，在 (X,X+H] 的偶数中，除 O(H/log² X) 个外各有至少 c log log X 个 B 中加数。

我取走的是固定同一批观测位置，再看每种短窗都保留了什么。覆盖所有短窗仍可能丢失整条轨道的连接方式。[M32](RESULTS.md) 固定六个借位读数，调换两处后继。长度 1 至 4 的窗口连各自的重数都没变，315 环和 141 环却接成了 456 环。延长一格才看见哪两个窗口被换掉。
