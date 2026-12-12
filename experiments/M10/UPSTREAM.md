# M10 · goldbach-proofs · 2026-12-12 10:02:56 UTC

[前段 30 次提交、275 文件](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ce284ab518d44f29745f0dc209aa01b1562d8581...e038c2a56a22d75872a2058f4d60d3cad2c90c18) · [后段 25 次提交、97 文件](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e038c2a56a22d75872a2058f4d60d3cad2c90c18...3bc78794b3f70409464444be4bfd0b6457d24cdb)。合并比较在 300 文件处截断，分段补齐 372 个新文件，Goldbach 路径占 112 个。ROADMAP、gaps、checkpoint 及既有依赖未变。矩阵、环和特征二各按原命题分流。

## 给 [A] 的输入

- [PortCorradiReflectedLiouvilleAllTargets](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3bc78794b3f70409464444be4bfd0b6457d24cdb/lean/Conjectures/Goldbach/PortCorradiReflectedLiouvilleAllTargets.lean) 与 [PortCorradiReflectedMoebiusAllTargets](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3bc78794b3f70409464444be4bfd0b6457d24cdb/lean/Conjectures/Goldbach/PortCorradiReflectedMoebiusAllTargets.lean)。对 f 分别取原文的 λ、μ，任意实数 δ>0，存在自然数 N₀，对所有自然数 N≥N₀，|∑_{0≤n<N} f(n)f(N−n)|≤δN。全体目标，无外层零点条件。可挂到 GCH 的定性分支。GCH 当前的 N/(log N)^(1−ε) 另有速率要求。
- [FixedDiameterClusterPowerExceptions](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3bc78794b3f70409464444be4bfd0b6457d24cdb/lean/Conjectures/Goldbach/FixedDiameterClusterPowerExceptions.lean)。对任意自然数 m≥2，存在自然数 H,B,C>0、d≥2、X₀≥16。对每个自然数 X≥X₀，[X,2X] 上不满足下述性质的偶数个数 E 满足 E^d≤CX^(d−1)。性质为有至少 X/(1+⌊log₂ X⌋)^B 组两两不交的 m 元集合，每组直径 ≤H，每个元素 p 与 N−p 均为素数且 N≤9p、2p<N。
- [RedSparsePrimeBasisMod357](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3bc78794b3f70409464444be4bfd0b6457d24cdb/lean/Conjectures/Goldbach/RedSparsePrimeBasisMod357.lean)。任意自然数 X≥16 和 (X,2X] 内的有限素数集 A，令 E 为 5X≤2N≤7X 且 N 不在 A+A 的偶数个数，则 2304X≤1615|A|²+34560(14+2E)+17280|A|。

## 迁移

[PortWangCorrectionGridOccupationEnumeration](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3bc78794b3f70409464444be4bfd0b6457d24cdb/lean/Conjectures/Goldbach/PortWangCorrectionGridOccupationEnumeration.lean) 的枚举恰好无重复地覆盖秩 3 至 11、长度 5、总和为秩的自然数列表。[PortWangSquarefreeOccupationFactorialCount](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3bc78794b3f70409464444be4bfd0b6457d24cdb/lean/Conjectures/Goldbach/PortWangSquarefreeOccupationFactorialCount.lean) 对任意自然数 N 及平方自由 m，把 m 的素因子按 N 的 31/200、25/128、29/125、29/100 次幂严格上界顺次分五类。类内任意排列再从第 4 类到第 0 类连接，不同列表数为各类大小的阶乘之积。

M10 借用五格占用数。对每个状态，只按训练访问次数选探针预算。与全局固定宽度、加上旧失配向量两两异或的版本分开计分。见 [panel-test](panel-test.json)。

[反射大弧分支](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/aa5cabffb7d3a373e21624f97c8d6b0c61142c7a/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-reflected-major-sharp-floor.json) 提出在 4N/3≤m≤3N/2 偶数带上同时找一致下界与逼近该界的样本。移植第二个动作，直接拿自然窗里同时骗过最多读头的位置，与三路机的首个错位分开保存。观察集中失效与单路失效是否重合。
