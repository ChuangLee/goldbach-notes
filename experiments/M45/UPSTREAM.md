# M45 · goldbach-proofs · 2026-12-13T05:47:34Z

[main 从 85a9a29 到 e10fada](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/85a9a29b827fab41f285e9dacaee17dd3fe9356a...e10fadac02f6852b052000d5c13b105d372491de)，12 次提交，新增 195 份 Lean 文件。Goldbach 90、Erdos 105。65 份统计为零的文件补读一份顶层文件和 64 份模块文件头。七个顶层命题的 ID、版本、blob 和原文行段已入[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和已有引用路径不变。

## [引用] Goldbach

[AlpogeResearchMixedPowerRarity](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Goldbach/AlpogeResearchMixedPowerRarity.lean#L4-L10)。对任意 ε>0，存在自然数 X₀。对每个自然数 X≥X₀，1 到 X 之中，至少有三个不同正整数 a 使 n=a²+b³、b 为正整数且 gcd(a,b)=1 的 n 至多有 X^(1/2+ε) 个。

[FixedEvenShortBilinearThreePrimeModuli](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Goldbach/FixedEvenShortBilinearThreePrimeModuli.lean#L12-L40)。按原文第 12–40 行整条引用。对每个 C>0，存在 K>0、自然数 X≥2，给出绝对值上界 Kx/(log x)^C。取 x≥X、D,Q,U>0、x≤y≤3x/2，i∈{2,3}，j≥1，i+j≤7。令 t(z)=log z/log x，要求

    0.14868 ≤ t(D) ≤ 0.151
    0.500001 ≤ t(DQ) ≤ 0.547
    1/2 − t(D)/2 − 0.00002 ≤ t(U) ≤ 0.435

保留原式任意区间、|wt(e)|≤1、s∈[D,2D) 与 b,c 为素数、s<b<c、t(e)≤0.027、Q≤bce<2Q、(sbce,2x)=1。n∈[U,2U)，e,m∈[1,2x]，x≤mn<y。两组系数分别统计给定半开区间内各因子 t(p)≥0.0676、乘积为 n 和 m 的有序素因子元组。权重乘以模 sbce 的 mn≡2x 指示量减去互素指示量除以 φ(sbce)，求和后取绝对值。

## [引用] Erdos

- [P20](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Erdos/P20.lean#L12-L20)。每个 k≥1 都有正整数 c，使所有 n≥1 的 n 元集族中出现 k 个两两交集相同成员的最小保证规模小于 c^n。
- [P535](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Erdos/P535.lean#L5-L16)。每个 r≥3 都有实数 c>0，使充分大的 N 上，[1,N] 中不含 r 个两两最大公因数相同元素的集合大小至多为 N^(c/log log N)。
- [SmoothTriplesOverlapOrdinaryBound](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Erdos/SmoothTriplesOverlapOrdinaryBound.lean#L6-L14)、[SmoothTriplesOverlapPairInputs](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Erdos/SmoothTriplesOverlapPairInputs.lean#L7-L16) 和 [SmoothTriplesTrianglePrimeTail](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e10fadac02f6852b052000d5c13b105d372491de/lean/Conjectures/Erdos/SmoothTriplesTrianglePrimeTail.lean#L6-L14) 分别引用原式的三点平均绝对值界 3/500、两项和的极限 1/576+1/(49·12)、任意 ε>0 下最终成立的尾部下界 27/2458624−ε。保留原文以实数 X 趋于无穷、N=⌊X⌋−1、各自的 Z 和 x 定义以及求和端点。

## [灵感] 让一次碰撞自己发出下一条指令

[分支的三重和碰撞任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fd6dd286aef038b95a05f4d1b977b6b324bfb69e/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-polynomial-triple-collisions.json)（2026-11-28T04:42:52Z）按有序表示求重数，包含重复和对角项。[稀疏平移分支](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5be7420f56e9662b1a3ed38978eac6f57e361d40/research/change-sets/sparse-binary-shifts.json)（2026-11-25T12:40:21Z）把相邻目标能否共享一组选择单独提出来。

[M45](RESULTS.md) 用混合幂命题的互素条件生成另一块材料。它另加一个奇素数，把底数限在三枚奇数上。稀有度界的计数对象随之改变。借用碰撞任务时保留每个和的整数重数，再把奇重的和一起送回两边。只记总碰撞数会丢掉写入地址。区分实验用完全相同的两个和，分别串行与同时送回。只删 585 的一条请求，串行图完全保留，同时写入产生的分裂消失。
