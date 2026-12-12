# M30 · goldbach-proofs · 2026-12-12T21:28:25Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/5d809f04929b2d45d65bd23c8c3e95396b362b22...18f8c0d0bad10886da8794633dc2b0ddfd14dc32) 到 300 个文件截断。按合并点补读，括号内为提交数与文件数。

- [5d809f0 → f07d322](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/5d809f04929b2d45d65bd23c8c3e95396b362b22...f07d32299594d4613d9a3267f02073617a329386)（8，7）
- [f07d322 → 8227d02](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/f07d32299594d4613d9a3267f02073617a329386...8227d024d156251e74594ac4a53f1c1c9b05d19c)（10，273）
- [8227d02 → b2c1f43](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/8227d024d156251e74594ac4a53f1c1c9b05d19c...b2c1f43953ac5b77155e5510b3a3072526cae67d)（9，19）
- [b2c1f43 → 18f8c0d](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/b2c1f43953ac5b77155e5510b3a3072526cae67d...18f8c0d0bad10886da8794633dc2b0ddfd14dc32)（10，101）

合计 37 次提交，400 个新增 Lean 文件。Goldbach 294、Tfc 6、Erdos 7、EmberEdisonNumberTheory 93。215 个行数为零的项目补读文件头。28 个顶层命题按 ID 对应原文，其中 22 个在 Goldbach 命名空间。版本、路径、内容哈希与完整命题行号见[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用文件未改动。

## [引用] 两个素数加六个二幂

[LinnikSixSubpowerShift](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/LinnikSixSubpowerShift.lean#L4-L4) 给出这条输入。任意实数 ε>0，存在自然数 N₀，对每个偶数 N≥N₀，存在素数 p、q 和六个自然数 aᵢ，使

    N = p + q + (2^(a₁+1) + … + 2^(a₆+1))
    2^(a₁+1) + … + 2^(a₆+1) ≤ N^ε

[原文接线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/LinnikSixSubpowerShift.lean#L5) 用到 [BlueLinnikSubpowerTripleVariance](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/BlueLinnikSubpowerTripleVariance.lean#L4-L14)。取 w(p) 在素数上为 log p，其余为 0。r(L,m) 对 1≤a,b,c≤L 累加 w(m−(2ᵃ+2ᵇ+2ᶜ))，减法用自然数截断。存在实数 0<δ<1 和自然数 N₀≥16，对每个偶数 N≥N₀ 及每个自然数 L 满足 ⌊log₂ N⌋³≤L⁴、L≤⌊log₂ N⌋，有

    ∑_{1≤m≤N, m 奇} (r(L,m) − 2L³)² ≤ (1−δ)·2NL⁶

我想移植的是两边各带三个可移动端点。先保存哪些三元组落在同一处，遇到缺口再把两边的标签配起来。直接取方差会丢掉“换掉哪一个端点会把碰撞拆开”这个读数。

## [引用] 按命题分流

- [FixedEvenTripleRowCapacityAndCuts](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/FixedEvenTripleRowCapacityAndCuts.lean#L29-L49)。F、G、Z 为自然数有限集，F 与 G 不交。h>0，d、e 取值于 h 个标签。容量 c 在 F∪G 上非负，b 在 Z 上非负。令 Cⱼ、Mⱼ 分别为 G 按 d、Z 按 e 分组的容量和。对任意实数 B，存在容量内非负分配 u、v，使 G 与 Z 的每个同名组分配总量相等且 6∑_F u + 4∑_G u = B，当且仅当 0≤B≤6∑_F c + 4∑ⱼ min(Cⱼ,Mⱼ)。选 Mⱼ<Cⱼ 的组取 M，其余取 C，就得到最小割。
- [HeathBrown1986ArtinThreePrimesPrimitiveRoot](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/HeathBrown1986ArtinThreePrimesPrimitiveRoot.lean#L29-L33)。存在一个固定的 a∈{2,3,5}、实数 c>0 和自然数 X₀≥3，使每个自然数 X≥X₀ 下，区间 [2,X] 内满足 a 在 ZMod p 中的乘法阶为 p−1 的素数至少有 cX/(log X)² 个。
- [OaiDec12A13AlgebraicindependentEPi](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/OaiDec12A13AlgebraicindependentEPi.lean#L12-L15) 与 [OaiDec12A15AlgebraicindependentEAddPiEMulPi](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/18f8c0d0bad10886da8794633dc2b0ddfd14dc32/lean/Conjectures/Goldbach/OaiDec12A15AlgebraicindependentEAddPiEMulPi.lean#L44-L47) 分别给出 (e,π) 在 ℚ 上、(e+π,eπ) 在 ℂ 中所有代数数构成的域上代数独立。归入超越性方向。

## [灵感 → 数值] 保留相位要能改变下一步

[2026-11-28 支线的搭档相位任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/523b8f46130fe42b3ef8d23f5e5bda27c1d56670/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-partner-principal-row-phase.json) 要在正偶数 m、原始特征 β、非零模 s 下保留整行复相位。平方自由且与 m 互素的 s 上保留 β(m) 及符号，其余为零。相位能在带符号的求和中参与抵消。

M30 取走其操作顺序。两次观察要有共同拍号。16434 和 16440 同拍读出，给四拍重新命名。把同一个 4153 信号分别接入低位和高位，检验单纯加一条线是否足够。接低位秩仍是 59，接高位升到 60。[下一步](RESULTS.md) 用即将被扔掉的一拍读回全部状态。
