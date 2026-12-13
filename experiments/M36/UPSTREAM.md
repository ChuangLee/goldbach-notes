# M36 · goldbach-proofs · 2026-12-13T01:15:11Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/94c7399a55f6e77f5ddebe084a6f587dbfa8f4a4...62846b34299f6424ccd6f179224a18e1007594ff) 截在第 300 项。按合并点拆读 [94c7399 → 3f8b6f8](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/94c7399a55f6e77f5ddebe084a6f587dbfa8f4a4...3f8b6f895e3df567680aea5b011926fe0c074805)（22 次提交，280 个文件）、[3f8b6f8 → 62846b3](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/3f8b6f895e3df567680aea5b011926fe0c074805...62846b34299f6424ccd6f179224a18e1007594ff)（26 次提交，65 个文件）。48 次提交，345 个互异的新增文件，Goldbach 272、EmberEdisonNumberTheory 71、Tfc 1、Cuts 1。分段后有 188 个文件显示零行，补读顶层原文及对应模块文件头。38 个顶层命题含 Goldbach 31 个，版本、blob 及原命题行号进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用文件未变。

## [引用] 关掉中心，保住另一个和的平均值

[FixedEvenPairedReweightingOffCentreDiscrepancy](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/62846b34299f6424ccd6f179224a18e1007594ff/lean/Conjectures/Goldbach/FixedEvenPairedReweightingOffCentreDiscrepancy.lean#L63-L80)。任给自然数 N、非负实数 L、取值在 [0,L] 的实权重 w，以及自然数有限集 P。每个 p∈P 满足 p>0、2p<N、N≤3p≤2N。每个布尔赋值 x 在 p 与 N−p 中取一端权重加倍，另一端清零，其余位置不动，得到 Wₓ。每对的权重乘积都为零。

任给自然数 M≥4、M≠N 和自然数 R。在 1≤m<M、M≤3m≤2M、m≤R、gcd(m,M)=1 的范围，F(x) 为 Wₓ(m) Wₓ(M−m) 之和。对全部赋值均匀平均，F 的均值等于原 w 下的和。两个赋值只在一个位置可能不同时，F 的差的绝对值至多 16L²。

[移植实验](RESULTS.md)把选择扩到所有目标素数对，允许不同对共用一根控制线。取另一目标 120950，保留上述中段和互素条件。令 R 走到 60013，相关选择的均值比单位权重少 1，走到 60037 又相等。这里放弃了所有前缀都不变，换来整个和上能定点改写的 2048 行。

## [引用] 上界与一个被否定的条件

[Lichtman2023BinaryGoldbachUpperBound3Part3907](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/62846b34299f6424ccd6f179224a18e1007594ff/lean/Conjectures/Goldbach/Lichtman2023BinaryGoldbachUpperBound3Part3907.lean#L5-L16)。存在自然数 A₀≥6，任给偶数 a≥A₀、自然数 P≥3，区间 [2,a−2] 内使 p 与 a−p 都是素数的 p 的个数，至多为 3.3907 × 2 × a/(log a)² 乘上两个积。第一个积是对 [3,P] 的素数 ℓ 乘 1−1/(ℓ−1)²，第二个积是对 [3,a] 中整除 a 的素数 ℓ 乘 (ℓ−1)/(ℓ−2)。这个版本的 P 任取，和 M34 记录的带 ε 版本分列。

[Refutea4aff4bfa70155d52bcc7afa](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/62846b34299f6424ccd6f179224a18e1007594ff/lean/Conjectures/Cuts/Refutea4aff4bfa70155d52bcc7afa.lean#L6-L54) 否定原文件第 6–43 行的整个蕴含命题。前件是所有正模本原特征的临界带零点均在实部 1/2。后件要求存在 B>0 与支撑于 (0.42,0.58) 的紧支撑实函数 w，满足原式的 ContDiff ℝ ⊤、平方积分为 1 和 w(1−x)=w(x)，使一切充分大的偶数 N 都有 (log log N)^(-1/6) ≤ |1+Q(N,w,B)|，Q 取原文定义。[同批的短零点传递](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/62846b34299f6424ccd6f179224a18e1007594ff/lean/Conjectures/Goldbach/FixedEvenShortZerosSignedPrimeRowTransfer.lean#L15-L78) 对同样正则性与归一化的 w 全称量化。文件第 62–74 行指出该阶数给出解析性，条件下 w 消失。账本把传递与存在性分开，旧依赖没有用到这个存在断言。

## [灵感] 先撤去共享位置

[2026-11-28 的支线任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fd6dd286aef038b95a05f4d1b977b6b324bfb69e/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-polynomial-triple-collisions.json) 把四元组碰撞中共享一个指标的部分交给三元组处理，保留八个指标完全分开的情形。M36 让四个响应共用观察位置，同时要求八个素数对编号互异。这样只开一个角就能读出额外的两个和，整块开关时两处抵消。
