# M11 · goldbach-proofs · 2026-12-12 10:31:10 UTC

[18 次提交](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/3bc78794b3f70409464444be4bfd0b6457d24cdb...b407742ccdd5f0f4ea0764259069d756c6a34f66)，新增 251 个文件。Goldbach 目录占 132 个，含三项等差数列主文件与 126 个分文件。另五个涉及环、矩阵等主题。ROADMAP、gaps、checkpoint 和旧输入未改。

[引用] [LogarithmicReflectedThreeTermProgression](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b407742ccdd5f0f4ea0764259069d756c6a34f66/lean/Conjectures/Goldbach/LogarithmicReflectedThreeTermProgression.lean)。任意自然数 A，存在实数 C>0、自然数 X₀≥4，对所有自然数 X≥X₀，区间 [X,2X] 上的例外偶数数目乘以 ⌊log₂ X⌋^A 至多为 CX。成功条件是存在自然数 a,d≥1，6 整除 d，d≤⌊log₂ X⌋⁶，N≤9a，2(a+2d)<N，且每个 i=0,1,2 的 a+id 与 N−(a+id) 都是素数。

[引用] [AlgfMatrixNonnegTriangularObstruction](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/b407742ccdd5f0f4ea0764259069d756c6a34f66/lean/Conjectures/Goldbach/AlgfMatrixNonnegTriangularObstruction.lean)。任意整数 a≥3、b≥0，矩阵 [[a,0],[b,5]] 无法写成两个非负整数二阶矩阵之和且各自行列式为素数。

[单点分拆](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/aafd955510eaf69380f0db78cefdcca5bec08d4f/research/notes/goldbach-chowla-single-point-split.md) 和 [H 进小弧分拆](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/98a8685248cf0afde6ed424da0c238e1dba6aca8/research/notes/goldbach-chowla-minor-arc-split.md) 逐级固定接口。本轮借用固定一个尺度、改动局部输入的动作。对同一 N 与 θ₂，保持基准行不变，另加一行限制 Ω=3 的总质量。若只有约束条数起作用，CNT2 与 CNT3 在 T(.2) 前后应相近。直接对照 [族表](families.json) 中两行的排除力与位移。
