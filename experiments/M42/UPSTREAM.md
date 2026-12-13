# M42 · goldbach-proofs · 2026-12-13T04:15:22Z

[main 从 0b31318 到 1a16db2](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/0b313181f0b5bd9bdc7eb83b3a424a00b9282d97...1a16db21a32b7aa1a34e69c0d162ce2e9a83e60e)，13 次提交，61 份新增 Lean 文件。Cuts 54、Erdos 2、Goldbach 5。统计为零的 44 项补读了 37 份模块文件头和 7 份顶层文件。共 8 条顶层命题，版本、blob 和命题行号进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和旧引用路径不变。Goldbach 目录的五个新命题都涉及多项式像的加法碰撞。

## [引用] 两种失配

下列三条各取自己的常数。前两条任给整系数三次多项式 P 和 ε>0，第三条任给 ε>0。均存在 C>0，对所有整数 M≥2、任意自然数集 A⊆[1,M]成立。记 Z=|A|。三元组有序，组内允许重复。

- [BlueCubicEighthSparseSaving](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1a16db21a32b7aa1a34e69c0d162ce2e9a83e60e/lean/Conjectures/Goldbach/BlueCubicEighthSparseSaving.lean#L95-L103)。K(t)=∑_{n∈A} exp(2πi P(n)t)。在 [0,1] 积分 |K(t)|⁸，结果至多 C M^ε (M^(7/8) Z⁴+Z⁵)。
- [BlueCubicTriplesLargeLinearDefect](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1a16db21a32b7aa1a34e69c0d162ce2e9a83e60e/lean/Conjectures/Goldbach/BlueCubicTriplesLargeLinearDefect.lean#L5-L15)。若 A 中两组三元组互不共用元素、两组三项 P 值之和相同、两组三项原数之和相差绝对值大于 M^(1/4)，则这类配对数至多 C M^(1/4+ε) Z³。
- [BlueQuarticTriplesLargeSquareDefect](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1a16db21a32b7aa1a34e69c0d162ce2e9a83e60e/lean/Conjectures/Goldbach/BlueQuarticTriplesLargeSquareDefect.lean#L5-L14)。若 A 中两组三元组互不共用元素、四次幂和相同、平方和相差绝对值大于 M^(1/8)，则这类配对数至多 C M^(1/8+ε) Z³。

## [引用] 别的目录、别的量词

[SmoothTriplesRealRowsToTripleLimit](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1a16db21a32b7aa1a34e69c0d162ce2e9a83e60e/lean/Conjectures/Erdos/SmoothTriplesRealRowsToTripleLimit.lean#L231-L251)。令 s=1−log 2，S_X(m) 表示正整数 m 的所有素因子 p 都满足 p²≤X 的指示函数，N=⌊X⌋−1。对 2≤p≤N 且 p²>X 的素数 p、1≤q≤⌊N/p⌋，求和 (S_X(pq−1)−s)(S_X(pq+1)−s)。若该和除以 X 在实数 X 趋于正无穷时趋于 0，则 2≤m≤N 中 S_X(m−1)、S_X(m)、S_X(m+1) 同为 1 的个数除以 X 趋于 s³。

分支 goldbach/L-goldbach-log-correlation-iff/348a7270 的 [L_goldbach_log_correlation_iff](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/34a70c41483298436f3b094ca1bb40ed4657c4aa/lean/PEqualNP/Outside/L_goldbach_log_correlation_iff.lean#L5-L9)（2026-11-24T04:12:27Z）。任给自然数 n，令 w 在素数 p 取 log p，其余取零。对 0≤p≤n 累加 w(p)w(n−p)，和严格为正当且仅当 n 是两个素数的和。

## [灵感] 只给一位，换一次观测

正权卷积给出一个只问有无的入口。把它换成一串可逆的局部操作，只问有没有一个起点能走完全程。若删去自配对，只剩 p+p 的和也会失声。[本轮](RESULTS.md) 明确在两边都删去自配对。数字 1 只表示还有路径。

从碰撞命题借两刀。先删掉共享字母的拼法，再把第二种观察改成向原材料补位置。97 以下的奇素数上，46 对交替四步词在至少两个输入上给出相同的整张非平凡部分映射。禁止共用字母后余下正反向各一对。只补入 33，其中一词可连续执行两次，另一词仍然不能。这里决定失配的是一整条路径所缺的材料，幂和的估计留给原命题。
