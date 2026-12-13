# M43 · goldbach-proofs · 2026-12-13T04:38:09Z

[main 从 1a16db2 到 3735782](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/1a16db21a32b7aa1a34e69c0d162ce2e9a83e60e...37357826428112bc688e649672fd99a3bcadc00e)，10 次提交，新增 7 份 Lean 文件。Erdos 1、Vizing 6，全部顶层原文已读，版本、blob 和命题行号进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint、Goldbach 目录和既有引用路径不变。

## [引用] 覆盖和指定命中

[ThreeBlockProjectionWithProtectedPoints](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/37357826428112bc688e649672fd99a3bcadc00e/lean/Conjectures/Vizing/ThreeBlockProjectionWithProtectedPoints.lean#L3-L25)。有限简单图 G、H，取 W⊆U⊆V(G)，W 内三个互不相交的块 Cᵢ 各有一点 aᵢ。覆盖指相同或相邻。S 的请求为被 S 碰到或被 S 整块覆盖的块，请求数超过 |S| 叫超载。假设 U 中任意至多两点都不能覆盖 W，单点均不超载，每个超载双点集至多碰到一块且避开全部 aᵢ。给 H 的每个 y 一组 Xᵧ⊆U。对每个 y 和每个 w∈W，若 Xᵧ 不覆盖 w，须有 y 的某个邻点 z 满足 w∈X_z。则可给各 y 分配至多 |Xᵧ| 个块标号，aᵢ∈Xᵧ 时必须分配 i，且 H 的每个闭邻域都汇集三个标号。

[RookObstructionToMandatoryTargetHits](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/37357826428112bc688e649672fd99a3bcadc00e/lean/Conjectures/Vizing/RookObstructionToMandatoryTargetHits.lean#L61-L84)。任给有限简单图 G 和 U⊆V(G)，W⊆U 为诱导的 4×4 车图。同一行或列的不同格相邻。若每个不在同一行列的有序对 w,t 都有 b∈U∖W，使 {w,b} 在 W 中恰好漏掉 t，则存在 161 点、支配数 16 的图 H 和总大小 320 的 Xᵧ⊆U，满足同样的邻点补缺条件。按各点容量分配三个标号可以覆盖所有闭邻域。但对任意三个非空 Sᵢ⊆W，如果碰到 Sᵢ 就必须分配 i，则做不到。

[分支 L_goldbach_coverage_0004_0010](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fb89a8000686a1600c3004d9a43cb557e3a62954/lean/PEqualNP/Outside/L_goldbach_coverage_0004_0010.lean#L3-L4)（2026-11-23T15:21:03Z）。每个 4≤n≤10 的偶自然数均有素数 p,q 使 p+q=n。这里允许两端相同。本轮交换只用两个不同位置。

## [灵感] 让补缺更换承担者

借用邻点接手的操作。一次交换可能毁掉一项请求的全部旧见证，允许另一组位置接手。若强行保护原配对，[本轮](RESULTS.md) 的四点交换一开始就会因 9 与 57 拆开而失效。只保护乘积余数 28，它可以改由 35 与 59 承担。拿掉请求的名字后，再让机器尝试只保持失败总数。这一步允许缺口从乘积迁入一个原本无路可走的词。
