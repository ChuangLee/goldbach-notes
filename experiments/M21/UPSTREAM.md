# M21 · goldbach-proofs · 2026-12-12T16:20:23Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/1aec80937fab4f6a4aa71f108698a4b0fa621134...078764876a9e05b38b6a1648131567e2c2b42be5) 共 17 次提交，新增 86 个文件。Goldbach 40、Erdos 3、LonelyRunner 34、Tfc 9。ROADMAP、gaps、checkpoint、已引命题均未修改。11 个顶层命题在[版本账本](../../x/goldbach-proofs.json)按原条件和量词引用，保留 ID、提交、文件版本和行区间。

## [引用] 短区间与两行

[GranvilleUniformLogarithmicallyShortenedSmoothIntervalCount](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/078764876a9e05b38b6a1648131567e2c2b42be5/lean/Conjectures/Goldbach/GranvilleUniformLogarithmicallyShortenedSmoothIntervalCount.lean#L4-L12)。存在 δ>0，对任意 α,ε>0，存在 b>0 和 x₀≥2，使一切实数 x≥x₀ 与 (log x)^(−δ)≤c≤1 满足下界。在 (⌊x⌋,⌊x+c√x⌋] 内，属于 Nat.smoothNumbers(⌊x^α⌋+1) 的自然数至少有 bc√x/(log x)^(log 2+ε) 个。

[SmoothTriplesBinaryRowOffDiagonalEnergy](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/078764876a9e05b38b6a1648131567e2c2b42be5/lean/Conjectures/Erdos/SmoothTriplesBinaryRowOffDiagonalEnergy.lean#L3-L14) 属于 Erdos。对任意非空有限自然数集 I、在 I 上取 0 或 1 的两行 f,g 和实数 s，令 a,b,c 依次为 f−s、g−s、(f−s)(g−s) 在 I 上的均值。令 U 在 0、2 处分别取 s、1−s，其他处取 0。f(i)f(j)U(g(i)+g(j)) 在 I² 的均值为 s(1−s)(s+a)²+(c+sb)²，含对角项。

## [灵感] 保留碰撞的方向

[多项式支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/fd6dd286aef038b95a05f4d1b977b6b324bfb69e/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-polynomial-triple-collisions.json) 于 2026-11-28 提出 L-goldbach-polynomial-triple-collisions，标为 challenge_only。对整系数多项式 P，次数至少 3，对每个 ε>0 寻找 C>0，使每个 M≥2 及 A⊆[1,M] 内两组有序三元组的 P 值之和相等的配对数至多 CM^ε|A|³。允许重复指标。其方法是在两组四元组中抽掉共享项，化成较短碰撞。这里需要每组内求和与次序无关。

M21 的传递表对次序敏感。移植时我只抽取处在相同边界上的共同部分，在两条发生碰撞的三字串内同一切口放回一个新动作。若只由字母重数决定，AB 与 BA 应相等。实际两者交叉读数相差 1，另有 CAA 与 ABC 整表相等。把同一个 A 插到这两条串的末字之前，交叉读数又差 8。双行实验也保留自配，1899 包里 878 的自配使 292 个无序地址对应 583 个有序地址。
