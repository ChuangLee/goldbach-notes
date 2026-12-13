# M49 · goldbach-proofs · 2026-12-13T07:54:22Z

[main 从 ef86c8c 到 9c0b835](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ef86c8cf0973cda7d79612cc4c2e2555dd69f720...9c0b83560af843770b54e01cfc85b285d2812042)。四次提交，新增两份 TwinPrimes 文件。ROADMAP、gaps、checkpoint、Goldbach 目录与已引文件无改动。[账本](../../x/goldbach-proofs.json) 收录两条顶层命题。

## [引用]

[FqtBezoutUnitsAndProgressionAvg](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9c0b83560af843770b54e01cfc85b285d2812042/lean/Conjectures/TwinPrimes/FqtBezoutUnitsAndProgressionAvg.lean#L894-L920) 合列三项。

- 任意域 K，n≥1，f 为 n 次首一多项式，P 的自然次数小于 n。P 与 f 互素当且仅当 Pa−fb=1 有唯一一对自然次数都小于 n 的多项式解。
- 任意自然数 D,n,r,d,k，有 2^(2n) C(D+3n+1,2n+1) ≤ 2^(D+5n+1)，∑_{j=0}^d C(r+j,j)=C(r+d+1,r+1)，以及在 r+k 元集全部子集 S 上求和的 ∑ C(|S|,k)=2^r C(r+k,k)。
- 有限域 F 有 q 个元素，n≥1，g 首一。取首一不可约 P 的正次幂上的 Λ 值为 deg P，其余为零。所有 n 次首一多项式的 Λ 和为 qⁿ。按模 g 的互素剩余类加总则为 qⁿ−E，其中 E 为 g 的不同首一不可约因子中次数整除 n 的那些因子的次数和，E≤deg g。

[FqtPoleDecoupling](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9c0b83560af843770b54e01cfc85b285d2812042/lean/Conjectures/TwinPrimes/FqtPoleDecoupling.lean#L3-L9)。任意自然数 k，复数 αᵢ 两两不同且非零，复系数 cᵢ，实数 M、C≥0、R>0，∑|cᵢ|≤M。若对每个整数 s≥1 都有 |∑cᵢαᵢˢ|≤CRˢ，则每个 cᵢ≠0 的项满足 |αᵢ|≤R，所有这些幂和的绝对值都至多 MRˢ，特别在 s=1 时至多 MR。

## [灵感] 何时让两边相遇

[codex/goldbach-transference-thresholds 的 mixed-restriction 任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8211aaedb8fd22cca0fdb1b02938b4d8fd94a31b/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-transference-mixed-restriction.json)（2026-11-28T05:30:00Z）让两侧分别选取大于 2 的限制指数，利用倒数之和大于 1/2 的区域。过早把两侧都换成较大的指数会丢掉其中一部分。

可移植的选择是推迟把两侧约成同一份信息。M49 用共享原始行的三份改写测试运算次序。若先合并行只损失分辨率，先在原始行上找共同操作应该覆盖合并后的每一次命中。实际有一对只在合并后命中，另一对只在合并前命中。原因见[同组内的正负抵消和错位](RESULTS.md)。
