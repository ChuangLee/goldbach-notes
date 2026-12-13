# M34 · goldbach-proofs · 2026-12-13T00:09:12Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/65aae732c64884360977bd7daf9e4e1ea356ae10...12c5f72fa7f906d8f462c120b66d76db96ab8089) 在第 300 个文件截断。按合并点补读，括号内为提交数与文件数。

- [65aae73 → 01a442b](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/65aae732c64884360977bd7daf9e4e1ea356ae10...01a442b1eac5a47fb29b2d9ad9eed8250915d26b)（8，39）
- [01a442b → 399df3b](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/01a442b1eac5a47fb29b2d9ad9eed8250915d26b...399df3b05dafebf3ca5416b865f05cf5a212daba)（13，16）
- [399df3b → 01a6f1f](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/399df3b05dafebf3ca5416b865f05cf5a212daba...01a6f1fee99a47070e36a221b4b9165f20d03047)（7，9）
- [01a6f1f → 12c5f72](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/01a6f1fee99a47070e36a221b4b9165f20d03047...12c5f72fa7f906d8f462c120b66d76db96ab8089)（8，290）

36 次提交，354 个新增 Lean 文件。Goldbach 251、EmberEdisonNumberTheory 87、Tfc 8、Erdos 8。173 项显示行数为零，补读两个顶层文件和 171 个模块文件头。29 个顶层命题按提交 ID 和原文逐一对应，17 个在 Goldbach 命名空间。版本、哈希和命题范围见[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用文件没有改动。

## [引用] 互补、计数、窗口

[FrontierDualPrimeRatios](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12c5f72fa7f906d8f462c120b66d76db96ab8089/lean/Conjectures/EmberEdisonNumberTheory/FrontierDualPrimeRatios.lean#L10-L14)。每个自然数 N≥3，N 能写成两个素数之和，当且仅当下列两项至少一项成立。

- 存在小于 N、各自与 N 互素的素数 p、q，在 ZMod N 中 p=−q。
- 存在素数 p 使 N=2p。

[SynthLichtman2023TwfGoldbachUpperBound33907](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12c5f72fa7f906d8f462c120b66d76db96ab8089/lean/Conjectures/Goldbach/SynthLichtman2023TwfGoldbachUpperBound33907.lean#L71-L81)。任给 ε>0，存在自然数 N₀≥16，使每个偶数 N≥N₀ 下，区间 [2,N] 内满足 p 和 N−p 均为素数的 p 的个数至多为 (3.3907+ε)·S·N/(log N)²。取 P=max(3,⌊log N⌋)，S 为 2 乘上 [3,P] 内所有素数 ℓ 的 ∏(1−1/(ℓ−1)²)，再乘上该区间内整除 N 的素数 ℓ 的 ∏((ℓ−1)/(ℓ−2))。

[FrontierPrimeProgressionWindow](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12c5f72fa7f906d8f462c120b66d76db96ab8089/lean/Conjectures/EmberEdisonNumberTheory/FrontierPrimeProgressionWindow.lean#L12-L15)。存在 K>0，对每对自然数 q、a 满足 q>0、gcd(a,q)=1 以及每个实数 u≥2，所有 p≤⌊u⌋ 且 p≡a mod q 的素数的 log p 之和与 u/φ(q) 相差至多 K√u·log²(2qu)。

[WorstNumeratorQuadraticMean](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12c5f72fa7f906d8f462c120b66d76db96ab8089/lean/Conjectures/Goldbach/WorstNumeratorQuadraticMean.lean#L15-L15)。令 S(N,x) 为 0≤m<N 上 Λ(m)exp(2πimx) 之和。对每个 η>0，存在自然数 N₀，使所有 N≥max(N₀,2) 以及所有自然数到自然数的函数 a，若对每个素数 q 均有 a(q)<q 且与 q 互素，则在 q≤⌊√N⌋ 且 N≤4q² 的素数上，|S(N,a(q)/q)|² 之和至多为 N^(23/12+η)。

## [灵感 → 数值] 不让周期替端点配对

[2026-11-28 支线修订](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/03d45379f40a8f26981ec3168d9fb2d34ece252d/research/problems/goldbach/routes/minor-truncation/tasks/L-goldbach-wheel-model-log-square-decay.json) 记录了 [#4136](https://github.com/CGandGameEngineLearner/goldbach-proofs/pull/4136) 对旧负线性目标 Q≤−n/312 的反例方向。后续目标在原大弧截断、二进掩膜、模 30 模型下改问是否存在 C>0 和 N≥2，对一切充分大的偶数 n≥N，有 |Q(n)|≤Cn/(log n)²。旧目标未进入本机依赖。

我取走分开处理周期内部和边界的方法。在 [M34](RESULTS.md) 中把两份表对齐到模 16384，若读完整张表，差一个整圈的和也会被读到。只让读头在目标范围里走，然后用 10000 作为对照，记录缩短前后各自能听见的暗拍数。两个条件都保留同样的底层配对动作。
