# M31 · goldbach-proofs · 2026-12-12T22:30:12Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/18f8c0d0bad10886da8794633dc2b0ddfd14dc32...cfa03980a449f36e3b5eb2f2852dc8280ca39ac2) 截到 300 个文件。按合并点补读，括号内为提交数与文件数。

- [18f8c0d → 4c30c74](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/18f8c0d0bad10886da8794633dc2b0ddfd14dc32...4c30c74f242f249bc362662202547678ec81e5d3)（12，169）
- [4c30c74 → 4f1a438](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/4c30c74f242f249bc362662202547678ec81e5d3...4f1a43811c33351eb14aabc8f57a3dc3d7bc8773)（12，197）
- [4f1a438 → 61be18f](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/4f1a43811c33351eb14aabc8f57a3dc3d7bc8773...61be18f8a39f4c0244651c4d0281e5afa885c468)（13，123）
- [61be18f → e7b16c6](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/61be18f8a39f4c0244651c4d0281e5afa885c468...e7b16c65af5ab60978b49480bd8c6f163c3328ab)（12，146）
- [e7b16c6 → cfa0398](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e7b16c65af5ab60978b49480bd8c6f163c3328ab...cfa03980a449f36e3b5eb2f2852dc8280ca39ac2)（14，126）

合计 63 次提交，761 个新增 Lean 文件。Goldbach 433、EmberEdisonNumberTheory 166、Vizing 124、Erdos 27、Tfc 11。比较中 285 项行数显示为零，按顶层文件、各自的提交补丁和剩余 228 个文件头补读。46 个顶层命题都能与提交的 ID、文件里的 theorem 对应，30 个在 Goldbach 命名空间。精确原文范围见[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 及原有引用文件均无改动。

## [引用] 同一问题的不同量词

[FrontierTwoPrimesFixedPower](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2/lean/Conjectures/EmberEdisonNumberTheory/FrontierTwoPrimesFixedPower.lean#L68-L70)。对每个自然数 k≥1，存在自然数 N₀，使所有自然数 N≥N₀ 都能写成 p+q+mᵏ，p、q 为素数，m 为正整数。

下三项使用自然数 X≥3、[X,2X] 中的偶数 n、素数 p、r、q，要求 n=p+r·q 且 ⌊X/4⌋<r·q≤⌊X/2⌋。

- [FrontierWeakGoldbachEveryA](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2/lean/Conjectures/EmberEdisonNumberTheory/FrontierWeakGoldbachEveryA.lean#L10-L17)。任给实数 a>1、ε>0，存在 C>0，对所有 X，找不到满足 r≤q^(a−1) 的表示的 n 至多有 C·X^ε 个。
- [FrontierWeakGoldbachSemiprimeWindow](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2/lean/Conjectures/EmberEdisonNumberTheory/FrontierWeakGoldbachSemiprimeWindow.lean#L12-L20)。任给实数 0<γ<1/2、θ>γ，存在 C>0，对所有 X，找不到满足 ⌈X^γ⌉≤r<2⌈X^γ⌉ 的表示的 n 至多有 C·X^θ 个。
- [FrontierWeakGoldbachSemiprimeCount](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2/lean/Conjectures/EmberEdisonNumberTheory/FrontierWeakGoldbachSemiprimeCount.lean#L12-L21)。同一 γ、θ 范围内，存在 c,C>0，对所有 X，在后一种 r 窗口中，可用的不同 p 少于 c·X/(log X)³ 的 n 至多有 C·X^θ 个。计数只认 p。

[WeakChenUnrestrictedComplementMass](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2/lean/Conjectures/Goldbach/WeakChenUnrestrictedComplementMass.lean#L56-L67)。任给实数 ε>0，存在自然数 N₀≥4，使每个偶数 N≥N₀ 具有至少 (1233/625−ε)Θ(N) 个不同的素数 p≤N，满足 N=p+r·q，其中 q 为素数，r≤q 且 r 为 1 或素数。这里 Θ(N) 是 N/(log N)² 乘上所有奇素数 ℓ 的 ∏(1−1/(ℓ−1)²)，再乘上整除 N 的奇素数 ℓ 的 ∏((ℓ−1)/(ℓ−2))。

## [引用] 按命题分流

[OaiDec12B19Schanuel](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/cfa03980a449f36e3b5eb2f2852dc8280ca39ac2/lean/Conjectures/Goldbach/OaiDec12B19Schanuel.lean#L13-L17)。任意自然数 n 和在 ℚ 上线性无关的 n 个复数 zᵢ，所有 zᵢ 与 exp(zᵢ) 在 ℂ 中生成的中间域在 ℚ 上的超越次数至少为 n。单列到超越性输入。

## [灵感 → 数值] 保留每个平移上的见证

[2026-11-28 支线目标](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/10aeb5897b9d8eafd2af7e2c3a02515242551a65/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-binary-shift-simultaneous-richness.json) 在 [X,2X) 的偶数上同时看 1≤e≤⌊log₂ X⌋/2 的 n−2ᵉ。目标给每个移位保留 cX/(log X)² 个表示，坏中心共至多 CX^(3/4) 个。它要求逐个平移都有重数。把所有移位上的见证加总会掩盖单个空位。

[M31](RESULTS.md) 从另一头借这件事。把两个移位换成同一配对表在连续两拍的读数。两拍沿用同一个起点，保留每一个见证的拍号。先要两拍全空，再让第二拍换四地址中的一个。保持配对数、端点和动作不变，只换拍号就能切换全空是否可达。这里可迁移的是让不同移位共用未知量，再看缺口能否共存。
