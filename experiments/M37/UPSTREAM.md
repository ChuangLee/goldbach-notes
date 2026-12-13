# M37 · goldbach-proofs · 2026-12-13T01:46:51Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/62846b34299f6424ccd6f179224a18e1007594ff...317d15d1dc4d3af1ddc25056744a85ffe0efeae8) 的文件表截在 300 项。分段读到 [62846b3 → eff4da8](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/62846b34299f6424ccd6f179224a18e1007594ff...eff4da8aad7e3c213d7880e49802dcc1fbe8ae2b)（19 次提交，53 个文件）、[eff4da8 → e6c4c06](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/eff4da8aad7e3c213d7880e49802dcc1fbe8ae2b...e6c4c0645ed20644acea383619583a3a9429149d)（12 次提交，101 个文件）、[e6c4c06 → 317d15d](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/e6c4c0645ed20644acea383619583a3a9429149d...317d15d1dc4d3af1ddc25056744a85ffe0efeae8)（11 次提交，211 个文件）。42 次提交，365 个互异的新增 Lean 文件。EmberEdisonNumberTheory 205、Goldbach 36、Erdős 56、QuadraticPrimes 1、Tfc 67。对统计为零的 214 项补读文件头，顶层另取命题原文。33 个顶层命题含 Goldbach 18 个，命题 ID、版本、blob 和行号进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用路径不变。

## [引用] 两种不同的稀疏

[FixedEvenGoldbachMultipleIntervalUpperSieve](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/317d15d1dc4d3af1ddc25056744a85ffe0efeae8/lean/Conjectures/Goldbach/FixedEvenGoldbachMultipleIntervalUpperSieve.lean#L1942-L1950)。存在实数 C>0 和自然数 N₀≥2。对自然数 N、j、A、H，若 N≥N₀ 且为偶数，1≤j≤N，N^(9/10)≤H≤N，则 [A,A+H) 内满足 p<jN 且 p、jN−p 同为素数的 p 的个数至多为 C·jN/φ(jN)·H/(log N)²。

[RedReflectedSquareShiftSparseModel](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/317d15d1dc4d3af1ddc25056744a85ffe0efeae8/lean/Conjectures/Goldbach/RedReflectedSquareShiftSparseModel.lean#L186-L196)。任给自然数 X，存在偶数 n≥max(X,4) 及 [1,n−1] 内的奇数集 S，满足 n−S=S 且 n/4≤|S|(log n)²≤2n。取 H=⌊√⌊√n⌋⌋，对 h 从 1 到 H 累加满足 x 和 x+6h² 同在 S 的 x 的个数，得 T。此时 T(log n)⁵<nH。这里的 S 可随 n 选取。

[LinnikPrivateOddPrimeSupport](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/317d15d1dc4d3af1ddc25056744a85ffe0efeae8/lean/Conjectures/Goldbach/LinnikPrivateOddPrimeSupport.lean#L89-L102)。以正互素整数 x,y 上的 ABC 为条件，即对任意 ε>0 存在 C>0 使 x+y≤C·rad(xy(x+y))^(1+ε)。任给整数 J≥1 和实数 δ>0，存在 j₀，对所有自然数 j≥j₀，令 u=(2^(J!)−1)·3^j。则 u>2^J。对每个 1≤k≤J，取 u−2^k 中指数为奇数且不整除其余任何 u−2^i（1≤i≤J，i≠k）的不同素因子，它们的乘积至少为 u^(1−δ)。

## [灵感] 同一份选择跨过所有窗口

分支 codex/goldbach-two-short-windows 的 [L-goldbach-thin-prime-reservoir](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/abfbf972138b0c5f6c737aa510c6132dbd6580e5/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-thin-prime-reservoir.json)（2026-11-28，abfbf97）给出的目标是固定一份素数集 B。存在 C,c>0，对一切充分大的自然数 X，至 X 用掉的元素数至多 C log X log log X。任意自然数 H 满足 √X≤H≤X 时，(X,X+H] 中至多 C H/(log X)² 个偶数缺少 c log log X 个不同的 B 中素数作素数分解的一端。

[本轮移植](RESULTS.md)取它的量词顺序。三点组的平移形状相同，且每组都由某个素数反射同一批和时，让所有组共用一个原点。只给一组时有 12250 种选法，合并 22 组后只剩一种。反过来，在未参与消对的位置造出另一批共用原点的组。仅互换两列就让这批组胜出。共用选择能定位一段人为植入的关系，不能由此判断哪段关系对应消失的配对。
