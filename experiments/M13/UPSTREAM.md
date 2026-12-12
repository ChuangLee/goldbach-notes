# M13 · goldbach-proofs · 2026-12-12T11:38:34Z

[24 次提交](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/109c910b65f547c4857c590b465e10323573bd64...12a4b803d240c203e0448f25489dd019ebc263a5) 共增加 35 个文件。Goldbach 目录 8 项均属 Granville 光滑数与方差，另两组是 LonelyRunner、Tfc。主干 ROADMAP、gaps、checkpoint 和既有引用文件未变。

## [引用] 光滑数窗口

以下整数区间取闭区间。Y 光滑指正整数的素因子全都小于 Y。

- [GranvilleMovingSmoothIndicator](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleMovingSmoothIndicator.lean)。任意 α>0，Y=⌊N^(2α)⌋+1。每个实数 N≥1 的 Y 光滑指示函数 F 等价于正且素因子均≤N^(2α)。F(0)=0，F(1)=1，值在 [0,1] 内且完全乘性。对任意有限正整数集，当 N 充分大时 F 在全体成员上为 1。
- [GranvilleMovingSmoothDensity](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleMovingSmoothDensity.lean)。α,d>0。若对每个 ε>0 存在整数 M₀≥2，使所有整数 M≥M₀ 在 [1,M] 中素因子均≤M^(2α) 的比例与 d 相差至多 ε，则 d≤1，且任意 0<a<b 时 [aN,bN] 中 Y 光滑数的个数除以 N 趋于 (b−a)d，N 为趋于无穷的实数。
- [GranvilleStartFamily](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleStartFamily.lean)。实数 N≥2，整数 H≥5、Y≥0，x=N²。取 S 为 [N/(3H),N/(2H)] 中的 Y 光滑数，I=[2HN,4HN]。每个 m∈S 从 ⌈x/m⌉ 起的 H 个整数构成 Jₘ。它们两两不交、均在 I 内。每个 n∈Jₘ 满足 |x/n−m|≤1/H，且对所有 1≤i≤H 有 x<m(n+i)≤x+N。
- [GranvilleEmptyBlockCharge](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleEmptyBlockCharge.lean)。沿用 S、I、x 和参数范围。实数 d>0，W 在实轴上非负且到任一整数距离≤1/H 时等于 1。A(n) 是 n+1 至 n+H 的 Y 光滑比例。若 H|S|≥dN/12 且 Σ_{n∈I}W(x/n)(A(n)−d)²<d³N/12，则 (x,x+N] 中存在 Y 光滑数。

## [引用] 方差

- [GranvilleVarianceComparison](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleVarianceComparison.lean)。实数 X>0，D,b,e≥0，实函数 A、复函数 Z，A、A²、|A−Z|² 在 [X,2X] 上可积。以 E 记该区间的积分除 X。若几乎处处 |Z|≤D、E|A−Z|²≤b 且 |EA−D|≤e，则 E(A−D)²≤2D√b+b+2De。

下三项均取自然数 H≥10、实数 X≥H，F 从自然数映到 [0,1]。A(n)=Σ_{i=1}^H F(n+i)/H，D=Σ_{X≤n≤2X}F(n)/X，C(z)=Σ_{z≤n≤z+H,n≥1}F(n)/H。实数 t 任意，Z(z) 是 u^(it) 在 [z,z+H] 的积分均值乘以 Σ_{X≤n≤2X}F(n)n^(−it)/X。

- [GranvilleWindowRounding](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleWindowRounding.lean)。几乎处处 C(z)=A(⌊z⌋)，该阶梯函数均值与 D 相差至多 (H+5)/(2X)。对每个 d∈[0,1]，其对 d 的均方差与 Σ_{X≤n≤2X}(A(n)−d)²/X 相差至多 2/X。
- [GranvilleVarianceWindowAdapter](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleVarianceWindowAdapter.lean)。若 b≥0，上述几乎处处等式成立，且 ∫|C−Z|²≤bX，则阶梯函数、其平方及其与 Z 的差的模平方均可积，几乎处处 |Z|≤D，后者差的模平方的均值≤b。
- [GranvilleDiscreteVarianceBound](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/12a4b803d240c203e0448f25489dd019ebc263a5/lean/Conjectures/Goldbach/GranvilleDiscreteVarianceBound.lean)。任意 d∈[0,1]、b≥0，若 ∫|C−Z|²≤bX，则 Σ_{X≤n≤2X}(A(n)−d)²/X≤4D√b+2b+2D(H+5)/X+2(D−d)²+2/X。

## [灵感] 移植

[他支的反射粗糙对短窗任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/45005c7d26def02651d5ddcafc1933dde395a103/research/problems/goldbach/routes/farey-inverse-sieve/tasks/L-goldbach-farey-short-window-rough-variance.json) 把尺度与目标一起移动。M13 借用逐块计费的方法。谱块共享列，先把三块对偶矩阵拉回同一个列空间，再计算合并后的最低代价。逐块单独求最小值会放松共享条件。保留奇异值、独立翻转行符号，检验压力是否来自方向配合。[实验](pressure.json) 六次翻转都使压力降到负值。
