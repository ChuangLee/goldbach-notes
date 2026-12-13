# M39 · goldbach-proofs · 2026-12-13T02:44:49Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/36cc0debf35e2aec2b02c74229cd0bd9ab32472a...a23cd1b733c14b116da0467ee4fd52564c47d06d) 截断到 300 项。第一列合并本身也超过 300 项，沿第二父节点拆开。分段读 [36cc0de → 00cd1e3](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/36cc0debf35e2aec2b02c74229cd0bd9ab32472a...00cd1e3b4b74b60b9b8a1d5d148d8568a40fe6a7)（2 次提交，228 个文件）、[00cd1e3 → ff21042](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/00cd1e3b4b74b60b9b8a1d5d148d8568a40fe6a7...ff21042f0117463e444ad3aa5ad4f8090a28ebee)（2 次提交，86 个文件）、[ff21042 → 6644c37](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ff21042f0117463e444ad3aa5ad4f8090a28ebee...6644c37e589a61f9f02f5b3a68c7b102b5db9c16)（4 次提交，141 个文件）、[6644c37 → 41ef99f](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/6644c37e589a61f9f02f5b3a68c7b102b5db9c16...41ef99f0204e24a8f12c762b0f111ade1c4b8104)（4 次提交，115 个文件）、[41ef99f → a23cd1b](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/41ef99f0204e24a8f12c762b0f111ade1c4b8104...a23cd1b733c14b116da0467ee4fd52564c47d06d)（4 次提交，55 个文件）。16 次提交，625 个互异的新增 Lean 文件。Tfc 378、Goldbach 228、Cuts 17、PrimeCertificates 1、TwinPrimes 1。统计为零的 270 项中 265 个模块补读文件头，其余读顶层原文。11 个顶层命题的 ID、blob、版本及行号进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 与既有引用文件未变。

## [引用] 五个二幂

[RedTeamBLinnikFiveShortFirstMoment](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/a23cd1b733c14b116da0467ee4fd52564c47d06d/lean/Conjectures/Goldbach/RedTeamBLinnikFiveShortFirstMoment.lean#L11-L19)。令 w(p) 在素数上为 log p，其余为零。R(m) 是 p 从 0 到 m 时 w(p)w(m−p) 的和。存在 c>0 和自然数 N₀≥4，对所有偶数 n≥N₀，令 L=⌊log₂ n⌋ 整除取商 20，D 为从 [1,L] 选五个不同指数的二幂和的集合。对 D 中 d<n 累加 R(n−d)，至少为 c n L⁵。

[移植](RESULTS.md)取五项平移的形状，另定七个指数。有限实验把对数权换成二值支撑，把总量拆回每个和的无序计数，保住 21 个读数。原定理的尺度、素性和权重保留在上面的引用中。

## [引用] 固定偶数的两个读数

[FixedEvenRoughFactorMarkerOneSidedBoundaryDebit](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/a23cd1b733c14b116da0467ee4fd52564c47d06d/lean/Conjectures/Goldbach/FixedEvenRoughFactorMarkerOneSidedBoundaryDebit.lean#L4-L30)。取 ν=1663/10000、ρ=(1−ν)/2、β=49999/100000。任给 ε>0，存在自然数 x₀≥2，对所有自然数 x≥x₀ 取 N=2x、L=log x、t(v)=log v/L、I=(x/2,x]。用[上轮固定因子单纯形的同一组 S、Y、a、b](../M38/UPSTREAM.md)。从 n 的不同素因子选 k 个，使所选 t 值之和落在 J 内的选法数记为 C(k,J)。令 W(n)=1−C(1,(−∞,β])+C(2,(ρ,β])−C(3,(−∞,β])。若 I 内没有素数 p 使 N−p 为素数，则在 I 内所有素因子 ℓ 都满足 t(ℓ)≥ν 的 n 上，(a(n)−b(n))W(n) 之和除以 x/(2L)，至多为 −1060188/10⁹+36/10⁵+ε。

[FixedEvenWideTwoSlopeGroupedPowerSaving](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/a23cd1b733c14b116da0467ee4fd52564c47d06d/lean/Conjectures/Goldbach/FixedEvenWideTwoSlopeGroupedPowerSaving.lean#L74-L100)。记 D(Y) 为 (Y,2Y] 内正整数。任给 R≥1，存在 C,δ>0、自然数 x₀≥2，对所有自然数 x≥x₀，置 N=2x、P=x^(1/3)、Q=x^(6641/20000)、T=x^(21/125)、B=x^(3/20)。任取实数 M 满足 x/R≤PM≤Rx。S 为 D(B) 中与 N 互素的素数。任取模长至多 1 的复值函数 g、α、β（三个自然数参数）和 l（两个自然数参数）。

对 a,b∈S、a≠b，取 A=N(b−a)。令 E(a,b) 对以下 q,s,n,m 累加 g(a,b,q) l(b,s) α(a,b,n) β(a,b,m) 乘以指示量之差 1_{qs 整除 bnm−A}−1_{q 整除 bnm−A}/s。q∈D(Q) 且 a 整除 q，s∈D(T) 为与 N 互素的素数且 gcd(qs,bA)=1，n∈D(P) 且最小素因子至少 x^(1/50)，m∈D(M)。则所有上述有序 a,b 上的 |E(a,b)| 之和至多为 CBx^(1−δ)。

## [灵感] 让另一个世界保留被检验的读数

分支 codex/goldbach-dyadic-entropy-floor 的 [L-goldbach-dyadic-tail-entropy-floor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/85f36356108d842bee940f0e354485552ca4e083/research/problems/goldbach/routes/minor-truncation/tasks/L-goldbach-dyadic-tail-entropy-floor.json)（2026-11-28T03:50:05Z）提出检验目标。对充分大自然数 L，在 [0,1] 中使 j=0,…,L−1 上 exp(2πi·2ʲx) 之和的模大于 0.744L 的 x，测度至少为 2^(−0.582L)。该分支用两状态链生成一族高值输入，检验只调阈值会遇到什么。

借用生成替代输入的办法。这里的单步随机重排会破坏原有配对数，故先按完整的 22 个反射位分组，再分别允许和禁止跨模 6 类混合。两者在原来 22 个和上接受所有相同的动作。换一批和，保持安静的地址分别只有 2 个和 1052 个。
