# M28 · goldbach-proofs · 2026-12-12T20:29:36Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/b73e1c43abaeb1531c8934f704a958de594cb6ab...995f73409768ea1663d059c9b367d9a08d2dd89e) 共 31 次提交、152 个新增 Lean 文件。Goldbach 125、EmberEdisonNumberTheory 19、Erdos 5、Cuts 1、Tfc 1、TwinPrimes 1。107 个行数为零的项目按文件补读。21 个顶层命题中有 11 个在 Goldbach 命名空间，逐条按提交 ID、原文和行号录入[版本账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用文件未变。

## [引用] 两个数域版本

[AlpogeExtendedRiemannHypothesis](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/995f73409768ea1663d059c9b367d9a08d2dd89e/lean/Conjectures/Goldbach/AlpogeExtendedRiemannHypothesis.lean#L15-L18) 的对象是任意 `F : Type` 的数域。存在整函数 Z，在 Re s>1 上等于 (s−1)ζ_F(s)，满足对任意复数 s，若 Re s>0 且 Z(s)=0，则 Re s=1/2。

[OaiDec12B05ExtendedRiemannHypothesis](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/995f73409768ea1663d059c9b367d9a08d2dd89e/lean/Conjectures/Goldbach/OaiDec12B05ExtendedRiemannHypothesis.lean#L33-L36) 对任意 `K : Type*` 的数域及任意函数 Z 从复数到复数，若 Z 在 {1} 的补集上复可微，在 Re s>1 上等于 ζ_K(s)，则所有满足 0<Re s<1 且 Z(s)=0 的 s 都有 Re s=1/2。两条各自保留原文中的函数和区域。

## [引用] 小素数开关

[FixedEvenSmallPrimeDivisorPairing](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/995f73409768ea1663d059c9b367d9a08d2dd89e/lean/Conjectures/Goldbach/FixedEvenSmallPrimeDivisorPairing.lean#L3-L18) 取正自然数 n，P 为 n 的素因子的任意有限子集，w 为自然数上的复权。对 p∈P，若 pd 整除 n 且 p 不整除 d，要求 w(pd)=−w(d)。若 p²d 整除 n，要求 w(p²d)=0。记 H 为不被 P 中任何素数整除的 n 的约数集。

- 对任意自然数上的复函数 F，Σ_{d|n} w(d)F(d) 等于 Σ_{h∈H} w(h) Σ_{U⊆P} (−1)^|U| F(h ∏_{p∈U}p)。
- 若 F(1)=1 且 F 完全乘性，上式等于 (Σ_{h∈H} w(h)F(h)) ∏_{p∈P}(1−F(p))。
- 对任意 p∈P 和自然数 D，求 d|n、d≤D 的 w(d) 之和，只须留下 p 不整除 d 且 D<pd 的项。

[Joshi ABC 切片](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/fe443ed2ebf764aa4e5327996667aeac701ecb03) 的 [Task1ee90a51fc18cb9f5c92b41a](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/995f73409768ea1663d059c9b367d9a08d2dd89e/lean/Conjectures/Cuts/Task1ee90a51fc18cb9f5c92b41a.lean#L6-L6) 取正自然数 n。若对 m=n+1 和 m=n 各存在自然数 a 使 a² 整除 m 且 m⁷<a³⁰，则 log(1+n)≤(15/8) log rad(n(n+1))+C，其中实常数 C 对所有这些 n 统一选取。

## [灵感] 同时移动与换字母

[2026-11-28 二进移位支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/10aeb5897b9d8eafd2af7e2c3a02515242551a65/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-binary-shift-simultaneous-richness.json) 的 simultaneous-richness 任务关心同一偶数中心在多个二幂平移下的表示数。这里取它的移位族，沿用同一个禁用端点集，每次只改目标和。在这台机器上要区分“配对多”和“每一位都可单独改写”。可直接看消去后还有多少独立读法。

从 M26 最大的和 16416 减去 2、4、8、16，剔除三本旧配对表里用过的素数。16412 剩 85 对，只能读出 51 个独立方向，16400 剩 92 对，读出 63 个方向。后者刚好能连同常数一起移植整台状态机。见 [M28](RESULTS.md)。
