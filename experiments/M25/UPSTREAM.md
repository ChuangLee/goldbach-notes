# M25 · goldbach-proofs · 2026-12-12T18:21:03Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/680ebf45ebb457afe32867228463c8252986ad54...ade9e24b0e488c7f013110afd9c06d465dd0ac69) 共 79 次提交，132 个新增 Lean 文件。Cuts 1、EmberEdisonNumberTheory 61、Erdos 7、Goldbach 60、LonelyRunner 2、Vizing 1。比较中 64 项行数为零，各按文件补读。72 个顶层命题均与提交中的命题名核对，按原条件和量词加入[版本账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 与既有引用文件无改动。

## [引用] 权函数的两个类型

[ef6bd23](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/ef6bd23638a993de36ab0a77a66e75f6ff7390f9) 的命题 ID 是 L-goldbach-liu-pc-abump，类型是 refute。按 [Refute20ef04c3be7558f05db04452](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Cuts/Refute20ef04c3be7558f05db04452.lean#L3-L10) 录入否定式。令 W 从实数映到复数，具紧支撑，拓扑支撑包含于 (0,1)，并满足 `ContDiff ℝ ⊤ W`。记 D(W,y) 为 0 到 y 上 W(u) 与 W(y−u) 共轭的乘积积分。不存在上述 W 使 ‖D(W,1)‖>0。此前账本中没有依赖这一存在式的条目。

[LiuPcAconvolution](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuPcAconvolution.lean#L3-L10)、[LiuPcAshift](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuPcAshift.lean#L3-L10)、[LiuPcAcollapse](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuPcAcollapse.lean#L3-L14) 与 [LiuPcCtruncate](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuPcCtruncate.lean#L3-L16) 使用上述 Small。D 在 y≥2 时为零，正半轴上的移位相关 J 在 y≥1 时为零。对所有正整数 n，按原文记号 H(W,n,n)=−S(n)D(W,1)，B(W,n,n)=R(W,n,n)。[LiuPcArecover](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuPcArecover.lean#L3-L18) 按 Diag → Plus 使用。[LiuPcAextract](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuPcAextract.lean#L3-L9) 对任意 W、自然数 n，从原文限定两端均为素数的加权和 P(W,n) 非零提取 p+q=n 的素数对。

[LiuSmoothAcollapse](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuSmoothAcollapse.lean#L3-L14) 与 [LiuSmoothCfinite](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/LiuSmoothCfinite.lean#L3-L12) 将光滑阶数写成 `(↑(⊤ : ENat) : WithTop ENat)`，单独保存。有限性结论对这一阶数、紧支撑、支撑包含于正半轴的 W，任意 X>0 与正整数 n，给出使 R(W,X,kn) 非零的自然数 k 只有有限多个。上段的否定式保留其原阶数。

## [引用] 两个独立输入

[OaiDec12D01RevMul](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/OaiDec12D01RevMul.lean#L3-L6) 对任意交换环、两个可判等有限指标类型和相反形状的矩阵 A、B，给出 AB 与 BA 的反向特征多项式相同。

[OrigB54CuberootRoughPurePrimeOnesidedReduction](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ade9e24b0e488c7f013110afd9c06d465dd0ac69/lean/Conjectures/Goldbach/OrigB54CuberootRoughPurePrimeOnesidedReduction.lean#L5-L19) 取偶数 N≥8、整数 z≥2、N<(z+1)³，p★ 为大于 z 的最小素数，权 w 处处非负。R 取 [2,N−1] 中没有素因子 ≤z 的数。P₁、P₂ 为其中素数及按重数计恰有两个素因子的数。R 为二者不交并，R 中不超过 N/p★ 的数均为素数。以 G(A,B) 记 A×B 内和为 N 的有序对权乘积之和，则 G(R,R)−2G(R,P₂)≤G(P₁,P₁)。

## [灵感] 观察窗与见证

[零移位支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7c2be8999393f4072a74fa81c1c8a7139f1a88e5/research/strong-goldbach.lean#L2598-L2640)（2026-11-25）在 largePeriodWeightFinite 中先用因子对为每个周期提供见证，再将有限和拆到见证空间。可移植的要点是先保留见证地址，再选择何时合并它们。聚合只保留奇偶时，地址可以成批移动。

M25 用同一段截断卷积作观察窗，再打开正中那一拍的逐地址读数。固定每窗全部奇偶、端点数和中心命中总数，试着清空一整类地址。对另一次读取，分别保留固定中心和由当前状态自选的位置。只有自选位置变动时，才把读数变化归给观察者迁移。见 [M25](RESULTS.md)。
