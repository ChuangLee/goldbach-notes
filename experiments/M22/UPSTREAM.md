# M22 · goldbach-proofs · 2026-12-12T16:49:56Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/078764876a9e05b38b6a1648131567e2c2b42be5...1265766b339fe74deddbc3c2d53a7bc9d615ff52) 共 89 次提交，新增 179 个文件。GitHub 比较中 115 项行数显示为零，逐文件补读。Goldbach 11、Erdos 40、EmberEdisonNumberTheory 21、LonelyRunner 14、TwinPrimes 77、Vizing 16。ROADMAP、gaps、checkpoint 和已引命题均未修改。80 个顶层命题按原条件与量词写入[版本账本](../../x/goldbach-proofs.json)，保留 ID、提交、文件版本和行区间。

## [引用] Goldbach 目录的数位配对

[VdpMidpointLinearization](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpMidpointLinearization.lean#L91-L91)。对底 b≥2、k≥2，χ 为模 b^k 的 Dirichlet 特征，置 n=⌊k/2⌋，t=k−n。存在整数 c，χ 本原时 c 与 b 互素。对一切整数 a,u,y，若 au≡1 (mod b^n)，则 χ(a+b^t y)=χ(a) exp(2πi cuy/b^n)。[VdpBAdicInverseDigitStep](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpBAdicInverseDigitStep.lean#L155-L155) 给出按前缀和倒序位拆解逆元相位的输入。

沿用 [VdpPairingStepContraction](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpPairingStepContraction.lean#L197-L197) 的单步收缩和 [VdpDigitPairingMaster](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpDigitPairingMaster.lean#L105-L105)、[Vdp2L2BilinearMaster](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/Vdp2L2BilinearMaster.lean#L109-L109) 的乘积界。每位采用有限概率行 P、Q，矩阵的 (z,d) 项为 √(P(d)Q(z)) exp(2πivdz/b)，v 为整数。逐位二范数上界 ρᵢ≥0，扰动只读前面输入位与当位输出且模长至多 1 时，双线性和的模至多为各 ρᵢ 之积乘两端的加权二范数。[VdpBlockSelection](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpBlockSelection.lean#L46-L46) 与 [VdpFullConductorNonvanishing](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpFullConductorNonvanishing.lean#L409-L409) 的整除筛选、[VdpTopRowL1Identity](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpTopRowL1Identity.lean#L248-L248) 的顶行恒等式和 [VdpTransferOpAsymptotic](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpTransferOpAsymptotic.lean#L306-L306) 的转移算子界各用原文假设。

[VdpFixedDigitSumCor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpFixedDigitSumCor.lean#L1035-L1035) 和 [VdpMissingDigitAndSparseCor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/1265766b339fe74deddbc3c2d53a7bc9d615ff52/lean/Conjectures/Goldbach/VdpMissingDigitAndSparseCor.lean#L379-L379) 均取 k≥4，最低位固定为 a₀，整数移位 h₀ 满足 gcd(|a₀+h₀|,b)=1，χ 为模 b^k 的本原特征。对下列 E⊆[0,b^k) 中的整数，χ(x+h₀) 的共轭求和模长至多 C(b^k)^(−η)|E|。

- 对 b≥2 和 0<ε<(b−1)/2，存在 C,η>0，对所有符合上述条件的输入及 εk≤m≤(b−1−ε)k 的整数 m，取 E 为数位和为 m 的集合。
- 对 b≥3 和包含两数位之差与 b 互素的数位集 A，存在 C,η>0，对所有符合上述条件的输入，取 E 为其余 k−1 位都在 A 内的集合。

## [灵感] 分开共用的地址

[数位支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/52f90824023dd97ed822f9046edc61b6e69fe73f) 记录 ChenCubicResidueSummands 的来源标记。[比值支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/6302acf7f4e445f34b48a74b56eb924b5ef3d040/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-near-extremal-reduced-conductor.json) 于 2026-11-28 提出 L-goldbach-near-extremal-reduced-conductor。它在排除五项整除例外后，按缩减导子定位超过 1/√2 的集中区，依赖 L-goldbach-sharp-singular-series-ratios。可借用的是将例外位置本身变成下一步输入。

M22 借数位配对的依赖顺序，把共用地址和读入方向拆开试。两次配对共用同一行，各自挑地址，沿原方向读，三元组集合保持原样。再反过来读两对的端点，两包都恰好换掉同一个三元组。方向在这里留下了独立信号。见 [M22](RESULTS.md)。
