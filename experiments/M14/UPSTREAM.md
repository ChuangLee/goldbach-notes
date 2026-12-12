# M14 · goldbach-proofs · 2026-12-12T12:15:17Z

[main 增量](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/12a4b803d240c203e0448f25489dd019ebc263a5...232c7273b0a737b0f353cc5e3df70687fed1cc41) 共 36 次提交，83 个新增文件。按第一父链切四段，分别 34、12、12、25 个文件，首段 6 个计数为零的文件补读文件头，均为 Tfc/Tf036。Goldbach 2 项，其余 Erdős P468、LonelyRunner、Tfc。ROADMAP、gaps、checkpoint、旧依赖均未改动。

## [引用] Granville 素数带

- [GranvillePrimeBandParameters](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/232c7273b0a737b0f353cc5e3df70687fed1cc41/lean/Conjectures/Goldbach/GranvillePrimeBandParameters.lean)。固定实数 α>0、0<a≤b、0<c≤d、Q≥1、T、K 和自然数 R₀。充分大的实数 N 上，任意 aN≤Z≤bN、cN²≤|τ|≤dN²，置 R=⌈N³⌉、Y=⌊exp((log R)^(3/4))⌋、U=⌊min(Z,N^(2α))⌋。有 R≥R₀，2≤Y≤U，log Y≥1，log log U−log log Y≥K，Q≤(log R)^(1/125)，max(T,2)≤|τ|−Z，|τ|+Z≤6R。
- [GranvillePrimeBandDistance](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/232c7273b0a737b0f353cc5e3df70687fed1cc41/lean/Conjectures/Goldbach/GranvillePrimeBandDistance.lean)。自然数 2≤Y≤U，实数 X≥U、Q≥1、τ、B、D，f 从自然数映到复数，在素数上模至多 1，在 P={素数 Y<p≤U} 上等于 p^(iτ)。设 L=log log U−log log Y，|Σ_P 1/p−L|≤D。若对全部整数 1≤q≤Q、模 q 的狄利克雷特征 χ 及 |τ|−X≤|u|≤|τ|+X 有 |Re Σ_P χ(p)p^(iu)/p|≤B，则 Σ_{素数 p≤X}(1−Re(f(p)·conj(χ(p)p^(it))))/p 在上述 q、χ 和 |t|≤X 上的下确界 ≥ L−D−B。

## [灵感] 移植

[另一分支的相容余类任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8211aaedb8fd22cca0fdb1b02938b4d8fd94a31b/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-prime-local-compatible-colors.json) 按目标类选择两侧加数类，要求两密度和统一超过 1。M14 取其逐对相容机制，把数据行拆成两端支撑，允许端点选择随位置变化。这里同一条边的两端共用一根随机轴，线性数据只约束均值。距离定理适合素数带上相位已锁定的输入，双端权重只给质量，移植时保留带内配对，舍去相位条件。小实验固定图和数据，比较先混合再限行与每个样本单独限行的代价，再对调折叠后的行序来区分几何次序和余类标签。
