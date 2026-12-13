# M35 · goldbach-proofs · 2026-12-13T00:44:12Z

[main 从 12c5f72 到 94c7399](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/12c5f72fa7f906d8f462c120b66d76db96ab8089...94c7399a55f6e77f5ddebe084a6f587dbfa8f4a4)。20 次提交，104 个新增文件。Goldbach 11，EmberEdisonNumberTheory 39，Erdos 54。比较中 49 项的行数为零，另读 11 个 Goldbach 文件和 P886 的 38 个模块文件头。14 个顶层命题逐一按原文登记，版本、blob 与命题行号见[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和已有引用文件无改动。

## [引用] 联合观察

[FixedEvenAffineJointSlotConditioningDebit](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/94c7399a55f6e77f5ddebe084a6f587dbfa8f4a4/lean/Conjectures/Goldbach/FixedEvenAffineJointSlotConditioningDebit.lean#L3-L19)。任意非零自然数 p、自然数 n、q ∈ (ℤ/p)ⁿ 和逐点非负实函数 fᵢ(r,s)。令 X=(ℤ/p)²，E 为 X×X 的非空子集。在 E 中均匀取 (a,b)，记 Kᵢ(r,s) 为 a qᵢ+b 落在 (r,s) 的概率，M 为 ∑ᵢ fᵢ(a qᵢ+b) 的均值，B 为 ∑ᵢᵣₛ fᵢ(r,s)/p²。则 B−M ≤ ∑ᵢᵣₛ fᵢ(r,s) max(1/p²−Kᵢ(r,s),0)。若 E=A×X 且 A 非空，则 M=B。

[FixedEvenJointProductOnCommonThresholdGrid](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/94c7399a55f6e77f5ddebe084a6f587dbfa8f4a4/lean/Conjectures/Goldbach/FixedEvenJointProductOnCommonThresholdGrid.lean#L4-L12)。对任意自然数 n、M，S ⊆ Fin n，实数 h>0，S 上非负的 x、y、w 满足每个 xᵢyᵢ≤Mh 时，h ∑_{0≤m<M} ∑_{i∈S, mh<xᵢyᵢ} wᵢ 与 ∑_{i∈S} wᵢxᵢyᵢ 的差在 [0,h∑_{i∈S} wᵢ]。

[FrontierPrimeReciprocalWindow](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/94c7399a55f6e77f5ddebe084a6f587dbfa8f4a4/lean/Conjectures/EmberEdisonNumberTheory/FrontierPrimeReciprocalWindow.lean#L11-L17)。任给实数 0<α<β，Y 沿自然数趋向无穷时，⌊Y^α⌋ < p ≤ ⌊Y^β⌋ 的素数倒数和趋向 log(β/α)。

## [灵感] 固定搭档和条件

[2026-11-28 的支线任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ed50b44a35bb57551104ae7f5f113d3a58020936/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-near-extremal-partner-count.json) 固定原始特征与正偶数，把不同导子上的搭档送到共同模数再去重。其目标是限制扭曲量超过普通量 1/√2 的搭档数。这里取其合并重复搭档的做法。不同动作若对所有单字后缀都失去同一批响应，就先共用一个名字。拼成两个字后，重新询问次序。

联合槽位命题里，让平移项走遍 X 可以抹平偏好。M35 的翻面受当前位置控制，后继选择和状态有关。在[同一副已学出的牌](orders.json)上，给两套支撑相同的列库存，再把两个和的配对数也对齐。这些条件能否同时固定两种次序的联合响应？[交换相邻两张牌](RESULTS.md)后再逐起点比较。
