# M47 · goldbach-proofs · 2026-12-13T06:59:25Z

[main 从 2af586c 到 f25da54](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/2af586ccdbc3ec220e91ebb2d52a1f83cb6bbe0f...f25da54f02efce605c5fbd9f317fc94a02b57108)，4 次提交，新增 2 份 Lean 文件。ROADMAP、gaps、checkpoint 和已有引用路径不变。ID、版本、blob 和命题行段进[账本](../../x/goldbach-proofs.json)。

## [引用] 两条命题

[SierksmaHamiltonianHitsForTwelvePartitions](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f25da54f02efce605c5fbd9f317fc94a02b57108/lean/Conjectures/Goldbach/SierksmaHamiltonianHitsForTwelvePartitions.lean#L2053-L2068) 在 Goldbach 目录，主题为平面点的划分。十个互异点，任意三点不共线，取六个不同点配成三对所得三条直线无公共点。合法划分把它们分成四个非空块，四个凸包有共同点。任取十二个不同的合法划分，存在一个排列，使每个划分都有某一块含这个排列中的相邻两点。

[ThreeHarmonicGroupsExcessMeasure](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/f25da54f02efce605c5fbd9f317fc94a02b57108/lean/Conjectures/LonelyRunner/ThreeHarmonicGroupsExcessMeasure.lean#L489-L504)。自然数 N≥20，p 是大于 N² 的素数，c=⌊2N/5⌋。三组非空有限集 Gⱼ⊆{1,…,p−1}，下标 j=0,1,2，大小之和 N−1−c。若某个 r∈Gⱼ 使 rx 到最近整数的距离至多 1/N+r/(2p)，记为该组在 x 处命中。设 wⱼ 是组 j 在 [0,1) 的命中测度，W 为三项之和。每项小于 1 且 0<W−1<1−2c/N 时，使每个 x∈[0,1) 都有某组 j 在 x+jy 命中的 y∈[0,1) 的测度至多 W−1。

## [灵感] 先选一个动作，让它面对整族改写

[分支的稀疏素数集任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/abfbf972138b0c5f6c737aa510c6132dbd6580e5/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-thin-prime-reservoir.json)（2026-11-28T04:40:00Z）让一个固定的素数集同时服务于多种短窗口。几何命题也把一个排列与多组不同的要求放在一起。M47 先用旧改写选一个二值操作，再让权看见它以后重新安排。所有邻居用同一批 p、同一份权和同一条操作。窗口内覆盖多数目标与逐次抓住任意一次反号是两个问题。[区分实验](RESULTS.md) 让新改写在任意三枚小素数的所有平移上都无声，第四阶操作仍能读到它。
