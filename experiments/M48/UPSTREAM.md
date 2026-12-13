# M48 · goldbach-proofs · 2026-12-13T07:23:11Z

[main 从 f25da54 到 ef86c8c](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/f25da54f02efce605c5fbd9f317fc94a02b57108...ef86c8cf0973cda7d79612cc4c2e2555dd69f720)。七次提交，新增七份 Lean 文件，四个顶层命题和 P517 的三个配套模块。ROADMAP、gaps、checkpoint 和过往引用的文件无变化。命题版本和行段见[账本](../../x/goldbach-proofs.json)。

## [引用]

[Refute1ca849535674179b8548eab1](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ef86c8cf0973cda7d79612cc4c2e2555dd69f720/lean/Conjectures/Cuts/Refute1ca849535674179b8548eab1.lean#L369-L384) 否定下述一致扩张命题。Sidon 表示各对的正差互异，D 为正差集。命题说存在自然数 C>0、j₀，使任意 j≥j₀，取 L=4ʲ、k=⌊2ʲ/(j+1)⌋、H=⌊k²/4⌋，任意 Sidon 集 A⊆[1,L] 若 |A|≤k 且 8∑_{t∈D(A)} max(0,H−t)≤H²，均有 Sidon 集 B⊆(3L,4L] 满足 |B|=k 且 |D(A)∩D(B)|≤Ck。

[P517](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ef86c8cf0973cda7d79612cc4c2e2555dd69f720/lean/Conjectures/Erdos/P517.lean#L567-L578)。自然数列 nₖ 严格递增且 nₖ/(k+1) 趋于无穷，复数列 aₖ 处处非零。若对每个复数 z，∑ aₖ z^{nₖ} 收敛到 f(z)，则每个复数都有无穷多个原像。

Goldbach 目录的两条命题属于平面几何。[SierksmaTenPlanarLabelsFourParts](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ef86c8cf0973cda7d79612cc4c2e2555dd69f720/lean/Conjectures/Goldbach/SierksmaTenPlanarLabelsFourParts.lean#L1959-L1966) 给出任意十个带标号的平面点至少有 36 个划分，每个划分有四个非空块且四个凸包有共同点。

[SierksmaWeightedCrossingsInConvexPosition](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ef86c8cf0973cda7d79612cc4c2e2555dd69f720/lean/Conjectures/Goldbach/SierksmaWeightedCrossingsInConvexPosition.lean#L2125-L2143) 再要求十点互异，无三点共线，用六个不同标号两两连成的三条直线不共点，且每点都在其余点的凸包外。按各划分里所有二元块组成的集合分组。Dₖ 表示恰含 k 个划分的组数，则 18≤D₂+2D₄。

## [灵感] 撤掉对齐方式

[codex/goldbach-periodic-error 的三幂任务](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/04f1bb9362dc6aeef559f3424805566bc311cd18/research/problems/goldbach/routes/minor-truncation/tasks/L-goldbach-linnik-triple-centered-energy.json)（2026-11-28T03:09:24Z）在带权素数加有序三个正二幂的支撑上看中心化二阶矩。M47 对两个世界的读数先按同一个 h 相减再平方，配对本身是一项输入。若分别忘掉 h，M48 的 A、B 有完全相同的单袋读数分布，任意阶单袋矩都相同。给每边保留独自重复同一步的能力，三点读数就能区分它们。C 把失败位置再往前推到生成读数之前。见[本轮实验](RESULTS.md)。
