?65 twist-generic : 窗口 p≈4·10^6：一般乘子 c=−1307/3000 的离散度与置换对照之比在 [0.85,1.15]，而 c=−1（哥猜）不超过对照的 0.55 | why:冒烟窗口 p≈2·10^4 已见 0.66 对 0.23（下注前看过），赌它随 N 保持 | settle:experiments/R65/twist.json 4000000 窗 | src:experiments/R65/twist.py | by:A
?55 twist-height : 离散度只是 β=log(高度)/log N 的函数：p≈4·10^6 处 D(1/100)/D(1/1) 在 [1.0,1.35] | why:小窗在高度 10 起升，β≈0.22；若按 β 缩放，高度 100 在大窗仍贴底 | settle:experiments/R65/twist.json 4000000 窗 | src:experiments/R65/twist.py | by:A
?60 twist-exp : 非主特征上 |ψ(2p,χ)|² 的 方差/均值² 在 p≈4·10^6 处落在 [0.86,0.93]（小窗 0.82，缓升向指数分布的 1） | why:它等于一般乘子的对计数方差，带 1/log 修正 | settle:experiments/R65/twist.json 4000000 窗 chars | src:experiments/R65/twist.py | by:A
?75 lit-weak-model : 已有发表的弱算术模型（开归纳一类）里哥猜为假，或由「无非标准素数的模型」一步推出 | why:Shepherdson 模型的印象 | settle:R65 子代理账本 | src:experiments/R65/twist.py | by:A
?80 lit-no-con : 没有任何发表结果把哥猜与某个一致性命题挂钩，或证明它独立于 IΔ0 以上的理论 | why:哥猜没有生成反例的引擎（R59） | settle:R65 子代理账本 | src:experiments/R65/twist.py | by:A
~ twist-generic : 一般乘子/置换对照 0.78（界外），哥猜/对照 0.40（界内） | was:b2529d | outcome:mixed | src:experiments/R65/twist.json | by:A
~ twist-height : D(1/100)/D(1/1)=1.50；同一高度在三个窗口读数相近，高度律不按 log N 缩放 | was:aa3c11 | outcome:miss | src:experiments/R65/twist.json | by:A
~ twist-exp : 方差/均值² 0.873 | was:b5fbf8 | outcome:hit | src:experiments/R65/twist.json | by:A
~ lit-weak-model : Shepherdson 模型无无穷素元（Berarducci–Otero 1996），无穷偶数不是两素数之和 | was:efff4f | outcome:hit | src:experiments/R65/logic.jsonl | by:A
~ lit-no-con : 检索未得哥猜的独立性结果或一致性等价 | was:bc882a | outcome:hit | src:experiments/R65/logic.jsonl | by:A
+ parity-energy : [证过] N=2p 时 G(N)=(1/φ)Σ(−1)^k|ψ(N,χ_k)|²；反例 ⟺ 奇特征均能量−非主偶特征均能量=2N·N/φ；GRH 下至少 N/log⁴N 个特征参与 | src:experiments/R65/RESULTS.md | by:A
+ twist-family : [数值] 扭曲对计数 G_c 的离散度：高度≤7 约 0.21–0.32（哥猜不特殊），随高度对数上升到 0.55，置换对照 0.65–0.76；单个 |ψ|² 近指数分布 | src:experiments/R65/twist.json | by:A
+ indep-is-adversary : [推过] PA 证不了哥猜 ⟺ 无标记奇偶世界可做成 PA 的模型；哥猜若独立，是第一例不靠强度不靠编码的自然 Π1 独立句；三种反例引擎（覆盖、分解、互反障碍）对 p+q 都不适用 | src:experiments/R65/RESULTS.md | by:A
+ order-line : [二手] 无序 (Z,+,Pr) 在 Dickson 下可判定（Kaplan–Shelah），带序 (N,+,P) 不可判定（BJW；Nieuwveld 2026 无条件），完整哥猜恰需序；开归纳对无穷处的哥猜两边不定 | src:experiments/R65/logic.jsonl | by:A
