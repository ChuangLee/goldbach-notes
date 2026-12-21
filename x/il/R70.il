~ diag-L1 : 三行推出 ψ(2X)−ψ(X)≤X·log4，c=2log2=1.386，不需 thm:A3；c<1.2 未得，Pascal 行到不了 | was:52e267 | outcome:mixed | src:experiments/R70/RESULTS.md | by:A
+ diag-identity : [证过] D_a = 平移 a 格作用于次数<a 的整值多项式 = Ĝ_m 的 a-级数 mod a = Witt 幽灵分量 w_n 对 a_1^n 的 Gauss 同余；已有的对角理论是 Honda；λ-结构缺指标的加法平移 | src:experiments/R70/RESULTS.md | by:A
+ diag-excess : [证过][数值] 对角格 L_A^{(D)}⊂⊕e^{Λ(a)}Z，过剩 ε_D(A)≥0，ΣΛ+ε=log covol；哥猜行集 N≤240 时 ε 在 D*≈2.2–3.5K 归零，此后可除性账本对行间关系失明 | src:experiments/R70/excess.txt | by:A
+ pair-place : [证过][数值 N≤1000] I_a·I_{N−a}≡0 mod a(N−a) ⟺ a、N−a 同素；可除性账本可加，AND 只在乘积位出现；对的对角线是迹为 N 的二次代数族，哥猜是分裂纤维 | src:experiments/R70/diag2.json | by:A
?35 excess-law : 哥猜行集的 D*(A_N)/K 在 N≤1000 的 20 个偶数上全部落在 [2,4] | why:N≤240 七个值为 2.2–3.5，2 进尾巴随 N 缓慢变长 | settle:excess.gp 加 parisizemax 跑到 N=1000 的读数 | src:experiments/R70/excess.txt | by:A
?20 pair-rank : 对的对角张量 𝒫₂ 的行族 {I_a·I_{N−a}} 的对角格 covol 含一项随 r(N) 单调的秩亏 | why:折叠秩 K=π−r(N) 已进入单行版本的行数，乘积位把两条腿绑在同一读数里 | settle:下一轮算 N≤300 的 𝒫₂ Smith 形并对 r(N) 回归 | src:experiments/R70/RESULTS.md | by:A
?2 diag-goldbach-2 : 对角线在本工程内给出通过验收的哥猜证明 | why:三个读数都是恒等改写，D* 之后账本失明，无一条不等式；唯一有机制的入口是二次族的退化 | settle:pair-rank 结算后重估 | src:experiments/R70/RESULTS.md | by:A
+ diag-novelty : [读过] 查新：对角环的四种身份为经典重述；fold-rank 被 goldbach-atg（12-17）先占；乘积位判据属 Dilcher–Stolarsky、Shevelev 一类；对角格过剩未检到前例 | src:x/kg/literature.jsonl | by:A
