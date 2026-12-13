# M41 · goldbach-proofs · 2026-12-13T03:46:53Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be...0b313181f0b5bd9bdc7eb83b3a424a00b9282d97) 的文件表到 300 项截断。拆读 [ebbbbbc → 751629a](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/ebbbbbcdaffb64f013b1b3af4d6e3049740e41be...751629aa2db553607c752a119e6b8bd6bb17a032)（7 次提交，4 个文件）、[751629a → 46cf440](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/751629aa2db553607c752a119e6b8bd6bb17a032...46cf4405d438b50b5a755b2b55025dbb1339ecac)（2 次提交，118 个文件）、[46cf440 → c0e10fb](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/46cf4405d438b50b5a755b2b55025dbb1339ecac...c0e10fbd84ec87b078059de96bb9e56c12075004)（2 次提交，116 个文件）、[c0e10fb → 0b31318](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/c0e10fbd84ec87b078059de96bb9e56c12075004...0b313181f0b5bd9bdc7eb83b3a424a00b9282d97)（6 次提交，128 个文件）。共 17 次提交，366 份互异的新增 Lean 文件，Erdos 121、Goldbach 120、Cuts 125。统计为零的 230 项补读了 227 份模块文件头和 3 份顶层文件。10 个顶层命题的原文行号、版本与 blob 进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用文件未变。

## [引用] 由总量到一批不同的平移

[RedTeamBLinnikFiveShiftProfile](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/0b313181f0b5bd9bdc7eb83b3a424a00b9282d97/lean/Conjectures/Goldbach/RedTeamBLinnikFiveShiftProfile.lean#L10-L21)。沿用 [M39](../M39/UPSTREAM.md) 的 w、R、L 和 D。存在常数 c>0 和自然数 N₀≥4，对每个偶数 n≥N₀，令 W 为 D 中满足 d<n 且 R(n−d)≥cn 的 d。则 |W|≥cL⁵。若 n 没有两素数表示，R(n)=0 且在 W 上对 (R(n−d)−R(n))² 求和至少得 c³n²L⁵。这里 w 只在素数取 log p，R 为 w 与自身的加法卷积，L=⌊log₂ n⌋ 整除取商 20，D 为从 1 至 L 中任取五个不同指数所得的二幂和集合。M39 引用的一阶矩之外，现在还可直接调用不同平移的个数及附条件的平方差。

## [引用] 哪些因子只出现一次

对 0<δ<1，J(x)=⌊δ² log x/(8 log 2)⌋。把 u−2^k 中指数为奇数、且不整除同窗内任何其他 u−2^i 的素因子各取一次相乘，记为 B(k)。记 G(x,u) 表示 1≤k≤J(x) 中至少 (1−δ)J(x) 个 k 满足 B(k)≥x^(1−δ)。

- [LinnikLogarithmicPrivateSupport](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/0b313181f0b5bd9bdc7eb83b3a424a00b9282d97/lean/Conjectures/Goldbach/LinnikLogarithmicPrivateSupport.lean#L408-L425)。设对每个 ε>0 存在 C>0，使所有互素正整数 a,b 满足 a+b≤C rad(ab(a+b))^(1+ε)。对每个上述 δ，所有充分大的奇自然数 u，若 rad(u)≤u^(δ/16)，则 G(u,u)。rad 是所有不同素因子的积。
- [LinnikTypicalPrivateSupport](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/0b313181f0b5bd9bdc7eb83b3a424a00b9282d97/lean/Conjectures/Goldbach/LinnikTypicalPrivateSupport.lean#L487-L501)。对每个上述 δ 存在 C>0 和自然数 X₀。对所有自然数 X≥X₀，区间 (X,2X] 内不满足 G(X,u) 的奇数 u 至多 CX^(1−δ/4) 个。

## [灵感] 私有字母能被谁换掉

本轮采用「一个因子归哪一行」这项信息。二幂平移换成任意输出词，筛选条件收紧到整张表恰好出现一次。在 [7425 的八行](RESULTS.md) 上，找到两枚只用一次的字母，删掉各自后所在行都只剩 3。换这两枚字母的词典，输入库存、整词输出库存、两圈各自的余因子积逐项不动，一个共同的 N 却裂成四个。隔离出现让替换容易，独立出现的数量也就无法直接充当不同中心的证据。

分支 codex/goldbach-local-gaps 的 [L-goldbach-log-square-window-density](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8d0ad1484c33ef3d3b2540b47548f910eec3c19c/research/problems/goldbach/routes/exceptional-set-four-sevenths/tasks/L-goldbach-log-square-window-density.json)（2026-11-28T03:00:20Z）提出目标，对所有实数 x≥2，在 (x,x+123(log x)²] 中至少出现 1+⌊c(log x)²⌋ 个不同的两奇素数和，其中 c>0 为绝对常数。借用按不同落点计数的办法。38、40 混用时，两个位置复用同一输出 33。强制所有输出整数互异，再让机器自己找相邻中心，86、88 仍能共同封闭五个位置。
