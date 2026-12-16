+ X97 把一整套旧测量的失效差变成缺一列的表示，再把极端关系编译成带有共同隐藏状态的工具 | fact:X97-tools.language | src:experiments/X97/RESULTS.md
> X97 : m 个答案且少于 d 问全同，反馈与预选的最优总变差比在首差为 (m/2)^(d−1)，多一问为 m^d/C(d,floor(d/2)) | fact:X97-tools.first | src:experiments/X97/FEEDBACK.md
> X97 : 额外预算 s 固定且 d 充分大，最佳比等于 m^(k−1) 乘 k−1 位零点指示的 d−2 次最佳一致逼近误差 | fact:X97-tools.degree | src:experiments/X97/lift.py
> X97 : 多问一次要达到最佳比，d=3 且 m≥5 需四批，d=5 且 m≥17 需三批，其他两批 | fact:X97-tools.rounds | src:experiments/X97/TWO.md experiments/X97/THREE.md
> X97 : 固定 t 问三元前缀，末答二选一。首差在末答时最优反馈比 2−2^(-t) | fact:X97-tools.stock | src:experiments/X97/CAPACITY.md
> X97 : 二元列清单每轴最少三项，组成 k 维格子最少 2^(k+1)−1 项，达到此值恰要求每轴含目标的删点仿射平面维数至少 k+1 | fact:X97-tools.square | src:experiments/X97/XOR.md
~ X97 : 两份十一行系统的四张重量谱相同，自乘七格对九格。八口置换预选四问为 8/35，反馈为 1 | fact:X97-tools.spectra X97-tools.cycles | src:experiments/X97/xor.json experiments/X97/perm.json
~ X97 : 反射整数全签名单份二元代价均三，自乘七对九，实数四对 25/9。九行表第四问原预期有增益，实际两方全分 | fact:X97-tools.real X97-tools.miss | src:experiments/X97/design.json experiments/X97/tables.json
+ X97 固定三个可选末答，问两两最小重叠是否能同时发生。再把极端关系带回有界重数原件 | fact:X97-tools.stock | src:x/kg/research-X97.md
