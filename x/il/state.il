# 全局状态一屏。开工：python3 x/il/il.py boot。改动时整行替换，不追加历史
> G00 <=> all N: P(N) > 0 ; P = (M-L)/2 - W_odd | why:账本律 law:K5 | src:x/rev/laws.jsonl
> 活着的充分条件 == 账本律的钉法 | src:x/rev/final.json
~ 割集 = C1{TSF} C2{HLmu} C3{T1P,ODDc} C4{T1s,W635} C5{T5q,CN3s} C6{OL4,MLB|WZ3} C7{TW3,SPEC} | src:x/rev/final.json
~ 假世界 == L 钉深度(4) x 粗糙奇偶位(2) ; R12:world_R_14 在格外（I 全对，T 响） | src:x/rev/gen/R13/sig.json
> 相线 th1 + th2 = 1 == Huang-Li | src:x/rev/laws.jsonl
~ rev:OL4 <=> C2/M <= 1/2 ; 极限 .4884 ; 真实余量 .035-.054 ; 违例 0 到 2^24 | src:x/rev/gen/R8/target.json
~ rev:MLB : kappa 可达 2.86 , 需 3.39 , 类顶 3.16 | src:x/rev/final.json
~ 靶杀伤常数 < 1.42 , 需常数 1.024 , 切换筛 >= 2 | src:x/rev/gen/R8/target.json
~ X01 @real = +.43 ; @fake = -.10..-.18 ; 差额 M:.33 D:.19 E:.03 T:.02 | src:x/rev/gen/R11/x01.json
~ tau*(th1) = 0,.12,.25,.31,.33,.65 at th1=.5..1 ; cap* = 1.20,1.29 | N:2^14 | src:x/rev/gen/R12/tier_14.json
~ I(.5) ^ T(.5) => X01 at tau=1 : +.004 @2^14 , -.085 @2^12 | src:x/rev/gen/R13/twist_14.json
~ M46 合读 @real > 0 , @靶 < 0 , @R12:world_R_14 < 0 | src:experiments/M47/r12.json
x M46 边际 ^ 三元余数表 => M-D > 0 | by:experiments/M47/silent.z | src:experiments/M47/result.json
~ M46 边际 ^ 邻居读数平方和 <= 5172 => M-D > 0 | N:65536 | src:experiments/M47/machine.py
> 能量读数（平方和） :: rev:SPEC 类 | why:R7 的 II 型算子范数叶读的也是 sum w^2
> G10..G14 :: ledger ; G15 G17 G18 :: root | src:x/kg/coords.jsonl
~ G10 三行 @real 不过：2 的幂破第一二行，小素因子多的 N 破第三行 | src:x/rev/gen/R10/lines.py
~ 迁移图严格下降到达率 = .22,.19,.15 ; 漂移 @E>=3 < 0 , @E=1 = +.57 | src:x/rev/gen/R9/greedy.py
> 无效操作 == LP 对偶证书, 恒等式格搜索, 整批导入上游引理, 固定命名假世界 | src:x/rev/meta.json
> 有效操作 == 解剖最强假世界, 杀伤矩阵, 容差切换, 先预言后跑, 价格 LP | src:x/rev/meta.json
?6 下一个有区分力的对象 = 同时贴 I 行、T 行、能量界的世界 ; 不存在 => G00(N)
?5 能量界 5172 == II 型（大筛）不等式的一个实例 , 可独立估计 | smell:rev:SPEC, R7 的 E2*
?3 [B] 的同拍读数 => rev:MLB 的 kappa 缺口 .53
?2 H1 常数 < 1.024
+8 价格 LP 加能量行 sum (H(w-1))^2 <= E ，读临界 E*(N) 与大筛界的比
+7 tau*(1), cap* @2^16,2^18 | ev:174
+5 [B] X07-X15, G16, G19 进 x/kg/coords.jsonl | ev:175
+4 Codex V4 回执裁决 | src:codex-tasks/V4-mlb-kappa-exchange.md
~ 树 = 202 节点 ; 文献路线缺 = 0 ; 充分条件两世界读数齐 = 1 of 15 | src:x/kg/holes.json
> 假世界两类 : RND（密度对、算术无）, TRF（素数去结构化 eps 集）; 账本世界是第三类 | why:R14 审计
> II17 : nu* in [.1616,.1663] , 有限影子 >= 2^30 | dep:arXiv:2407.14368 | scale:2^30 | why:x/rev/gen/R14/ii.py
~ 树 = 207 节点 ; TRF 世界入树 ; glift 给 G 卡第一批假读数（G14 变号，恒等式破）| src:x/rev/gen/R15/trf_16.json
~ 树 = 218 节点 ; 工具登记 x/kg/instruments.jsonl = 14 件 ; 反射后除数行可见度 = .0003 | src:x/rev/gen/R16/restrict_18.json
~ 发现总账 = 108 条（new 24 , near 24 , ledger 16 , closed 16 , infra 12 , root 10 , dead 6）; 树 = 225 节点 | src:x/kg/findings.jsonl
