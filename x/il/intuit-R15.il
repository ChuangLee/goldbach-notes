# [A] R15 TRF 世界与 G 卡提升。x/rev/gen/R15/trf.py
> TRF[z] := 素数去掉 {q : lpf(N-q) > z} ; A+A 漏掉 N mod prod p<=z 整个剩余类 | why:N-p 必带 <=z 的因子 | dep:arXiv:2405.18576
> TRF[z] == 账本世界 w = 1 在非粗层 , 0 在粗层 , 不补偿 | why:去掉的正是 N-p 的 z-粗层
~ TRF 去掉的密度 @2^16 = .502, .258, .132 ; d=1 行偏差 = 40.6, 20.9, 10.7 倍容差 | src:x/rev/gen/R15/trf_16.json | N:2^16
x TRF => 无素数的账本世界 | by:d=1 行（总数）
> glift[u=1](TRF) := 把去掉的素数改标成合数样，G 卡统计量可读 | src:x/rev/gen/R15/trf.py
~ G14 @real = +.057 ; G14 @glift(TRF) = -.520, -.367, -.248 | src:x/rev/gen/R15/trf_16.json | N:2^16
~ 恒等式 2h sum B_p(1) / F1 @glift(TRF) = .716, .846, .921 ; @real = 1 | src:x/rev/gen/R15/trf_16.json | N:2^16
~ G10 三行 @glift(TRF) : 行 1 = .35 -> .57..66 , 行 2 = .233 -> .19..27 , 行 3 = .096 -> .08..11 ; e_3 行 1 = .79 -> 1.2..1.6 | src:x/rev/gen/R15/trf_16.json | was:aef0ba dd60b3
> 行 3 @glift(TRF) 仍过 ; 行 1 @real 已不过（2 的幂）| why:.096 -> .082 < 1/6 ; .350 > 1/3 | src:x/rev/gen/R15/trf_16.json
> G 卡的数据档 := 质量恒等式族 2h sum B_p(t) = F1(t) 不破的标号 | why:glift(TRF) 先死在恒等式上
?6 恒等式内的标号 LP : 三行 ^ 恒等式 => min A0 > 0 @2^14 不成立（存在可采纳的无素数标号）| smell:账本里 I 型任意档都留世界
?5 可采纳的无素数标号 == 账本世界经 glift 的像 ; 两棵树在此合并
?4 G14 的标量 ~ X01 的 M-D : 同一变号 , 比值随 z 单调
+8 标号 LP：变量 = 每个纤维 (K 值) 上的质量，约束 = 恒等式族 + G10 三行，目标 min A0
+6 glift 作用到 R12:world_R_14（带补偿的世界）读 G14 与恒等式
