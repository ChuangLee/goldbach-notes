# 图谱完整性审计 + 文献扫描。机器对象 x/kg/holes.json，脚本 x/rev/gen/R14/holes.py
~ 充分条件 15 张 : 有坐标 15 , 两世界读数齐全 1（X01/G20） | src:x/kg/holes.json
~ G 卡无反例对照 = G01..G06,G08..G11,G17 ; N 卡无对应条件 = N03,N06,N07,N10,N11 | src:x/kg/holes.json
~ 充分条件不在任何条件树 = G02,G03,G04,G06,G10..G15,G20 | src:x/kg/holes.json
> x/ideas 判据 == 双侧统计量 ; x/rev 世界 == 单侧权 ; 二者之间没有提升 | why:G 卡在假世界上的读数全空的原因
> 任何无解世界 -/> G 卡 | by:定理（充分条件） | why:假读数恒为「不过」，有信息的是哪一行破和允许的数据档
~ x/rev 树 = 194 节点 , 开 98 , 开且无可执行谓词 57 | src:x/kg/holes.json
~ 文献路线在树里缺 = Granville 等价式, 函数域, 密度/Schnirelmann, 转移(Green-Tao/Shao), 随机模型, 零点密度, 三元, Kloosterman | src:x/kg/holes.json
> 必要侧（无解 => ?）只有 N 卡 , 无可执行谓词 | src:x/kg/holes.json
> II17 := I(1/2) ^ II(N^eps..N^nu), nu>=.1663 => C^- > 0 | src:x/rev/gen/R14/nodes.jsonl | why:Ford-Maynard 2407.14368 Thm 2.7
~ II17 的门槛 nu* in [.1616,.1663] ; C^-(1/2,0,1/5) = .362 | src:x/rev/gen/R14/nodes.jsonl
> II17 :: new ; rev:SPEC 的 K 区间可从 N^th2..N^.5 换成 N^eps..N^.1663 | why:同为 1_P(N-kl) 的双线性型
> A19 := (1+a) 轴 : a=2 Chen , 1.9 无条件 , 1.4 if WEH(.999) , 1 根 | src:x/rev/gen/R14/nodes.jsonl | why:Li-Liu 2606.05224
> A19 == C2 层小因子上界 r <= N^((a-1)/a) = .474,.286,0 | why:r<=q^(a-1), rq~N
x I(gamma<1) 单独 => G00 | by:Selberg a_n=1+lambda(n) ; Ford-Maynard Thm 2.1 | src:x/rev/gen/R14/nodes.jsonl
> 弱 Goldbach 渐近 => 无 Siegel 零点 ; GRH 已是定理 => 此支闭合 | why:Matomaki-Merikoski 2112.11412, Bhowmik-Grimmelt 2607.27282
?6 II17 @R12:world_R_14 不过（世界在短区间 II 型上响）| smell:T 行残差 4.7-26 倍
?5 价格 LP 加 II 行（m<=N^.1663） => X01 @2^14 | smell:I(.5)^T(.5) 已在边界
?4 a 轴在账本里连续：cap*(a) 随 a 降到 1 单调 , a=1.4 处 cap* < 1.42
+8 读 II17 @real, @R12:world_R_14 ; 价格 LP 加 II 行
+6 给 G 卡定数据档（允许哪些独立输入），再造双侧世界
+5 八条缺的文献路线各进树一个节点（st: n 或 x）
+4 [B] 补 G/N 对照边与条件树归属
