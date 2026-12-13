# X01 的两世界读数、价格、坐标。散文对照：notes/log.md 的 R11、R12 两条
~ X01 @real = +.42..+.46 | N:2^12..2^22 | src:x/rev/gen/R11/x01.json
~ X01 @world:cheap_65536_0.1_OL4-MLB-WZ3 = -.10..-.12 | src:x/rev/gen/R11/x01.json
~ $gap = real - fake = .50..54 ; M:.31-.34 D:.18-.19 E:.03 T:.02 | src:x/rev/gen/R11/x01.json
~ $Mall,$Dall @fake == @real | tol:D .5%, M 2-4% | src:x/rev/gen/R11/x01all.json
> X01 == ledger(P=(M-D)+2C3+E) :: ledger | why:Kuhn 权系数 1
> $gap == rev:MLB ^ rev:MLB(A_q) | why:I 型钉住的总量在粗糙/非粗糙之间搬运
~ $tau*(th1) @2^14 = 0,.12,.25,.31,.33,.65 | if:th1=.5,.6,.7,.8,.9,1 | src:x/rev/gen/R12/tier_14.json
~ $tau*(th1) < 1 | N:2^12..2^16 | src:x/rev/gen/R12/tier_12.json
~ $cap* @tau=1 = 1.20,1.29 | N:2^12,2^14 | src:x/rev/gen/R12/cap_14.json
> $cap* == law:K8c(1.42) | why:同一条曲线的小 N 端
~ $worldR @leaves = 00000000011 | src:x/rev/gen/R13/sig.json
~ kill $worldR by rev:T1P | tol:4.7x | src:x/rev/gen/R13/sig.json
~ I(.5) ^ T(.5) => X01 @2^14 = +.004 | tol:tau=1 | src:x/rev/gen/R13/twist_14.json
x I(1) => X01 | by:$worldR | tol:sqrt
x T(1) => X01 | by:cap world | tol:sqrt
?7 线性整除读头 -/> X01 at sqrt, 任何 N | by:$worldR 族
?4 $tau*(1) -> 1 as N -> inf
?3 非线性读头（同一整数跨 q 一起动）给 $tau* > 1 | need:[B] M47 在 $worldR 上的区间
+8 读 $tau*(1), $cap* @2^16,2^18 | ev:174
+6 造同时贴 I 行和 T 行的世界，读它要的 cap
