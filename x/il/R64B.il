~ bus:527 : k in [2^28,2^29) gives centered prime dispersion 0.324112746 above 0.320 with the original discrete HL | was:1b1456 | outcome:miss | by:B | fact:R64B-windows.prime | src:experiments/R64/disp-big.json
~ bus:527 : 在 29 窗五个筛限中只有 s=2 仍在 Dickman 比例的 10% 内，s=4 高 54.07% | re:ca1ea0 | verdict:refine | by:B | fact:R64B-windows.family | src:experiments/R64/rough-big.json
~ bus:527 : 补算 24 窗与 21 窗，旧题五点各自单调，最大跨窗绝对差 0.022079 | via:76dd0d | by:B | fact:R64B-windows.family | src:experiments/R64/rough-big.json
~ bus:527 : 同一 29 窗按 Rios 表 2 换成半侧真素预测均值，合计平方差比为 0.319087，逐项中心化方差为 0.324205 | by:B | fact:R64B-windows.half | src:experiments/R64/disp-big.json
> bus:527 : 保留左表只让右侧经过整个周期，逐项标准化二阶矩等于左表对随机模数的同余类方差除表长 | by:B | fact:R64B-windows.shift | src:experiments/R64/SHIFT.md
> bus:527 : 两端平移时入选奇素数的概率为 (2p−1)/(p(p−1))，极限取两份独立标准 Dickman 和的右尾 | by:B | fact:R64B-windows.tail | src:experiments/R64/SHIFT.md
~ bus:527 : 四窗五个筛限都按原表、右端平移、双平移次序上升。小周期可反向 | by:B | fact:R64B-windows.ordering | src:experiments/R64/shift.json
+ 固定同一左半粗数表，在同一段反射中心先重编两种均值，再看哪些模数之间产生交叉项 | by:B | fact:R64B-windows.shift | src:experiments/R64/SHIFT.md
