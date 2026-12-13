# 下注与了结。? 行写在实验前，了结行带 was:。il.py score 读这里出校准表
?8 BV(eps=.1) -/> X01 for th1<=1 | smell:rho_S=rho0-.353 eps logN
?6 BV(eps=.03) => X01 needs th1 >= .9
?6 BV(eps=0) => X01 needs th1 in (.75,1) | smell:线性筛 f(s)、F(s) 在 s=2..4
~ BV(eps=.1) -/> X01 for th1<=1 @2^12..2^16 = -.03,-.06,-.10 | src:x/rev/gen/R12/price_16_1.0.json | was:c9789d
~ BV(eps=.03) => X01 at th1* = .82,.90,.955 | N:2^12,2^14,2^16 | src:x/rev/gen/R12/price_16_1.0.json | was:dc9dda
x BV(eps=0) => X01 needs th1 in (.75,1) | by:th1*=.57,.56,.60 | src:x/rev/gen/R12/price_16_1.0.json | was:609144
?6 能量严格下降 -/> 素数对 | smell:局部极小
~ 严格下降到达率 = .22,.19,.15 | N:1e4,1e5,1e6 | src:x/rev/gen/R9/greedy.py | was:a5b24c
?7 G15 :: root
> G15 :: root | why:mu Q^k 1 <= (8/15)^(k/2) 无条件 | was:373451
?5 M46 @R12:world_R_14 < 0 | smell:合读用精确值，等于 tau=0
~ M46 @R12:world_R_14 = [-171.6,-140.2] | src:experiments/M47/r12.json | was:74b248
