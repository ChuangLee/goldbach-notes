+ third-identity : [灵感] ATG 里素数只有位与 Frobenius 两种身份；哥猜要第三种（加法的指标），对应 Spec Z×Spec Z 的对角线：指标与位重合 | src:experiments/R68/RESULTS.md | by:A
+ pascal-lambda : [证过] Λ(n)=log gcd_{0<i<n}C(n,i)；指标相加=Pascal 行相乘；I_a·I_{N−a} 的容度为 e^{Λ(a)+Λ(N−a)}（N=60 数值核对）；素性的局部证书在位 n 自身 | src:experiments/R68/RESULTS.md | by:A
+ coproduct-poly : [灵感] P_N(t,s)=Σ t^{Ω(a)}s^{Ω(N−a)} 非负系数、边际无条件已知；哥猜是 c11，Chowla 是 (−1,−1)，加性除数问题在整数点；未知的只有耦合 | src:experiments/R68/RESULTS.md | by:A
+ copula-data : [数值] κ11=𝔖(N)；κ 非秩一（第二奇异值 0.19–0.83），随 N 的小素因子变形；κ11κ22/κ12κ21 在 N 少小素因子时 0.89–1.03 | src:experiments/R68/copula.json | by:A
?45 copula-rough : 改用只数大于 z=N^{1/8} 的素因子的 Ω_z，N=2^20 与 10^6 处 κ 的归一化第二奇异值降到 0.05 以下 | why:κ 的变形来自小素因子把两端粗糙度绑在一起，去掉后两端应近独立 | settle:experiments/R68 下一次运行 copula_z.json | src:experiments/R68/RESULTS.md | by:A
