# M09 · goldbach-proofs · 2026-12-12 09:31:41 UTC

[主干 25 次提交](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/4b97d51d5d16957f1c5fd4cea13d4da123b6bbf3...ce284ab518d44f29745f0dc209aa01b1562d8581)。新增 80 个文件，其中 Tfc 65 个。Goldbach 名下 15 个中，6 个讨论二元多项式或特征二；整数问题单列。ROADMAP、gaps、checkpoint 和在用输入均未变。

## 直接引用

- [PortAllEvenWeightedCutoffConversion](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ce284ab518d44f29745f0dc209aa01b1562d8581/lean/Conjectures/Goldbach/PortAllEvenWeightedCutoffConversion.lean)。任意实数 b、s，自然数 N 和实函数 f，在 [0,1] 上 0≤f≤s。对 p<N 为素数，权为 log(p) f((N−p)/N)。补数是素数或两不同素数 r<q 之积时的总权，至多为 log(N)s 乘以补数是素数或素数积 r≤q 且 r≤q^b 的 p 数量，再加上补数为不同素数积且 q^b<r 的总权。
- [PortMarkedNestedCharacterErrorBudget](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ce284ab518d44f29745f0dc209aa01b1562d8581/lean/Conjectures/Goldbach/PortMarkedNestedCharacterErrorBudget.lean)。任意有限外层支撑、各层有限内指标集 Iᵢ、实系数 cᵢ 和误差 eᵢ，若各复数项与中心之差的范数均 ≤eᵢ，则两套加权嵌套和之差的范数 ≤∑ᵢ|cᵢ|·#Iᵢ·eᵢ。
- [PortSection4IntegerCertificateMarginCast](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ce284ab518d44f29745f0dc209aa01b1562d8581/lean/Conjectures/Goldbach/PortSection4IntegerCertificateMarginCast.lean)。任意四整数 o,p,c,e 和正自然数 s，若 o−p−c−e>0，则实数 o/s−p/s−c/s−e/s>0。job 41 保留整数平面。可把 8C₁−C₄ 与 16M 分离，跨尺度比较时只更换读出。

## 分支与变异

[周期构造](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/c92ea0cb1f2558903f60e65ceb90e3c0a0beb761/research/ROADMAP.md) 的 h、T、G、S 取原定义。完整周期、c=g/(s−g)、任意 t∈T 时，E[h·1(t|n)]=−cs/(t+1)。只把「用失败样本自身长出的因子来选观察位置」迁到 M08。两次漏读的最大公因子固定，交换乘数与反转源事件顺序分开跑。若反转能补出新窗里同样的失配向量，保留反转机；若主要靠公因子迁移，保留乘数机。见 [实测](RESULTS.md)。

[另一个 sieve-parity 分支](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/2e0e277d9b9dd2765996d97f0dcc4cce140577c3) 本次所见为目录与路线文案，依赖沿用原版本。
