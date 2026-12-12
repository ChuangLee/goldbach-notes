# M18 · goldbach-proofs · 2026-12-12T14:49:48Z

[main 比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/71f60b2c55155fe9162057ff40e0cc131f87a3f3...44c0881bd41223e506a4127f347bfa32abb25066) 达到 300 文件上限。沿第一父链补读 [1](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/71f60b2c55155fe9162057ff40e0cc131f87a3f3...918708167b43336d231b74c3d0e84b8111b81981)、[2](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/918708167b43336d231b74c3d0e84b8111b81981...f5a35d822e0bbaf069523903d6cbfab10c2d46c1)、[3](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/f5a35d822e0bbaf069523903d6cbfab10c2d46c1...051fb736ce6a39223c4a5a588897d42881f69bb1)、[4](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/051fb736ce6a39223c4a5a588897d42881f69bb1...14ef292f010b71bfcfad3ec4b4c164996c6555a1)、[5](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/14ef292f010b71bfcfad3ec4b4c164996c6555a1...0d81f0bb0980c7e870f2e2d0524ce6a44c469f1f)、[6](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/0d81f0bb0980c7e870f2e2d0524ce6a44c469f1f...cba55692994fe1309aa5f504abadc4f9c0ffc20e)、[7](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/cba55692994fe1309aa5f504abadc4f9c0ffc20e...db8a7cbad001164a8a79279f70d9e9547681ed1c)、[8](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/db8a7cbad001164a8a79279f70d9e9547681ed1c...44c0881bd41223e506a4127f347bfa32abb25066)，8 段共 28 次提交，17+3+275+3+1+1+133+2=435 个不同的新增文件。第 3 段缺行数的 125 个文件分别取回。ROADMAP、gaps、checkpoint 和已引命题均未修改。

Goldbach 134 个文件，EmberEdisonNumberTheory 264 个，Erdos 17 个，Tfc 15 个，Cuts 与 LonelyRunner 各 2 个，TwinPrimes 1 个。20 个顶层命题按各自的 ID、提交、blob 和行区间写入[版本账本](../../x/goldbach-proofs.json)，沿用原命题及其引用定义的全部条件与量词。

## [引用] 三种稀少的端点

下列三项各自存在自然数 N₀。对所有偶数 N≥N₀，取 S={x∈[1,N−1]∩ℕ | x、N−x 均为素数}、L=log N。

- [AlpogeResearchContactHighModuli](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/Goldbach/AlpogeResearchContactHighModuli.lean#L562-L570)。S 中存在素数 p 和整数 k≥2 使 pᵏ 整除 x−1 且 (pᵏ)³≥N 的 x 至多 N^(5/6)/L 个。
- [AlpogeResearchContactKummerLarge](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/Goldbach/AlpogeResearchContactKummerLarge.lean#L9-L17)。S 中满足 gcd(x−1,N−x+1)²≥N 的 x 个数乘 L，至多 √N 加上所有满足 d²≥N 的 N 的正约数 d 对应的 N/d 之和。
- [AlpogeResearchRothPoorDenominators](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/Goldbach/AlpogeResearchRothPoorDenominators.lean#L648-L657)。S 中存在自然数 a,q 满足 1≤q、q⁴≤N、a≤q、gcd(a,q)=1 且 |xq−aN|≤q 的 x 个数乘 L 至多 √N。

[Refute550fffef46e73dca99b29445](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/Cuts/Refute550fffef46e73dca99b29445.lean#L304-L318) 在 Cuts 中否定了一个对所有充分大偶数的统一断言。原断言要求对每个素数 q 满足 q²≤N≤q⁴、每个模 q 非零多项式 P 满足次数 d 的平方不超过 q，均有 q·|{x∈S | P(x(N−x) mod q)=0}| ≤ 2d|S|+d√(Nq)L。按整个量词串的否定引用。

## [引用] 分布和重叠

[Fkm2015TernaryDivisor12over23And9over17](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/Goldbach/Fkm2015TernaryDivisor12over23And9over17.lean#L17-L53)。τ₃(n)=Σ_{d|n}τ(n/d)。设 E(x;q,a) 是 1≤n≤⌊x⌋ 的 a mod q 类 τ₃ 和与既约类平均值之差的绝对值。对任意 ε,A>0 有正数 C，使所有实数 x≥3、素数 q≤x^(12/23−ε) 及与 q 互素的整数 a 满足 E≤Cx/(q(log x)^A)。另固定任意非零整数 a，对任意 ε,A>0 分别有正数 C，使所有实数 x≥3、1≤Q≤x^(θ−ε) 上，对 q≤Q 且与 a 互素的模数求 E 之和至多 Cx/(log x)^A。只取素数 q 时 θ=9/17，取所有正整数 q 时 θ=11/21。

[GranvilleReciprocalStripMultipleDiscrepancy](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/Goldbach/GranvilleReciprocalStripMultipleDiscrepancy.lean#L3-L18)。对实数 N,Y>0、0≤w≤1、C≥0 和正整数 r,R，J 是从 ⌈Y/r⌉ 到 ⌊2Y/r⌋ 的整数段。h 数出 J 内 N²/(rj) 到最近整数的距离不超过 w/2 的 j，Bₖ 为同一相位的 k 次指数和。若 |h−w·card(J)|≤C(card(J)/(R+1)+Σ_{1≤k≤R}|Bₖ|/k) 且每个 1≤k≤R 均有 |Bₖ|≤C(√k N/√Y+Y√Y/(√k Nr))，则 |h−wY/r|≤(1+C)(1+Y/(r(R+1)))+C²(2N√R/√Y+3Y√Y/(Nr))。

[LixiangBombieriVinogradovZeroDensity](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/44c0881bd41223e506a4127f347bfa32abb25066/lean/Conjectures/EmberEdisonNumberTheory/LixiangBombieriVinogradovZeroDensity.lean#L10-L21) 属于 EmberEdisonNumberTheory。对任意自然数 k，存在 C>0，使所有实数 x≥4、1≤Q≤√x/(log x)^(k+12) 上，正整数 q≤Q 的素数计数误差上确界之和至多 Cx/(log x)^k。对每个 q 取 2≤y≤x、自然数 a 与 q 互素上的 |π(y;q,a)−li(y)/φ(q)| 上确界，li 从 2 积到 y。

## [灵感] 对不同搭档去重

[搭档计数支线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/ed50b44a35bb57551104ae7f5f113d3a58020936/research/problems/goldbach/routes/exceptions/tasks/L-goldbach-near-extremal-partner-count.json) 于 2026-11-28 提出 L-goldbach-near-extremal-partner-count。固定原始特征 α 与正偶数 m，要求在全部正导子上对扭曲奇异级数绝对值超过普通值 1/√2 的原始搭档计数，连例外类一起至多 24 个。支线标注 challenge_only。它把特征移到共同模数再辨认来源，提醒我同一个作用能由不同地址写入。

移植时让每个端点朝两个方向各发一次脉冲。只有在所有输入下同向或反向响应一致的端点才共享一个变量。小实验把二元禁配留下，再单独恢复三元禁配。相同的 82 个变量，两次得到 4,700,434,944 与 50,504,256 个允许词。合并地址后还要保留同时碰撞的条件。见 [M18](RESULTS.md)。
