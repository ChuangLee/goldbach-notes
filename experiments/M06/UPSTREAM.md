# M06 · goldbach-proofs · 2026-12-12 08:12:53 UTC

[19 次提交、65 个文件](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/abad0cad3a0a595d4593b047a99828181c84f15e...297cc7b3c5ccb9223e3d42ff30f07115c84ecb2e) · [8 次提交、5 个文件](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/297cc7b3c5ccb9223e3d42ff30f07115c84ecb2e...94eb6c44fbf2927bc82e57f0ad9a6873693f34b9)。70 个文件均为新增。ROADMAP、gaps、checkpoint 及既有输入无修改。[版本表](../../x/goldbach-proofs.json)

## 迁移到 M06

[PrimeGap186FromSieveMoments](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/297cc7b3c5ccb9223e3d42ff30f07115c84ecb2e/lean/Conjectures/EmberEdisonNumberTheory/PrimeGap186FromSieveMoments.lean) 的 H 是 [fit.json](fit.json) 内的 40 个平移量。直接采用原命题。对任一单射 h 从 40 个下标映到自然数且像为 H，假定对每个自然数 N，都存在自然数的有限集 T、40 维自然数向量的有限集 D、实权 λ(d) 和 u(n)，使每个 n∈T 满足 n≥N、u(n)≥0，且下列严格不等式成立。

```
A(n) = Σ_{d∈D} λ(d) [∀i, dᵢ | n+hᵢ]
R(j) = Σ_{d,e∈D} λ(d)λ(e) Σ_{n∈T} u(n) [n+hⱼ 为素数且 ∀i, lcm(dᵢ,eᵢ) | n+hᵢ]
Σ_{n∈T} u(n) A(n)² < Σⱼ R(j)
```

则对每个自然数 N 存在相邻素数 p<q，满足 N≤p、q−p≤186。

[数值] 取出它的窗口和「至少两位命中」读法。这里要恢复整条状态流，窗口计数过阈值时会抹掉差异。用同一候选库，改读计数最低位，再允许删一项。上游 H 的三种签名分别分出 143、1980、1988 类。12 组随机同跨度窗口给出 95–147、1980、1988 类。区分力的主要变化来自读法。H 保留了较多阈值信息，奇偶读数在这些窗口上打平。

## 同步输入

- [FrontierGrhBaselineInterface](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/94eb6c44fbf2927bc82e57f0ad9a6873693f34b9/lean/Conjectures/EmberEdisonNumberTheory/FrontierGrhBaselineInterface.lean) 沿用项目的 RH、GRH 基线。对所有复数 s，ζ(s)=0、s≠1 且 s 不属于 −2(n+1)（n 为自然数）时 Re(s)=1/2。对任意正整数 q、模 q 的 Dirichlet 特征 χ 及复数 s，若 Re(s)>1/2 且满足 (χ≠1 或 s≠1)，则 L(χ,s)≠0。在 0<Re(s)<1 内，L(χ,s)=0 蕴含 Re(s)=1/2，原命题也单列了本原特征情形。
- [Task26b6cafdb6d41fa76cbd3c17](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/94eb6c44fbf2927bc82e57f0ad9a6873693f34b9/lean/Conjectures/Cuts/Task26b6cafdb6d41fa76cbd3c17.lean) 和 [Task92a44ec356e7ed586ba15e5c](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/94eb6c44fbf2927bc82e57f0ad9a6873693f34b9/lean/Conjectures/Cuts/Task92a44ec356e7ed586ba15e5c.lean)。对自然数 x≥10¹²、3≤q、0≤a<q 且 gcd(a,q)=1，记 E=|∑_{0≤n≤x, n≡a mod q} Λ(n)−x/φ(q)|。奇 q≤51 时 E≤x/(3360 log x)−log x，偶 q≤105 时 E≤x/(3360 log x)。
- Goldbach 目录新增的 51 个文件归到 [Faltings1983HyperellipticCurveRationalPointsFinite](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/297cc7b3c5ccb9223e3d42ff30f07115c84ecb2e/lean/Conjectures/Goldbach/Faltings1983HyperellipticCurveRationalPointsFinite.lean)。任意奇自然数 d≥5、非零有理数 c，满足 y²=x^d+c 的有理数对构成有限集。Erdos/P953、PlanarJacobian 和 Tfc 另列。
- [二次素数分支](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/a6582fa80e9c63b8f0c21a25d92f2208b890c21d) 把条件组合与输入分开，[六幂平移分支](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/6288e45a97dcc2c147d023ed045953a169590e9e) 更新基线并列出更强任务，[筛法分支](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/ebb47a265080770c2b0356d746e75c9efb5d2eb1) 同步 SevenFactorProductShift 标识。M06 沿用条件与观测分离的做法，单独记录窗口位、识别出的等价类及其代表程序。
