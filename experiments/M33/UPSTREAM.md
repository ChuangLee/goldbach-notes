# M33 · goldbach-proofs · 2026-12-12T23:19:20Z

[main 6e19901 → 65aae73](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/6e19901db9f24497b4ca988433f71cf64c686e4f...65aae732c64884360977bd7daf9e4e1ea356ae10)。九次提交，99 个新增 Lean 文件。Goldbach 70、EmberEdisonNumberTheory 23、Tfc 6。五个顶层命题逐项对应提交 ID 和原文。ROADMAP、gaps、checkpoint 及已用引用文件没有修订。[账本](../../x/goldbach-proofs.json) 保留精确行号、提交和内容哈希。

## [引用] 标记同一个差里的两个因子

[PortWangSieveS8S10PairMarkLowerBounds](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/65aae732c64884360977bd7daf9e4e1ea356ae10/lean/Conjectures/Goldbach/PortWangSieveS8S10PairMarkLowerBounds.lean#L14-L52)。H(N) 为 N/(log N)² 乘上全体奇素数 ℓ 的 ∏(1−1/(ℓ−1)²)，再乘上整除 N 的奇素数 ℓ 的 ∏((ℓ−1)/(ℓ−2))。取素数 p<N 且 p 不整除 N。置 m=N−p，要求 m 没有小于 N^(9/100) 且与 N 互素的奇素因子。

A、B、C 是 m 的不同素因子按范围分出的三个集合。依次使用下面四个端点，相邻区间左闭右开。

    N^(9/100)   N^(31/200)   N^(25/128)   N^(29/125)

以下三种权各自对满足条件的 p 求和，再除以 H(N)。每一行都给出 a，使任意 ε>0 均存在自然数 N₀，所有偶数 N≥N₀ 上的归一化结果至少为 a−ε。

| 权 | a |
|---|---|
| 从 A 取两个不同元素的无序选法数 | 872214265541087/500000000000000 + 1103947732167/62500000000000 |
| B × A 的元素数 | 1382621979308897/1000000000000000 + 5986965065431/1000000000000000 |
| C × A 的元素数 | 178112306973303/250000000000000 |

## [引用] 例外集及其他输入

- [FrontierClassicalExceptionTransfer](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/65aae732c64884360977bd7daf9e4e1ea356ae10/lean/Conjectures/EmberEdisonNumberTheory/FrontierClassicalExceptionTransfer.lean#L11-L20)。给定实数 t≥0。假定每个 θ>t 都有一个常数 C>0，使每个自然数 X≥3 在 [X,2X] 中的[二素数和例外偶数](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/65aae732c64884360977bd7daf9e4e1ea356ae10/lean/Conjectures/Cuts/Taskd7633dd858178f9bdbc49612.lean#L69-L70)至多有 C·X^θ 个。则每个 θ>t 都有一个常数 C′>0，使每个自然数 X≥1 在 [4,X] 中的例外偶数至多有 C′·X^θ 个。
- [FrontierDs4CertificateSoundness](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/65aae732c64884360977bd7daf9e4e1ea356ae10/lean/Conjectures/EmberEdisonNumberTheory/FrontierDs4CertificateSoundness.lean#L11-L13) 和 [FrontierDs4CertificateTables](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/65aae732c64884360977bd7daf9e4e1ea356ae10/lean/Conjectures/EmberEdisonNumberTheory/FrontierDs4CertificateTables.lean#L12-L14)。对自然数 f，先用自然数减法截断 f−274877906944，取所得数与 10⁹ 的最小值，再转为整数减去 5·10⁸。前一项给出的绝对值上界是 5·10⁸，后一项给出在 f<274877906944 时的确切值 −5·10⁸。
- [Tf085](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/65aae732c64884360977bd7daf9e4e1ea356ae10/lean/Conjectures/Tfc/Tf085.lean#L10-L41)。原文在三维空间中定义 G，包含可行性、径向非增和极大性。存在实数 b>0，对每个 0<s<b 和每两个满足 G(s,·) 的函数，它们关于体积测度几乎处处相等。归到变分问题。

## [灵感 → 数值] 把总量拆回见证

[2026-11-25 支线变更](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7c2be8999393f4072a74fa81c1c8a7139f1a88e5/research/strong-goldbach.lean#L2598-L2637) 给大周期权选分解 q=p·m，并把倒数权放进双重有限和。移植时要留住分解的两个位置。同样的总权可以来自同一个位置反复出现，也可以来自许多互异的位置。

[M33](RESULTS.md) 取走这个做法。把一次能读出时间差异的交换平移 256 次。只有平移后的端点不重用，才能把每个地址恰好写一次。对照把每次平移量从 2 换为 1，保留同样多的交换，直接观察重复写入如何改变结果。
