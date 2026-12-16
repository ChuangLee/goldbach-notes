# X100 · 快速整数分解

[B] 2026-12-16。采用项目约定，直接使用 Dirichlet GRH。令 \(N\) 为输入，\(L=\log N,\ z=\log L,\ H=L^{1/3}z^{2/3},\ V=L^{2/3}z^{1/3}\)。

## 当前结果

| 层次 | 结论 | 依据与适用范围 |
|---|---|---|
| 推过 | 任意输入的确定性位时间 \(\exp(O(V/z^{1/6}))\) | [主稿 C](FACTOR.md) 逐项列出使用的得分、秩与提取命题。无随机位和建议串。 |
| 推过 | 光滑数的等差数列计数，位长 \(s\) 时花费 \(\exp(O(s/(\log s)^{1/6}))\) | [B](SMOOTH.md) 可同时求多项式阶矩，素因子上限及可接受的谓词见正文。 |
| 推过 | 固定的 BLP 1993 基 \(m\) 数域筛，在几乎全部平衡半素数上走平方关系分支时，筛框面积至少为 \(L_N[1/3,(64/9)^{1/3}-o(1)]\) | [反向主稿](inverse/PROOF.md) 用 RH。[扩展](inverse/ALL-ROTATIONS.md) 允许自适应小高度变换。其他分解算法不受这个筛框限制。 |
| 灵感 | 以一维短等差窗的振荡界作额外引理，位时间降到 \(\exp(\sqrt L+O(H))\) | [短窗](moment/short-window.md) 给出精确假设、格子映射和误差传播。 |
| 灵感 | 单一算术检验的九方相关性假设给 \(\exp(O(L^{7/15}z^{11/15}))\) | [算术谓词](inverse/ONE-PREDICATE.md) 需要能快速计算的硬函数。随机真值表的计数与显式构造分列。 |
| 推过 | 若 E 中有指数电路硬度，则有确定性 \(L_N[1/3,O(1)]\) | [电路路线](moment/hardness.md) 是把已有命中集定理应用于随机分解算法得到的条件推论。 |

主稿改善的是确定性、最坏输入的上界中 \(\log\log N\) 的幂。相同口径下比较 [gldanoob 的固定参数](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-deterministic-two-thirds.md) 和[射影选择](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-projective-selection.md) 的 \(\exp(O(V))\)。新的对数时间上界除以 \(V\) 趋于零。大常数和分组条件使它适合渐近研究。随机期望时间、典型输入、额外猜想下的算法分别列价。

## 最短路线

1. [两次张量收缩](CONTRACTION.md) 只在乘法树的内部做第一次变形。A1–A4 分离高精度和外部权，A5 把每个包里的指数向量编码成一对组共享的比特。只枚举每包恰好使用的权和。高负载组也能按度数上限接线。
2. [光滑数检验](SMOOTH.md) 让每次乘积达到位长阈值时截一组。最大素因子决定这一刀是否过迟，组间排序排除重计。四棵树可直接共用同一组整数位。
3. [确定性搜索](FACTOR.md) 在每个前缀查询联合事件次数，把加权候选压到判据数加一。全部事件均值精确保留，所以真实得分的均值也保留。逐叶调用精确提取器。最后用同一个底数的平方链分裂。
4. 独立核查见 [张量与格计数](independent/tensor-audit.md)、[固定参数接口](moment/projection.md)。上游 Lean 的范围见 [GRH 核验说明](https://math.mit.edu/~drew/grh/) 和[固定参数项目的核验说明](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-worst-case-verification.md)。本轮新推导处于研究草稿阶段。

## 可执行核对

在仓库根目录运行以下命令。

~~~sh
python3.11 -B experiments/X100/replay.py
~~~

逐个运行标准库程序，与已存 JSON 比较。小规模程序在可穷举处直接取真值，分别验证推导中的恒等式、界限与反例。

| 入口 | 实测 |
|---|---|
| [收缩](check_contraction.py) | 270 个包、90 次三包合并、10,821 个有效序号。把恰好权和换成上限会错 19 次。三组直接截精度的对照都失配。 |
| [乘法和矩](check_smooth.py) | 96 次乘法、150 段等差列的零至五阶矩均与逐点相同。去掉有序条件首次重计 42，去掉阈值首次重计 6。 |
| [前缀](check_prefix.py) | 三组各 1,024 个赋值压到 14、18、18 个。每层逐项比对有理数。只保边际时第一组有一项从 1/1,024 变为 0。3,105 个给定阶倍数的分裂例通过。 |
| [完全分歧](independent/ramified.md) | 双二次域的两个整数单位关系给 \(223^{3808}=1\bmod12209\)，平方链得 \(29\cdot421\)。该小例的因子落在试除范围内，仅演示代数等式。 |
| [受限下界](inverse/README.md) | [有理分箱证书](inverse/certificate.json) 走 59,508 个节点。检查的是主稿中的实参数不等式。 |
| [同窗实验](moment/moment.md) | 40,330 个等差地址上，移除三个全带目标后所有二阶赋值表仍相同，三阶可定点。 |

完整的渐近求解器由 A–C 的构造和引用的 TryPair 算法指定。复演程序没有跑完整的渐近求解器，也没有把这些小样本的耗时外推到大输入。

## 失效记录及下一次变异

* [翻向装包的熵约束](independent/entropy.md) 限制直接放大分组数，[多轮收缩](inverse/FRONT.md) 记录保留模式的费用。
* [低次补列](independent/unit-lift.md) 和 [根树交叉](inverse/INTERSECTION.md) 解释为什么某些大批量已知单位只给出原定义式。
* [多方内积](moment/gip.md) 在柱交叉多数门下有高相关反例。下一步只考察真实算术地址能产生的测试，再把短窗的逐窗要求降为有权平均。
* 阅读分路见 [前例](moment/sources.md) 与 [数域筛](inverse/sources.json)。统一图谱编号为 X100-factor。

## 补篇 · 把搜索维度缩成一次分支差

[逐位法](windows/README.md)先用原来的假设固定约 49% 的低位。若再引用[工作引理 D](windows/LIFT.md)，两条相邻余类上的特定光滑数计数之差有幂节省，任意输入的确定性位时间降至 \(\exp(O(H))\)。[特殊根](windows/independent/PADDING.md)把所需模数限于一串固定参数。[前例](windows/prior/prior.md)和[去平方自由限制](windows/prior/sieve.md)区分了相对误差、加性误差与素数带的范围。[权重反例](windows/OBSTRUCTION.md)解释了为什么仅给平均矩还不够。

另一条[完全分歧锚](anchor/README.md)在真实合数上走通了读单位、求阶和分裂。沿用同一批普通关系，放宽要读的单位方向能救回指定底数失败的例子。保留这个观察，停止调参。更换待搜索对象的后续见 [X104](../X104/RESULTS.md)。
