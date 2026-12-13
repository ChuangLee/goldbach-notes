# 证据表与查重记录

[灵感树](README.md) · [审查记录](notes/audit.md) · 2026-12-13（北京时间）

卡片里的编号指向本页。**源码**表示读了相应定义或命题，**手稿**表示作者的陈述或证明步骤，**摘要**仅用于确认对象与量词。没有独立重建两个仓库的全部 Lean 证明。本文没有把预印本的发布本身当成复核完成的证据。以下查询有范围限制，不能据此宣称某构造首创。

## 项目现场

<a id="p1"></a>
### P1　固定和、分级与目标

**源码**　[oovm/FormalDerivative 的 master 快照](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/Readme.md) 固定在 `913014e739f570eca2645a325dab061650cf7c33`。[有序分拆与逐偶数目标](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Problems/Goldbach.lean#L16-L52)、[按重数的 Ω](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Grading/Omega.lean#L7-L28)、[两侧分级](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Grading/Profile.lean#L20-L37)。当前库去掉包含 1 的样本后再减两次，避免负指数。

<a id="p2"></a>
### P2　项目的奇偶接口

**源码**　[ParityGenerating](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Estimates/ParityGenerating.lean#L7-L44) 和[正性判据](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Estimates/ParityGenerating.lean#L167-L201) 的权重先选素数一侧，再截断另一侧。[平衡半素数窗口](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Estimates/BalancedSemiprime.lean#L6-L36) 仅覆盖特定区域。[不可辨识例子](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Sieve/Indistinguishable.lean#L85-L103) 给出符号投影碰撞。本库另给同一偶数内的例子。

<a id="p3"></a>
### P3　通用导数与目标像

**源码**　[UniversalLog](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Foundation/UniversalLog.lean)、[稳定性条件](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Foundations/StabilityCharacterization.lean#L145-L197)、[算术导数定义](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Instances/ArithmeticDerivative.lean#L230-L295)、[整除和输入成本](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Instances/ArithmeticDerivative.lean#L568-L660)、[极大子式](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Algebra/FittingMinors.lean#L6-L22)。这些接口可移植，所需的算术上界还要另找来源。

<a id="p4"></a>
### P4　权重条件的方向

**源码**　[DeltaObstruction](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/DeltaObstruction.lean#L9-L50)、[SmallWeight](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/SmallWeight.lean#L13-L53)、[OnePlusPowerCost](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/OnePlusPowerCost.lean#L122-L179)。逐项区分假设推出高度界、逆否以及固定常数逆命题，见[审查 B](notes/audit.md)。

<a id="p5"></a>
### P5　跨支线的对照

**源码**　[配对形式](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/DifferentialForms.lean#L34-L74)、[单导子 Ax](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/AxTrdeg.lean#L214-L256)、[重数插值矩阵](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/GelfondSchneider/ConfluentDet.lean#L26-L39)、[Stepanov 系统](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/StepanovSystem.lean#L166-L239)、[有限逆根族](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/PowerSumRootBound.lean#L9-L29)、[ZeroExit](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/ZeroExit.lean#L7-L34)、[秩二迹](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-langlands-theorem/FormalDerivativeLanglands/RankTwo.lean)。可作为工具是否复用的试题。[函数域 Mason](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Algebra/FunctionFieldCanonicalAssembly.lean#L167-L176) 是保留非退化性前提的正面样本。

## OpenAI 工作与可借用范围

<a id="o1"></a>
### O1　欧氏张量几何与发布口径

**手稿与发布记录**　[欧氏几何论文](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/README.md)、[导言](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex)、[12 月提交](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026)、[Lean 范围 382](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)、[383](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/383.md)、[384](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/384.md)。本库使用 `0a7d702ba75db81ba09de7600adeefcd637588c1`。11 月的基础手稿与 12 月新增的 12 篇手稿分开计，后者涵盖三个结果族。篇数不能直接换算为相互独立的猜想个数。[Ostmann 逆哥德巴赫](https://github.com/openai/math/tree/main/preprints/the-additive-indecomposability-of-the-primes-September-24-2026) 讨论素数集合的加法不可分解性。

<a id="o2"></a>
### O2　位置与高度

**手稿**　[算术张量几何的误差类型](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L76-L99)、[阿代尔比较](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L121-L145)。范数和高次整除允许把操作的成本记在不同地方。F02 只使用免费局部线性变换的版本。

<a id="o3"></a>
### O3　abc 的多点同时性

**手稿与源码**　[Witt 加法及有限障碍条件](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L724-L815)、[多方向辅助多项式](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L966-L1025)、[四个位置](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L4159-L4213)、[标签](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L4740-L4905)、[Lean 汇合点](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/FiniteObstruction.lean#L7-L17)。目标可以换，给定目标后公共相容性不能逐点重选。普通一维消失阶检验只审查朴素替代品。

<a id="o4"></a>
### O4　Schanuel 的偏差

**源码**　[总陈述](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel.lean#L11-L15)、[偏差秩](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Discrepancy.lean#L13-L68)、[有限满射归约](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Reduction.lean#L209-L227)、[组装](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Proof.lean#L713-L742)。本库抽取可复用的目标，不把独立性前提视作初等事实。

<a id="o5"></a>
### O5　附加标签与位置

**手稿**　[Dedekind ζ 的两个估计](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L445-L518)、[为什么要分开下标](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L793-L814)。同一位置已能计算出的附加数字不一定带来信息增量。

## 哥德巴赫与最近邻

<a id="g1"></a>
### G1　充分条件与量词

**摘要**　[Huang 与 Li](https://arxiv.org/abs/2005.03811) 的充分条件同时使用 Elliott–Halberstam 及 Möbius 扭曲变体，两个分布水平之和须超过 1。[Akeno](https://arxiv.org/abs/2606.29559) 的分布水平结论适用于几乎所有正偶数。这两处均不给出 G03 所需的两条无条件逐点估计。

<a id="g2"></a>
### G2　近素数权重

**预印本摘要**　[Wang、Zhu、Song](https://arxiv.org/abs/2612.04863) 在特定素因子区间加入二次计数，余数允许至多两个素因子。可借鉴按区间分配二次标记的想法，不能直接把该下界放到恰好两个或恰好一个因子上。

<a id="g3"></a>
### G3　分布模型的迁移限制

**摘要与相关段落**　[Kowalski 与 Nikeghbali 的 mod-Poisson](https://arxiv.org/abs/0905.0318) 解释一维模型来源。[Mangerel 的二元 Erdős–Kac](https://arxiv.org/abs/1612.09544) 涉及平移、截断和不同素因子计数。这里需要固定和、按重数、尺度随 $N$ 缩小的尾部估计。三处差异都要重查。

<a id="g4"></a>
### G4　半素数加半素数

**正文核查**　[Caraccioli Abrego，v1](https://www.preprints.org/manuscript/202510.2442/v1/download#page=3)，[版本页](https://www.preprints.org/manuscript/202510.2442)。核查式 (1)、定理 1、命题 1。因权重归一化和系数条件存在问题，未采纳为正向证据。[可复查的量级反驳](notes/audit.md)。

<a id="g5"></a>
### G5　奇偶敏感性

**方法说明与摘要**　[Tao 关于奇偶障碍的讨论](https://terrytao.wordpress.com/2014/11/21/a-general-parity-problem-obstruction/) 针对一类筛法论证，不能外推为所有办法的不可能性。[Mangerel 的无条件结果](https://arxiv.org/abs/2404.12117) 给出全和卷积严格小于极端绝对值，[另一篇的双负号结论](https://arxiv.org/abs/2412.17199) 在文中假设 GRH。[Cantarini 等](https://arxiv.org/abs/2603.10241) 研究带权平均。读取原文量词，不自动把其他论文的输入接入此处。

## 通用构造的前例

<a id="m1"></a>
### M1　标记与离散矩

[Flajolet 与 Sedgewick，Pointing-erasing](https://algo.inria.fr/flajolet/Publications/FlSe02.pdf#page=157) 解释求导如何选择原子。[Prékopa，1988](https://ideas.repec.org/a/inm/oropre/v36y1988i1p145-162.html) 与[离散矩问题文献表](https://rutcor.rutgers.edu/Prekopa/Discrete%20Moment%20Problems.html) 提供 Boole–Bonferroni 与线性规划背景。本文的具体阈值、极值分布和两尺度联系在库内直接推导，未声称文献首见。

<a id="m2"></a>
### M2　凸性与求积

[Jensen 积分不等式](https://vuir.vu.edu.au/17366/1/j7.pdf#page=2) 与 [NIST DLMF 求积公式](https://dlmf.nist.gov/3.5) 是后续搜索入口。本文的 $2/3$ 只需对密度 $2x$ 用凸性，也给了独立的单项式证明。

<a id="t1"></a>
### T1　边际碰撞

[Hajdu 与 Tijdeman，Algebraic Aspects of Discrete Tomography](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf#page=1)，特别是 switching components 和定理 1。可借用零线和的构造语言，六格例子在本库逐格列出。

<a id="t2"></a>
### T2　最大收缩秩的超乘性

[Li、Qiao、Wang、Duan](https://arxiv.org/abs/1612.06491) 的[正文定理 12 与式 (7)](https://opus.lib.uts.edu.au/rest/bitstreams/5a59698f-19b0-4099-bd02-a581eb1694b6/retrieve) 已覆盖反对称矩阵空间一次秩亏而平方满秩的现象。F04 另限制联合收缩可用的可分离项数，库内另给出了[四份、六份的显式构造](notes/cost.md)。

<a id="t3"></a>
### T3　多因子 Koszul 展平

[Hauenstein、Oeding、Ottaviani、Sommese，第 5.1 节与命题 5.1](https://academicweb.nd.edu/~jhauenst/preprints/hoosTensor.pdf#page=12) 讨论多个外乘映射的张量积及逐项秩上界。在三维选定体积形式后，向量的外乘映射可写成交叉乘矩阵。本库另外用像空间两两相交改进这一特例的维数估计。一般工具已有前例，未查清本库具体最小值的优先权。

<a id="a1"></a>
### A1　整数算术导数

[Pasten](https://arxiv.org/abs/2106.16165) 研究单条加法关系上的小导数和非退化条件，注意范数差异。[Laniewski 与 Müller，Lemma 4.1](https://arxiv.org/pdf/2610.26490#page=3) 已涉及 Wronskian 像格。[Linnik 型最小素数上界](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1) 用在未分流成本的无限族反例。

<a id="a2"></a>
### A2　加法缺陷

[Buium 的整数微分](https://www.math.unm.edu/~buium/statupdated.pdf#page=4) 和[算术微分几何](https://www.math.unm.edu/~buium/resdes2.pdf#page=1) 是 Fermat 商、算术微分的直接前例。[Leinster，Entropy modulo a prime](https://arxiv.org/abs/1903.06961) 提供有限域函数方程的另一条线索，未给出本库要求的高度增益。

<a id="a3"></a>
### A3　指数导子

[Kirby，Exponential algebraicity in exponential fields](https://arxiv.org/abs/0810.4285) 是指数代数闭包与导子方向的前例。不能由此直接获得特定复数指数图上任意指定偏差的结论。

## 检索边界

本轮使用过的英文检索族包括 `Goldbach / Ω / shifted multiplicative functions / Sathe–Selberg`、`two semiprimes / E2 + E2 / exact prime factors`、`Liouville convolution / parity barrier`、`discrete binomial moments / Bonferroni LP`、`switching components / matrix spaces / maximal Schmidt rank / restricted measurement`。已找到相邻方法以及上述直接前例。尚未从查阅的文献中取得 G03 的两条统一估计，也未查清 F04 的具体有限结果在文献中的最早出处。补查词包括 Koszul flattenings、tensor product of exterior maps 和 secant varieties。下次先查引用链和新版本。

## 本轮增补　共同数据、进位与三条直线比较

这一轮把公开手稿的陈述当作可暂借的研究输入。局部构造会明确它用了哪条陈述。未使用这些手稿的证明可以单独复查。接受探索假设并不等于确认其正确率，库中没有给缺乏统计依据的想法硬打百分比。

<a id="o6"></a>
### O6　算术张量几何和 Adelic 比较

**原稿定理及证明思路**　[范数误差和高整除误差下的秩](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L498) 从近似单位阵中选出非零子式，同时看整除下界与奇异值上界。[位置、直和与平均宽度](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L330-L363) 规定了可用操作。[Adelic 比较定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L386-L414) 的有限位直和律直接用于 [F12](cards/F12.md) 的对角算例。[多检验的共同嵌入](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L225-L270) 启发 [G10](cards/G10.md) 对三项测试采用同一批数据。这里沿用论文标题 Arithmetic tensor geometry，译为“算术张量几何”。

<a id="o7"></a>
### O7　周期和单值群

**原稿陈述与方法**　[原文适用范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L114-L131)、[轨道界](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L188-L207)、[共同嵌入的原因](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L233-L256)、[公共核与商空间上的过滤](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L273-L300)。借用“让一族关系作用在同一个对象上，再看公共核”的方式。整数模逆元的有限作用由本库直接定义，未由周期定理推出。[分圆域的 Galois 群](https://math.stanford.edu/~conrad/121Page/handouts/cyclotomic.pdf#page=1) 给出这个有限群的另一种来源。

<a id="m3"></a>
### M3　移去一个标记后的分布

[Last 与 Penrose，Theorem 4.1](https://www.math.kit.edu/stoch/~last/seite/lectures_on_the_poisson_process/media/lastpenrose2017.pdf#page=39) 是 Poisson 过程的 Mecke 公式。它提供提问方式，不能把结论直接套到固定和上的素因子。[Mertens 第二定理](https://www.ma.imperial.ac.uk/~bin06/M34PM16-Analytic-Number-Theory/2014/m3pm16l13.pdf#page=2) 用于确定尺度及比较素因子大小区间。三项有限比较的蕴含只使用 $L$ 的定义。

<a id="m4"></a>
### M4　Farey 区间与模逆元

[Farey 分数及相邻矩阵](https://arxiv.org/pdf/math/0408309#page=4) 与 [Stern–Brocot 路径](https://arxiv.org/pdf/2001.00086#page=15) 是经典背景，本库给出所需的行列式和分母下界证明。[Bettin 与 Chandee 的 Kloosterman 分数三线性和](https://arxiv.org/abs/1502.00769) 有分离系数结构，进位读数中的权重一般依赖多个变量。只有相位相似还不足以应用。

<a id="m5"></a>
### M5　迁移障碍的解析输入

[等差数列素数定理](https://terrytao.wordpress.com/wp-content/uploads/2012/12/mbk-77-tao4-epsilon2.pdf#page=114) 用于固定模数的局部陷阱。[Landau 固定素因子个数定理，定理 21](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/pmath440notes_0.pdf#page=28) 用于偶数区间上的平均。短区间上界用 [Montgomery–Vaughan 型 Brun–Titchmarsh 不等式的引述，式 (6.10)](https://arxiv.org/pdf/1708.04122#page=24)。[迁移障碍笔记](notes/limits.md) 中将这些输入拼合的推理是本轮纸面工作，没有把文献的平均结果改称逐点定理。

**新增检索词**　Mecke formula、size bias、Goldbach Liouville dilation、Stern–Brocot Euclidean algorithm、Farey adjacent denominators、Kloosterman fractions、additive divisor problem。已确认上述方法前例。没有据此断言本库提出的具体比较、权重或容量界为文献首创。

## 新接入的树与相邻工作

<a id="m6"></a>
### M6　从迁移到单比特交换

**项目原始材料**　[反向条件树](https://github.com/ChuangLee/goldbach-notes/blob/bd2a4630dd3251944ae51c9e38866101954a8b55/notes/57-reverse-tree.md)、[R9 迁移](https://github.com/ChuangLee/goldbach-notes/blob/bd2a4630dd3251944ae51c9e38866101954a8b55/x/rev/gen/R9/greedy.py)、[M37 出口](https://github.com/ChuangLee/goldbach-notes/blob/bd2a4630dd3251944ae51c9e38866101954a8b55/experiments/M37/ports.py)、[M38 原表、字母和双图](https://github.com/ChuangLee/goldbach-notes/tree/bd2a4630dd3251944ae51c9e38866101954a8b55/experiments/M38)。一位响应表与开关 89 的现象来自 M38。此处补充从表到下游闭路的恢复及原图对照。

<a id="m7"></a>
### M7　主子式和圈和

**原文**　[Huang 与 Oeding，` 2.3 及命题 2.7](https://arxiv.org/pdf/1510.02515#page=6) 给出主子式与按支撑求和的圈之间的坐标变换，亦追溯 Lin 与 Sturmfels。本文先将双图响应化成一族主子式，再按最小字母拆圈。检索词为 principal minors、cycle-sums、determinantal representations。

<a id="n1"></a>
### N1　反例世界仍须服从的算术输入

[Shparlinski，式 (10)](https://arxiv.org/pdf/1103.2879#page=14) 用于模双曲线上的矩形计数。[陈氏定理的显式版本，定理 3](https://arxiv.org/pdf/2207.09452#page=2) 用于保证固定大偶数的低层质量。[负逆元笔记](notes/negative.md) 中的筛上界与必要偏差由本库组合。标量判据和假模型不需要陈氏定理。

<a id="n2"></a>
### N2　哥德巴赫因子图的前例

**原文**　[Andrzej Bożek，定义 2.1 和定理 2.6](https://arxiv.org/pdf/1909.09900#page=5) 研究原方向上的源强连通分量。[定理 2.6 与 3.2](https://arxiv.org/pdf/1909.09900#page=7) 给出无解的必要现象和双点例外分量的方程。本文在互素顶点上反转边，保留余因子及其乘积。[路径分叉、固定次迹和两种转移权](notes/fibres.md) 由这里直接推演。检索词为 Goldbach factorization graph、exceptional autonomous component、largest prime factor iteration。未据此判断优先权。

<a id="t4"></a>
### T4　三次型与展平

**原文**　[Dobes，定理 1](https://arxiv.org/pdf/2512.03093#page=4) 用于识别三次型。结合 [T3](#t3) 的展平和 [O6](#o6) 的比较思路。分母格、局部递推基、共同短周期和模二障碍见[本库的具体推演](notes/tool2.md)。
