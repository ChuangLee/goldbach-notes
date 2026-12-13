# FormalDerivative 研究路线复盘

2026 年 12 月 13 日 · 依据 [master 快照 913014e7](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/Readme.md) 和 [OpenAI 12 月发布](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026)

**建议保留形式导数主线，调整研究排序。** 项目已有乘法权重的通用表示，也有从局部重数推到全局高度的完整函数域实例。近期工作更多留在各猜想包里。按照“中前期创造能在多类问题中使用的新数学工具”这一目标，下一阶段最值得做的是让同一条定理同时解释两个问题里的非退化性，并给出取得这种非退化性所需的次数或高度。单纯增加猜想覆盖面，无法回答这个目标是否达到。

下一轮选题可以围绕这个问题展开。**满足所有局部约束之后，还能独立指定多少个目标值？最低次数或整数高度是多少？** Schanuel 给出要指定的值，abc 给出局部约束和高度代价，Riemann 的有限域实验提供可算对照。以下分别标明源码事实、手稿主张和本次建议。

## 一、这次发布的关键证据

[11 月 24 日的欧氏张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/README.md)从 Hilbert 空间中带位置的张量出发。对固定位置，谱函数在直和下相加、张量积下相乘，局部线性映射不能增大它。取对数后，成本在张量积下相加。两点共享一比特的成本规定为距离，多点共享的成本被确定为归一化平均宽度，平面上是凸包周长的一半。这里最有价值的是**简单对象的标定能约束复杂对象的成本**。

[12 月 12 日发布记录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026)的[合并提交](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1)对应北京时间 12 月 13 日 01:28。新增 12 篇手稿，分为超越数论等 8 篇、丢番图问题 3 篇、Dedekind ζ 1 篇。篇数与独立猜想数没有一一对应关系。三个结果族都列出了 Lean 证明范围，见 [382](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)、[383](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/383.md)、[384](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/384.md)。本次查读了手稿的 LaTeX 原文、Lean 命题、解答模块和部分依赖，未独立复跑其全部证明。验证状态应按[原仓库说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/README.md)逐项判断。

[算术张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L76-L99)进一步处理欧氏范数小与高次整除两种误差。[阿代尔比较](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L121-L145)用张量高度控制各个地方上测量差距的加权和，还能让多项检验共用同一对嵌入。三条与项目最相关的路线都能在原文中追到这套思想。

| 从终点反推 | 手稿需要的中间结论 | 可独立核对的入口 |
|---|---|---|
| 复 Schanuel | 在指数图上，任意有理独立的有限元组允许独立指定导子的链式法则偏差。算术输入经周期、轨道及消失阶估计进入。 | [周期论文](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/README.md)、[归约](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Reduction.lean#L209-L227)、[依赖组装](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Proof.lean#L713-L742) |
| 整数 abc | 一批假想的高质量三元组会同时给出局部高度节省和多点插值条件。有限障碍定理排除这种共存。显式常数另有 Vojta 路径。 | [直接证明概览](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L421-L487)、[四点几何的用途](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L590-L622)、[Lean 组装](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/FiniteObstruction.lean#L7-L17) |
| Dedekind ζ | 保留素数处的高重数，并让辅助数字在既定约束下仍能增加足够的对数秩。偏离临界线将与该增量下界冲突。 | [手稿的两个估计](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L445-L518)、[Lean 总定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ExtendedRiemannHypothesis/Main.lean#L14-L26) |

这是从公开证明依赖提取的研究方法。无法由此断言模型发现定理时的实际先后顺序。尤其值得借鉴的是，对目标的反推最后落到可以独立测试的矩阵、秩或误差上，正向理论则必须控制**同一个对象**在不同地方的表现。若各地都各选最有利的对象，就失去了直接相加的依据。

## 二、项目有没有偏离

[项目自述](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/Readme.md)把满足 $\ell(ab)=\ell(a)+\ell(b)$ 的广义对数放在中心。我把中前期目标拆成三个可检查的问题。能否推导超出定义本身的限制？能否在两个不同问题中使用同一个结论？能否用反例说明还缺哪条定量估计？

### 已经值得保留的成果

- **形式乘法的适用边界已经可证。** [素权重唯一延拓](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Foundation/UniversalLog.lean)给出通用表示。[费马关系的稳定性刻画](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Foundations/StabilityCharacterization.lean#L145-L197)表明在相应无零因子及指数非零条件下，只能选等权重，求导只得到原关系的倍数。[相同输入的两种权重](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/WeightedLog.lean#L252-L298)则显示，次数权重有可能看不见相减后的信息。它们排除了仅靠乘积律和理想稳定性完成排除证明的设想。
- **最成熟的复用发生在函数域。** [核心 Mason 定理](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Algebra/FunctionFieldCanonicalAssembly.lean#L167-L176)保留导子和 Wronskian 非零等前提。[三坐标极点界](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/FunctionField/GeneralizedThreeTermHeight.lean#L93-L113)与 [Mordell 骨干](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-szpiro-theorem/FormalDerivativeSzpiro/GeneralField.lean#L237-L254)共享这条主线。[5bbe02e](https://github.com/oovm/FormalDerivative/commit/5bbe02e45f83bf764ee552405030bab7c28d9a21)真正提取了共用极点运算。两条证明由此复用了同一个数学结论。
- **正特征已有很好的对照组。** [Sylvester 的整数值 Euler 权重](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-sylvester-theorem/FormalDerivativeSylvester/PolynomialDerivation.lean#L1-L27)保留特征二中可能丢失的重数。[Riemann 的局部计算](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/LocalJets.lean#L7-L26)说明反复作用 $X\partial_X$ 保持单项式的消失阶。[Hasse 系数判据](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/StepanovMultiplicity.lean#L28-L58)能把真正的消失条件转成次数界。三种算子读出的信息不同，正适合校准通用工具。

### 近期确有偏移的证据

检查了 10 个包的 1,007 个 Lean 文件。表中“主体”去掉包根模块与 Checks。最后一列数的是从该模块沿直接或间接 import 能走到核心包的模块数。它可能包括未实际调用的声明，也可能漏掉在实验包内独立发展的通用数学。

| 包 | 全部文件 | 主体 | 直接导入核心 | 直接或间接可达核心 |
|---|---:|---:|---:|---:|
| 核心 | 133 | 129 | — | — |
| Elementary | 57 | 39 | 14 | 37 |
| Fermat | 50 | 46 | 9 | 34 |
| Szpiro | 11 | 7 | 5 | 5 |
| Schanuel | 215 | 212 | 2 | 25 |
| Riemann | 298 | 295 | 8 | 14 |
| Goldbach / Parity | 136 | 132 | 2 | 56 |
| Sylvester | 95 | 93 | 1 | 88 |
| Collatz | 7 | 5 | 1 | 2 |
| Langlands | 5 | 3 | 0 | 0 |

所给分支最新提交为北京时间 8 月 1 日。回看最近 50、100、200 次提交，触及核心包 Lean 文件的都只有上述一次。最近 100 次中，43 次触及 Goldbach、19 次 Riemann、17 次 Sylvester。一次提交可计入多个包。核心包自身 129 个主体模块中，104 个以 FunctionField 开头。核心包的大部分体量集中于函数域基础设施，其他方向产生的通用想法又往往留在本包。

一个值得优先处理的例子来自两个实验包。[Schanuel 的带重数插值矩阵](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/GelfondSchneider/ConfluentDet.lean#L26-L39)要排除非零核，[Riemann 的 Stepanov 线性系统](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/StepanovSystem.lean#L166-L239)要构造非零核。二者可以共享“给定约束后哪些读数仍可实现”的问题，我在两条证明链中没有找到这样的共用估计。反过来，即使让这两个文件都 import 核心，也不会自动填上该缺口。

### 三项容易误判的进展

1. [多项式六倍界](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-szpiro-theorem/FormalDerivativeSzpiro/MordellSixFold.lean#L49-L66)在特征零、互素、非退化等条件下给出 $\deg D\le 6\deg\operatorname{rad}(D)-6$。一般函数域的 [导体校正版](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-szpiro-theorem/FormalDerivativeSzpiro/Conductorized.lean#L34-L52)仍含三项根基次数。[包内说明](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-szpiro-theorem/README.md)指出零点和极点重复记账会使系数和从 $5/6$ 变为 $5/3$。下一步要在统一高度下控制重复计数。整数情形还须独立建立导体与高度的比较。
2. [有限幂和界](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/PowerSumRootBound.lean#L9-L29)能给出有限逆根族的模长上界。要得到精确模长还需相反方向或乘积约束。经典 ζ 的无穷零点、解析延拓与素数估计另有依赖。[ZeroExit](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-riemann-theorem/FormalDerivativeRiemann/ZeroExit.lean#L7-L34)已经写明范围。
3. [奇偶分级的正性条件](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-goldbach-theorem/FormalDerivativeParity/Estimates/ParityGenerating.lean#L172-L201)精确地把任务变成 $G_N(1)\ge L$、$|G_N(-1)|\le E$、$E<L$。有价值的下一步是同一族上独立的误差估计，或证明哪类观测得不到它。[秩二迹读数的碰撞](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-langlands-theorem/FormalDerivativeLanglands/RankTwo.lean)也适合作为信息丢失的反例。建议保留这些负例，暂停只增加实例数量的工作。

## 三、优先借用的数学接口

### 1. 先用 Schanuel 校准反向路线

令 $K=\mathbb Q(z_1,\ldots,z_n,e^{z_1},\ldots,e^{z_n})$。在 $\Omega_{K/\mathbb Q}$ 中取

$$
\omega_i=dz_i-e^{-z_i}d(e^{z_i}).
$$

这里 $d$ 是域的万有导子，不预设它对复指数满足解析链式法则。对有理线性无关的 $z_i$，只要证明下式左端的线性无关性，就能推出目标。

$$
\omega_i\text{ 在 }K\text{ 上线性无关}
\Longrightarrow n\le\operatorname{rank}_K\Omega_{K/\mathbb Q}
\le\operatorname{trdeg}_{\mathbb Q}K.
$$

[OpenAI 的正式陈述](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel.lean#L11-L15)与本项目 [SchanuelConjecture](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/AxStatements.lean#L69-L87)在数学上匹配。其[偏差秩定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Discrepancy.lean#L13-L68)写在 $\Omega_{\mathbb C/\mathbb Q}$ 中。由包含映射把坐标域的形式送过去，像在复数上线性无关即足以排除原域上的非平凡关系。本项目 [AxTrdeg](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/AxTrdeg.lean#L77-L92)的秩上界本身已经允许一般特征零基域。

**差距在独立性的来源。** 仓库的 [pairingForm](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/DifferentialForms.lean#L34-L74)反号无碍，但基域锁定为 $\ker D$，并且指定的 $D$ 将配对形式全部送到零。[单导子 Ax 定理](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/AxTrdeg.lean#L214-L256)在模常数独立下多得到一维。OpenAI 的[有限满射归约](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Reduction.lean#L209-L227)则允许随目标向量选取导子，让各个偏差同时取指定值。后者的独立性本身已包含猜想级难度，不能当作免费的假设。

最好的回归测试是仓库已有的 [周期对 (1, 2πi)](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/FormalDerivativeSchanuel/PeriodObstruction.lean#L85-L110)。每个导子都杀死 1，旧前提失效。新形式为 $-de/e$ 与 $d(2\pi i)$。能把它们正确写出来是接口通过，证明二者独立则已经涉及 $e,\pi$ 的代数独立。测试通用形式时，正例可用有理函数域中的独立变量 $x_i=t_i,y_i=u_i$，偏导 $\partial/\partial t_i$ 能分别检出各项。负例取 $x=1,y=1$，形式为零。两例只检验代数接口。

### 2. 用 abc 校准局部约束和成本

设 $a+b=c$ 为互素正整数三元组，$R=\operatorname{rad}(abc)$。[项目定义](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Instances/ArithmeticDerivative.lean#L230-L295)为

$$
D_w(n)=\sum_{p\mid n}\frac np v_p(n)w_p,\qquad
M_w(n)=\sum_{p\mid n}v_p(n)|w_p|.
$$

要求 $D_w(a)+D_w(b)=D_w(c)$ 且 $W=aD_w(b)-bD_w(a)\ne0$。项目给出 [整除链和成本界](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Instances/ArithmeticDerivative.lean#L568-L660)

$$
\frac{abc}{R}\mid W,\qquad \frac cR\le\frac{|W|}{ab}\le M_w(a)+M_w(b).
$$

这可直接指导筛选反向条件。

- **有信息的充分条件。** 若在需要处理的三元组上独立构造 $M_w(a)+M_w(b)\le C_\varepsilon R^\varepsilon$，代回可得对应的 abc 界。$c\le R$ 部分本来就满足，可以单独处理。
- **过强的全称条件。** $1+31=32$ 时 $R=62$，配平迫使 $w_{31}=80w_2$。非退化最小输入成本为 80，尽管 $32<62$。这否定“$c\le R^2$ 总能反推出成本不超过 $R$”。它没有否定归一化的 $|W|/(ab)$ 界。项目 [DeltaObstruction](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/DeltaObstruction.lean#L9-L31)的前两个定理是一个蕴含及其逆否方向，文件头所说的固定常数下的“等价”还需要另证存在性。
- **无限族排除。** 取 $p\equiv -1\pmod{2^k}$ 的最小素数，$a=1,b=p,c=p+1$。每项 $(c/q)v_q(c)$ 都被 $2^{k-1}$ 整除，故非零 $w_p=D_w(c)$ 的绝对值至少为 $2^{k-1}$。[Linnik 定理](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)给 $p\ll 2^{kL}$，于是 $R\le p(p+1)\ll 2^{2kL}$。固定 $0<\varepsilon<1/(2L)$ 即知，没有对所有三元组成立的上述成本常数。此族 $c\le R$，不影响 abc。这个排除只针对未经分流的候选条件。[Pasten 的小导数研究](https://arxiv.org/abs/2106.16165)使用不同范数，并对特殊族另作处理。

[OpenAI 的 abc 解答](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Main.lean#L43-L57)直接调用有限障碍。其[关键量词](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L769-L815)值得照搬到实验设计中：先固定一批点和整数矩阵。给定辅助素数和目标点后，可以换一个多项式矩阵 $G$，但同一个 $G$ 要在所有点满足规定的截断相容性，在目标点还要恢复单位矩阵。次数和重数的比例不能随样本数任意放宽。单点能选权重并不能替代这一结论。

## 四、建议的正向研究对象与最小实验

**先研究受约束的多点插值。** 把导数值、消失重数、同余条件组织成线性映射。保留项目特有的乘法权重、加法缺陷和高阶乘积公式，同时允许改变系数域与局部的加法规律。以下是本次提出的工作方案，未声称文献首创，也未作为 Lean 定理提交。

给定域上的有限维候选空间 $V_D$，下标 $D$ 表示次数上限。用 $A_m$ 收集所有应当为零的条件，$B$ 收集仍希望指定的目标值。$m$ 表示保留到 $m-1$ 阶。记录

$$
r(D,m)=\dim B(\ker A_m)
=\operatorname{rank}\binom{A_m}{B}-\operatorname{rank} A_m.
$$

等式来自把合并映射的像投影到第一分量。由此可作三种不同判断。

1. 标量目标可取 1 当且仅当 $r=1$。要任意指定 $d$ 个数需要 $r=d$。仅指定某个向量 $b$ 时，直接检查 $b\in B(\ker A_m)$，满射可能过强。
2. 最小可行次数 $D_*(m)$ 是第一个可实现所需目标时的 $D$。扩大候选空间不会让可实现值变少，叠加约束不会让它变多。若在线性条件下先选出非零系数，还须证明它代表的辅助函数非零。
3. 换到整数时，保留格 $B(\ker_{\mathbb Z} A_m)$ 本身。秩一的像可能是 $80\mathbb Z$，有非零解也未必能取到 1。最小正像与最小原像成本应该分开测量，见附录。

这条秩恒等式是基础线性代数。**真正的研究目标是随重数、点数和特征变化，证明 $D_*(m)$ 的上下界，并控制整数提升的高度。** 普通导数与 Witt 加法的区别给出了第一个可检验的边界。

### 两点上的可复现实验

普通模型在 $\mathbb F_p[X]$ 上要求同一个 $f$ 满足

$$
 f\equiv 1\pmod{X^m},\qquad f\equiv0\pmod{(X-1)^m}.
$$

唯一的次数小于 $2m$ 的解是 $(1-X)^m\sum_{j=0}^{m-1}\binom{m+j-1}{j}X^j$。它来自截断 $(1-X)^{-m}$，其他解相差 $X^m(X-1)^m$ 的倍数。故最低次数为 $m$ 加上最后一个系数模 $p$ 非零的下标。这给出一个完全独立于消元程序的答案。

更一般地，在素域一元普通平移下，多点条件 $C_i f\equiv b_i\pmod{(X-a_i)^m}$ 若矩阵、右端和点均为素域常数，且有解，则 **$D_*(pm)=pD_*(m)$**。上界对解逐项取 $p$ 次幂。下界把任一高重数解唯一写为 $\sum_{j=0}^{p-1}X^j f_j(X^p)$。因 $(X-a_i)^{pm}=(X^p-a_i)^m$，取第零分量就得原条件的解，次数至多为原来的 $1/p$。此处按非零目标讨论。

对照模型采用[手稿中的长度二 Witt 加法](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L724-L763)。坐标 $X_0,X_1$ 的权重为 $1,p$，平移后只保留权重 $<m$ 的增量项。取 $p=3$，两点为 $(0,0),(0,1)$。两点低位相同，次数小于 3 无法区分。$1-X_1$ 在两点的非常数误差权重恰为 3，因此 $D_*(1)=D_*(3)=3$。普通模型的等式不能直接搬到这里。

| 最低次数或加权次数 | m=1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 普通两点，特征 3 | 1 | 3 | 3 | 7 | 9 | 9 |
| 普通两点，特征 5 | 1 | 3 | 5 | 5 | 5 | 11 |
| 长度二 Witt，两点低位相同，特征 3 | 3 | 3 | 3 | 9 | 9 | 9 |

**控制变量。** 后一例同时改变了坐标权重与点的相对位置，单凭这张表无法把差异归因于进位。独立检验进位时，改在 $(1,0)$ 平移，第二坐标的增量为 $v-u-u^2$，其最低权重从 3 降到 1。这说明真正需要记录的是平移后的消失阶。这个有限实验还不涉及手稿要求的多点间距、矩阵高度或全局比较。

### 把有限域实验接到整数高度

下面给出一条可以立即在两个方向使用的基础估计。设 $A,B$ 为整数矩阵，取整数解格 $L=\ker_{\mathbb Z} A$ 的一组基。令 $T$ 是目标映射 $B|_L$ 在这组基上的矩阵，$r=\operatorname{rank}_{\mathbb Q}T>0$。记 $s_1,\ldots,s_r$ 为非零 Smith 因子，$M$ 为任意非零 $r$ 阶子式对应的方阵。则

$$
\sum_p \bigl(r-\operatorname{rank}_{\mathbb F_p}(T\bmod p)\bigr)\log p
\le \sum_{j=1}^r\log s_j
\le \log|\det M|
\le \sum_{i=1}^r\log\|M_{i,*}\|_2.
$$

第一步因为每个模 $p$ 丢掉的方向至少贡献一次 $p$ 因子，第二步因为最大阶子式的 gcd 是 $\prod_j s_j$，最后使用 Hadamard 不等式。若把每一层 $p^k\mid s_j$ 都计入，第一步取等。例如 $1+31=32$ 的目标像是 $80\mathbb Z$，只看模素数得到 $\log 2+\log 5$，计入所有层得到 $4\log 2+\log 5=\log 80$。

这里必须先取整数解格再约化。直接计算模 $p$ 的核可能平白增加解，例如 $A=[p]$。可以复用项目的[极大子式与余核](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative/FormalDerivative/Algebra/FittingMinors.lean#L6-L22)并补齐 Smith 因子与高度估计。**下一项真正需要发明的内容**是找到具有共同消失条件的辅助对象，同时证明某个非零子式足够小。若基的高度或行列式上界来自待证的 abc 估计，整个论证仍然循环。上式只给出矩阵情形的对照，不能替代张量比较定理。

### 下一轮建议按下表验收

| 先后 | 要交付的定理或结果 | 验收与停止条件 |
|---|---|---|
| 1 | 提取任意特征零基域上的 $dx-d\log y$，证明形式独立、有限偏差满射的对偶关系，以及到坐标域超越次数的归约 | 让现有 Ax 路径与复指数条件命题共用秩上界。分别跑符号变量、常数和周期输入。独立性假设必须显示在签名中 |
| 2 | 让 Schanuel 插值和 Riemann 的 Hasse 消失系统实际调用同一条约束与目标的秩定理 | 一个实例证明无核，一个实例证明有核并保留非零读数。若只剩类型包装，暂缓扩展，先找可共享的次数估计 |
| 3 | 证明普通两点最低次数及 Frobenius 缩放，补长度二 Witt 失效例 | 从两点推广到不同低位、相同低位两类多点配置，找能统一预测最低次数的参数。优先检验不同点能否共用同一个解 |
| 4 | 在整数上补齐像格及原像成本的区分，把局部整除与独立的全局高度上界接起来 | 在 $c>R$ 的样本上与现有两权重构造比较，记录上界从何而来。若上界已使用待证的高度结论，标为等价改写 |

这些验收由两个方向共同决定。正向追求可迁移的定量定理，反向要求它严格排除一种原先无法排除的配置。若只有“用外部最终定理重证外部最终定理”，可记为兼容性验证，不能计为项目创造了新工具。

## 附录 A　整数 Wronskian 的精确校准

可把 [SmallWeight](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/SmallWeight.lean#L13-L53) 的右侧 gcd 与 [OnePlusPowerCost](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Integer/OnePlusPowerCost.lean#L122-L179) 的精确最小值统一起来。以下像格公式已有文献来源，见 [Laniewski 与 Müller，Lemma 4.1](https://arxiv.org/pdf/2610.26490#page=3)。这里给出便于转成 Lean 的 Bézout 证明及一个针对本项目的推论。

取 $a+b=c$、$\gcd(a,b)=1$、$1\le a\le b$、$c>2$。记 $g(1)=0$，$g(n)=\gcd_{p\mid n}((n/p)v_p(n))$，并写 $x=g(a),y=g(b),z=g(c),d=\gcd(x,y,z)$。所有配平整数权重的 $W$ 值组成 $J\mathbb Z$，其中

$$
J=\frac{\gcd(cxy,bxz,ayz)}{d}.
$$

三个素支撑互不相交，Bézout 给出独立取值 $(x u,y v,z t)$。设 $F=(x,y,-z)/d$，$H=(-bx,ay,0)$。配平等价于 $Fq=0$，目标为 $Hq$。每个 $F_i e_j-F_j e_i$ 在核中，其读数为二阶子式。反过来取 $Fs=1$，则核中任意 $q$ 满足 $Hq=(Fs)(Hq)-(Hs)(Fq)$，展开即为这些子式的整数组合。再用一次 Bézout 就能构造达到最小正值的权重。

**针对有符号差的推论。** 对每个 $\eta>0$，存在仅依赖 $\eta$ 的常数，使

$$
\frac cR\le \min_{\mathrm{配平},\ W\ne0}\frac{|W|}{ab}
=\frac{J}{ab}\le C_\eta\frac{c^{1+\eta}}R .
$$

下界来自仓库的整除定理。为证上界，令 $r_n=\operatorname{rad}(n)$，对 $n>1$ 写 $g(n)=(n/r_n)h_n$。设 $e_p=v_p(n)$，$e=\gcd_{p\mid n} e_p$。由 $h_n=\gcd_{p\mid n}(e_p r_n/p)$ 逐素数比较得到

$$
h_n\mid e\prod_{p\mid n,\ p\mid e_p}p .
$$

确实，对 $q\nmid n$，赋值等于 $v_q(e)$。对 $q\mid n$，赋值至多多出 1，且多出时必有 $q\mid e_q$。乘积中 $p>1/\delta$ 的部分至多 $n^\delta$，因为 $e_p\ge p$。小素数部分只依赖 $\delta$，且 $e\le\log_2 n$。因此 $h_n\ll_\delta n^\delta$，这里把初始指数缩小一半以吸收对数。

若 $a>1$，在 $J$ 的三个分子项中提出 $abc/R$ 后，剩下 $r_c h_a h_b,r_b h_a h_c,r_a h_b h_c$。其 gcd 整除 $h_a h_b h_c$，因为三根基两两互素。若 $a=1$，只留下 $h_b h_c$。取足够小的 $\delta$ 即得上界。

**研究含义。** 若允许对任意正指数重新选择常数，则“最小归一化有符号差为 $O_\varepsilon(R^\varepsilon)$”与通常的 abc 估计互推。一个方向由下界立即得到，反向把 $c\ll_\delta R^{1+\delta}$ 代入上界，并取 $(1+\delta)(1+\eta)\le1+\varepsilon$。这解释了单纯最小化有符号差为何难以带来独立的高度信息。此论证没有推出固定常数的逆命题，也没有控制 $M_w$。它是本次纸面推导，未做 Lean 验证。

## 附录 B　验证与复现

- [项目 CI 工作流](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/.github/workflows/check-lean.yml#L118-L187)在该提交的 [GitHub Actions 记录](https://github.com/oovm/FormalDerivative/actions/runs/48255413313)中三平台均成功。Fermat、Szpiro 指定的目标均为各自的 Checks.FunctionField，沿 import 未触达各自任何主体模块。建议同时构建各包根模块与 Checks，显式覆盖 [Fermat 公理入口](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-fermat-theorem/FormalDerivativeFermat/Checks/Axioms.lean) 和 [Szpiro 公理入口](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-szpiro-theorem/FormalDerivativeSzpiro/Checks/Axioms.lean)。工作流也没有单列 Langlands 构建。
- Schanuel 的根模块和 Checks 合起来未导入 GelfondSchneider 目录的 8 个文件以及 Positive.PellarinRationalResidue。建议给这些文件显式构建目标。只看导入图无法断言所有其他构建方式都遗漏了它们。去掉注释后的静态扫描未命中 sorry、admit、axiom、sorryAx 或 native_decide，扫描不能替代内核和公理依赖检查。
- [OpenAI 的工具链](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/lean-toolchain)为 Lean 4.34.1，[项目工具链](https://github.com/oovm/FormalDerivative/blob/913014e739f570eca2645a325dab061650cf7c33/projects/formal-derivative.lean/formal-derivative-schanuel-theorem/lean-toolchain)为 4.36.0。先分别核对命题，再决定移植。OpenAI 的 [Comparator 配置](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/SchanuelDiscrepancies.json)区分命题文件和解答文件，验证时应检查 solution_module 与定理名。不得把含占位符的挑战文件导入核心作为证明。
- 同目录的 `check_formal_derivative.py` 仅用 Python 3.9+ 标准库，直接运行可复核两点实验、进位项和整数算例。程序对 $1\le a\le b$、$3\le a+b\le200$ 的全部 6,115 组互素输入构造达到公式值的权重，逐一代回配平、Wronskian 与整除条件。最小性的依据是上述证明，有限代回只验证构造。附加本地仓库根路径可复算文件和提交统计。
- 首轮复盘使用 FormalDerivative 的只读快照。当时环境没有 Lean / Lake，未进行完整构建或独立复验 OpenAI 证明。报告的判断适用于所给公开分支，未纳入未发布的设计文件、其他分支或私下实验。
