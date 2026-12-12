# T15 · 从整数权除数恒等式到 Li–Liu 还隔着什么

2026-12-09。**草稿，未经独立审稿。** 固定偶数 $N\ge4$，令 $M=N-1,\ L=\log N$。文中按有序对计数。新推导均标草稿。对外部输入沿用工程的探索阶段引用规则。

**核对结论。** 完整的 $Z_N$ 能精确恢复以 von Mangoldt 函数加权的表示数。在 Li–Liu 规定的中心窗上，这个标量等于已知主项减去 Hardy 算子在指定向量上的二次型。假设 S 要求对所有单位向量一致。若逐除数一致恢复 Möbius 系数，整数权插值需要线性权。即使放宽为全区间的一端均方逼近，任何固定对数幂的权也达不到所需精度。直接针对两端有符号误差的估计仍开放。

## 1　对三个观察逐项核对

| 观察 | 可成立的表述 | 需要修正的位置 |
|---|---|---|
| 1．卷积与整除计数 | 对未乘端点幂的族，精确有 $Z_N(s,w)=\sum_{d,e}c_N(d,e)d^s e^w$。完整整除表经双 Möbius 反演可还原每个带标号的端点对。 | $a^k b^{k'}$ 对应同一剩余类上的加权矩。对权变量求导会插入除数的对数。纯模乘积还须扣两端的常数交叉项，$m=1$ 或 $n=1$ 以及端点幂会引入拟模导数。 |
| 2．素数读出与谱 | $-\mu(d)\log d$ 是精确读出系数，其 Dirichlet 级数为 $(1/\zeta)'$。Motohashi 对固定和确有含全纯、Maass、连续谱的公式。 | 竖线必须作等频系数投影。权零实解析 Eisenstein 乘积的第 $N$ 个 Fourier 系数还含常数交叉项、负频率与 Bessel 权。 |
| 3．两个取值域 | 相同的加权算术和在除数表上是双线性型，在 Li–Liu 原稿中是一个 Hardy 方向的读出。 | 全范数 S 的原始核同时用 $a-b=\pm kN$ 和 $a+b=kN$ 的所有尺度。固定 $Z_N$ 的复权延拓没有给出对这些方向的范数不等式。 |

[草稿] $c_N(d,e)$ 可由 CRT 直接算。所有 $d,e\le M$ 的精确数据比筛法所称的短水平 I 型**估计**强得多。这里的判定限于 T14 的除数卷积族，未声称类数或模 2 后再提升等其他检测器也是这种单项式取值。T14 §3.3 的无双零耦合保留了边际与指定的少数矩。若施加全部带标号的反射数据，双 Möbius 反演已固定原配对。[T14 §2、§3.3](17-exactness.md) · [整除表反演与权修正](../proofs/T15-spectrum.md)

## 2　A．谱展开、整数点与恢复公式

**除数谱。** [已知定理+出处，草稿应用] 在 $(0,1)$ 内取光滑 $W_N$，使每个采样点 $a/N,\ 1\le a\le M$ 处都等于 1。于是 $Z_N$ 恰是 Motohashi 的固定和 $B_N(s,w;W_N)$。在 $b<\Re s<0,\ \Re(s+w)<2b-2,\ b<0$，其分解由一个显式留数项、一级 Maass 和、偶权全纯和及实轴连续谱组成。尖谱的算术因子为
$\lambda_f(N)L_f((1-s-w)/2)L_f((1+s-w)/2)$。连续谱为 $N^{-ir}\sigma_{2ir}(N)$ 乘四个 zeta 因子、除以 $|\zeta(1+2ir)|^2$。附稿 (2) 给出全部常数、奇偶号和三个 Bessel 变换，(3) 在固定收敛域取有限阶导数，给任意 $(s,w)\in\mathbb C^2$ 的精确谱展开。全域公式每轴至多取 $N-2$ 阶导数。实际恢复可直接选 $\Re s=2,\Re w=8$，用除数对合 $\sigma_s(a)=a^s\sigma_{-s}(a)$ 将两条线送入原始收敛域，代价转入测试函数随高度增长的导数。[Motohashi 1994，§§3–4](https://www.numdam.org/articles/10.24033/asens.1700/) · [完整谱式 (2)、(3)](../proofs/T15-spectrum.md)

**整数点。** [已知定理+出处] 对正奇数 $m,n\ge3$，比较 $(E_{m+1}-1)(E_{n+1}-1)$ 的 $q^N$ 系数，即得权 $m+n+2$ 的一个 Eisenstein 系数、尖系数的线性组合及两项低权扣除。以 $m=n=3$ 为例，结果是 $(\sigma_7(N)-\sigma_3(N))/120$。$m=n=1$ 则出现 $-N\sigma_1(N)/2$。在同一个有限算术和上，两种计算精确一致。任意光滑插入的三类谱项没有逐项消失的推论。Deligne 控制首项归一的每个全纯本征形式，“知道全部整数值”和“只知道每个尖形式的大小”是不同的输入。[整数权精确式 (4)](../proofs/T15-spectrum.md) · [Deligne](https://www.numdam.org/item/PMIHES_1974__43__273_0/)

**素数幂读出。** [草稿] 写 $b_d=-\mu(d)\log d,\ B(z)=(1/\zeta)'(z)$，令 $\delta=\log(1+1/M)$，$K_\delta(t)=\frac{\delta}{2\pi}\mathrm{sinc}^2(\delta t/2)$，其中 $\mathrm{sinc}(x)=\sin(x)/x$。对 $c,c'>1$，有

$$
\begin{aligned}
R_\Lambda(N)
 &=\sum_{a+b=N}\Lambda(a)\Lambda(b)=b^t C_N b\\
 &=\int_{\mathbb R^2}K_\delta(t)K_\delta(u)
 Z_N(c+it,c'+iu) B(c+it)B(c'+iu)\,dt\,du .
\end{aligned}
$$

$\widehat K_\delta$ 支撑在 $[-\delta,\delta]$，恰好隔开 $\log d$ 与所有不同的 $\log m$。双积分绝对收敛。用有限 $B_M(z)=\sum_{d\le M}b_d d^{-z}$ 可将两条线都取在实部零。要排除真素数幂也可用 $b_d=(\mu*\Lambda_1)(d),\ \Lambda_1=1_{\mathbb P}\log$ 与有限多项式。中心窗和互素限制或者放进 $C_N^F$，或者放进 $b_{F,N}=\mu*(\Lambda F_N)$，其中 $F_N(a)=1_{(a,N)=1}\phi(a/N)$。附稿分别给出 sinc 核有限高度的绝对尾界、Gaussian 截断及其误差传播。[积分线、截断与误差 (1)–(4)](../proofs/T15-readout.md)

## 3　B．Li–Liu 多要的恰好是哪一项

[依赖预印本: Jiamin Li–Jianya Liu] $T_N$ 是奇 Dirichlet 特征的两个 $L'/L$ 的平均，减去精确对角与连续 Beta 模型后，在 Hardy 条带 $1/L<\Re s<1/8$ 构造的紧自伴算子。它的本征值是四元数谱函数 $\mathcal X_N(q)$ 的构件。GRH$(N)$ 指本原导子整除 $N$ 的全部 Dirichlet $L$ 函数。方向与全范数分别满足以下等式。

$$
\begin{aligned}
c_\phi\mathfrak S(N)-N^{-1}b_{F,N}^t C_N b_{F,N}
 &=\langle T_Nv_N,v_N\rangle,\qquad \|v_N\|^2\ll_\phi1,\\
\mathrm S(N;h)\quad &\Longleftrightarrow\quad
 \sup_{\|v\|=1}|\langle T_Nv,v\rangle|
 \le\frac{\mathfrak S(N)}{2h(N)\sqrt{1-\eta_N}},
 \qquad \eta_N=\frac{h(N)^2L^3}{N\mathfrak S(N)} .
\end{aligned}
$$

先指定正函数 $h\to\infty$，最终 $\eta_N\le1/4$。再对每个充分大的合格偶数，要求 $\mathcal X_N(q)$ 在开半空间 $\Re q>1-\eta_N$ 无零点。GRH 给 $\|T_N\|\ll L^2$。S 要额外估计**三个核相减后的算子范数**。在固定 $Z_N$ 上能翻译出的推论为中心、互素、归一化的读出 $G(N)=c_\phi\mathfrak S(N)+O_\phi(\mathfrak S(N)/h)$。若用全部 $(Z_H)_{H\ge2}$，可以先重建原始同余核，再把 S 等价写成上面的上确界。在一级 Maass Fourier 系数的点态界、对谱大筛沿 $N$ 的一致性、三重积周期三种提议中，原稿没有把其中任何一种指定为该上确界。[依赖预印本: Fu 的形式化反证] 更强的 R 已有反证，某些预定 $h$ 的 S 也失败，存在可用 $h$ 的 S 仍开放。[本地原稿 p.4](../refs/li-liu-conditional-goldbach.txt#L173) · [逐式核对与全族的翻译](../proofs/T15-li-liu.md) · [Fu 的反证与各版本 S](https://github.com/RaymondVoldemortFu/li-liu-spectral-hypotheses-lean/blob/56090686f4dcc16147ea74548d52184b2cfa89cb/README.md)

[草稿，依赖预印本: Li–Liu] 原工程链三较弱，只需存在固定 $\kappa>0$，使每个大偶数的方向误差至多 $(c_\phi-\kappa)\mathfrak S(N)$。这给 $G(N)\ge\kappa\mathfrak S(N)$，剔除指数至少为 2 的素数幂后，有序中心素数对仍有 $\gg_\phi N\mathfrak S(N)/\log^2 N$ 个。该判据保留了符号。直接以固定向量上的绝对误差代替全范数，也只能证明该向量的结论。[T12 链三](15-trajectory.md#L194) · [原作者发布页](https://mrc.sdu.edu.cn/english/info/1018/1514.htm)

### 截至 2026-12-09 的结果范围

| 对象 | 本轮核到的结论与适用范围 |
|---|---|
| 11 月 Alpöge–Claude 档案 | [已知定理+出处，工程基线] 11 月公开 Lean 的终命题对任意模数、任意 Dirichlet 特征给临界带内零点实部 $1/2$，包含 $\zeta$。证明中使用高秩自守形式的事实不扩大终命题。12 月 5 日 Banks 讲解的是同一族。[归档终命题表](https://github.com/leanprover-community/riemann-hypothesis#readme) · [Banks](https://arxiv.org/abs/2612.09198) |
| 12 月 7 日另一次发布 | [依赖预印本: Alpöge–Claude 后续公告，按章程采用其已宣布结果] 另包列出所有数域的 Dedekind zeta ERH、非平凡不可约 Artin 全纯性、Dedekind 商的全纯性。公开件是命题文件。前两项合用，有限 Galois 扩张的 Dedekind zeta 按不可约表示分解，得有限像 Artin $L$ 函数的 GRH。这个推论包括有匹配有限像参数的 GL(2) 及其有限张量积。作者还把有理椭圆曲线的 motivic RH 描述为相信已奏效的方向。即使该特例成立，也只涉及相应权二形式。三条公布命题都没有量化全部 Maass 形式。[作者 12-07 公告](https://x.com/__alpoge__/status/2130080183470411888) · [41 文件逐项对照，§IV](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/#sec-first) |
| 其他已出现的 GL(2) 特例 | [依赖预印本: Baiying Liu v2、Axiom Math] Liu 12-03 的定理 1.4 与 §28 给全实或 CM 底域上每个秩的**某些**尖表示，例如有限阶特征的循环自守诱导，要求切出场等满足文中条件。推论 28.1 处理有限像参数、全实或 CM 分裂域及规定扭转。包含特征值 $1/4$ 的若干二面体、四面体、八面体 Maass 例。若两个局部参数均匹配这类 Artin 参数且合成场仍满足条件，则其张量的 Artin 因子给相应 Rankin–Selberg 例（这里是局部因子相乘的推论）。Axiom 的独立 ERH 档案处理全实、CM 的 Dedekind zeta 和规定的 Hecke 特征，列出三个引作文献公理的输入。两者都与 11 月 Dirichlet 终命题区别列账。[Liu v2，§28](https://arxiv.org/html/2612.00545v2#S28) · [Axiom 论文](https://hexagonmath.org/2611.01389v1) · [Lean 输入](https://github.com/AxiomMath/erh-totally-real) |
| Selberg $1/4$、Maass 的 Ramanujan–Petersson | [已知定理+出处] 一级及若干小级已验证无例外特征值，一般同余级尚未查到 $1/4$ 定理。Kim–Sarnak 给 $\lambda_1\ge1/4-(7/64)^2=975/4096$。未分歧有限素处的酉 Satake 参数有 $p^{7/64}$ 界，全体 Maass 的单位圆结论仍开放。Axiom 的 Ramanujan–Petersson 仓写明对象是权 $k\ge2$ 的**全纯**尖形式。Unterberger 的 Maass 声明已由作者注明命题 8.4 错误。[Kim–Sarnak，附录 2](https://doi.org/10.1090/S0894-0347-02-00410-1) · [Booker–Lee–Strömbergsson](https://arxiv.org/abs/1803.06016) · [Axiom 的定理陈述](https://github.com/AxiomMath/RamanujanPetersson/blob/dd91d58/README.md) · [Unterberger v18 说明](https://arxiv.org/abs/2001.10956) |
| 一般 GL(2)、GL(2)×GL(2) 与三重积 | [已知定理+出处／依赖预印本: Humphries–Yang、Hu–Michel–Nelson] 对本问题所需的任意 Maass 形式及相关 Rankin–Selberg、三重积族，未查到普适 GRH，也未查到所有参数上一致的逐形式 Lindelöf $L(1/2+it)\ll_\epsilon C^\epsilon$（$C$ 为解析导子）。可核的新结果包括素级 $p$ 的 $f$ 与固定一级 $g$ 的 $p^{1/2-1/524+\epsilon}$ 次凸界、2026 年 6 月数域上 GL(2) 对的显式次凸改进，以及三重积在指定分歧条件下的次凸界。12 月条目 Han 给 GL(3)×GL(2) 的特定谱方向次凸界。Wang 的 GL(2)×GL(2) 短谱矩稿已在 11-02 撤回。即便今后取得个别 $L$-值的最优大小界，要从大小界估计 Li–Liu 相减后的核，仍须控制各项的相位。[Aggarwal 等](https://arxiv.org/abs/2412.12410) · [Humphries–Yang](https://arxiv.org/abs/2606.11451) · [Hu–Michel–Nelson](https://arxiv.org/abs/2207.14449) · [Han](https://arxiv.org/abs/2612.09870) · [Wang 撤稿记录](https://arxiv.org/abs/2610.27804v2) |

时点检索包含 12-08、12-09 的公开更新、arXiv 十二月数学数论月表、原稿版本记录及作者、形式化项目的公开说明。表中“未查到”指此范围的公开结论。本稿的算术反演与对数幂次数下界均无条件。更强的一端下界用普通 RH，Hardy 方向的结论用原稿规定的 Dirichlet GRH。[arXiv 十二月月表](https://arxiv.org/list/math.NT/2026-12?show=2000) · [11 月档案及范围](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/)

## 4　C．哪些插值能控制误差

1. **唯一性。** [草稿] 每坐标取 $1,3,\ldots,2M-1$，矩阵 $A_{j,d}=(d/M)^{2j+1}$ 可逆，故整个有限指数多项式已确定。用无限样本时，实频率使差函数 $F(1+2z)$ 在虚轴有界，乘 $M^{-(1+2z)}$ 后在右半平面有界。Carlson 的半平面条件或 Blaschke 零点条件均能证明唯一。仅凭圆周上的粗型 $\log M$ 判断 Carlson 不适用，会漏掉这条方向增长信息。Pólya 的整值小型刚性要求严格的型限制，未归一化的奇权样本可指数增长，归一化又丢失整值性。[Pila](https://people.maths.ox.ac.uk/pila/carlson.pdf) · [Pólya 原文](https://doi.org/10.1007/BF03014836) · [奇权反演](../proofs/T15-interpolation.md)
2. **精度。** [草稿] 全表反演时 $\log\kappa_\infty(A)=(\log2+\pi/2)M+O(\log M)$，双坐标条件数为其平方。若只要一个泛函，可直接检验读出向量 $A^{-t}b$ 的一范数及已知样本的绝对精度。若用奇幂多项式逐除数逼近 $b_d=-\mu(d)\log d$，一致误差 $\ll1/(hL^2)$ 足以付清目标标量误差。而一致误差 $<1/2$ 已迫使最高幂 $\ge M/\pi^2-O(\sqrt M)$。证明比较连续两个 4 的倍数与其中的平方自由整数。精确重建的最高单端幂 $2M-1$、乘积权 $4M$ 足够，最高环境尖空间维数 $\asymp N$。这些下界针对指定的奇次除数幂基。若同时利用 T14 的端点幂、端点遮罩或直接估计有符号双端泛函，所需最小权数目前未知。[条件数、精度不等式与根数证明](../proofs/T15-interpolation.md)
3. **幂和与频率密度。** [已知定理+出处，草稿应用] Turán–Nazarov 对 $m$ 项指数和从正测度集传播控制时，损失含 $(C|I|/|E|)^{m-1}$。整数采样点本身测度为零。在这里每轴有 $M$ 个可见频率，最小间距约 $1/M$。若另证只有少量有效项，并给其余项对指定有符号读出的尾界，才可用稀疏幂和方法降低代价。Beurling–Malliavin 的完备半径针对实频率指数系在区间上的完备性，不能从实权轴上的离散 Laplace 矩推出稳定的 Fourier 值。将来若给出频谱间隔、采样框架下界和一致范数控制，则可另行计算误差。[Nazarov](https://www.mathnet.ru/eng/aa397) · [Beurling–Malliavin 原文](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6032-11511_2006_Article_BF02392477.pdf)
4. **两种不同的解析延拓。** [已知定理+出处，草稿应用] Hida 族在 $p$ 进权空间内插普通本征形式（Eisenstein 插值另有 $p$ 处修正）。它提供同余信息。要用于这里须给复绝对值、谱归一化与所用算子之间的比较。Bernstein–Reznikov 在给定实李群表示中延拓解析向量以估三重积等自守量。套用须先把本题的有限和实现为相应向量或周期，再控制其范数对 $N$ 的增长。两条理论均未提供从全部奇权到 S 的比较式。[Hida](https://www.numdam.org/item/ASENS_1986_4_19_2_231_0/) · [Bernstein–Reznikov](https://arxiv.org/abs/math/9907202)
5. **小实部、有界虚部。** [草稿] 在除数区间 $d/M\in[\eta,1]$、固定 $\eta>0$，若能另取区间矩和其余部分的尾界，则 $|\Im s|\le T,\ \Re s$ 有界时的归一化 $d^s$ 可由次数 $O_\eta(1+T+\log(1/\varepsilon))$ 的奇幂多项式逼近。对全部除数逐个取系数，任何总质量 1 的非负有限高度核要将相邻最高频率串扰压到一半以下，须 $T\gg M$。在 $c>1$ 上 $(1/\zeta)'(c+it)$ 的均方为 $\sum |b_d|^2 d^{-2c}>0$（绝对收敛后取长平均），高度衰减来自测试核。**Li–Liu 的指定方向允许截短高度。** 在其端点 Mellin 线 $\Re s=2/L$ 上，参考向量截在 $|\Im s|\le T$ 的二次型尾为 $O_{\phi,A}(L^2(1+T)^{-A})$。对 $h=\log\log N$ 可取 $T=L^\epsilon$，仍缺此短矩形内部的抵消。该结论没有将除数权变量的频带同步缩短。[除数频率与误差](../proofs/T15-readout.md) · [端点 Mellin 截断 (5)](../proofs/T15-li-liu.md)

## 5　D．障碍与假权

| 检验 | 结论 |
|---|---|
| B1，一个对数 | [草稿] $\sum_{a<N}\Lambda(a)^2\asymp NL$，自然主项为 $N\mathfrak S(N)$。把每个 CRT 格换成密度后，逐格按取整误差至多 1 付费，预算达 $\asymp N^2L^2$。必须利用这些误差在固定 $N$ 上的符号。一端逐除数或均方估计只控制换权的代价，不能给出主项。Li–Liu 的模型对消后要估的正是指定方向或更强的全范数。 |
| B2，奇偶障碍 | [草稿] 全表 $c_N$ 只问整数整除性，替换任何端点权都保持它。真实 $\Lambda=1*b$ 却把所有长短除数上的带符号 $-\mu(d)\log d$ 一起放回。精确回代识别真权。把这些带符号项改用绝对值、短模数分布或各个本征值的大小，缺少排除假模型的下界。 |
| Liouville 假素数 | [草稿] 对支撑在 $\lambda=+1$ 上且 $w(1)=0$ 的权，素数上 $b_w(p)=(\mu*w)(p)=0$，真实 $b(p)=\log p$。在 $\Re z>1$ 且绝对收敛时 $B_w(z)=(\sum w(n)n^{-z})/\zeta(z)$，一般有限支撑直接用 $b_w$ 的有限多项式。选择真 Euler 对数导数是引入区别的算术步骤。随后公共投影对两种权均精确。 |
| Droll 稀释权 | [依赖预印本: Droll §10] $0\le w\le2\Lambda_1$，能在指定 $N$ 删除全部 $w*w$ 表示，同时保留原文的前缀及特征等测试精度。在被删素数 $p$ 上 $b_w(p)=0$。按 $\Lambda_1$ 比较也有 $b_{\Lambda_1}(p)=\log p$。照用真 $b$ 算出的是真权的加性自卷积，并未给稀释的 $w$ 作下界。若另给全部单端带权整除和 $\sum_{d\mid a,\ a<N}w(a)$（对每个 $d$），从大除数向下反演即可恢复 $w(a)$。Droll 保留的是文中指定的分布精度。[Droll 原文 §10](../refs/droll-exceptional-0129.txt#L2324) |
| 孪生素数 | [草稿] 取 $Z_{X,h}^{-}(s,w)=\sum_{1\le a\le X}\sigma_s(a)\sigma_w(a+h)$。同样的除数投影在两轴以 $X+h$ 作上限，精确给 $\sum_{a\le X}\Lambda(a)\Lambda(a+h)$。Motohashi 的普通移位 $A_h$ 有相应平滑谱展开。差为 2 时，取正的主项需保留符号，且无穷多对要求 $X\to\infty$。正权的普通 $q$-级数乘法取 $q^N$ 和模 $N$ 奇特征提取固定和的机制，都不能原封搬到固定差。[Motohashi，普通与对偶两种移位](https://www.numdam.org/articles/10.24033/asens.1700/) · [Li–Liu §8](../refs/li-liu-conditional-goldbach.txt#L2679) |

## 6　E．小数值

[数值证据] 下表用 $H=8M$ 的 Gaussian 系数投影，高度截到 $12H$。$E_K$ 是真实中心窗一端函数在全体端点上的最小均方误差，试验 $K=\lceil L^2\rceil$ 个奇权，充分门槛为 $1/(L(\log L)^2)$。表中的零为双精度相减结果。

| $N$ | $R_\Lambda$ 直接值 | 恢复绝对误差 | $\log_{10}\kappa_\infty(A)$ | $E_K$ / 门槛 |
|---:|---:|---:|---:|---:|
| 1,000 | 1,880.070221 | $6.82\cdot10^{-13}$ | 979.72 | 20.49 |
| 10,000 | 16,855.213723 | 0 | 9,828.18 | 53.98 |
| 30,030 | 156,342.353161 | 0 | 29,521.80 | 77.52 |
| 100,000 | 176,573.649814 | 0 | 98,317.32 | 108.53 |

Gaussian 读出采用五个高度，并用素数幂筛独立核对真值。$N=32$ 另用两条实部不同的竖线直接求积。精确 sinc 核也做了 9 次硬截断。在 $N=1000$，将高度从 $16\pi/\delta$ 提至 $1024\pi/\delta$，绝对误差从 47.28 降至 0.7439。两种核的尾速率有显著差异。[可复现程序、完整 CSV 与误差约定](../experiments/T15-interp/RESULTS.md)

## 7　诚实概率与第一个可独立判定成败的步骤

**主观概率。** 原定“两个谱域相同，从 Deligne 直接得到 S”的那条推理已有对象错配。对更弱的事件“未来两年，仅沿整数权/除数谱路线，补出新的逐偶数有符号估计，证明链三的正比例方向下界”，我给 **0.02%**。期限从 2026-12-09 起算。

**第一个独立检验已有判决。** [草稿] 固定原稿中心窗，令 $g_N=F_N\Lambda$，尝试用 $U_P(a)=\sum_{d\mid a}P(d/M)$ 逼近它，以一端全区间均方 $E_K=N^{-1}\min_P\sum_{a<N}|g_N(a)-U_P(a)|^2$ 支付反射误差。对任意固定 $B$，最高次数 $\le L^B$ 时 $E_K\asymp_\phi L$。证明在 $p/N\in(1/3,1/2)$ 比较 $p,2p$ 与 $2p$ 附近的素数，逐段强迫多项式穿越固定阈值。只使用单变量素数定理。采用 RH 时，排除范围扩到最高次数 $\le c_\phi'\sqrt N/L^2$。这一步可单独审，需保留全区间均方的量词。[根数论证与短区间输入](../proofs/T15-interpolation.md)

仍可独立尝试的下一项是固定上述 $K=\lceil L^2\rceil$ 的最小二乘解，令 $r=g_N-U_P$，检验能否对每个大偶数证明 $\big|\sum_{a<N}U_P(a)r(N-a)\big|=o(N\mathfrak S(N))$。这个混合项只含一端的真素数权，允许用独立的单素数工具判定。即使通过，仍须估 $r(a)r(N-a)$ 的有符号和。目前没有由奇权矩、GRH 或已知 GL(2) 特例给出的逐点结论。
