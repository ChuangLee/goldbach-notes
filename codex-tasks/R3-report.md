# R3 独立审稿 · T6–T10

2026-12-09。**影响验收的三处边界**是 B7 的窗口起点、T7 的真值输入与证伪量词、T9 粗数奇质量的逐目标下界。B7 的任意移动窗口版本有反例。T7 的三个指定证书通过。T9 的两条不等式合用确实足够，目前仍缺独立证明。

按章程采用 RH、Dirichlet GRH 及标注的探索阶段输入。下文“成立”指写明前件后的命题，“有缺口”指出缺失的前件或推理，“错误”给出反例。史例核对的是作者、定理陈述、实验数字和发表材料的覆盖范围。此次在临时副本重放了本工程的数值证书。[章程](../CLAUDE.md) · [障碍检查表](../notes/01-landscape.md) · [复算结果](../experiments/R3-check/RESULTS.md)

## 一、按严重程度排列的裁决

### 1. B7 的任意移动窗口版本错误，证明稿的固定起点版本成立

[障碍表 B7](../notes/01-landscape.md) 写“在 $2m-1$ 个连续位置上”。若允许起点 $J=J(m)$ 任意，即使固定 $a=1,h=18$，这个量词也是错的。对 $0\le j<2m-1$ 取各不相同且不整除 $h$ 的素数 $p_j$，用 CRT 同时解

$$
J\equiv-j-a h^{-1}\pmod {p_j^2}.
$$

于是每个 $a+h(J+j)$ 都有平方因子，整段 Möbius 值为零。一维零输出即可逐点精确。取 $m=3$ 和 $p_j=5,7,11,13,17$，一个解是 $J=6765910218$。这个反例针对 $\mu$，已足以否定同时声称对两种符号成立的移动窗口版。若另给 $0\le J\le Cm$、$C$ 固定，前缀指数和相减仍有原界，进展中平方自由计数误差仍为 $O_{h,C}(\sqrt m)$，同一证明可以延伸到该范围。建议障碍表逐字写出“固定 $1\le a\le h$，$j=0,\ldots,2m-2$”。[T10 正式量词及矩阵证明](../proofs/T10-cofactor.md) · [CRT 与 Hankel 实验](../experiments/R3-check/check.py)

### 2. T7 的有限证伪成立，须保留盒、期望层和起始量词

**成立。** 对主实验的素数幂盒，$u_i=2\Lambda(i)$。从上界表就能恢复 $\Lambda=u/2$，甚至能另算 $r_\Lambda=\sum_i u_i u_{N-i}/4$。这是实验已知的信息。优化对 $w$ 只施加盒约束；C5、C6 的右端为零，C7 的宽度来自另一个一阶混合和。程序在建立模型时确实计算真卷积作核对，行的右端和正性证书均未把它当下界。故“算术行对真权成立”和“没有直接输入目标值”成立；“完全不知道真权仍逼出这些值”**错误**。额外的奇偶支撑掩码只用于对照，例如限制到 $\lambda(i)=+1$ 就删掉了 $i=2$ 的真权。[层级与两个对照盒](../notes/10-tool-by-duality.md) · [建模及预算代码](../experiments/T7-duality/hierarchy.py)

**成立。** 在 $Q=12$，$N=98$ 或 $512$ 任一反例就足以否定“对每个 $N\ge50$ 的偶数，C1–C8 强迫正性”。两份证书在 $Q=32$ 也成立。由这些有限 $N$ 推翻“存在 $N_0$，对所有偶数 $N\ge N_0$ 强迫正性”**有缺口**，需要无界的反例族。笔记 §4 明确保留了这一点。目标为零指互补边乘积为零，证书的总权严格为正。真实素数仍有 $98=19+79$、$512=3+509$。百万级浮点残差仍按数值证据分级。[零权及量词原文](../notes/10-tool-by-duality.md) · [证书重放](../experiments/R3-check/replay_t7.py)

**成立，另有一个可证的无穷族。** 对**仅施于均值**的一阶检验，若 $N/2$ 不是素数幂，将每条有支撑的互补边定向。两个等概率原子在边两端交替取 $2\Lambda,0$，孤点都取 $\Lambda$。于是 $\mathbb Ew=\Lambda$，$\mathbb E(w_i w_{N-i})=0$，盒、增广 PSD 和 C4 的乘积上界都满足。$N=12k$ 即给任意大的此类 $N$。孪生边按 $\lfloor i/2\rfloor\bmod2$ 染色。若 $N/2$ 是素数幂且强制真均值，则 PSD 给 $M_{N/2,N/2}\ge\Lambda(N/2)^2$，如 $N=98$ 的中心 $49$；该处 C8 零权靠的是改变均值。这个反例的底层是盒、PSD 与 C1–C4。若读成“在完整 C8 之上再加一阶行也失败”，这个推论**有缺口**。在 $N=60$，两原子均值虽为真，二阶矩量却已被 C5 的正下界排除。要求每个原子逐一过行，或把一阶行乘以未知权，也需要另证。[笔记 §1](../notes/10-tool-by-duality.md) · [独立二染色检查](../experiments/R3-check/check.py)

### 3. T9 候选 1 的恒等式成立，两条逐目标不等式都有缺口

取笔记的中心段 $I$、$z=N^{1/4}$、$v=N-p$、$M=\mathfrak S(N)\#I/\log N$，并取充分大偶数。$P^-(v)>z$ 蕴含 $\Omega(v)\le3$，因为四个因子计重数的积会超过 $z^4=N>v$。中心段中 $v>z$，素数补数都入 $B_1$。因此有两个独立的计数表达

$$
 O_z=\sum_{p\in I\cap\mathbb P}\log p\,{\bf1}_{P^-(v)>z}\frac{1-\lambda(v)}2,
 \qquad B_1=O_z-B_3.
$$

**条件蕴含成立。** 在同一 $N,I,z$ 上若有 $B_3\le3M/4$ 和 $O_z\ge7M/8$，相减即得 $B_1\ge M/8$。第二端再乘 $\log v\ge\log(N/3)$ 得 $R_{\Lambda_1}(N)\gg\mathfrak S(N)N$。中心段存在一对的充要条件为 $O_z>B_3$。$3/4$ 和 $7/8$ 是给出固定裕量的充分门槛。单有上界容许 $B_1=B_3=O_z=0$，单有下界容许 $B_1=0,\ B_3=O_z=7M/8$。[候选 1 的定义与两步](../notes/12-wild-proofs-atlas.md)

**未证的两步不同。** 三因子上界需要按 $z<a\le b\le c$（含重复素因子）对 $N-abc$ 计素并合计，给出对所有目标一致的常数。在同一带权粗数池上记总质量为 $A_z$、带 $\lambda(v)$ 的质量为 $L_z$，则奇质量下界等价于 $A_z-L_z\ge7M/4$。无筛选的 CK 既没有这个筛选条件，其 $o(N)$ 误差也未指定达到 $M\asymp\mathfrak S(N)N/\log N$ 的尺度。陈氏定理容许补数有两个素因子，同样没有给这条下界。[依赖预印本: Lin 反射粗数定理] 定理 1.3 的逐目标筛限是 $\exp((\log N)^\alpha)$，固定 $0<\alpha<1/2$；定理 1.4 允许固定幂 $N^\delta$，给全段、无 $\log p$ 权的 $P_f$ 在 $X<N\le2X$ 求和的负主项。这里要的是 $\delta=1/4$、中心段、每个目标的下界。从 $B_1$ 的实测或预期真值倒推 $O_z$ 会循环。若第一端换成稀释权 $w$，同一分拆至多给 $w$ 与真素数指示的混合下界，不能据此给两端都取 $w$ 的卷积下界。11 个归档样本独立重算给 $O_z/M=1.085013$–$1.247040$，$B_3/M=0.055725$–$0.095068$。[Lin 定理 1.3–1.4](https://zenodo.org/records/24635814/files/QuantitativeReflectedChowla_RoughPrimeParity.pdf) · [复算结果](../experiments/R3-check/RESULTS.md)

### 4. 影响复用的两处文字细节

- **T7 C4 的孪生单权行有文码差异。** 笔记 §2 末说半区间与目标定义域相交。实现中双权行取 $i\le X-2$，单权行取两半的整个 $1\le i\le X$。例如 $N=60,X=59$，上半单权行含 $w_{59}$，截到 $57$ 的行中这个系数为零。两种单权行各有真权的点态上界。归档孪生模型应按代码注明口径；本次指定的三个哥德巴赫目标两种范围一致。[C4 定义](../notes/10-tool-by-duality.md) · [实现中的两条求和范围](../experiments/T7-duality/hierarchy.py)
- **T9 §4.2 的 CK 格模数需注明约化。** 若已把公因子 $g$ 除掉，应写 $h=N/g$。由 $h-mn=au,\ h-rs=bu$ 消去 $u$ 得 $bmn-ars=h(b-a)$。把右端在所有分支都写成原始 $N(b-a)$ 是错误的。单看消元，取 $N=60,g=3,h=20,a=7,b=11,u=1,mn=13,rs=9$，左边为 $80$。这是对写法的反例，CK 的带标记估计另有盒与互素条件。若行中的 $N$ 已重新命名为约化目标，应明说。[工程内原推导 §2](../notes/06-corradi-katai-transfer.md) · [图谱 §4.2](../notes/12-wild-proofs-atlas.md)

## 二、其余推导与证书的逐项验算

### T6 · 对角、Sidon 集和带局部约束的反模型

**对角吸收成立。** [依赖预印本: Droll 遗传加法能量] 设 $t=29/225$，非空 $A$ 大小为 $m$。有序四元组中两种排列对角共 $2m^2-m$ 项，重叠恰 $m$ 项。Droll 对固定 $k=2,\varepsilon>0$ 给 $E_2\ge m^4/X^{t+\varepsilon}$。当 $m\le X^{29/450}$，有 $m^4/X^{t+\varepsilon}\le m^2X^{-\varepsilon}\le 2m^2-m$。这给充分范围；对固定 $\varepsilon$，$m^2\le X^{t+\varepsilon}$ 也已足够。不能把结论扩成所有阶数都由同一对角吸收；第 $k$ 阶的这个充分条件为 $m^k\le X^{t+\varepsilon}$，原定理的起点依赖 $k,\varepsilon$。[T6 §3](../notes/09-exception-structure.md) · [Droll 定理 1.2](../refs/droll-exceptional-0129.txt)

**只用遗传能量的第一步反模型成立。** 令 $s$ 为奇素数，$u_i=2si+(i^2\bmod s)$。若两对等和，低位之和小于 $2s$，故指标和相同，模 $s$ 的平方和也相同。因 $2$ 可逆，两指标的积相同，故两对是同一二次多项式的无序根。任意 $b$ 点子集都满足 $E_2=2b^2-b$、$\#(B+B)/b=(b+1)/2$。平移和乘二保留这些关系。取 $s\asymp X^{t/2}$ 时宽度 $O(X^t)$，故 $M_k(B)=b^{2k}/E_k(B)\le\#(kB)\ll_k X^t$，可吸收进 $X^{t+\varepsilon}$。因此所列全局界允许**每个正比例子集**的倍增随 $m$ 发散。四个小素数对应的 2,212 个非空子集全部符合精确公式。[T6 §4](../notes/09-exception-structure.md) · [独立逐子集计数](../experiments/R3-check/check.py)

**同时要求数列局部遗传能量的较强反模型也成立。** 与外部目标界比较时用 [依赖预印本: Karalis–Cleveland 数列例外界、Wang 端点能量]。给定 $0<t<1/4,\delta>0$，先固定 $1/r<\min(t,\delta)$，再取素数 $s\to\infty$、$X=s^r$。每位 $<d=\lfloor s^t\rfloor$ 的盒取较大奇偶类，平移到档内偶数，以 $1/s$ 独立抽稀。规模以高概率为 $\gg X^{t-1/r}$，且 $\#(kB)\le(kd)^r\le X^t L^k$ 对大 $X$ 和所有 $k\ge1$ 同时成立。小于 $s$ 项的每条数列入选均值至多 1，阈值 $10L$ 的二项尾界胜过 $O(X^3)$ 次并集。对 $h\ge s,\ k\le L$，两组和的指标差 $w$ 有 $\lvert w\rvert<kh$；$qw$ 的低 $v_s(q)$ 位依次为零，因为各带符号数字绝对值 $<s$。后 $\lceil\log_s(2kh+1)\rceil$ 位给出单位 $(q/s^{v_s(q)})w$ 在足够大模数下的余数，唯一确定 $w$。因此 $\#(kB)\ll_r L^{r+3}h^{2t}\le\sqrt h$。$k>L$ 时 $\#(kB)\le kh$ 可被局部矩界吸收。小数列用 $M_k\le(\#B)^k$。较强长数列计数中的 $\exp(-c\sqrt{\log h})$ 同样由固定幂余量吸收，小数列须在该命题自身的对数门槛以上比较。[构造与全量词](../notes/09-exception-structure.md) · [Karalis–Cleveland 定理 3、引理 8、命题 12](https://zenodo.org/records/24701241/files/Goldbach-exceptions-under-GRH-a-bound-o-sqrtX.pdf)

此构造排除从**指定的计数与能量不等式**推出固定幂节省。它没有把模拟点实现成真实 $\mathcal E_X$，也没有构造一个权在整列目标上均无表示。Droll 的稀释权是 $\forall N\,\exists w_N$。若采 Wang 较强的指数 $3087/25000$，模型里的 $t$ 要同步更换；在旧 $t$ 下造的大集合不自动满足新指数。[Wang 两个不同端点](https://hexagonmath.org/2612.00686v1) · [T6 自举与删除检验](../notes/09-exception-structure.md)

### T7 · 八级行是否适用于真权

以下各行均对 **$\Lambda$ 和 $M=\Lambda\Lambda^T$ 的主模型成立**。普通素数权 $\Lambda_1$ 去掉了高次幂，例如在 $4$ 处 $\sum_{d\mid4}\Lambda_1(d)=\log2$，不等于 $\log4$。Droll 的 $\Lambda_1$ 结论不能直接替换这八级行。[T7 精确定义](../notes/10-tool-by-duality.md)

| 行 | 真权成立的理由、输入及使用范围 |
|---|---|
| C1 | 盒已用到素数幂表；真外积满足增广 PSD 和全部乘积盒界。总质量为 $\psi(X)$，Schoenfeld 的 RH 界从 $x\ge73.2$ 开始，整数 $1,\ldots,73$ 用宽度 8 逐项核验。[定理 10 (6.2)](https://doi.org/10.1090/S0025-5718-1976-0457374-X) |
| C2 | $49\le X\le10^6,\ 2\le q\le12$ 的**每个**整数端点重跑定点包络。单位类误差的 $\ell^1$ 和控制实、虚特征分量，主特征中心为 $X$。每个非单位类至多含同一底素数的幂，质量 $\le\log X\le b$。把所有非单位类合并后仍声称 $\le b$ 则错误，例如 $X=59,q=6$ 有 $5\log2+3\log3>6=b$。大 $X$ 的 Lee 界用 $x_0=e^{10}\ge q\ge3,\ x\ge x_0$ 的 **$\psi$** 行，将 $7.84909$ 放宽到 8 并舍去负项；$q=2$ 单算。扩展 $Q$ 的紧宽度按所测端点验证。[Lee 推论 1.1 表 1](https://arxiv.org/pdf/2301.13457#page=2) · [整数包络](../experiments/T7-duality/budgets.py) |
| C3 | 前缀复用 C1。两端相减花 $B(y)+B(y-h)$。当 $y\ge2h$，$(y-h,y]$ 内的每个 $p^j$ 均大于 $h$，在 $\binom yh$ 的 Legendre 公式第 $j$ 项贡献 1。各项非负，可同时求和并取两个上界之小。[前缀及区间复核器](../experiments/T7-duality/verify.py) |
| C4 | 两端都为大底数素数幂时 $S_R(it)=1$，且 $\Lambda(i)\Lambda(t)\le\log i\log t$。有小底数时显式指示补足上界。一端非素数幂时左边为零、右边非负。单权式同理。这使用小底数幂的识别，给的是上界。孪生单权行的端点差别见上文。[筛权生成](../experiments/T7-duality/hierarchy.py) |
| C5 | 令 $D_i(m)=w_i\log m-\sum_{d\mid m}M_{id}$。对真外积，$D_i(m)=\Lambda(i)(\log m-\sum_{d\mid m}\Lambda(d))=0$。Vaughan 展开中 $\mu_{>U}*1=\delta_1-\mu_{\le U}*1$ 消去 $V$，每半段一条 $\sum_{i,a\mid t(i),\,a\le U}\mu(a)D_i(t(i)/a)=0$。这是二次结构恒等式，未声称已有反射 II 型和界。[式 (1)](../notes/10-tool-by-duality.md) |
| C6 | 每半段只施加 $\sum_i D_i(t(i))=0$，真除数位置保留 $M_{id}$。既未把 $\Lambda(t(i))$ 填成第二因子，也未逐点施加 $1*w=\log$。后一组若全加，Möbius 反演确会恢复真权。归档中不同于真权的 C8 解也直接证明两条投影没有唯一锁定 $w$。[C6 定义](../notes/10-tool-by-duality.md) |
| C7 | 这是对真混合和 $F=\sum_i\Lambda(i)\mu(t(i))$ **逐目标校准**的预算。$N=66$ 时 $K_0=33$，但 $\lvert F\rvert=33.08844\ldots$，实际行用 $66$。62 个哥德巴赫目标有 11 个需扩大。枚举的对数包络及总质量截顶均对真权有效。渐近论证使用数学上可任意精度计算的整数包络，脚本的定长整数只在复算范围内使用。[依赖预印本: 反射 Corrádi–Kátai 混合端点] 的 $F=o(X)$、$K_0=o(X)$ 和定点误差 $O(\#\{p^j\le X\}/10^8)=o(X)$ 给 $K=o(X)$（首次足够的倍增至多损失因子 2）。从这里指定 $O(X/\log X)$ 速率有缺口。孪生实验用逐次核算。此行读取有符号的一阶真统计。[预算代码](../experiments/T7-duality/hierarchy.py) · [复算](../experiments/R3-check/check.py) |
| C8 | $\log m=\sum_{d\mid m}\Lambda(d)$；乘 $\log m=\log d+\log(m/d)$，再展开后一个对数，得 $\log^2m=\sum_{d\mid m}\Lambda(d)\log d+\sum_{ab\mid m}\Lambda(a)\Lambda(b)$。对 $m\le X$ 求和正好产生两条带取整的等式，与反射目标无关。[式 (2)](../notes/10-tool-by-duality.md) |

| 证书 | 独立重放裁决 |
|---|---|
| $N=60,\ Q=12$ | **成立。** C4 的有理秩一权零目标。C5 等式里 $M_{i,t}$ 的系数是 1，用盒界按其余系数的符号消去真除数，得到笔记式 (3)。上半段质量下界 14、反射倍数 2、$\tau=1946/1000$ 给 $15.429751$；完整外层 LP 对偶以有向区间给 $V_5(60)\ge36.318264$。这只认证下界。该例含高次素数幂的项仅为 $11+49$ 及其反序，总权 $2\log11\log7<9.333$。扣除后仍有正的真素数对质量。“首次在 C5”限于给定的约束顺序和此处的目标、盒与预算。 |
| $N=98,\ Q=12,32$ | **成立。** C8 秩一见证有 27 个非零素数幂坐标，中心 $49$ 删除。六个修正坐标为 $11,13,31,47,73,23$，区间修正绝对值均小于 $6.10\cdot10^{-12}$。 |
| $N=512,\ Q=12,32$ | **成立。** 96 个非零坐标，六个修正坐标为 $23,67,271,113,83,79$，修正绝对值均小于 $7.30\cdot10^{-12}$。 |

后两例的“精确”来自存在性论证。固定其余有理坐标后，校正坐标之间没有 $d\mid t(i)$ 或 $id\le X$ 产生的二次交叉项及平方项，故六条等式是仿射方程。区间消去证明各主元避零，唯一精确解落在通过所有不等式的盒内。互补边至少一端精确为零，取 $M=ww^T$ 即满足 PSD。还按 §4 的记述重放了 $N=2310$ 的 378 阶零矩量。整数 Gram 因子和行和误差界给增广矩阵最小特征值 $>0.00008621$，从而推翻了 SCS 试算的正值。重新生成的 5 个 CSV 与归档逐行一致，含 170 个正对偶。使用浮点求近似乘子不影响检验，因为最后重新定价的是有理乘子及全盒残差。[原始核验器](../experiments/T7-duality/verify.py) · [有向对偶重放](../experiments/T7-duality/verify_duals.py) · [复跑入口](../experiments/R3-check/replay_t7.py)

### T8 · 算术导数、状态数和模 3 模型

| 命题 | 裁决与证明 |
|---|---|
| 奇数上 $\lambda(n)=(-1)^{n'}$ | **成立。** 由 $p'=1$、Leibniz 律，$n'=\sum_{p^e\parallel n}e\,n/p$。奇 $n$ 的每个 $n/p$ 都是奇数，故 $n'\equiv\Omega(n)\bmod2$；$n=1$ 时空和为零。若原式扩至偶数则**错误**，$6'=5$ 而 $\lambda(6)=+1$。对 $n=2^a u$、$u$ 奇，通式为 $(-1)^{a+u'}$。[T8 §3](../notes/11-missing-definition.md) |
| 兼有加法与 Leibniz 律的导子必为零 | **成立，须保留定义域 $\mathbb Z$ 及通常的模作用。** $d(1)=d(1\cdot1)=2d(1)$，然后由可加性得 $d(n)=n d(1)=0$，也涵盖负数。若泛称一切环则**错误**，$\mathbb Z[T]$ 上的形式微分将 $T$ 送到 $1$。只在指定的一个 $a+b=c$ 上可加也不足以推出 $d=0$。[原文的环与作用](../notes/11-missing-definition.md) |
| 精确反射迫使状态区分所有正整数 | **成立。** 一个跨目标共用的 $D$ 读出真正的 $\mu$ 或 $\lambda$，每个充分大偶数 $H$ 对**全体** $0<n<H$ 有自治 $R_H$。若 $D(a)=D(a+d)$，先后施 $R_H,R_{H+2k}$，得到两端同时平移 $2k$ 后仍相等。对原碰撞另施 $R_{2(a+d)+2k}$，连接后得到同奇偶尾上周期 $2d$。取与 $a$ 同奇偶的 $c\in\{1,2\}$，选不同的大奇素数 $u,v\equiv1\bmod 2d$。$cu,cuv$ 在该尾部同余且平方自由，两种读出都变号。矛盾。只固定一个 $H$ 时，在 $0<n<H$ 用 $(s(n),s(H-n))$ 并交换坐标，域外可补为 $(s(n),0)$，总共至多九态。去掉符号读出时 $D(n)=n\bmod2$ 也能对所有偶数反射。结论计数状态，$[1,X]$ 上至少 $\lfloor X\rfloor$ 个，不能据此推导同阶比特数或运行时间。[证明 §1](../proofs/T8-reflection.md) |
| 局部模型 $\Delta_3(N-1)/N\to-5/12$ | **成立。** $3\nmid N$，在 $F_N$ 与 $S_3$ 两处都换为 $f_3(v)=\mu(3^{v_3(v)})$。六个单位类的 $\Lambda$ 质量各为 $N/6+o(N)$。$3\nmid v,\ 3\parallel v,\ 9\mid v$ 各占 $3,2,1$ 类，函数值依次 $+1,-1,0$；非单位输入只含底数 $3$ 的幂，总质量 $O(\log N)$。故 $F_N/N\to1/6$，$S_3/N\to-1/3$，$\Delta_3=S_3-F_N/2$ 给所报符号和常数。两种非零模 3 的目标均如此。若在 $3\mid N$ 时仍形式上用同一半数中心，单位类上 $f_3=1$，极限将是 $-1/2$。换回真实 $\mu$ 时余因子仍在。[T8 局部模型](../notes/11-missing-definition.md) · [两类目标的复算](../experiments/R3-check/RESULTS.md) |

### T10 · 迹、短除数、素幂链与 Hankel 秩

**迹式 (2)(3) 成立。** $C_d^v$ 的归一化迹是 $\mathbf1_{d\mid v}$。写 $\kappa=v/3^{v_3(v)}$，$b=\mu*\mu$。因 $3\nmid d$ 且 $1*b=\mu$，
$$
\sum_{3\nmid d} b(d)(\mathbf1_{d\mid v}-\mathbf1_{9d\mid v})
=\mathbf1_{9\nmid v}\mu(\kappa)=(1-2\mathbf1_{3\mid v})\mu(v).
$$
$3\parallel v$ 时最后一步恰翻一次号，$9\mid v$ 时两端皆零。对 $1\le n\le y<N$ 乘 $\Lambda(n)$ 求和，$v=N-n\ge1$ 可截到 $d\le N-1$，再交换有限和，得到 $F_N(y)-2S_3(y)=-2\Delta_3(y)$。程序对 $v\le10000$ 用卷积重建 $b$，另对八个目标逐个 $n$ 核对乘 $\Lambda(n)$ 之前的整数系数，以及短、长两段系数之和。这同时验证了所有前缀。[迹与进展的定义](../notes/13-cofactor-sign-object.md) · [复算](../experiments/R3-check/check.py)

**命题 P 成立，按章程取 Dirichlet GRH。** 对偶数 $3\nmid N$、$D=\lfloor N^{2/5}\rfloor$、全部 $0\le y<N$，核算分三步。[原证明 P](../proofs/T10-cofactor.md)

1. $(d,3N)=1$ 时，两模 $d,9d$ 的单位类主项相减为 $5y/(6\varphi(d))$。进展误差对这里的模数与端点一致为 $O(\sqrt N\log^2(2N))$，模 1 用 RH，有限小端点可平凡处理。若 $(d,N)>1$，该公因子的每个素因子都必须整除有权的 $n$。若存在两个不同的公因子素数，则两个进展都没有素数幂。若只有一个，则每条进展的总质量至多 $\log N$。合用 $\lvert b(d)\rvert\le\tau(d)$，误差为 $O(D\sqrt N\log^3(2N))$。[Ernvall-Hytönen–Palojärvi 定理 3](https://arxiv.org/abs/2003.01925)
2. RH 的 Mertens 界经双曲线分拆给 $\sum_{d\le x} b(d)\ll_\eta x^{3/4+\eta}$。为控制随 $N$ 变的互素条件，置 $M=3N,\ c_M(d)=\mathbf1_{(d,M)=1}b(d)d/\varphi(d)=(b*h_M)(d)$。对 $p\nmid M$，$h_M$ 的局部非恒定第 $j$ 项系数确为 $-(j+1)/(p-1)$。对 $p\mid M$，局部因子为 $(1-p^{-s})^{-2}$。故任一固定 $\sigma>0$ 有 $\sum_d\lvert h_M(d)\rvert d^{-\sigma}\ll_{\sigma,\eta}M^\eta$，每个充分大的 $p\mid M$ 只花至多 $p^\eta$。取 $\sigma=3/4+\eta$ 得 $\lvert\sum_{d\le x}c_M(d)\rvert\ll_\eta M^\eta x^{3/4+\eta}$。
3. 对固定 $M$ 先由分部求和令 $s\downarrow1$，$\zeta(s)^{-2}H_M(s)\to0$ 给 $\sum c_M(d)/d=0$。再用刚得的**一致**部分和界估有符号尾和，截断和为 $O_\eta(M^\eta D^{-1/4+\eta})$。乘 $y\le N$ 与第一步的误差平衡，$ND^{-1/4}$ 与 $D\sqrt N$ 同为 $N^{9/10}$ 量级。按给定 $\varepsilon>0$ 取小 $\eta$ 即可，一致覆盖最大前缀。

取 $\varepsilon<1/10$，短段为 $o(N/\log N)$，所以长段同阶小量与**这一模 3 列**的验收等价。$d>N/2$ 的素数 $d$ 在 $v=d$ 处已带系数 $-2$；删去长段会删到真正的素数补数。整族混合模数的总误差仍缺界。[T10 式 (3)–(4)](../notes/13-cofactor-sign-object.md)

**素幂链置换的符号成立。** 除数格中每条不可约元链 $p,\ldots,p^e$ 各加自己的一份底元，轮转后有一个长 $e+1$ 的循环。这些循环互不相交，故符号 $\prod_p(-1)^e=\lambda(u)$。$u=1$ 取空置换。若所有循环长至多 2 则保留符号，否则置零，恰为 $\mu(u)$。只记轮换型仍不能自治更新：$37,73$ 原来都给一个 2-轮换，减 18 后 $19$ 与 $55$ 的符号相反。[T10 §4.4](../notes/13-cofactor-sign-object.md) · [直接构造置换并数逆序对](../experiments/R3-check/check.py)

**B7 在证明稿的量词下成立。** 固定互素 $1\le a\le h$，$s_j=\mu(a+hj)$ 或 $\lambda(a+hj)$，$0\le j\le2m-2$。允许每个 $m$ 用新系统，要求该段内转移 $T$ 固定、读出线性、误差平方和 $o(m)$。证明的三个要点如下。[B7 的正式陈述](../proofs/T10-cofactor.md)

- $G_{ij}=\ell(T^{i+j}x)$ 分解为行 $\ell T^i$ 和列 $T^jx$；$\operatorname{Tr}(BT^j)$ 由 Cayley–Hamilton 满足阶至多 $r$ 的递推，允许奇异 $T$。两类的 Hankel 秩均至多 $r$。
- 真矩阵 $H_{ij}=s_{i+j}$ 的算子范数由 Parseval 界为 $\lVert \sum s_j e(j\theta)\rVert_\infty$。$\lambda$ 的 Frobenius 平方为 $m^2$；对 $\mu$，中段每个指标重复 $\gg m$ 次，固定互素进展中平方自由密度 $\prod_{p\nmid h}(1-p^{-2})>0$，由平方除数展开即得。故 $\lVert H\rVert_F^2\gg_h m^2$，而 $\lVert H-G\rVert_F^2\le m\sum\lvert s_j-g_j\rvert^2=o(m^2)$。向 $G$ 的列空间投影给 $r\lVert H\rVert_{\rm op}^2\gg_h m^2$。
- Davenport 及 GRH 下的 Baker–Harman 给普通 Möbius 指数和全频率界 $O_A(x/\log^A x)$、$O_\eta(x^{3/4+\eta})$。用有限加性特征限制进展；对 $\lambda=\mu*\mathbf1_{\rm square}$ 展开平方因子，幂次界可求和，对数界在 $d=x^{1/4}$ 分开。于是无条件 $r\gg_{a,h,A}(\log m)^A$ 对每个固定 $A$ 成立，GRH 下 $r\gg_{a,h,\epsilon}m^{1/2-\epsilon}$。若用一般频率测度读出，同一指数和及 Cauchy–Schwarz 给其总变差 $\gg_{a,h,\epsilon}m^{1/4-\epsilon}$。[Davenport](https://doi.org/10.1093/qmath/os-8.1.313) · [Baker–Harman](https://doi.org/10.1112/jlms/s2-43.2.193)

**适用位置成立。** 取 $h=18$，在 $N\equiv1,2\bmod3$ 分别取 $a=5,1$。$m=\lfloor N/40\rfloor$ 使 $v=a+18j$ 的整段有效，$n=N-v$ 为与 3 互素的奇数。沿 $n\mapsto n+9$ 的同一推进取两步再倒序，秩界仍适用。若只在素数幂输入点准确、只控制 $\Lambda$ 加权前缀、以非线性函数读出或让转移逐点变化，证明缺少误差能量界或低秩分解。任意平移的明确反例见第一节。[T10 应用条件](../proofs/T10-cofactor.md)

## 三、T9 §1 的 25 条事实抽查

图谱共 150 条。固定收录 §1 中全部 24 条 2024–2026 年 AI 或人机协作案例（119–139、148–150）。将其余 126 个编号升序排列，以种子 20261209 无放回补抽一条，得到 037。判定日期取图谱的 2026 年 12 月 8 日截点。下表核对原文的陈述、发现归属和适用条件，形式验证以注明版本的公开记录为据。[图谱 §1](../notes/12-wild-proofs-atlas.md) · [可复现抽样和算术核对](../experiments/R3-check/check.py)

| 编号 | 裁决与核对依据 |
|---|---|
| 037 Ax–Kochen | **成立。** 1965 年论文第一条结论的量词是先固定次数 $d$，再删掉依赖 $d$ 的有限个素数。对余下每个 $p$，多于 $d^2$ 元的每个 $d$ 次齐次形式在 $\mathbb Q_p$ 都有非平凡零点。图谱保留了这一次序。[Ax–Kochen 原文](https://www.mathnet.ru/eng/mat376) |
| 119 AlphaGeometry | **成绩及机制成立。** 2024 年论文为 25/30。语言模型提出辅助构造，符号引擎由内置几何规则和代数运算继续推导。“穷尽”应限于该引擎支持的推理闭包，通盘欧氏几何完备性没有依据。[作者论文](https://doi.org/10.1038/s41586-023-06747-5) · [团队给出的基准与解例](https://deepmind.google/blog/alphageometry-an-olympiad-level-ai-system-for-geometry/) |
| 120 AlphaProof | **成立。** 人工形式化 2024 IMO 题面。AlphaProof 解两道代数及一道数论题，AlphaGeometry 2 解几何题，合计 $4\times7=28/42$。团队说明部分题耗时数日。银牌分数段对应两系统的合计成绩。[团队记录](https://deepmind.google/blog/ai-solves-imo-problems-at-silver-medal-level/) |
| 121 等式图 | **成立。** Bolan、Tao 等人的对象是 4,694 条 magma 恒等律的异点有序对。$4694\cdot4693=22{,}028{,}942$ 是待判关系总数，含可证与可反驳两种答案。论文报告全部由 Lean 检验，归功于混合协作恰当。[团队论文](https://arxiv.org/abs/2512.07087) |
| 122 十一维接吻数 | **成立。** 从团队固定版本抄出 593 个整向量，复算全部 175,528 对，最小距离平方严格超过最大范数平方。因此对任意两点 $u,v$ 有 $2\langle u,v\rangle<\min(\|u\|^2,\|v\|^2)$，径向归一后夹角大于 $60^\circ$。这认证一个下界。[原始坐标](https://github.com/google-deepmind/alphaevolve_results/blob/4226acbf237ff9ad10ba7673a2af127a2d8a5971/mathematical_results.ipynb) · [整数复算](../experiments/R3-check/check_kissing.py) |
| 123 Erdős 728 | **成立。** Sothanaphan 明列 Barreto 操作 GPT-5.2 Pro 和 Aristotle。证明式 (1) 取 $n=2m,\ b=m,\ a=m+k$，再用 Kummer 进位控制各素数处的赋值。每个固定 $0<C_1<C_2$ 都有无限多解，文中确实能把 $k$ 夹在两个指定的对数倍数之间。[作者讲解及构造](https://arxiv.org/html/2601.07421v5) |
| 124 Erdős 397 | **参数族及优先权成立。** 用 $B_{j+1}/B_j=2(2j+1)/(j+1)$ 化简原等式，恰得 $c=8a^2+8a+1$。$a\ge2$ 时六个下标互异。历史登记列有 2012 年中国国家队选拔赛的先行解。归属宜补明 Somani 借助模型找出恒等式，Wu 用 Aristotle 形式化。[形式化索引及署名](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/397.lean) · [定版优先权记录](https://github.com/teorth/erdosproblems/wiki/AI-contributions-to-Erd%C5%91s-problems/1f49e918b9d068e7a1ce8aa4a849a3a7df372b81) |
| 125 Erdős 281 | **成立。** 假设所有剩余类选择都几乎覆盖，特别是全选零类。Davenport–Erdős 以有限前缀逼近倍数集的下密度。Rogers 给有限前缀未覆盖密度在零类时最大，故同一个 $k(\varepsilon)$ 对所有选择有效。题目页区分 Somani 的解和 KoishiChan 指出的旧结果组合法。[题目页的两条证明](https://www.erdosproblems.com/281) |
| 126 700 题筛查 | **成立。** Feng 等 v3 报告 700 道标为开放的问题中，5 个表面新解加 8 个已有解，共 13 个。修订说明明确把 935 重列为独立再发现。该数字保留作者对新颖性的限定。[作者 v3](https://arxiv.org/abs/2601.22401v3) |
| 127 Lean 批量搜索 | **成立。** Tsoukalas 等报告 Erdős 题 9/353、OEIS 猜想 44/492。简化的生成与 Lean 核验循环复现 Erdős 成功例，对最难例成本更高。[作者 v2](https://arxiv.org/abs/2605.22763v2) |
| 128 FrontierMath Erdős | **成立。** Adamczewski 与 Bloom 从当年 8 月仍开放的题中选 68 道，5 个系统每题预算 300 美元，最高约 3%，其余为 0。解题率的分母和评估时间都写对了。[基准作者](https://arxiv.org/abs/2609.25050) |
| 129 简单零点 | **成立。** Alpöge–Furman 无条件定理以全部非平凡零点按重数计作分母，取 Montgomery–Taylor 窗口给下界 0.6725，确实严格大于 $2/3$。有限压缩的 Weil 厄米型与惯性估计处理偏离临界线的配对。约 60 个代理是团队对该轮工作量的记录。[论文](https://arxiv.org/abs/2608.13637) · [团队记录](https://www.anthropic.com/research/riemann-zeta) |
| 130 RH、Dirichlet GRH | **按章程成立。** 形式声明覆盖 $\zeta$ 和 Dirichlet $L$ 函数。Rubinstein 原版 v2 特化到 $\zeta$，将平滑和的主不等式 (M) 归到十三项输入，纸稿留有这一步。图谱分清原版讲解与五项形式终点。[Rubinstein 的版本及范围](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/) |
| 131 短版核验 | **成立。** MIT 在相同的去空行、去注释口径下记录原版 15,531,759 行、紧凑版 76,149 行。可读版和紧凑版都重放了相同五个终点。Banks 12 月 5 日提交的是 Dirichlet 版讲解。[MIT 核验](https://math.mit.edu/~drew/shortgrh/) · [Banks 原稿](https://arxiv.org/abs/2612.09198) |
| 132 逐点二元 CK | **成立。** 定版仓库有 Liouville、Möbius 两个 AllN 声明。给定 Dirichlet GRH，纯相关的定性 $o(N)$ 遍及充分大的奇、偶目标。混合端点另有声明，二素数幂都只有一个不同底素数，典型侧抽取论证在这部分失效。第三方构建有自己的提交号，图谱所引 12 月 8 日版本是定位声明的快照。[定版 README 与审计版本](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/README.md) |
| 133 Droll 稀释权 | **成立。** §10 明写每个 $N\ge17$ 各有一个 $w_N\le2\Lambda_1$，且 $w_N(u)w_N(N-u)=0$。扭转前缀的比较对象为 $\Lambda_1$，范围是 $q\le N^2$ 的特征和 $k/N^3$ 网格，界为 $26\sqrt{y+1}\log N$。[Droll 原文 §10](../refs/droll-exceptional-0129.txt) |
| 134 光滑四维庞加莱 | **在所述终点成立。** Sutherland 的 12 月 8 日记录给出两套构建及挑战命题 (O)、(A) 的 Mathlib 双向推导。由 (A) 再得到同胚版本 (H) 用到 OpenAI 的 Freedman 特例。其源文注明环面填充、非阿贝尔单极子及排除微分同胚，精确 Yamabe 值在另一层。[MIT 比较](https://math.mit.edu/~drew/exotic4sphere/) · [OpenAI 形式化范围](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/381.md) |
| 135 数域 ABC | **按章程成立 [用 ABC]。** 只读检查作者发布包，41 个 Lean 源文件的末项声明均留有 sorry，三个 ABC 文件分别为 Fields、Rationals、Relative。可按约定使用相应有量词的声明，公告本身只支持图谱中的“声明与定义”归类。[作者原包](https://alpo.ge/statements_only.tar.gz) · [逐件对照](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/) |
| 136 不变子空间 | **在所引输入下成立。** 对象为复 $\ell^2$ 上的有界线性算子。论文取有循环向量的有限维幂零块，微扰各块直和并取范数极限，排除非平凡闭不变子空间。团队说明列出了人工读稿和 Lean 偏差记录。[作者论文](https://github.com/anthropics/formal-math/blob/main/isp-hilbert-spaces/paper.tex) · [声明及偏差说明](https://github.com/anthropics/formal-math/tree/main/isp-hilbert-spaces) |
| 137 VP/VNP | **在所引输入下成立。** Hamilton 圈多项式的算术电路下界涵盖每个域，permanent 的下界要求特征异于 2。平坦分支确实以 Zorn 引理取谱点。声明未给布尔电路结论，仓库对发布时人工核验状态的交代与图谱相符。[作者定理及 §1.2](https://hexagonmath.org/pdf/2611.00954v1) · [作者发布说明](https://github.com/anthropics/formal-math/tree/main/vp-vnp) |
| 138 First Proof 第三批 | **成立。** 10 道研究题各有不超过 12 页的已知解。30 位专家给匿名答卷评分，ProofCouncil 为 9/10，基础系统为 7/10。评分同时记录表达与引用，命中数限于这批题。[主办方原始结果](https://1stproof.org/third-batch-press-release.html) |
| 139 八维球堆积 | **成立。** 作者明确给出 2016 年原数学证明、2024 年形式化项目、2026 年 2 月完成最终阶段的时间线。Gauss 参与的是形式化的最后阶段。作者稿的数学终点为八维。[参与者论文 v3](https://arxiv.org/html/2604.23468v3) |
| 148 普通二点 Chowla | **固定正斜率版成立；移植反射有缺口。** 论文定理 1.1 明写 $a_i\ge1,\ b_i\ge0,\ a_1b_2\ne a_2b_1$，定量对象是两份 $\lambda$，节省的幂为绝对常数，隐常数可依赖四个系数。加权整除图和高迹控制普通截断。$(n,N-n)$ 除了截距随目标移动，还含斜率 $-1$。同一仿射重编号仍给相反的两个斜率。图谱应补出这个前件。[作者论文定理 1.1 与 §9](https://github.com/openai/math/blob/main/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf) · [形式化范围](https://github.com/openai/math/blob/main/lean/docs/007.md) |
| 149 三维 Jacobian | **成立。** 代入原映射，$(0,0,-1/4),(1,-3/2,13/2),(-1,3/2,13/2)$ 同像 $(-1/4,0,0)$。行列式各变量次数至多 $(8,7,2)$，在 $9\times8\times3$ 个整点上恰为 $-2$ 已能确定整个多项式。Gallagher 的族、Speyer 的切线解释及 Gao 的高维推广归属相符，二维未由本例决定。[原映射与核验](https://zenodo.org/records/21514514) · [Gao 的说明](https://arxiv.org/abs/2608.00222v2) |
| 150 Erdős 542 | **成立。** 集合中任意两个不同元素 $a,b$ 的 $\operatorname{lcm}(a,b)>n$，故其在 $[1,n]$ 的倍数集两两不交。作者在 $8\times24$ 格找对偶权，报 Lean 有限阈值 $n\ge10^6$ 时 $\rho(n)<1.0079$。更紧的 $\limsup\rho(n)\le1.007883$ 由纸面有效公式取极限，原题的常数 1 仍是缺口。[作者定理和核验范围](https://hexagonmath.org/2612.00761v1) |

## 四、T9 §4.2 的十一行机制

| 图谱行 | 裁决、真正增加的输入与移用范围 |
|---|---|
| 1　Bombieri 渐近筛、Friedlander–Iwaniec 筛公理 | **成立，须分清两个贡献。** Bombieri 的渐近筛揭示单靠除数密度留下奇偶自由度。FI 增加被筛序列自身的、带 Möbius 型系数的双线性估计，在相应分布和密度公理下才得到素数渐近。迁移到 $a_v=\Lambda(N-v)$ 须对这一个序列验证公理。[Bombieri 原文](https://media.accademiaxl.it/memorie/S5-VI-II-1975-1976/Bombieri243-269.pdf) · [FI 筛公理](https://arxiv.org/pdf/math/9811186) |
| 2　Friedlander–Iwaniec 的 $a^2+b^4$ | **素值渐近与双线性机制成立。** 在 $\mathbb Z[i]$ 中分解 $a+i b^2$，把虚部为平方的限制带入计数，通过实特征双线性和验证筛公理。若把“保留平方坐标又能乘开”读成平方虚部子集对乘法封闭，则**错误**。例如 $(1+4i)(5+4i)=-11+24i$，两输入的范数甚至都是素数，乘积的虚部却不是平方。[FI 的多项式论文](https://arxiv.org/abs/math/9811185) |
| 3　Heath-Brown、Heath-Brown–Moroz、Maynard | **机制成立，推广有局部与维数前件。** $x^3+2y^3$ 是三维域上二维切片的范数，可用理想分解、格点计数给 II 型估计。HB–Moroz 的本原不可约整二元三次型若恒取偶值，定理 1.1 计的是 $f/2$ 的素值。Maynard 的一般不完备范数定理在次数 $d$、删去 $k$ 个坐标、$d\ge4k$ 时给渐近。这几种参数化都提供了固定反射缺少的自由度。[Heath-Brown](https://doi.org/10.1007/BF02392715) · [HB–Moroz 定理 1.1](https://ora.ox.ac.uk/objects/uuid%3Ae1fc87e1-42f5-4827-9b1e-acbc13c8bc99/files/m55653d0698350e03b318cdbb5ef1eccc) · [Maynard](https://arxiv.org/abs/1507.05080) |
| 4　Fouvry–Iwaniec、Heath-Brown–Li、Xiao、Merikoski | **各自的结果成立，合称 Harman 筛须限范围。** Fouvry–Iwaniec 在高斯范数中有一个素坐标，Heath-Brown–Li 将素数平方坐标放入范数而得 $a^2+p^4$ 的渐近。Xiao 对 $\mathbb Q$ 上不可约且无局部障碍的整二元二次型给 $f(a,b^2),f(a,p^2)$ 的渐近。Merikoski 对 $x^2+(y^2+1)^2$ 和 $x^2+(y^3+z^3)^2$ 用 Weil 界取得较窄的 II 型范围，再用 Harman 筛保住正确量级的正下界。此行宜将最后一种筛法归给最后一项。[Fouvry–Iwaniec](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7935.pdf) · [Heath-Brown–Li](https://arxiv.org/abs/1504.00531) · [Xiao](https://arxiv.org/abs/2111.04136) · [Merikoski](https://arxiv.org/pdf/2112.03617) |
| 5　Green–Sawhney | **成立。** 固定正整数 $d\equiv0,4\bmod6$。虚二次域的 I/II 型估计、Gowers 范数拼接及逆定理控制多方向相关，从而得到 $p,q,p^2+dq^2$ 三处的素值渐近。v3 的确修正 §8.3 的分部求和。固定 $N$ 的两个仿射式的线性部分成比例，缺少相应的独立方向。[作者 v3](https://arxiv.org/abs/2410.04189v3) |
| 6　Bombieri–Friedlander–Iwaniec | **普通素数分布机制成立。** 固定非零类代表 $a$、对 $(q,a)=1$ 的模数用良好可分解权，分解模数与 Kloosterman 型消去使水平达到 $4/7-\varepsilon$。该行跨过普通素数分布的半水平。将它称作独自检测一对素数的奇偶突破则**有缺口**，还需移动剩余类、反射 Möbius 权和所需的跨模误差界。[BFI 原文](https://doi.org/10.1007/BF02399204) · [Maynard 对前件及水平的对照](https://arxiv.org/abs/2006.07088) |
| 7　Matomäki–Radziwiłł、Tao、Tao–Teräväinen | **成立。** MR 用素因子分带与 Dirichlet 多项式均方，把有界实乘性函数几乎所有短区间均值与长均值联系，长度须趋于无穷。Tao 的二点结果在固定移位的对数平均上用熵消减取得近独立尺度。Tao–Teräväinen 的奇数阶还利用乘素数后的翻号。三者都没有给指定起点、固定目标且经筛选的素数补数列逐点下界。[MR](https://arxiv.org/abs/1501.04585) · [Tao](https://arxiv.org/abs/1509.05422) · [Tao–Teräväinen](https://arxiv.org/abs/1710.02112) |
| 8　例外实零点 | **条件机制成立；任意目标正主项有缺口。** Heath-Brown 用异常实特征约束素数分布。Tao–Teräväinen 的混合式至多含两个 $\Lambda$，取互异固定位移及相应尺度。Matomäki–Merikoski 的定理 1.3 对平移取 $0\ne h=O(X),\ X=q^V,\ V\ge10$，定理 1.4 对反射取总数 $h\ge q^{10}$。原假设有本原二次特征及实零点 $1-1/(\eta\log q)$，主项另有依赖 $(h,q)$ 的修正，误差还含 $V(\log\eta)^6/\eta$。原文举 $3\mid q,\ h=2q/3$ 说明平移修正甚至可使偶数主项为零。项目的 Dirichlet GRH 排除所需的近 1 零点。[Heath-Brown](https://doi.org/10.1112/plms/s3-47.2.193) · [Tao–Teräväinen](https://arxiv.org/abs/2109.06291) · [Matomäki–Merikoski 定理 1.3–1.4](https://arxiv.org/pdf/2112.11412#page=3) |
| 9　Sawin–Shusterman、Bary-Soroker | **成立，两个极限要分开。** 前一定理 1.1 固定奇特征 $p$ 和域大小 $q>685090p^2$，取固定非零多项式位移、次数趋于无穷。首一 $f$ 的 Pellet 公式把 $\mu(f)$ 变为判别式二次特征，规定 $\chi_2(0)=0$。在 $r+s^p$ 上导数固定，可估相应特征和，还须用不可约多项式进展的超半水平输入和卷积恒等式。备注 1.2 提及加法版本。Bary-Soroker 的另一极限固定次数与元组长度、奇 $q$ 趋无穷，使用 Frobenius 分解型及乘积单值群。[Sawin–Shusterman](https://arxiv.org/pdf/1808.04001#page=2) · [Bary-Soroker](https://arxiv.org/abs/1206.3930) |
| 10　逐点反射 Corrádi–Kátai | **纯相关与少标记机制成立，未约化的格公式错误。** 在指定目标上抽标记、配对共同余因子，再用行列式的高矩。一个素数幂只有一种底素数，故 $\Lambda\Lambda$ 的全部支撑落在双少标记部分。约化后模数为 $h=N/g$，反例和方程见第一节第 4 项。对大偶数的无模混合端点另供 $F_N=o(N)$。图谱式 (1) 的 $q=1$ 中心化列恒为零，增长模数的总界仍是独立前件。[纯相关的定版声明](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/tree/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3) · [混合端点](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626) |
| 11　普通二点、固定移位与反射粗数 | **各项在原量词下成立。** [依赖预印本: OpenAI 普通二点 Chowla、Lichtman、Lü–Wang–Wu、Lin 反射粗数定理] OpenAI 的定量 $\lambda\lambda$ 用固定正斜率仿射式的整除图高矩，见条目 148。Lichtman 的两个定量例分别是 $\mu(n)\mu(n+1)$ 与 $\mu(p+2)$，Lü–Wang–Wu 的定性式也是移位素数上的 $+2$。Lin 定理 1.3 的逐目标粗糙度为 $\exp((\log N)^\alpha)$、$0<\alpha<1/2$，定理 1.4 在固定幂粗化后对目标求和，得到负主项。移用为 $z=N^{1/4}$ 的逐偶数结论有缺口。[OpenAI 定理 1.1](https://github.com/openai/math/blob/main/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf) · [Lichtman](https://arxiv.org/abs/2611.28392) · [Lü–Wang–Wu](https://arxiv.org/abs/2610.20242) · [Lin 定理 1.3–1.4](https://zenodo.org/records/24635814/files/QuantitativeReflectedChowla_RoughPrimeParity.pdf) |

**按章程的障碍检查。** B1、B3 要求控制单个 $N$ 的带符号误差。P 用 GRH 赢回短段，长除数以及增长模数的总误差仍在。B2 的检验能区分输入强度。T7 的素数幂盒已经识别支撑，纯偶 $\Omega$ 的假权若配同一真盒只剩偶次素数幂；T9 把第一端换成假权，粗补数奇质量仍可为正。B4 下，两原子构造也适用于孪生图，固定移位的累积正值可能全来自早期素数对。B5 中，T8 给出可数的状态数，B7 给出限定模型的线性维数，两者都没有推出算法运行时间的下界。B6 中，T6 的抽稀用来证明某抽象集存在，T9 的 11 个样本只检验常数，不能赋予真实例外集概率。[障碍 B1–B7](../notes/01-landscape.md)

## 五、可升级

| 位置 | 可升级的精确命题 | 分级依据 |
|---|---|---|
| T6 §§3–4 | $m\le X^{29/450}$ 时四阶下界被对角吸收。Sidon 反例否定从遗传能量提取大比例、有界倍增子集。数字盒反例覆盖文中明列的全局与数列不等式。 | 有限组合论与构造证明通过。被反驳的是这条黑箱蕴含，可保留 **[已证伪]**。 |
| T7 §§1–3 | 主模型 C1–C8 的真权可行性、式 (3)(4)、纯一阶期望检验的两原子反模型。 | 八级所用的外部输入、逐例计算及恒等式可分别追溯。**[已证伪]** 可用于相应一阶期望命题。 |
| T7 指定三例 | $Q=12$ 时 $V_4(60)=0,\ V_5(60)\ge36.318264$。$Q=12,32$ 时 $V_8(98)=V_8(512)=0$。 | **经区间证书证明的有限命题。** 下界与精确零见证均已重放，可从求解器数值升级。 |
| T8 §§3、6 | 奇数的算术导数读出、整数环导子为零、跨大偶数精确反射且读出真符号的状态单射、局部模型端点 $-5N/12+o(N)$。 | 自足的恒等式或已有定理推论。单射的原证明已在 [proofs/](../proofs/T8-reflection.md)。 |
| T10 §§2、4.4 | 迹式 (2)(3)、素幂链置换的符号和 Möbius 的平方因子筛除。 | 有逐项恒等式和构造证明。 |
| T10 P、B7 | P 的全部前缀短除数界；B7 的固定互素进展、固定起点、整段小均方误差下的两个秩界。 | 可列 **[本工程已证，证明在 proofs/]**，P 及 B7 的幂次版标 Dirichlet GRH，B7 对数版无条件。[两份推导](../proofs/T10-cofactor.md) |
| T9 §4.4 候选 1 | $O_z=B_1+B_3$；两项逐目标不等式若成立，则 $B_1\ge M/8$。 | 可升级恒等式与条件蕴含。常数样本列 **[数值证据]**。 |

## 六、须降级

| 位置或转述 | 裁决与保留范围 |
|---|---|
| 障碍表 B7 的“连续位置”若容许任意起点 | **[已证伪]（对 Möbius）。** 中国剩余定理给任意长的全零段。保留正式证明中的固定起点及整段误差条件。对任意平移的 Liouville 版本，本反例没有裁决。 |
| T7 的“一阶检验已证伪”若含原子逐一过行，或默认已加 C5–C8 | **有缺口。** 两原子只保证一阶期望、盒、PSD 和 C4。$N=60$ 的 C5 正下界已排除该处的零目标延拓。另一个对全 C8 的有限命题有独立的秩一反例。 |
| T7 用有限 C8 零权否定最终正性，或宣称闭式预算无需真权输入 | 前一外推 **有缺口**，后一说法对素数幂盒与 C7 **错误**。最终正性留 **[猜想]**，百万级浮点结果留 **[数值证据]**。C2 的非单位预算逐类使用，C4 的孪生单权行按程序端点记。 |
| T9 将粗补数常数、特别是 $O_z\ge7M/8$ 当作现有定理 | **有缺口。** 两个逐目标估计各留 **[猜想]**。原稿将它们作为工作目标是恰当的。仅从已测 $B_1$ 的值倒算会把待证结论带回前件。 |
| T9 §4.2 的 CK 格、条目 148 的仿射范围、例外零点条件 | CK 公式若一直取原 $N$ 则 **错误**。普通二点定理移至异号斜率、或用例外零点定理推出项目 GRH 下的正性，均 **有缺口**。保留各自的约化目标、系数方向及零点前件。 |
| T6、T8、T10 的障碍外推 | 从抽象集合断言存在真实例外，从状态单射推时间下界，从 P 推长除数小量，或从 B7 排除只在素数点准确的非线性算法，均 **有缺口**。应分别保留相应的未证估计与模型限定。 |
