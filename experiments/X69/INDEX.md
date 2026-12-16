# X65　双端大素数的阅读顺序

[B] 2026-12-16。状态 [推过]，输入 Dirichlet GRH。

1. 先读 [GIANT §§1,3–7](GIANT.md)，其中 [ROOT §§1–5](ROOT.md) 处理远段， [COMPACT](COMPACT.md) 处理实核的绝对误差，[END](END.md) 处理末端。原证 $\epsilon=10^{-11}$，$B=L^{.004\ldots.005},T=L^{.04}$，250 层。外部输入为 JD §§3–5、8 到 (8.15)，前端 X59 AMPLIFY、MARTINGALE、POISSON、TWIST 与 X65 LONG、CUT。 [TERMINAL](../X67/TERMINAL.md) 仅为另一支的旧末端。
2. 现行普通双端用 [VISIBLE](VISIBLE.md) 替代相关步骤，$\epsilon=.001$，$B=L^{.090\ldots.091},T=L^{.32}$，32 层。只在 K 商平均前保留各自总数，平均后换整站点和浅第三端。末端标记对数 $[L^{.4},L^{.68}]$。原 $P_0=L^{83}$。
3. 加双端粗筛及任意两组真大素数权时，再叠 [ROUGH](ROUGH.md) 和 X63 SIFT、RESIDUE 所列局部恒等式。改 $P_0=\exp(L^{.00002})$，$L^{83}$ 留作分段点。得到 $N=ap+bq$，$(ap,bq)=1$，$a,b\le\exp(L^{.999})$ 且无 $\le P_0$ 的素因子。§8 是强制 $a=1$ 后的反例。

机器输入见 [sources.json](sources.json)、[CHECKS](CHECKS.md)、[visible_test.json](visible_test.json)、[rough_test.json](rough_test.json)。脚本同名，以 `python3 -B` 在本目录运行。

4. 单侧真素数独立读 [MARKS](../X60/MARKS.md) 到 (M1)，用 X60 FULL-QUOTIENT 及 MARKS §5 得 (M5)，再读 [ONEPRIME](../X60/ONEPRIME.md)。条件改为反射行列式 H2′、QRH$(7/8)$ 及 Aquila (I) 的推导层，或明确取 (M1) 和 QRH$(7/8)$ 为输入。$p+mq=N,\ \Omega(m)=k$ 固定且 $k\ge K+1$，$m$ 落在 $D$ 附近相对宽 $\delta\ge L^{-A}$ 的窗，$\log\log N=o(\log D)\le L^c,\ c<1/2$。主版 $P^-(m)>L$，(O3) 版去掉。见 [one_sources.json](../X60/one_sources.json)、[one_test.json](../X60/one_test.json)。K 来自反射平方，未触及 $m=1$。

当前状态 [推过]。后续暂不压 K 的数值，改问如何让 $m=1$ 的真实列进入同一个测试。

## 回到无标记真素数列

1. [CROSS §§1–3](../X75/CROSS.md) 给单次截短、两次校准和基础恒等式。只读这三节即可进入下一步。任意对数原点已见 X18。
2. [FIXED](../X75/FIXED.md) 是现行的固定幂版，$\sqrt L\le T=\delta L\le\delta_0 L$，两端有平滑开关。只用经典输入。真计数等于主项加一个仅在 $m,r\gg N^{1/2+\delta}$ 的有号配对，另有 $O(NS(N)\delta^{.05})$。实测 [fixed_test.json](../X75/fixed_test.json) 与 [cross_test.json](../X75/cross_test.json)。
3. [TILT](../X75/TILT.md) 独立给任意内部位置的窄带，包括无粗筛、非平方自由及异尺度。其 §1 替代 CROSS §4 和 [EVEN](../X75/EVEN.md) §1 原来的条件步骤。于是 EVEN (4) 将真计数归结到两端均为偶数枚素数的合数配对，仍有 $o(N)$ 误差。实测同上。尚无该有号配对的必要单边下界。
4. [WIDE](../X75/WIDE.md) 是 TILT 的光滑宽带版，任意内部位置，$s,k\le L^{1-\eta}$；[STRIP](../X75/STRIP.md) 是早先使用 Aquila 比较核的独立条件版本。两者不参与 FIXED 的推导。

文献与行号见 [cross_sources.json](../X75/cross_sources.json)。脚本在本目录直接运行 `python3 -B fixed_test.py` 和 `python3 -B cross_test.py`，前者调用后者的整数表。
5. [POTENTIAL](../X75/POTENTIAL.md) 给半截 $C$ 的 Gram 卷积、原标签的最小特征值、最小差分后的精确等距与全空间反射的负惯性。见 [potential_test.json](../X75/potential_test.json)。
6. [SHAPE](../X75/SHAPE.md) 以自对偶的首次越界分解给每个偶数阶的锐上、下界和近等号条件，六枚给精确的负部。见 [shape_test.json](../X75/shape_test.json) 及 [shape_sources.json](../X75/shape_sources.json)。这两篇都只用有限恒等式，脚本与 JSON 同名。
7. [HIGH](../X78/HIGH.md) 用 PAIRED (12)、(13)、(15) 给两端皆为合数的非负和。到 $j+1$ 枚为止，减 $4j(j-1)$ 后恢复 g，误差 $O_I(j^C(4e/j)^j)$。§4 用同一串指数变量实现全部测量，§5 给单端层平均符号。见 [high_test.json](../X78/high_test.json) 和 [high_sources.json](../X78/high_sources.json)。
8. [COST](../X78/COST.md) 给 HIGH 的反面。半截交替差分若对 K 以内全部合数形状非负，斜率至少为 $cK^\eta$，双端线性重编的扣除量至少为 $c'K^{2\eta}$。纯有限证明，无需未决猜想。见 [cost_exact.json](../X78/cost_exact.json) 的逐网格精确证书与 [cost_sources.json](../X78/cost_sources.json)。
9. [SQUARE](../X78/SQUARE.md) 是当前非负权主线。按 §§1–3、6、5 读可直接得到逐整数、允许 K 随 N 变的 (S11)，无需 PAIRED。支撑在三角形的联合平方有锐扣除量 8。§4 是 PAIRED 版本，§7 另用 GATE §2 的 Bettin–Chandee 校准将方形版改到 $8-4/289$。运行 `python3 -B square_test.py`，只需 [cross_test.py](../X75/cross_test.py) 和标准库。见 [square_test.json](../X78/square_test.json)、[square_sources.json](../X78/square_sources.json)。
