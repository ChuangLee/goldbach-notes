# X60　外部输入、独立推导和复算

[B]，2026-12-16。最短入口为 FULL-QUOTIENT.md，R-AUDIT.md 标明输入边界，ASSIGNMENTS.md 是带任意素数赋值的另一主项。HISTOGRAM.md §3–5 给相对余项和精确层。COEFFICIENT.md 单列从这些层走向双素数还缺的标量。

## 已核来源

1. [Wren Aquila, Möbius and Liouville on prime complements in arithmetic progressions，2612.00985v1](https://hexagonmath.org/pdf/2612.00985v1#page=4)，第 1 页定理 A 的 (I)、(II)，第 4 页引理 2.1 (3)，第 5–7 页的行列式、比较核、类格与根坐标。第 8–11 页核选定的 signed edge、记忆截断和参数段，另读第 11 页式 (8)、第 12 页端点范数和去投影、第 12–13 页 §2.4 的短 $U,V$ 与带下界、第 13–14 页 §2.5 角色平均、(9)、第 15–16 页 Lemma 3.1 的网格与共同商、第 17 页 Lemma 4.1 的筛、第 18–20 页的粗外因子和进展拆分。原文所依赖的技术论证没有逐式复核。取 (I) 保留 H2′ 及 QRH(7/8)，取 (II) 另保留 Guo v2 仿射行列式论证。完整余因子用 (3) 即够。改标记赋值需接受从 (8) 到比较核的端点层论证，另做大弧。
2. [G. Lü, Z. Wang, J. Wu, On the Hardy–Littlewood–Chowla conjecture，v1](https://arxiv.org/html/2610.20242v1#S4)。读 [PDF 第 4–5 页命题 2.1](https://arxiv.org/pdf/2610.20242v1#page=4) 的筛版 Vaughan 恒等式，以及 HTML §4.1 (4.1)–(4.9) 与命题 4.2 的系数范围，§4.2 列表、(4.14)–(4.21)，§4.4 (4.42)–(4.51) 的矩形、带相位与 dirty edge，§4.5 的 (4.52)–(4.58)，§4.6 (4.63)–(4.68) 和 §4.7 首段。原 (4.48) 的原始记忆边代价含 $L^2(J+1)^{-K}$，Schur 后开方，不能由去权平方擅取 $K=1$。附录 A 及整个行列式证明仍是上述前件。
3. [Scott D. Hughes, Two-point Chowla and multiplicative functions at shifted primes，v1](https://arxiv.org/html/2612.15815v1)，2026-12-09。读 [定理 12 及其后](https://arxiv.org/html/2612.15815v1#S1)、[§3 引理 21–23、式 (3.1)–(3.2) 与第二部分证明](https://arxiv.org/html/2612.15815v1#S3)、§2 引理 20 和推论 11 的 $\Omega$ 系数提取段、定理 36、备注 41–43。固定移位，主项 $\Lambda_w$，标记素数允许逐个赋值。此文的短长项用大筛逐导子提取低导子模型，本文的全模或粗模 CRT 先在余因子上合并平方。细节见 R-AUDIT.md §3。本地对照 x/il/R19.il 第 26–29、32–35、37、39 行 MKzero 与 MKcarry。
4. [Tao 254A Notes 8](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)，所读命题 24 与 Siegel–Walfisz 归因见 COVER-SOURCES.md。FULL-QUOTIENT.md §3 在一条标记带上用小模素数进展，模和相位均为固定对数幂，允许无效常数。
5. [Ernvall-Hytönen–Palojärvi，arXiv:2003.01925](https://arxiv.org/pdf/2003.01925#page=2)，读第 1–3 页定理 1、3、第 31 页定理 29 的单特征显式公式，以及第 35–38 页引理 30 和恢复进展处的定位。SPARSE.md 的备用证明取定理 3。HISTOGRAM.md §2 与 ASSIGNMENTS.md §4 另给单特征 Perron 论证。对 [de la Bretèche–Tenenbaum](https://arxiv.org/pdf/2010.12929) 只检索定理的统一性，整数模型的系数提取改由 HISTOGRAM.md §4 自行作 Hankel 计算。
6. 固定层、PD、K1–K3 与未取到正文的范围详见 SPARSE-SOURCES.md。Hughes 与 Aquila 链接来自不同平台，不把 Hexagon 号当作 arXiv 号。检索文件 sparse-search.json 和 x60-search.json 内其余条目计作题录。对 K3 全文、Guo v2 原 PDF、所有 Lean 工程未做独立通读或编译。这里不主张覆盖这些未取到的版本。

## 独立声明和适用域

* FULL-QUOTIENT.md (CRT)、(S) 为独立的有限交叉恒等式及其估计。主分路提出先合物理短模再在共同商上平方。(F) 对原标记二倍权允许任意 $G(v)$，比较 $\sigma_N(av)$，无须 GRH 单角色估计。
* ASSIGNMENTS.md (A) 可给所有标记素数赋任意闭单位盘值，乘性延长。主项改成 $\mathcal L_z(N-av)$，保留低模偏差，不能替成 $\sigma_N(av)$。§4 重做的高矩使用每条带每个标记恰一枚及分离指数，不允许任意依赖 $a,v$ 两者的联合权。
* HISTOGRAM.md (1)–(3) 用 $z^{\Omega}$、实 $r=|z|\le1$。在 $k\to\infty,\ k\le V_N$ 的 $\Omega=k+1$ 层转移后，条件 $k/V_N\to r_0>0$ 给 $\mathrm{PD}(r_0)$，$k=o(V_N)$ 的移动边界见 SPARSE.md。以 FULL-QUOTIENT.md 代替 HISTOGRAM.md §2 后，所有未删因子均可保留真值。WALSH.md 是独立的有容量限制的对照。
* COEFFICIENT.md 两圆检验给 $T_b(F)\le [z]F$。$b=4,r=1/V,s=2/V$ 时 $D_4>0.9995$，需额外给未标记模式上的单边误差。到这里还没有推出该不等式。

## 复算

同目录执行 `sh replay-x60.sh`，只用系统 Python 标准库。此脚本将三个程序重新算一遍，对存档 JSON 逐字段核对，浮点傅里叶误差只核小于 $10^{-10}$。

| 文件 | 核对内容 | 读数 |
|---|---|---|
| sparse_probe.py / sparse_probe.json | 真实地址按余商恢复、漏交叉平方、同边际异真值 | $135,354,729$ 个加权原子逐个完全相等，漏项质量 $31/2,31,395/6$ |
| quotient_checks.py / quotient_checks.json | 非单位 CRT、粗模遮罩、局部模型、两圆系数 | 原组 6400 个、迁移组 5904 个完整周期。错用 $h=g$ 首错 $N=2,d=e=4$，正确值 0，错误值 $1/8$。四组遮罩分别给 $-1/294,1/363,0,0$；模 3 赋值给 $-1/2$ 与 0。160 组非负多项式及三个额外真实偶数。$D_4$ 有理区间存 JSON。 |
| walsh_check.py / walsh_check.json | Walsh 能量、组合码与同模反例 | 三组能量 $4,25,65$。模 5 反角色把一整条素数槽变成常数 1。 |

这些程序验证有限代数、恢复和反例。它们没有验证外部反射平方的渐近估计。
