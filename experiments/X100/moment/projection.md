# X100 · 对整数标记的外部输入逐项核查

[B] 交叉复核，已见主解 C 的方案和正文。状态为推过。结论是 C1 只需固定参数版、原始整数标记、用前缀计数保留各项。可跳过 Farey 标记、射影选系数、数值积分及指标饱和。本页沿研究稿采用它的光滑窗与矩估计，核查这些估计接到精确计数时需要的条件。没有重建依赖库的 Lean 证明。

下文 G 为 [Google Research / Cogentic 原稿](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf)，页码按页眉。记号 L、H、V 同 [C](../FACTOR.md)，再令 $D=(L/\log L)^{1/3}, z=\log L$。上游固定版的出处是 [参数](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-deterministic-two-thirds.md#L7-L75)、[Dirichlet 窗](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dirichlet-smooth-windows.md#L5-L57)、[得分](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-conditional-score.md#L5-L40)、[有限盒与布尔测试](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-universal-score-sampler.md#L11-L35)。

## 1　严守整数标记固定表

对足够大且已去除偶数、完全幂和小因子的合数，取 $d\sim D$、$P_0=\prod_{p\le d}p$、$m=\lceil N^{1/d}\rceil$。$\log B\sim1000H,\ \log A\sim10000H,\ \log K_1\sim100H,\ \log(1/w)\sim 3H,\ \log U\sim100000V$。整数尺度可按固定参数 L23 舍入到二次幂。两场各取两坐标，$S_0=UA,S_1=U,\ \bar u_j=L_0^2S_j$，用 G §8.2 的整数 $L_0=\Theta(L)$。G pp.37–39 CRT 构造使

$$
 f_i=f_i^{(0)}+P_0\ell(X-m)(u_{i0}+Xu_{i1}),\qquad
 k_i=f_i^{(0)}(m)/N .
$$

因此 $k_i$、允许的 $J_*=\{p:\sqrt B<p\le B,\ p\nmid k_1k_2\}$、标记集 $\mathcal A^*$ 和保护的 $\ell$ 根全部先于选择固定。G 用 $k_0,k'_0$ 表示这里的 $k_1,k_2$。$4dA<m$，$A^d=\exp((10000+o(1))V)$，$m=\exp((1+o(1))V)$，$X_{\rm sc}=c_d A^d=\exp((100001+o(1))V)$。$c_d$ 仅含不大于 $d$ 的素因子。G 引理 8.1 的整数乘法与 CRT 可直接用，$2^d$ 枚举也在 $\exp(O(H))$ 内。

G p.39 在 §§8.2–10 的总假设写有 $P^-(N)>K_{\rm idx}$。本路线只用 $P^-(N)>B$ 和 $1\le a\le A$ 时 $\gcd(a-m,N)=1$。因为 pp.37–39 的逆元只涉及 $P_0,\ell$，$J_*$ 全为单位，$f_i(m)=k_iN$ 对 $p\in J_*$ 非零模 $p$，故普通根行排除 $r=m\bmod p$。对 $a-m$ 的 gcd 扫描在 $a<m<N$ 下不可能返回 $N$。pp.40–55 的筛与窗口依赖 $k_1k_2$ 的素因子个数、互素性和上面的点差，均不需要额外的 $K_{\rm idx}$ 下界。另见[原作者这一步的说明](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-finite-coins.md#L5-L11)。

## 2　固定参数矩估计的量级

* **筛。** 固定参数 L29–32。$p\mid k_1k_2$ 均大于 $d$，$\omega(k_1k_2)=O(V/\log d)$。最小这些素数的倒数和至多 $\log2+o(1)$，保留正比例。按 $hM\le B^4$ 分格、再切短段，短段相对模数的对数长度仍至少 $(5990+o(1))H$，覆盖 Brun 截断 $2\lceil z^2\rceil$ 的总误差。$\log|P_i^*|\ge-4H$，保留实根分隔和 $K_1^{0.9}$ 级的窗口宽比。
* **一、二点。** G pp.48–51 条件化只需每场至多两个不同普通根素数，另有保护素数 $\ell$。这限制适用于证明矩界时的 Gram 条件。普通根质量平方还会遇到同素数不同根，在 pp.53–54 用单素数至多 $d$ 根和不同素数近独立处理。真实条件模数上界是 $P_0mAB^{O(1)}$，$\log q\le(2+o(1))V$。固定参数 L36–53 的对数中心仍是 $(100001+o(1))V$，宽比 $R_{\rm win}=\exp(O(H))$。在 Dirichlet 窗式 (2) 中 $\delta=O(z/\log B)=o(1)$，两个非主误差及高频尾均比 $\exp(-49000V)$ 小。归一化基准倒数 $\le\exp((34+o(1))H)$，且 $u\sim100.001D$，$u/\log^2(2u)\gg z^2$。相对误差可以取 $O(e^{-50z^2})$。应用采用 Dirichlet GRH，原中、高导子例外在证明中均删去，$F_{\rm med}=\varnothing$。
* **保留精确中心。** G pp.45–46 的一阶与两阶比值及 pp.51–53 的 $\widetilde U^{\rm ex}$ 用相同带、相同标记归一化。不能在中心消去之前把精确二点比值换成独立均值乘积。一个标记有至多三个预除素数（含 $\ell$），这只参与参考密度。G p.50 的 $Z_i^{(0)}$ 排除集还可能包含 $J_*\cap\operatorname{supp}|a-m|$，此集可有多项式多个元素，但在所有扰动上固定。
* **Gram 与删行。** 固定参数 L55–67。原对角项的指数上界在 $H$ 单位下为 $0.05+2000-10000+3+68<-7000$，近点占比由 $w^{-1}K_1^{-1/2}+B^3/(Aw)$ 控制，首项指数 $-47$。真实二点物理地址处的 $p^2\mid a'-a$ 异常用 $\operatorname{lcm}(M_{c'},p^2)\ge p M_{c'}$。$\gamma^2$ 的长因子尾用最短前缀，短因子在各格乘入固定筛因子后作精确中心消去。$E_{\rm Br}=e^{-4z^2}$ 平方小于 $E_{\rm rel}=e^{-7z^2}$。实根块的对角幅度 $(3+o(1))H$，非对角的行列和上界 $(2/3+o(1))H$。因此可保留 G pp.54–55 去掉两条范数方向后的多项式正下界，足以用引理 7.4(3)。

## 3　得分的布尔展开清单

每个 $a\in\mathcal A^*$ 记 $S_i(a)$ 为 $|f_i(a)|$ 非零、平方自由且全在 $J_*$ 的指示，$J(a)=S_1(a)S_2(a)$。普通行 $(i,p,r)$ 的出现掩码 $e_\alpha$ 是 $R_i(p,r)=1_{f_i(r)\equiv0\bmod p}$。保护行、常数行和实根行的掩码都取 1。额外记 $T_i(p,r)=1_{f'_i(r)\equiv0\bmod p}$。两个同余的变量部分为

$$
 P_0\ell(r-m)(u_{i0}+r u_{i1}),\qquad
 P_0\ell(u_{i0}+(2r-m)u_{i1}).
$$

全部布尔项可由下表枚举，允许列出冗余项。每项至少有一场或两场为常数时也保留。

| 得分部分 | 足够的布尔项 |
|---|---|
| $64(\widehat C-1)^2$ | $1,\ J(a),\ J(a)J(a')$ |
| $\mu(F_i)$、$\|w_i\|^2$ 与固定中心的差平方 | $1,\ R_i,\ R_iR_i'$，包括同一素数的两个不同根 |
| 多重根与共根质量 | $R_i T_i,\ R_1 R_2$，同一 $p,r$ |
| $D_A,F_A^2,F_\ell^2$ 和保护行对角平方 | $e_\alpha e_\beta J(a)J(a')$ |

最后一行的原因是，G p.51 用原始联合光滑事件作矩，使用的是固定目标根的对数向量。p.52 中心矩阵在所有可能行上先定义，再限制到实际根。给定行号，$r_\alpha^\circ(a)$ 的取值只依赖于 $a$ 与该行标签。故入选后中心矩元素为

$$
  \sum_a w_{\rm eq}(a)
       (r_\alpha^\circ(a)r_\beta^\circ(a)-\widetilde U^{\rm ex}_{\alpha,\beta})J(a).
$$

平方后对入选行求和只多乘出现掩码。$\ell$ 行标签固定。$F_A^2$ 对相同素数的不同根项作排除，$F_\ell^2$ 也是在不相等素数上求和。可以枚举表的超集。每场至多两个标记、两个仿射同余。普通行至多 $2B^2$ 个，保护行和实根行 $O(d)$ 个，标记至多 $A$ 个，故项数 $\exp(O(H))$。各项中 $C=f_i^{(0)}(a)$、$P_0\ell(a-m)$、$a$、$B$、$k_1k_2$ 及盒内待测整数皆有 $O(V)$ 位。它们可先用多项式位操作从原始 $N$ 构造。

**得分保证的核对。** 设 $T_0=(7/.15)z^2$，$\tau=e^{-.0375T_0},\mu_*=e^{-.07T_0}$。在 [得分 L7–21](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-conditional-score.md#L7-L21) 中，$D_A/(\mu_*\tau^2)$ 的均值至多多项式乘 $e^{-.005 T_0}$，最后一组的均值至多多项式乘 $e^{-.002T_0}$。其余由上面的均值与方差界直接控制。$P<1$ 令 $|\widehat C-1|<1/8$，根行总质量小于 $3u$，$w$ 的范数平方相对误差小于 $B^{-.2}$，坏根与坏对角初始质量至多 $\mu_*/2$，保护行不在坏对角中。连同最后三项给出 G p.54 的好事件。之后的自适应删行、实际数域根、理想消去与连分数提取，均不属于得分的布尔表。G pp.34–37 的 TryPair 仍会在验证叶子时近似实根与对数，所需位数受 $P_{\rm bit}=64d^3 D_{\rm row} L_0$ 控制，$D_{\rm row}\le1+2dB$。这是 $\exp(O(H))$ 级，不能把该阶段的整套运算塞进 $O(V)$ 位的计数输入。

## 4　前缀交接和剩余费用

各场均匀盒换元时每坐标概率比至多 $e^{4\pi}/2$，四坐标乘起来是绝对常数。用得分非负性得到均匀盒期望 $o(1)$。因此只要精确保留本页表中各布尔项的均值，就保留原得分均值，符号及实权无关。无需对 $q_0/\varphi(q_0)$ 试除，无需取样机和通用建议串。前缀下共享输入位必须接到同一份四坐标上，允许同时有四个光滑标记。单独计四个边缘后相乘通常错误。B2 中用四棵乘积树同时检查，相同的自由输入只选一次。根同余用定长唯一商，共同端口只引入常数倍开销。

选择后按 [单底数引理](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dense-exponents.md#L37-L43) 逐一验证阶倍数再平方分裂。无论两个素因子是否有相同的 $v_2(p-1)$，均存在导子至多 $N$ 的一个非主二次特征，负号底数分开两阶的二部分。Dirichlet GRH 给出的素数区间误差 $O(\sqrt B\log^2(NB))=o(B)$。原固定版 L71–75 的 $K_{\rm idx}$ 试除和最小公倍数、副程序原有的 $U^4$ 扫描均不进入 C。试除只到 $B$，初始 gcd 扫到 $A$。

## 5　旁路核对

[射影版 L38–86](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-projective-selection.md#L38-L86) 按降次条件化每场系数。两标记投影的兼容余数模 $Q_0|ab'-a'b|$，$Q_0\le B^2$，可列出 $\exp(O(H))$ 个。固定一轴输出后，标记为该轴线性值的全带检测。二维 Gaussian 核可让两轴同时切面板，半径取 $\rho\asymp A^{-2}$，使 $2\pi\rho^2\|T^{-1}\|\le1$。复双圆模长至多 $e$。在两轴半径减半的内盒各截到 $CV$ 阶，误差 $O(2^{-CV})$，归一化系数被常数控制。射影版 L78 原计算 $\varphi(|a-mb|)$ 的试除代价为 $\exp((1/(2x)+o(1))V)$，即使单轴表加速也得另行处理。C 用固定整数版和符号无关的前缀均值处理，因而跳过了射影版的这项代价和新的格点、秩估计。
