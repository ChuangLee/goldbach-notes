# 06 · 逐点 Corrádi–Kátai 如何避开二元障碍，哥德巴赫还差哪一步

2026-12-08。记 $\lambda(n)=(-1)^{\Omega(n)}$，$\mu$ 为 Möbius 函数，$G_f(N)=\sum_{1\le n<N}f(n)f(N-n)$，素数对计顺序。下文的 Dirichlet GRH 采用工程章程的定理基线。`[已形式化]` 表示可以定位到公开的 Lean 声明。此次核对了源码、合并记录和第三方构建报告，只作静态审读。`[本文推论]` 给出另作的推导。文中引用的预印本与经过内核检查的声明分别标明。[工程基线](03-post-GRH.md) · [项目首页][home] · [独立构建报告][audit]

**结论。** 逐点二元 CK 确实合并了，$\lambda$ 和 $\mu$ 都覆盖全部充分大的整数。赢回对数的地方是固定 $N$ 后，在有许多不同小素因子的那一侧抽出素因子，再对剩余因子做 Cauchy–Schwarz。由此得到一个保留模 $N$ 信息的行列式方程，可以用高阶矩估计。两个加数都缺少这些素因子的情形，CK 只需按个数丢弃。**每个素数幂都只有一种素因子，因此 $\Lambda(a)\Lambda(N-a)$ 的全部非零项恰好落在被丢弃的一块。** [典型项与双例外项][even-l] · [原稿的行列式][vv-det]

距哥德巴赫更近的已形式化结论是每个充分大偶数的 $\sum_{p<N}\mu(N-p)=o(\pi(N))$。由此已能得到 $\sum_{n<N}\Lambda(n)\mu(N-n)=o(N)$。Huang–Li 给出了从这里通向 Hardy–Littlewood 渐近式的一项明确条件，要求这个混合权在算术级数上有超过 $1/2$ 的分布水平。题设的裸 $\lambda\lambda$ 除数和没有这样的已知阈值。§4 给出一个能擦去所有素数对、同时保留题设全部精度的检验。[混合相关的 Lean 定理][mixed] · [Huang–Li，定理 1 与推论 1][hl]

## 1　声明核查与节省量

主仓为 `CGandGameEngineLearner/goldbach-proofs`。下表的 CK 声明取自独立包 `Goldbach-Proofs/binary-goldbach-chowla`。另一个仓库 `2batsloverandomartifactromps-dotcom/goldbach-frontier` 提供 Droll 的哥德巴赫例外集估计和稀释定理，见 §3。[主仓合并记录][pr-l] · [CK 独立包][ck-repo] · [Droll 仓库][front-repo]

| 对象 | 范围和量词 | 核查结果 |
|---|---|---|
| $G_\lambda,G_\mu$ | 对每个 $\delta>0$ 存在 $N_0(\delta)$，对每个整数 $N\ge N_0$ 均有 $\lvert G_f(N)\rvert\le\delta N$ | `[已形式化]` 两条 `AllN`。使用 Mathlib 的 `ArithmeticFunction.liouville`、`moebius`。`Finset.range N` 中 $n=0$ 的项为零。[Liouville][all-l] · [Möbius][all-m] |
| 同上，读证明体 | 全体充分大的奇数和偶数，$\lvert G_f(N)\rvert\ll N/\sqrt{\log N}$ | `[已形式化的中间不等式]` 固定参数 $1/2$ 得到常数 $2C+2D$，最后才按 $\delta$ 选阈值。这个常数与 $\delta$ 无关。[两条证明的说明][paper] |
| 同上，定量终定理 | 每个固定 $0<\varepsilon<1$，每个充分大**偶数** $N$，$\lvert G_f(N)\rvert\ll_\varepsilon N/(\log N)^{1-\varepsilon}$ | `[已形式化]` 两条 `BinaryChowla`。常数和起点依赖 $\varepsilon$，不能取 $\varepsilon=0$。[Liouville][even-l] · [Möbius][even-m] |
| 同一近整次对数幂 | 全体充分大的整数 | `[本文推论]` 对已形式化的两个中间引理保留自由参数即可，见 §2 末。Karalis–Cleveland 的 K3 定理 1.7 也在统一无零半平面下给出此范围的纸面证明。[K3，第 4 页与 §8][k3] |

主仓 [PR #8681][pr-l] 于 12 月 8 日 03:41:38 UTC 合并 Liouville 声明，[PR #8701][pr-m] 于 04:52:04 UTC 合并 Möbius 声明。两份原声明写有前件「存在 $\beta_0<1$，所有 Dirichlet $L$ 函数在 $\Re s>\beta_0$ 无零点」。证明体没有使用传入的这个前件，实际取 `New.zeros_on_line New.grh`。独立仓 `1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3` 删除未使用的前件，留下表中非条件式的 `AllN`。其解析依赖仍然包括 Dirichlet GRH。Linux 复核者在 `618956e` 用锁定的 Mathlib 缓存从源码构建 CK 及随附 GRH，十项公理审计只列 `propext`、`Classical.choice`、`Quot.sound`。从复核提交到本文所引版本，改动涉及文档、引文元数据及构建范围外的 Comparator 测试材料。MIT 的外部检查器记录针对上游 GRH。此次审读未发现最终命题换了函数、缩小了目标集或另假设了所求抵消。[原始 Liouville 声明][old-l] · [独立构建][audit] · [两个版本的差异][diff] · [MIT 的 GRH 核查范围][mit]

**与 12 月 4 日的原稿区分。** Visio-Vanitas 的定理 A 对固定 $\operatorname{rad}(H)\le R_0$ 的偶数给出无条件纸面界，定理 B 在统一无零半平面下覆盖任意大偶数，定理 C 还处理 $\sum_{p<H} f(H-p)$。初版 Lean 的 `goldbach_chowla_conditional_assembly` 只证明一个带前件的组装引理。其 `h_typ` 若按字面要求对所有 $\lvert g\rvert\le1$ 有小界，固定 $H$、取 $g(H-n)$ 抵消 $T(n)f(n)$ 的相位，就得到 $\sum_n\lvert T(n)f(n)\rvert$。指望由此获得典型项的抵消是错误的。12 月 8 日的证明实际只估计两种指定掩码，且给出了证明。原稿的光滑 Mellin 截断还有一处误差。文中的固定 $j$ 次分部积分只给 $(\log H)^{A+20-3j}$ 量级的尾界，推不出该处写的 $O_A(H^{-10})$。这定位了纸面论证的一处缺口，未在 `AllN` 的依赖中发现这个假设。[原稿定理 A–C][vv-thm] · [初版组装][early] · [Mellin 尾项原式][vv-tail] · [后来两种掩码的准确量词][typ-l]

此前 Mangerel 的 IMRN 定理 1.2 给 $N\ge11$ 时 $\lvert G_\lambda(N)\rvert<N-1$，排除全部符号乘积相同。Krishnamoorthy 的定理 2 给 $\#\{N\le X:\lvert G_\lambda(N)\rvert>\delta N\}\ll_A\delta^{-2}X/(\log X)^A$。该文二元估计利用对目标求均方，能用一个 Fourier 因子的上确界。$k\ge3$ 才有其全体目标的逐点界。两者都允许二元归一化相关沿某个稀疏子列不趋零。[Mangerel，IMRN 2024][mang] · [Krishnamoorthy，§§1–2][krish]

## 2　对固定目标的证明怎样工作

写 $H$ 为原目标，$L=\log H$。直接写 $G_\lambda(H)=\int_0^1 S_\lambda(\alpha)^2 e(-H\alpha)\,d\alpha$，其中 $S_\lambda=\sum_{1\le n<H}\lambda(n)e(n\alpha)$、$e(x)=e^{2\pi i x}$，取绝对值后只得 $\int |S_\lambda|^2=H-1$。以下各步始终固定 $H$。[工程障碍 B1，§3](01-landscape.md) · [形式化论文的证明架构][paper]

**① 两边各找可剥离的素因子。** 取 $s_H=L^{\varepsilon/8}$，$B_H=\lfloor(1/2-\varepsilon/4)\log_2 L\rfloor$。第 $j$ 带收集 $p\nmid H$ 且 $2^js_H<\log p\le2^{j+1}s_H$ 的素数，$0\le j<B_H$。整数至少在 $3k$ 个不同带中有素因子时称为典型，指标为 $T_H$，其余记 $E_H=1-T_H$。对 $a+b=H$ 有

$$
1=T_H(b)+T_H(a)E_H(b)+E_H(a)E_H(b).
$$

第二项交换 $a,b$ 后也有一个指定的典型侧。对任意预先给定的 $A>0$ 可选固定的 $k=k(\varepsilon,A)$，使前两项各自的带符号和为 $O_{\varepsilon,A}(H L^{-A})$。给双例外作上界筛时，未命中带中的每个 $p$ 都排除了 $a\equiv0,H\bmod p$ 两个不同剩余类，局部因子为 $1-2/p$。删去两边合计至多 $6k-2$ 个命中带，用 Mertens 估计与截断的 Brun 筛，即得偶数目标上的双例外基数 $\ll_{\varepsilon,k}H L^{-1+\varepsilon}$。此处用 $\lvert f\rvert\le1$ 将基数变成贡献的绝对上界。$\mu$ 可以取零。[Brun 筛与双例外终定理][exc] · [典型项的两种掩码][typ-l]

**② 典型项化为 I 型和 II 型和。** 先分 $g=(a,H)$，两个加数同除以 $g$，新目标 $h=H/g$。对 $\lambda$ 有 $\lambda(gu)\lambda(gv)=\lambda(u)\lambda(v)$。大 $g$ 的尾部另作除数和估计。小 $g$ 的项中分开光滑因子与粗糙因子，以 Rankin 估计等排去过大的光滑部分，并控制粗糙部分含素数平方的贡献。剩下的粗糙平方自由数上 $\lambda=\mu$。按首先命中的带分成互不相交的图式，从 $3k$ 个带选出 $k$ 个有间隔的带。对一个加数用光滑–粗糙 Vaughan 恒等式。I 型的另一个加数形如 $h-qm$，带命中及避开条件用有限容斥展开。II 型在长方形盒中形如

$$
T=\sum_{m\asymp M,\ n\asymp K}\alpha_m\beta_n\,F(h-mn),\qquad mn<h .
$$

这里 $\alpha$ 支撑在与 $h$ 互素的粗糙数上，$\beta$ 有对数幂上界，$F$ 携带典型侧的符号和带标记。这些支撑和系数条件会在换权时用到。[光滑–粗糙分拆][vaughan] · [盒子的准确接口][box] · [Lichtman 的固定移位方法][licht]

**③ GRH 提供一维输入。** 设本原 Dirichlet 零点满足 $\Re\rho\le\Theta<1$。代码取 $\sigma_0=(1+\Theta)/2$，从无零区取得正则处理的 $1/L(\sigma+it,\chi)\ll_\eta(q(2+|t|))^\eta$，$\sigma_0\le\sigma\le2$。这里的 $q$ 是特征模数。对 $\Theta=1/2$，Perron 移到 $\sigma_0=3/4$ 已足够。实际调用的 `q9r` 对 $q,b,X\ge1$、模 $q$ 特征和实数 $t$ 给出

$$
\left|\sum_{\substack{n\le X\\(n,b)=1}}\mu(n)\chi(n)n^{it}\right|
\ll_\eta \{qb(2+|t|)\}^{\eta}X^{3/4+\eta}.
$$

I 型确实用 $\lambda(v)=\sum_{\ell^2\mid v}\mu(v/\ell^2)$，把平方除数剥出后估计一维 Möbius 进展和。例如 `typeI_phiJ_liouville_bound` 对内部参数 $q\le h^{3/50}$ 给一个区间长度除以 $L^{A_t}$ 加 $h^{0.85}$ 的界。优弧还用非主特征的短和、粗 Möbius 的扭转和与特征均方。程序也用 GRH 版的素数带 Mertens 输入。$3/4$ 是该证明选用的移线位置，$3/50$ 是 I 型盒的内部截断，二者都不是二元相关的分布水平。[零点输入与四个调用点][typ-l] · [倒数界][inv] · [扭转部分和][q9r] · [平方除数恒等式][sq] · [I 型估计][type1]

**④ Ramaré 抽因子后出现新的二次型。** 在 $F$ 的每个活跃带各选一个素数，令 $a$ 为这 $k$ 个素数的积。用倒数权分摊同一个整数的多种选择，控制共用素因子和平方整除的误差。对 $(a,u)=1$，实际接口要求在相应图式上 $F(au)=F_0(u)$，右边与所选的 $a$ 无关。这里 $\lambda(au)=(-1)^k\lambda(u)$，而 $\mu(au)=(-1)^k\mu(u)$ 对互素的上述 $a,u$ 成立。按 $a\asymp Y=2^j$ 分组，对余因子 $u$ 用 Cauchy–Schwarz。若 $V$ 是各带倒素数和的乘积，新的能量可示意为

$$
Q_Y= V^{-2}\!\!\sum_{\substack{h-mn=au,\ h-rs=bu}}
 \eta_Y(a)\eta_Y(b)\alpha_m\overline{\alpha_r}\beta_n\overline{\beta_s}.
$$

对 $T$ 的相应贡献以 $(h Q_Y/Y)^{1/2}$ 为尺度。$\eta_Y$ 是分割权，$a,b$ 分别出自同一组素数带。对互素的 $a,b$，消去 $u$，在 $mn,rs<h$ 的范围等价于

$$
t=bmn-ars=h(b-a).
\tag{1}
$$

可用的额外平均来自同一目标上的素因子选择及余因子碰撞。至此已经离开原圆法中只有两个 $S_\lambda$ 的平凡估计。[Ramaré 引理的支撑和分解条件][ram] · [能量及劣弧的 Lean 定义][energy] · [反射行列式的推导][vv-det]

**⑤ 劣弧究竟怎样组装。** 在 (1) 中先保留 $h\mid t$，再在整数频率 $t/h-(b-a)$ 上用 Fourier 正交。设 $\mathfrak M$ 由分母 $q\le L^{A_0}$、距 $j/q$ 至多 $2L^{A_0}/Y$ 的弧组成，$\mathfrak m$ 为其余部分。对 $h\mid t$，两个核各取 $\psi(t/(hY))\int_{\mathfrak M\ {\rm 或}\ \mathfrak m}e(\theta(t/h-b+a))\,d\theta$。对 $h\nmid t$，两个核同时为零。$\psi$ 在方程可能取到的位置等于 $1$。独立仓将劣弧量定义为 `ramareEnergy − majSumGen`。优弧经模 $qh$ 的正交与最大公因子分拆化成特征均方，用③处理。[核的公式][vv-det] · [缩放后的弧][arcs] · [优弧均方][major]

劣弧先控制 $a,b$ 有公共标记素数以及不满足所需互素条件的端点，再插入辅助素数积 $d\asymp D$。两向量 $(bdm,s),(adr,n)$ 的行列式为 $dt$。首坐标与 $h$ 互素时，$h\mid t$ 将它们锁在同一格 $y\equiv c x\bmod h$ 内。换到行列式为 $\pm h$ 的格基，巨大的因子 $h$ 在相对行列式中消掉。高阶矩展开按标记素数是否已出现区分各步。新标记的步用劣弧 Fourier 算子范数控制，重复标记的素数 $p$ 把可行参数限制在长度 $O(1/p)$ 的窗口，分离良好的状态只剩至多一个选择，不良状态另估。独立仓重构 $\sum_D\langle f_D,T_D f_D\rangle/D$ 并显式估计重构误差。每个 $D$ 档有 $\ll MKY L^{-A-1}$ 的预算，合计 $O(L)$ 档得到 $\lvert Q_Y^{\rm min}\rvert\ll MKY L^{-A}$。劣弧定理本身没有 GRH 前件。盒长、粗糙性、带间距等约束写在该定理中。选择更大的固定 $k$ 和内部节省指数，吸收开平方、盒数、图式数及小 $g$ 的损失。[格与高阶矩][vv-mom] · [重构与误差][recon] · [每档预算][per-d] · [劣弧定理的量词][minor]

平台另有 `ChowlaMinorArcDeterminantForm`，在 12 月 5 日的主仓提交中从**不良状态剔除、模目标的矩转移、相对矩收缩**三个已命名定理组装出行列式劣弧界。独立仓 `AllN` 直接用的是上段的 `ChowlaMinor.minor_arc_chowla_bound` 及其优弧、I 型、II 型配套引理。两条调用路径可以分别追到源码。[主仓三个输入与输出][det-main] · [独立仓的直接调用][typ-l]

**⑥ 偶数到全体，以及一个定量推论。** 典型项在原目标 $H$ 上已有全整数界。只把双例外对 $(n,H-n)$ 注入 $(2n,2H-2n)$。正式 `AllN` 程序固定 $\varepsilon=1/2$，在 $2H$ 放宽命中阈值参数为 $k'=2k+2$，用偶数的双例外基数界收尾。这里没有用到 $G_f(2H)$ 与 $G_f(H)$ 之间的消去。[倍增与注入][double] · [最终证明][all-l]

`[本文推论，未单独形式化]` 上述注入对每个固定 $0<\varepsilon<1$ 都成立。事实上 $s_H\le s_{2H}\le2s_H$ 且 $B_{2H}\le B_H+1$。在 $2H$ 的第 $j$ 带命中 $2n$ 的素数不整除 $2H$，故整除 $n$，在 $H$ 的第 $j$ 或 $j+1$ 带。至多末尾两带越界。若 $c_H(n)$ 为命中带数，则 $c_{2H}(2n)\le 2c_H(n)+2$。所以 $H$ 的双例外注入 $2H$ 的 $k'$ 双例外。对原目标的两类典型项取 $A=1$，对 $2H$ 用任意 $\varepsilon$ 的偶数双例外引理，就得到表中最后一行，对两个函数均成立。此推导依赖中间引理公开的自由 $\varepsilon$，单凭表中第一行的极限无法恢复速率。[全整数典型估计，$\lambda$][typ-l] · [全整数典型估计，$\mu$][typ-m] · [偶数双例外估计][exc]

## 3　将两侧改为中心化的 $\Lambda$，证明在哪行失效

区分加法卷积 $*$ 与 Dirichlet 卷积 $*_D$。正确恒等式为 $\Lambda=\mu *_D\log=-(\mu\cdot\log)*_D{\bf1}$，其中 $\cdot$ 是逐点乘积。代 $n=p$ 即可核对符号。令 $R_\Lambda(H)=\sum_{a+b=H}\Lambda(a)\Lambda(b)$。在 Droll 的 $X\le H\le2X$ 归一化下，取 $R=\lfloor X^{1/3}\rfloor$，

$$
g_R(n)=\sum_{q\le R}\frac{\mu(q)c_q(n)}{\varphi(q)},\qquad
f_R=(\Lambda-g_R){\bf1}_{[1,2X]},\qquad
\mathfrak S_R(H)=\sum_{q\le R}\frac{\mu(q)^2 c_q(H)}{\varphi(q)^2}.
$$

`[已证/已形式化，Droll 引理 3.1]` 混合卷积由 $d\le R$ 的进展和控制，模型自卷积可计算，遂有

$$
(f_R*f_R)(H)=R_\Lambda(H)-H\mathfrak S_R(H)+O(X^{5/6}\log^4 X).
\tag{2}
$$

对区间中的大偶数，$H\mathfrak S_R(H)\ge X$。无素数对时只有真素数幂的 $O(\sqrt X\log^2 X)$ 贡献，于是 $(f_R*f_R)(H)\le-X/2$。只证每个这样的 $H$ 都有 $(f_R*f_R)(H)>-X/2$ 便已足够。Droll §1.3 在大小为 $m$ 的例外子集上累加这个缺口，通过大谱、Fejér–Schur 行、Heath–Brown 恒等式和带标记的双筛得到 $E(X)\ll_\eta X^{29/225+\eta}$。§10 中短变量长度 $K$ 给出对角 $K^2m$，好行门槛为 $X^{-\sigma}K m^2$。其提取要求 $K\le mX^{-\sigma}/4$。令 $m=1$ 后，单点的 Fourier 模长处处为 $1$，这一提取条件连 $K=1$ 都不允许。[Droll，§§1.3、3.1、10][droll] · [工程内的同版全文](../refs/droll-exceptional-0129.txt)

**典型侧没有素数质量。** 一个素数幂最多命中一个带，$3k\ge3$。所以 $\Lambda\,T_H$ 恒为零。若在 CK 的双例外基数界上乘两个 $\log H$，只得 $O_\varepsilon(H\log^{1+\varepsilon}H)$。所求加权主项为 $H\mathfrak S(H)$，尤其在 $H$ 为 $2$ 的幂时只有常数乘 $H$。可以直接算出中心化后的素数权。对 $p\asymp X$、$p>R$，有 $g_R(p)=\sum_{q\le R}\mu(q)^2/\varphi(q)=\log R+O(1)$，故 $f_R(p)=\log p-\log R+O(1)$ 仍为 $\asymp\log X$。要验证这里的求和式，可从 $\sum\mu(q)^2/(\varphi(q)q^s)$ 中提出 $\zeta(1+s)$，余积的局部因子为 $1+(p^{-s}-p^{-2s})/[p(p-1)]$，在 $s=0$ 的积为 $1$，其系数按 $1+\log n$ 绝对可和。[典型的准确定义][even-l] · [Droll，式 (2.2)][droll]

再看 §2④ 的接口。对抽出的多素因子积 $a$，$\Lambda(au)$ 在有多个不同素因子时为零，而 $g_R(au)$ 随 $a$ 的小除数变化。一般得不到 $f_R(au)=F_0(u)$。即使以 $\log H$ 归一化强行满足模长上界，放回两个因子要付 $\log^2 H$，而素数对一直留在双例外块。Vaughan 或 Heath–Brown 恒等式能产生可估的长方形盒。要保留主项还得估计没有这些标记的盒，或控制筛到大素因子后真实余项的符号。原证明处理了 B1 形状的一种算术权，其中提供额外平均的因子在这里消失。[Ramaré 引理的 `hF_supp` 与 `hF_fac`][ram] · [K3 §1.5 对少标记数的说明][k3]

Lin 的命题 1.5 还量出了无标记项的质量。取 $0<\alpha<\beta<1/2$，用 $b=\lfloor(\beta-\alpha)\log_2 L\rfloor$ 个带覆盖从 $\log p\asymp L^\alpha$ 开始的区间。记 $Z_H(v)$ 表示 $v$ 没有命中这些带中的 $p\nmid H$。在 Dirichlet GRH 下，他证明 $\sum_{n<H,\,(n,H)=1}\Lambda(n)Z_H(H-n)\mu^2(H-n)\asymp H2^{-b}$。即使一侧已经取了素数权，只按绝对值丢掉另一侧的无标记平方自由数，代价也大于 $H/\sqrt L$。将反射换为孪生素数的固定移位时，两个真素数仍各只有一种素因子，抽因子这一步同样失去作用。[Lin，命题 1.5][lin] · [固定移位的原方法][licht]

**稀释反例检验了什么。** `[已形式化，无需 GRH]` Droll 对**每个** $N\ge17$ 构造同一个随 $N$ 选取的非负权 $w_N$，支撑在 $[1,N-1]$ 的真素数上，$w_N\le2\Lambda_1$，其中 $\Lambda_1(p)=\log p$、其余为零。它满足 $(w_N*w_N)(N)=0$，甚至在论文定义的初始区间 $[1,P]$ 与 $\Lambda_1$ 完全相同。对每个 $0\le y\le N$，普通前缀差不超过 $7\log N$，而

$$
\left|\sum_{n\le y}(w_N-\Lambda_1)(n)c(n)\right|\le 26\sqrt{y+1}\log N
$$

同时对所有模 $q\le N^2$ 的 Dirichlet 特征，以及 $c(n)=e(kn/N^3)$ 的加法网格成立。这是两类测试各自的界。若要任意实频率，取最近的网格点，附加误差 $\ll N^{-3}\sum_{n\le y}n\log N\ll(\log N)/N$。被消掉的是这个权在 $N$ 处的表示。反例本身已经支撑在素数上，因此只增加“支撑在素数上”这个条件仍放行了 $w_N$。[Droll，§10][droll] · [正式声明与证明][barrier]

$|\lambda(n)|=1$ 排除了把某项置零的字面稀释操作，但模长约束本身不蕴含反射抵消。固定 $N$，在每个轨道 $\{n,N-n\}$ 独立取等概率的同一个符号 $u(n)=u(N-n)$，则 $G_u(N)=N-1$。对每个前缀上的一个模长不超过 $1$ 的线性测试，把同轨道的系数合并，系数平方和至多 $2y$。Hoeffding 不等式对实虚部给出尾界，对上述多项式个测试和所有 $y$ 取并，存在一个选择使全部部分和都为 $O(\sqrt{y\log N})$。这是以零为中心的例子。若只要求模长为 $1$ 且完全乘性，常函数 $1$ 的反射和同样为 $N-1$。CK 对真实 $\lambda$ 还用到了每个素数上的固定取值 $-1$、乘法分拆、扭转部分和及固定目标的行列式计数。对 $\Lambda$ 可用而稀释权会破坏的性质包括每个素数幂的**精确系数**、$\sum_{d\mid n}\Lambda(d)=\log n$ 及其带符号双线性展开。Droll 的反例要求论证有能区别两种权的输入，并未指定这些输入中的某一个必定足够。

## 4　除数水平与筛法的奇偶性

**题面的除数和。** 定义 $T_d(H)=\sum_{1\le a<H,\ d\mid a}\lambda(a)\lambda(H-a)$。`[已证的特例]` 当 $d\mid H$ 时，$T_d(H)=G_\lambda(H/d)$，故对每个固定 $\eta>0$，在 $d\mid H,\ d\le H^{1-\eta}$ 上一致为 $o(H/d)$。一般取 $g=(d,H)$，有 $T_d(H)=T_{d/g}(H/g)$。约为互素后只剩

$$
T_d(H)=\lambda(d)\sum_{m<H/d}\lambda(m)\lambda(H-dm),\qquad (d,H)=1 .
$$

当 $H$ 奇、$d=2$，反射把偶加数与奇加数交换，另有 $T_2(H)=G_\lambda(H)/2$。对 $\mu$，即便 $d\mid H$ 也要保留平方自由与互素条件。`AllN` 对任意模数族所直接给的水平只相当于 $\vartheta=0$（$d=1$）。没有找到一条对**所有** $d\le H^\vartheta$、所有大 $H$ 给上述相对误差的正幂水平定理。内部的 $h\mid H$、素数带里的标记积、Droll 的 $R=X^{1/3}$ 都不能充当这个 $d$。[CK 原量词][all-l] · [I 型局部参数][type1]

**为什么不能给裸 $T_d$ 填一个哥德巴赫阈值。** 在一行 $b_H(a)=\lambda(a)\lambda(H-a)$ 中，把所有真正的素数对位置都置零。$d=1$ 的测试最多改动 $\pi(H)$。$d>1$ 时 $d\mid a$ 且 $a$ 是素数只可能有 $a=d$ 一项。因此对任何固定 $\vartheta<1$，

$$
\sup_{d\le H^\vartheta}\frac dH\left|\Delta T_d(H)\right|
\le \max\{\pi(H)/H,H^{\vartheta-1}\}=o(1).
\tag{3}
$$

同一检验适用于 $\mu\mu$。它说明这族观测在指定精度下看不见全部目标项的删改。改动后的行不再是算术函数 $\lambda$ 的乘积，故 (3) 的结论限于凭这些估计作筛输入的论证。$\vartheta=1$ 的裸 $\lambda$ 假设本身也不可能，$d=H-1$ 时只有一个绝对值为 $1$ 的项。即使误差逐个为 $\delta_H H/d$、$\delta_H\to0$，直接相加也只得 $O(\delta_H H\log H)$，还没有计筛系数及对数权。**现有文献没有给题面这一条件一个充分的 $\vartheta$。**

在 $\Lambda=\mu *_D\log$ 的展开中，两个对数权和两个余因子都要跟踪。例如用 $\Lambda=-(\mu\cdot\log)*_D{\bf1}$，Pan 分解中两个大除数的项，在 $Q=\sqrt H/(\log H)^{20}$ 处包含

$$
\sum_{u,v<H/Q}
\sum_{\substack{ur+vs=H\\r,s>Q,\ (s,H)=1}}
      \mu(r)\mu(s)\log r\log s.
$$

这解释了平方根为何自然出现。需要处理两个斜率、截断和系数，并在 $u,v$ 上控制总误差。进入 $u,v\asymp\sqrt H$ 且互素的盒时，单个直线段可只有 $O(1)$ 个格点，逐格索取 $o(\text{项数})$ 也不合适。Bombieri 渐近筛和 Friedlander–Iwaniec 的双线性公理所控制的是**被筛序列本身**与因子分拆相关的余项。裸 CK 证明整数上的符号均衡，不能保证在陈定理留下的 $N=p+P_2$ 子集中同样均衡。[Pan 的分解，见 Huang–Li 式 (3)–(6)][hl] · [Bombieri 的渐近筛][bomb] · [Friedlander–Iwaniec，公理 (B)][fi]

**有数值门槛的正确命题。** 令 $b_N(n)=\Lambda(n)\mu(N-n)$，$F_N(y)=\sum_{1\le n\le y}b_N(n)$。Huang–Li 的 $\mathrm{EH}_\mu(N^\beta)$ 要求对每个 $A>0$、每个充分大的目标（此处只需偶数），

$$
\sum_{q\le N^\beta}\max_{y<N}\max_{\substack{a\bmod q\\(a,q)=1}}
\left|\sum_{\substack{n\le y\\n\equiv a\bmod q}} b_N(n)
             -\frac{F_N(y)}{\varphi(q)}\right|
\ll_A \frac{N}{(\log N)^A}.
\tag{4}
$$

作者指出只用与 $N$ 互素的模数上的特定剩余类 $a=N\bmod q$ 也足够。普通素数分布指数为 $\alpha$、混合权指数为 $\beta$ 时，**$\alpha+\beta>1$ 是充分条件**。含对数余量的推论 1 使用普通 $\mathrm{EH}(N^\alpha(\log N)^{12+\epsilon})$ 与 $\mathrm{EH}_\mu(N^{1-\alpha})$。Bombieri–Vinogradov 可供应任意 $\alpha<1/2$ 所需的普通部分，故**任一固定 $\beta>1/2$ 足够**。等号没有由此获得，必要性也没有证明。这里模数上取绝对误差之和，目标 $N$ 逐个固定，前缀 $y$ 一致，基准为同一个混合权的平均。CK 没有给 (4) 正幂水平。K2 预印本中至 $N^{1-\epsilon}$ 的结果涉及未扭转的素数、一个剩余类及几乎所有模数，误差强度也不同。[Huang–Li，第 4–5 页][hl] · [K2，定理 1.5–1.6][k2]

已有实质进展也能标到正确的位置。`[已形式化]` `MoebiusGoldbachComplement` 给每个大偶数 $\sum_{p<N}\mu(N-p)=o(\pi(N))$。乘 $\log N$，用 $\sum_{p<N}\log(N/p)\ll N/\log N$（由 $\int_2^N\pi(t)\,dt/t$）并加回真素数幂的 $O(\sqrt N\log^2 N)$，即得 `[本文推论]` $F_N(N-1)=o(N)$。这控制了未限制剩余类的终点。式 (4) 的 $q=1$ 差值**恒等于零**，因此不能把这个进展误记为证明了扭转 EH 的第一级。Lin 的预印本定理 1.2 对有界变差权给出 $O_\epsilon(N(\log N)^{-1/2+\epsilon})$，可覆盖单一前缀。跳跃于每个模类的指标并无一致的有界变差范数。[混合相关的 Lean 定理][mixed] · [Lin，定理 1.1–1.3][lin]

**筛到素数尺度时，甚至要改变预期符号。** 记 $P^-(1)=\infty$。对 $y=\sqrt N$ 有精确等式

$$
\sum_{\substack{p<N\\P^-(N-p)>y}}\lambda(N-p)
={\bf1}_{N-1\ {\rm 为素数}}-\#\{p+q=N:\ p,q\ {\rm 为素数},\ q>y\}.
\tag{5}
$$

$N-p<N$ 且其最小素因子大于 $\sqrt N$ 时仅有 $1$ 和真素数两种可能。把无筛选的 $o(\pi(N))$ 机械加强为在这个筛选下相对粗糙集质量仍抵消，会错过整个主项。Lin 的定理 1.3 在 $y=\exp((\log N)^\gamma)$、固定 $\gamma<1/2$ 给混合奇偶抵消，定理 1.4 则在固定幂筛限 $N^\delta$ 的目标平均中算出负偏差。一次指定的反射与固定筛限有不同的算术内容。[Lin，第 2–3 页][lin]

## 5　P2 中真正得到的能量，及 M4 仍缺的零点对

**先补单位群。** 对 $\Lambda$，非单位的素数支撑很少。对 $\lambda$，例如 $N$ 偶时每个偶加数都不是单位。写

$$
U_\lambda(N)=\sum_{\substack{1\le a<N\\(a,N)=1}}\lambda(a)\lambda(N-a),
\qquad A_\chi^{\rm raw}=\sum_{1\le a<N}\lambda(a)\chi(a).
$$

在整个区间 $[1,N-1]$ 上，$a\equiv-b\bmod N$ 仍等价于 $a+b=N$。特征正交给出精确式

$$
\frac1{\varphi(N)}\sum_{\chi\bmod N}\chi(-1)\lvert A_\chi^{\rm raw}\rvert^2
=U_\lambda(N),\qquad
\frac1{\varphi(N)}\sum_{\chi\bmod N}\lvert A_\chi^{\rm raw}\rvert^2=\varphi(N).
\tag{6}
$$

按 $g=(a,N)$ 分层，用 $\lambda(g)^2=1$，得 $G_\lambda(N)=\sum_{d\mid N}U_\lambda(N/d)$。`[本文推论]` 反演后对 $d\le\sqrt N$ 用正式证明体的半次对数节省，对其余用平凡界，可得

$$
|U_\lambda(N)|=\left|\sum_{d\mid N}\mu(d)G_\lambda(N/d)\right|
\ll \frac{N\log\log(3N)}{\sqrt{\log N}}+\sqrt N\,\tau(N)
=o(\varphi(N)).
$$

这里 $\sum_{d\mid N}1/d\le N/\varphi(N)\ll\log\log(3N)$。所以在**整个区间、单位类**上，偶特征与奇特征各分得 $(1/2+o(1))$ 的能量，对每个模 $N$ 成立。这是 CK 在 P2 坐标下可直接提取的二次估计。M4 取 $w(a/N)w(1-a/N)$ 的中央光滑窗口。从一个完整反射和的小量无法靠分部求和截掉两端，还需固定同一个 $N$ 的局部和或带权版本。Lin 的纸面定理 1.1 给出了 $\mu\mu$ 的有界变差版本。`AllN` 的声明没有这样的权参数。[P2 恒等式](../proofs/P2-energy-parity.md) · [完整区间的速率][all-l] · [Lin 定理 1.1][lin]

**再分清三种 Dirichlet 级数。** 对模 $N$ 的同一个 $\chi$，在 $\Re s>1$ 有

$$
\sum_{n\ge1}\frac{\mu(n)\chi(n)}{n^s}=\frac1{L(s,\chi)},\quad
\sum_{n\ge1}\frac{\lambda(n)\chi(n)}{n^s}
=\frac{L(2s,\chi^2)}{L(s,\chi)},\quad
\sum_{n\ge1}\frac{\Lambda(n)\chi(n)}{n^s}=-\frac{L'}{L}(s,\chi).
$$

例如 $A_\chi(\lambda,w)=N^{-1/2}\sum_n\lambda(n)\chi(n)w(n/N)$ 的 Mellin 积分含 $\widehat w(s)N^{s-1/2}L(2s,\chi^2)/L(s,\chi)$，其中 $\widehat w(s)=\int_0^\infty w(u)u^{s-1}du$。在不与分子极点重合的单零点 $\rho$，除去相位 $N^{i\operatorname{Im}\rho}$ 后的留数权是 $\widehat w(\rho)L(2\rho,\chi^2)/L'(\rho,\chi)$。对 $\mu$ 则是 $\widehat w(\rho)/L'(\rho,\chi)$。重零需要高阶留数。若 $\chi^2$ 为主特征，分子在 $s=1/2$ 另有极点，须单独处理中心点，非本原 Euler 因子也须保留。GRH 给零点实部，对 $1/L'(\rho,\chi)$ 的大小、二次可和性或两个逆导数的相位均不给所需估计。CK 的用法是在零点**右方**估计积分。[倒数所用直线与估计][q9r] · [M4 的显式公式](../proofs/M4-zero-pair-criterion.md)

M4 的 $-L'/L$ 在 $\rho$ 的留数是负的零点重数。写 $W(t)=\widehat w(1/2+it)$，其 $Z_{\rm off}^{\Lambda}$ 对**同一特征内**两不同索引的零点求 $W(\gamma_j)\overline{W(\gamma_k)}N^{i(\gamma_j-\gamma_k)}$，再用 $\chi(-1)$ 对非主特征求和并除以 $N$。主特征的素数项另给 $I_w^2$，$I_w=\int w$。即使为 $\lambda$ 或 $\mu$ 另行做好平滑、移线与截高，(6) 对应的也只是所有贡献合起来的带符号能量。要抽出非对角还须评估带逆导数权的对角、额外极点和截断误差。已核实的 CK 证明没有给这种 $Z_{\rm off}$ 的独立逐点界。一个加权二次和的净抵消也无法逐项除去 $L(2\rho,\chi^2)/L'(\rho,\chi)$ 来得到 M4 的非对角下界。[M4 充分条件](../proofs/M4-zero-pair-criterion.md) · [M5 对角项与索引约定](../proofs/M5-offdiagonal.md)

## 6　最短引理链、可达到的范围与结论

| 节点 | 状态与精确作用 |
|---|---|
| 单目标奇偶抵消 | `[已证/已形式化]` $G_\lambda,G_\mu=o(N)$。同一技术已有素数一侧的 $\sum_{p<N}\mu(N-p)=o(\pi(N))$。§4 的换权给 $F_N(N-1)=o(N)$。[最终声明][all-l] · [素数一侧][mixed] |
| 普通素数的分布 | `[已知文献]` Bombieri–Vinogradov 提供普通 EH 所需的任意固定 $\alpha<1/2$，含所需的固定对数余量。[Huang–Li，推论 1][hl] |
| 混合权的分布 | **`[开放，极难]`** 存在固定 $0<\eta<1/2$，对全部充分大偶数证明式 (4)，$\beta=1/2+\eta$。难点同时在目标逐点、模数求和、前缀一致以及超越平方根。单目标已有终点估计远未达到这个范数。[Huang–Li 对 EH 的两种定义][hl] |
| 推出正性与渐近 | `[已知文献，条件蕴含]` 取 $1-\beta<\alpha<1/2$。Huang–Li 定理 1、式 (22) 给 $R_\Lambda(N)=\mathfrak S(N)(N-F_N(N-1))+O_A(N/\log^A N)$。接上第一行即有 $R_\Lambda(N)\sim\mathfrak S(N)N$。偶数的 $\mathfrak S(N)$ 有正的绝对下界，剔除真素数幂仍有素数对。只求存在性时可直接用其推论 1。[定理与推论][hl] |
| 从充分大到每个偶数 | `[已知文献＋未闭合]` 已发表有限核验覆盖 $4\le N\le4\cdot10^{18}$。上述条件定理未给与该范围衔接的有效起点。全称哥德巴赫还须给出能衔接的界或覆盖中间区间。[Oliveira e Silva–Herzog–Pardi][finite] |

这条链中第三行是一个可以单独陈述的缺口。它本身很强。`[本文推论]` 按 Huang–Li **字面包含所有模数**的 (4)，令 $p$ 为最小不整除 $N$ 的素数，则 $p\ll\log N$（否则小素数的乘积已大于 $N$）。取 $q=p^2$、$a=N\bmod p^2$，整列 $\mu(N-n)$ 恒为零。因此 (4) 在任一固定正幂水平上已强迫 $\max_{y<N}|F_N(y)|\ll_B N/(\log N)^B$ 对所有 $B>0$ 成立，在 (4) 中取 $A=B+2$ 即可。故采用这个强假设且 $\beta>1/2$ 时，它和普通分布已足以给渐近式。现成的混合相关独立地供应了弱得多、却有实质内容的终点 $o(N)$。若把假设改写为只测平方自由模数，平方模数这一推论随即失去依据。[原文定义与式 (22)][hl]

**已经可达的平均版本。** `[已证/已形式化]` Droll 对哥德巴赫本身给出例外数 $O_\eta(X^{29/225+\eta})$。对每个 $\theta>83/641$，在 $[X,2X]$ 除 $O_\theta(X^\theta)$ 个偶数外，每个 $n$ 至少有 $n/(768000\log^2 n)$ 个有序真素数对。任何一个指数都容许孤立反例。固定根基的 CK 结果，或在 $N$ 含许多小素因子时改进局部密度，都没有给出这一子族中每个偶数的二素数下界。[Droll，定理 1.1–1.3][droll] · [Visio-Vanitas 的固定根基条件][vv-thm]

对于题面的 $T_d$ 也有可复核的平均基准。`[本文推论]` 设 $S_M(\alpha)=\sum_{n\le M}\lambda(n)e(n\alpha)$。当 $H\le X$ 时，$T_d(H)$ 是 $\lambda(d)S_{\lfloor X/d\rfloor}(d\alpha)S_X(\alpha)$ 的第 $H$ 个 Fourier 系数。用 Davenport 的一致对数节省和 Bessel，固定 $\eta>0$，对每个 $d\le X^{1-\eta}$ 一致有

$$
\sum_{H\le X}\left|\frac{d\,T_d(H)}{X}\right|^2
\le \frac{d^2}{X^2}\|S_{\lfloor X/d\rfloor}\|_\infty^2\|S_X\|_2^2
\ll_{A,\eta} X(\log X)^{-A}.
$$

所以对任意固定 $A,B,C>0$，除 $O_{A,B,C}(X/\log^A X)$ 个 $H\in[X/2,X]$ 外，所有 $d\le(\log X)^B$ 同时满足 $d|T_d(H)|/H\le(\log X)^{-C}$。证明只需在前式中把节省指数取得大于 $A+B+2C$ 后取并。目标平均在这里买到的正是逐点问题中缺的自由度。[Krishnamoorthy 的 Davenport 与 Fourier 输入][krish]

**工程可执行的下一步。** 先在混合相关证明中只插入一个指定剩余类，保留前缀。以 $3\nmid N$ 的偶数及 $a=N\bmod 3$ 为例，列和恰是 $-\sum_{(N-y)/3\le m<N/3,\ 3\nmid m}\mu(m)\Lambda(N-3m)$，取正整数 $m$。第一项任务是把该约束逐项带过 Type I 容斥、Type II 抽因子和行列式的模 $N$ 分格，记录每处对模数的损失。固定模数时，做出 $o(N)$ 的中心化前缀界只检验插入是否可行。继而才有理由问能否在 $q\asymp Q$ 上合计损失。到 $Q>N^{1/2}$ 时余因子长度降至 $N/Q$，(4) 要求对所有这些盒子的总误差负责。也可在素数侧用 (2) 的单侧门槛，或在 M4 侧固定一个光滑 $w$，直接寻求某个 $\delta>0$ 使所有大偶数满足 $Z_{\rm off}^{\Lambda}(N)\ge-I_w^2-\Delta_D(N)+\delta$，其中 $\Delta_D$ 是 M4 的已算对角。这两项均为 `[开放，极难]`，是逐点的充分条件。[混合相关的源码][mixed] · [Droll 引理 3.1][droll] · [M4 推论 B](../proofs/M4-zero-pair-criterion.md)

**结论。** CK 用可抽出的素因子在一个指定目标上制造了抵消，证明了整数加法分解的奇偶信息，也已触及一侧取素数的序列。换到 $\Lambda$ 时，真正需要计数的素数对全部属于这套证明按基数舍弃的部分，中心化不能改变这一点。全体裸除数和的 $o(N/d)$ 精度允许这些位置全被擦去，GRH 强度的线性检验又允许 Droll 的稀释权通过。可推进的方向是给**素数补数上的奇偶信息**加入有误差预算的模数分布，或者直接控制中心化卷积的负偏差。就现有证据，二者的逐点关口都还在。

[home]: https://www.goldbach.tech/
[ck-repo]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/tree/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3
[front-repo]: https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/tree/b9a1090c996159da138958e0939535a836e49d63
[audit]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/discussions/3
[diff]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/compare/618956e5718dbbfef8911712364c055840029bf4...1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3
[mit]: https://math.mit.edu/~drew/shortgrh/
[pr-l]: https://github.com/CGandGameEngineLearner/goldbach-proofs/pull/8681
[pr-m]: https://github.com/CGandGameEngineLearner/goldbach-proofs/pull/8701
[old-l]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/3eeabcce2a9e37bb4b7155ce29ded9141584667b/lean/Conjectures/Goldbach/KcTargetThm15TwoLiouville.lean#L1526-L1544
[all-l]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcTargetThm15TwoLiouvilleAllN.lean#L1526-L1606
[all-m]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcTargetThm15TwoMoebiusAllN.lean#L114-L194
[even-l]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/BinaryChowlaLiouville.lean#L156-L218
[even-m]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/BinaryChowlaMoebius.lean#L18511-L18547
[paper]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/paper/main.tex#L47-L72
[mixed]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626
[typ-l]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcTargetThm15TwoLiouvilleAllN.lean#L20-L61
[typ-m]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcRadicalChowlaMoebius.lean#L19-L53
[double]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcTargetThm15TwoLiouvilleAllN.lean#L1293-L1424
[exc]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaReflectedExceptionalPairs.lean#L2272-L2292
[sq]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L13379-L13416
[type1]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L14265-L14290
[ram]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L15934-L15978
[energy]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L8517-L8550
[recon]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L10662-L10717
[per-d]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L13191-L13203
[minor]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L12868-L12915
[major]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L6092-L6122
[box]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L18154-L18194
[vaughan]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L16413-L16458
[inv]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusShiftedPrimesLargeShift.lean#L727-L739
[q9r]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusShiftedPrimesLargeShift.lean#L1136-L1147
[arcs]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusShiftedPrimesLargeShift.lean#L6026-L6032
[vv-thm]: https://github.com/Visio-Vanitas/goldbach-chowla/blob/a44433dba9584a36bcfa299051868e47a0015916/paper/main.tex#L140-L173
[vv-det]: https://github.com/Visio-Vanitas/goldbach-chowla/blob/a44433dba9584a36bcfa299051868e47a0015916/paper/main.tex#L381-L438
[vv-mom]: https://github.com/Visio-Vanitas/goldbach-chowla/blob/a44433dba9584a36bcfa299051868e47a0015916/paper/main.tex#L686-L883
[vv-tail]: https://github.com/Visio-Vanitas/goldbach-chowla/blob/a44433dba9584a36bcfa299051868e47a0015916/paper/main.tex#L354-L363
[early]: https://github.com/Visio-Vanitas/goldbach-chowla/blob/6a59896f4c153dd124ef23d0ad351a3af957fa23/lean/GoldbachChowla/LichtmanCore.lean#L324-L345
[det-main]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/e7398f631e3440b9b65ff5e34863dccc2694bc5b/lean/Conjectures/Goldbach/ChowlaMinorArcDeterminantForm.lean#L7848-L7906
[droll]: https://zenodo.org/records/24664004/files/goldbach-exceptional-set.pdf?download=1
[barrier]: https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2.lean#L9-L23
[hl]: https://arxiv.org/pdf/2005.03811
[lin]: https://zenodo.org/records/24635814/files/QuantitativeReflectedChowla_RoughPrimeParity.pdf?download=1#page=2
[k2]: https://zenodo.org/records/24866937/files/One-residue-class-for-almost-all-moduli.pdf?download=1#page=3
[k3]: https://zenodo.org/records/24867496/files/The-number-of-prime-factors-of-N-minus-p.pdf?download=1#page=4
[licht]: https://arxiv.org/abs/2611.28392
[mang]: https://durham-repository.worktribe.com/OutputFile/2782464#page=2
[krish]: https://arxiv.org/html/2608.13266v1#S1.SS1
[bomb]: https://media.accademiaxl.it/memorie/S5-VI-II-1975-1976/Bombieri243-269.pdf
[fi]: https://arxiv.org/pdf/math/9811186#page=3
[finite]: https://sweet.ua.pt/tos/goldbach.html
