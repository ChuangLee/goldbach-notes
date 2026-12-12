# 14 · 长除数、少标记大商与一对素数

> **审稿注（2026-12-09 R4）**：R4 已审：式 (7)、(W2)(W3)、粗层定位成立；「三路线同一对象」只是共用反射，三标量不相等；四次根半数条件与立方根 (W) 是两个不同条件。详见 codex-tasks/R4-report.md §2.1、§5。

2026-12-09。三条路线共用反射 $v=N-n$。Huang–Li 的余项有确定标量 $\mathcal L(N)$，模 3 测其中一族相关的单列，对偶零权见证一组投影还容许删去全部互补边。保留模数符号，先可去掉 $q$ 或 $k=(N-n)/q$ 多标记的部分。再用短除数主系数在零点的消失，可把中心长和缩到 **$q,k$ 都没有小素因子**。任意给定对数精度下，所留三元组的绝对和只比 $\mathfrak S(N)N$ 多一个 $O_A((\log\log N)^2)$ 因子。容许预定的常数比例误差时，筛限可达固定小幂 $N^{\gamma}$，绝对和已是主项量级。正性仍缺逐目标的单侧余量。[粗补数定位与固定幂证明](../proofs/T11-rough-localization.md) · [双侧标记证明](../proofs/T11-double-mark.md)

只求一对有另一条实质进展。原筛限 $N^{1/4}$ 下，中心三素因子补数的对数权 $B_3$ 占参考量 $M$ 的上极限小于 $0.49927925$。[依赖预印本: Wang–Zhu–Song 正素数乘积盒上界] 经典输入单独给 $0.588883$ 以下。因而原候选中 $B_3\le3M/4$ 这一步可以完成。§5 另给严格只要求一个整数单位余量的命题 (W)，不给未知奇质量预设正比例下界。[三因子常数证明](../proofs/T11-three-primes.md) · [单对判据证明](../proofs/T11-one-pair.md)

**分级。** [已知定理+出处] 用于外部结果。按章程取 RH 与 Dirichlet GRH。预印本采用探索阶段的 30% 门槛，依其写明的前件使用。工程新推导均附草稿，未完成整链验收的解析命题暂按 [猜想]（有证明草稿）管理。文中另行标明尚无证明的命题以及 [数值证据]。这里 $r(N)$ 数有序真素数对，允许 $N/2+N/2$。解析量词为“所有充分大的偶数”。[章程](../CLAUDE.md)

## 1　三条路线在哪个等号处分开

写 $L=\log N,\ D=\lfloor N^{12/25}\rfloor,\ Q=\lfloor(N-1)/D\rfloor$，$\Lambda_1(p)=\log p$ 且在素数外为零，$\psi(y;d,a)=\sum_{n\le y,\,n\equiv a\bmod d}\Lambda(n)$。偶目标的奇异级数取

$$
 \mathfrak S(N)=2\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right)
                  \prod_{2<\ell\mid N}\frac{\ell-1}{\ell-2}\qquad(\ell\text{ 遍历素数}) .
$$

选 $12/25$ 是为了与 T9 对照。固定其他 $0<\theta<1/2$ 改取 $D=\lfloor N^\theta\rfloor$ 时，需按与 $1/2$ 的间距重选截断参数。统一的线性泛函是

$$
 {\cal C}_N[K;y]=\sum_{n\le y}\Lambda(n)\mu(N-n)K(N-n),\qquad 0\le y<N.
$$

本篇的规范标量取 T5 式 (10) 的原符号。令 $v=N-n$，则

$$
 \boxed{\mathcal L(N)={\cal C}_N[K_D;N-1]},\qquad
 K_D(v)=\sum_{\substack{q<v/D\\(q,N)=1}}\mu(q)
       \left(1_{q\mid v}-\frac1{\varphi(q)}\right)\log(q/v).                 \tag{1}
$$

指示函数只作用于命中项。均值项遍历所有 $q<v/D$，包括不整除 $v$ 的 $q$。$q=1$ 在中心化后逐点为零。互换求和后的严格上端为 $n<N-Dq$。[Huang–Li §3](https://arxiv.org/pdf/2005.03811#page=15) · [Moya 对移动截断的独立订正](https://zenodo.org/records/21939906) · [T5 式 (7)–(10)](08-mixed-level.md)

若把命中项的对数写成正的 $\log k$，定义

$$
 H_D(J)=\sum_{n\in J}\Lambda(n)
   \sum_{\substack{qk=N-n,\ k>D\\(q,N)=1}}
      \mu^2(q)1_{(q,k)=1}\mu(k)\log k,\qquad
 B_D(v)=\sum_{\substack{q<v/D\\(q,N)=1}}\frac{\mu(q)}{\varphi(q)}\log(q/v).
$$

于是 $\mathcal L=-H_D([1,N-1])-{\cal C}_N[B_D;N-1]$。这是有限等式。$\mu(q)\mu(qk)=\mu^2(q)1_{(q,k)=1}\mu(k)$ 解释了命中列为什么只余商的符号。在 $v\ge N^{(1+\theta)/2}$，Huang–Li 引理 1 给 $B_D(v)=-\mathfrak S(N)+O_A(L^{-A})$，短尾总误差 $O(N^{(1+\theta)/2}L^3)$。故中心项 ${\cal C}_N[B_D;N-1]=-\mathfrak S(N)F_N+O_A(NL^{-A})$，$F_N=\sum_{n<N}\Lambda(n)\mu(v)$。[依赖预印本: Lin 定理 1.2] $|F_N|\ll_\eta NL^{-1/2+\eta}$，$\mathfrak S(N)\ll\log\log(3N)$，整个中心项为 $o(N)$。逐列丢掉中心项会损失这个消去。[R2 §1](../codex-tasks/R2-report.md) · [Lin 定理 1.2](https://doi.org/10.5281/zenodo.24635814)

| 路线 | 精确的量与自由变量 | 与 (1) 的关系 |
|---|---|---|
| Huang–Li | $R_\Lambda=\sum\Lambda(n)\Lambda(v)=\mathfrak S(N)(N-F_N)+\mathcal L(N)+O_A(NL^{-A})$，固定 $D$ 如上，真素数幂已吸收 | 全部模数、三角截断、$\log k$ 和均值一起组成 (1)。对 $\mathfrak S$ 有界的子族，已有 $F_N=o(N)$ 后，$\mathcal L=o(N)$ 和该族的 HL 渐近等价。直接假定前者并未解释抵消。[普通侧及端段](../proofs/T11-projections.md) |
| T10，$3\nmid N$ | $\Delta_3(y)={\cal C}_N[1_{3\mid v}-1/2;y]$。令 $b=\mu*\mu,\ U=\lfloor N^{2/5}\rfloor$，则 $-2\Delta_3=T_{\le U}+T_{>U}$，其中 $T_{>U}=\sum_{d>U,\,3\nmid d} b(d)(\psi(y;d,N)-\psi(y;9d,N))$ | 这里的 $d$ 探测余因子 $v/3^{v_3(v)}$，包括 $3\nmid v$ 的支。无 $\log k$，有独立前缀 $y$。取 $N=80,n=73,v=7$，有 $D=8,U=5$。(1) 在该点的核为零，长迹在该点的系数却是 $b(7)=-2$，可取相邻前缀之差验证。[T10 式 (1)–(4)](13-cofactor-sign-object.md) |
| T7 对偶 | $D_i(m)=w_i\log m-\sum_{d\mid m}M_{id}$。半区间只约束 $\sum_i D_i(v_i)$ 及 $\sum_i\sum_{a\mid v_i,a\le U}\mu(a)D_i(v_i/a)$，$v_i=N-i$。真权 $M_{id}=\Lambda(i)\Lambda(d)$ 使每个 $D_i(m)=0$ | $w,M$ 可变，(1) 的权则已指定。T7 式 (3) 的真除数还读 $u_dw_i-M_{id}$ 和 $M_{id}$。例如 $N=98$ 的可行零权有 $D_{11}(87)\simeq-16.16$、$D_{19}(79)\simeq12.28$；固定同一 $N$ 根本不改变 (1)。这说明需在候选真权上增加约束，不能把零权数值代入 (1) 当作等式。[T7 §3–4](10-tool-by-duality.md) |

## 2　卷积如何分块

星号在本节均为 Dirichlet 卷积，$e=1_{\{1\}}$。两个完整展开是

$$
 \mu(v)=\sum_{abc=v}\mu(a)\mu(b)=\sum_{d\mid v}b(d),\qquad
 \mu(v)=\sum_{j=1}^k(-1)^{j-1}{k\choose j}\,
             (M_Y^{*j}*1^{*(j-1)})(v),\quad v\le N,                         \tag{2}
$$

其中 $Y=N^{1/k},\, M_Y=\mu\,1_{n\le Y}$。证明后一式时令 $E=e-M_Y*1$，则 $E$ 在 $n\le Y$ 为零，$E^{*k}(v)=0$ 于 $v\le N$；展开 $\mu*(e-E^{*k})$ 即可。取 $k=3$，依次为 $3M_Y,-3M_Y*M_Y*1,M_Y*M_Y*M_Y*1*1$。$k=2$ 则是 $2M_{\sqrt N}-M_{\sqrt N}*M_{\sqrt N}*1$。对 $k'=(N-n)/q$ 展开同理，并把 $(q,k')=1$ 分配给每个槽。系数 $3,-3,1$ 要在原位保留。素数 $v>Y$ 在三阶式中由 $-3+2=-1$ 恢复。出现长的无权槽不保证单盒的算术权为正。[Heath–Brown 型卷积恒等式的另一应用](https://arxiv.org/abs/1807.09569)

各槽按二进长度从短到长排列，以 $M$ 表示带 Möbius 权的槽，$F$ 表示自由的 1 槽。对 $\mu*\mu*1$，或三阶式的中项，顺序只有 $MMF,MFM,FMM$。三阶首项为 $M$，在本题的大商 $k'>D>N^{1/3}$ 上为空。三阶末项的全部顺序是

$$
 FFMMM,\ FMFMM,\ FMMFM,\ FMMMF,\ MFFMM,\ MFMFM,\ MFMMF,\ MMFFM,\ MMFMF,\ MMMFF .
$$

等长时依原槽号打破平局。三阶式中每个 $M\le N^{1/3}$；在未截的三重卷积中长 $M$ 可以直到 $N$。每种顺序都要和素数端的 I、II 两型分别配对。下面的长度条件让同一行覆盖多种顺序。

外层可保留 $\Lambda$，亦可作 Vaughan 分解

$$
 \Lambda=\Lambda_{\le V}+\mu_{\le V}*\log
  -\mu_{\le V}*\Lambda_{\le V}*1+\mu_{>V}*(\Lambda_{>V}*1).
$$

中间两项 $n=hm,\ h\le V^2$，$m$ 有无权或对数权，称 I 型。末项两边都 $>V$，称 II 型。中心区间上第一项为空。使用 T5 的 CK 估计时，改用其式 (2) 的粗支撑版本，保留原始第一系数。下表给每个展开块的处理规则，“主项 + 误差”只估到该盒自己的主项。尤其不能逐盒假定主项为零。

| 分块或支撑 | 可核的预算 | 剩下的范围或代价 |
|---|---|---|
| 无条件整除展开的全部形状 | $(\mu,\mu,1)$ 中交换两只 $\mu$ 后只需三种顺序，即无权槽在短、中、长位置。三阶 (2) 另有一只短 $\mu$、两只短 $\mu$ 加一只自由槽、三只短 $\mu$ 加两只自由槽。每种与外层 I/II 配对，长度为 1、相等长度及重复素因子都保留 | 两自由槽可互换，两只相同 $\mu$ 槽可互换；短 $\mu$ 有 $Y$ 的上界。其余顺序与并块按下面各行的自由槽和长度判定。原始 $b(p)=-2,b(p^2)=1,b(p^j)=0\ (j\ge3)$ |
| I×I，有自由无权槽 $t$ | 写 $hm+qct=N$，$c$ 为其余槽之积，$h\asymp H,q\asymp Q',c\asymp C$。固定 $h,q,c$ 后数一条同余与两区间交，误差 $O(1)$，有 $(t,q)=1$ 时先对 $e\mid q$ 容斥。单位切片要求 $(h,qc)=1$。盒误差 $O_\epsilon(N^\epsilon H Q'C)$，对数权用分部求和 | $HQ'C<N^{1-\varepsilon}$ 有幂余量，主项为对应区间长度除以格点步长。非单位 $n$ 先在完整 $\Lambda$ 上删去 |
| I×带 $\mu$ 的块（包括与 II 型补数交叉） | 上式改为 $t$ 有 $\mu$ 权。固定 $h,q,c$ 后 $t\equiv N(qc)^{-1}\pmod h$。GRH、特征正交及附加互素主特征给 $O_\epsilon(N^\epsilon\sqrt{N/(Q'C)})$。累计 $O_\epsilon(N^\epsilon H\sqrt{NQ'C})$。HB 截断只改区间 | $H^2Q'C<N^{1-\varepsilon}$ 可估；多变量中更换最大的合适槽再试。对很短的所有槽逐项取绝对值会超支。若有额外标记避开条件，须计截断个数，T5 对此给专门预算。[T5 式 (3)](08-mixed-level.md) |
| 长自由槽，保留整个外层 $\Lambda$ | 固定其余槽，普通进展 GRH 误差 $O(\sqrt N L^2)$，有 $(t,q)=1$ 的容斥至多 $\tau(q)$ 项。故 $Q'C<N^{1/2-\varepsilon}$ 时总误差省幂。固定 $q=3$ 改用 $d,9d$ 的精确差 | 自由槽长于 $N^{1/2+\varepsilon}$ 时可用。两自由槽合并为 $\tau$ 后可把较短的一只压至 $\sqrt{N/(q c)}$，实际进展模数仍可达 $\sqrt{Nqc}$。普通 $\tau_k$ 全和另见 §4 |
| 模 3 普通侧 | $d\le N^{2/5}$ 为 $O_\epsilon(N^{9/10+\epsilon})$。任给 $A$，$d\le\sqrt N/L^{A+5}$ 为 $O_A(NL^{-A})$，均覆盖全部前缀；若只取 $d\le N^{1/3}$，改以 $1/\zeta^2$ 移线还给 $N^{5/6+\epsilon}$ | $d>\sqrt N/L^{A+5}$ 仍缺 $o(N/L)$ 的有符号界。单列现有 $NL^{-1/2+\eta}$，临界差半个对数幂。$d>N/2$ 的素数项是 $-2\sum_{d\ {\rm prime}}\Lambda(N-d)$（取相应前缀）。[推导 (P4)(P5)](../proofs/T11-projections.md) |
| 三角和的普通侧与中心化 | 普通短除数 $d\le D$、平方修正 $h\le L^{B(A)}$，模数 $[h^2,d]$。任一共同区间 $J$ 的值为 $\mathfrak S(N)\#J+O_A(NL^{-A})$。全中心项由引理 1 合并。两端各长 $N/L$ 的原始命中总和为 $O(\mathfrak S(N)N/L)+O_A(NL^{-A})$ | 普通侧可把 $D$ 取至 $\sqrt N/L^{B'}$（预给精度后把 $B'$ 加大），相应混合模数为 $\sqrt N L^{B'}$。这保留了对数超额；原 (8) 中任意固定 $\beta>1/2$ 足够。[端段证明](../proofs/T11-projections.md) |
| II×I 或 II×II，商 $k$ 多标记 | 在 $n\in J_0=[N/L,N-N/L]$ 内，按商抽标记，I 型用 T5 (3)，II 型平方和用 (5)，任意模数子集、共同区间经网格可取三角端点。给 $O_A(NL^{-A})$，对数权可付 | $q$ 可到 $N^{1-\delta}$，每个固定 $\delta>0$。任意两段 II 系数并不自动满足 Lin 的前件。要先重组回粗 Möbius 第一系数、容许的第二系数与共同余因子。[T5 §2](08-mixed-level.md) |
| II×I 或 II×II，模数 $q$ 多标记，商可以少标记 | 对 (1) 命中项，外层 $\mu(q)$ 已消去。把 $q=ad$ 中的标记积 $a$ 抽出，$u=dk$。余权只依赖 $u$，绝对值 $\le L\tau(u)$。同一行列式平方和给 $O_A(NL^{-A})$；I 型对这种模数子集逐列用 GRH | 这是额外可去的一块。若给每列任意符号 $s_q$，就留下 $s_{ad}$，不能从本预算推出绝对值版本 (8)。[双侧抽取证明](../proofs/T11-double-mark.md) |
| 任意平衡型、长 $\mu$ 型，无可抽的标记 | 重组后统入 $q,k$ 同时少标记的带符号和 $H_{00}$，含单个大素数 $k$，也含不同符号的合数商 | 逐目标绝对上界 $O_\varepsilon(NL^{1+\varepsilon})$。原式 (10) 的充分预算为 $o(N)$。各个带一般系数的平衡盒仍缺统一省幂的估计。精确的单侧预算见 (4) |
| 先按 $v=qk$ 合并，再去掉带小素因子的补数 | 任意固定 $A$，$z=\exp(c_A L/\log L)$。非粗层整层 $O_A(NL^{-A})$，粗层逐三元组绝对和 $\ll_A\mathfrak S(N)N(\log L)^2$ | 渐近所缺的是留下的粗层相对 $\mathfrak S(N)N$ 的带符号小 $o$。对 (10) 原数值目标则要求 $o(N)$。见 (5) |
| 固定精度的粗补数层 | 任给 $\eta>0$，可先选固定 $\gamma(\eta)>0$，使去掉 $P^-(v)\le N^\gamma$ 所花至多 $\eta\mathfrak S(N)N$。余下 $q,k$ 各有至多 $\lfloor1/\gamma\rfloor$ 个素因子，绝对和 $\ll\gamma^{-2}\mathfrak S(N)N$ | 这已给常数尺度，一对的困难是使带符号上界严格低于普通侧主项，并盖过 $\eta$ 的损失。没有给随意指定 $\gamma$ 的逐模混合分布。见 (6) |

表中的 I 型初等盒界在未加任意耦合掩码时使用，$N^\epsilon$ 吸收有界深度的除数重数和对数。多标记的 I/II 分类是对剩余盒的重组估计。若要重建每个 HB 盒的单独渐近，现有结果没有这种结论。用上述分法，原恒等式中没有被默认为零的盒。

例如 $q\asymp N^{1/3}$，商的 $MMF$ 三槽都 $\asymp N^{2/9}$，首端在中心且保持真素数权。用 $F$ 作自由槽，固定其余两槽后的普通进展模数为 $qC\asymp N^{7/9}$；逐项累加 GRH 余项的预算达 $N^{23/18+o(1)}$，超过 $N$ 一个 $N^{5/18}$ 因子。这是该估法在平衡盒的损失。即使先完成所有 $q\le N^{1/3}$ 的**无额外系数**混合估计，这个盒的另外两个因子权仍在。重组回带符号的 $H_D$ 后才有 (3)、(5)、(6) 的较好预算。

## 3　双曲线、双侧抽取以及 $N^\delta$ 的实际断点

**双曲线对称。** $\tau(v)=2\sum_{d\mid v,\,d\le\sqrt v}1-1_{\square}(v)$。在 $(\mu,\mu,1)$ 中，固定自由槽 $c$ 可以对 $ab=v/c$ 作同一分割，短边 $a\le\sqrt{v/c}$，但另一边仍有 $\mu(b)$。若最短槽是自由槽 $c\le N^{1/3}$，留下的是 $b(v/c)=(\mu*\mu)(v/c)$ 以及长除数截断；在素数平方上 $b(\ell^2)=1$ 而 $\mu(\ell^2)=0$。若最短槽带 $\mu$，另一对槽带 $(\mu,1)$，不截断的卷积恰为 $e$，各盒单独却含非零边界。只有两只权确实相同的槽才可互换。例 $v$ 为大素数时，原始三元组的三项依次为 $-1,-1,+1$。已有“模数到 $N^{1/3}$ 的 CK”即使作为假设，也不能由此等号直接作用于这些带权余因子；清单还包含平衡盒、中心项及整个三角模数族。

**第二次抽取。** 在 $J_0$ 固定 $0<s<t<1/2,\ h=t-s$。取 $b_0=\lfloor h\log_2 L\rfloor$ 个素数带（这里 $\log_2 L=\log L/\log 2$），每带对数端点为 $2^{j-1}L^s,2^jL^s$，剔除整除 $N$ 的素数。少标记指命中少于 $3m$ 条带。先指定所需误差精度，再选固定 $m$。下述 $H_{00}$ 是 $H_D(J_0)$ 的同一公式，加上 $q,k$ 各自少标记的限制。它支撑于 $v=qk$ 命中至多 $6m-2$ 条带。标记阈值不随 $N$ 拟合。

$$
 H_D(J_0)=H_{00}+O_A(NL^{-A}),\qquad
 \sum_{\text{双少标记三元组}}|\Lambda(n)\mu^2(q)1_{(q,k)=1}\mu(k)\log k|
       \ll N L^{2-2h+o(1)} .                                                \tag{3}
$$

第一式用两套互不重复的分块。先取 $q$ 多标记、$k$ 任意，后取 $q$ 少标记、$k$ 多标记。第二式的一份 $L^{-h+o(1)}$ 来自少标记 $q$ 的倒 $\varphi$ 和，另一份来自在该 $q$ 上同时筛 $N-qk$ 及 $k$。没有用两个事件独立的假设。若只剔除多标记的 $k$，同一计法给 $NL^{2-h+o(1)}$。这是原始绝对包络近半个对数的改进。[依赖预印本: Lin 命题 2.5、Karalis–Cleveland K2 上界筛] [完整推导](../proofs/T11-double-mark.md)

**有符号预算还能说得更准。** 由普通侧 (P1)(P2)、(3) 及高次素数幂界，

$$
 \boxed{\quad \sum_{n\in J_0}\Lambda_1(n)\Lambda_1(N-n)
      =\mathfrak S(N)|J_0|-H_{00}+O_A(NL^{-A}).\quad}                         \tag{4}
$$

因而正性及两素数的经典上界筛已经给 $H_{00}=O(\mathfrak S(N)N)$，而且 $H_{00}\le\mathfrak S(N)|J_0|+O_A(NL^{-A})$。这个带方向的上界允许恰好吃光主项。只求一对时，只须在**上侧**赢过已知误差，例如取 $A>b$、在该精度选好标记，对每个大偶数证明 $H_{00}\le\mathfrak S(N)|J_0|-N/L^b$（任一固定 $b>0$）。它已比要求 $|H_{00}|=o(N)$ 弱。按绝对包络，离 $N$ 约一个对数；按 (4) 的带符号一侧，缺的是严格余量。不能把前一个数解读为还需要一个对数才能有一对。[端段及普通主项](../proofs/T11-projections.md)

可以直接查出哪些长商会互消。若 $v=rs$ 为两个不同素数的积，$(v,N)=1,\ r<s,\ v>D^2$，则 $s>D$，正 $\log k$ 的总命中核为 $\log v-\log s-1_{r>D}\log r=1_{r\le D}\log r$。若 $v$ 自身为素数且 $v>D$，总命中核为 $-\log v$。即使都没有足够多的标记，两种因子结构也给不同的账。后一个是原始命中项；在 (1) 中 $q=1$ 仍逐点与自己的均值抵消。

### 先合并同一补数的长除数，可以去掉整个非粗层

令 $H_z$ 为 $H_D(J_0)$ 加上 $P^-(qk)>z$，约定 $P^-(1)=\infty$。令 $H_z^{\rm abs}$ 在每个 $(n,q,k)$ 处取绝对值。[猜想]（按章程取 GRH，有证明草稿）任给固定 $A>0$，存在 $c_A>0$，取 $z=\exp(c_A L/\log L)$ 有

$$
 H_D(J_0)=H_z+O_A(NL^{-A}),\qquad
               H_z^{\rm abs}\ll_A\mathfrak S(N)N(\log L)^2 . \tag{5}
$$

任给固定 $\eta>0$，存在 $\gamma=\gamma(\eta)>0$，取 $z=N^\gamma$ 有

$$
 |H_D(J_0)-H_z|\le\eta\,\mathfrak S(N)N,\qquad
               H_z^{\rm abs}\ll\gamma^{-2}\mathfrak S(N)N . \tag{6}
$$

各式对所有充分大的偶数成立。两种 $z$ 都大于抽取用的标记素数，故粗层在双少标记层内。结合 (3) 与 (5) 可估两层之差的**带符号**质量。这一步没有给旧层所有三元组绝对和以 (5) 的上界。[两套精度及参数的完整证明](../proofs/T11-rough-localization.md)

决定性的整除关系是，删去 $n=p^j,\ p\mid N$ 的可忽略项后，一个 $v$ 上所有命中的和恰为

$$
 \mu^2(v)\big(A_D(v)-\Lambda(v)\big),\qquad
 A_D(v)=-\sum_{d\mid v,\,d\le D}\mu(d)\log d .
$$

有 $P^-(v)\le z$ 且 $v\ge N/L>z$ 时，$\mu^2(v)\Lambda(v)=0$。将非粗指示展开为短的平方自由除数 $w>1$ 的线性组合，另截平方除数 $h\le L^B$。普通 GRH 处理模数 $[h^2,w,d]$。主项中令 $R=[h^2,w]>1$。级数 $\sum_{(d,N)=1}\mu(d)/(\varphi([R,d])d^s)$ 同时有 $1/\zeta(1+s)$ 和 $\prod_{p\mid R}(1-p^{-s})$ 两个零因子，其在 0 的一阶导数为零。移线给 $O_\varepsilon(D^{-1/4}N^\varepsilon)$ 的每项主系数。取 $w\le N^{1/200}$，累加进展误差为 $N^{0.985+o(1)}$。留下的粗层用普通双上筛，对每个 $q$ 同时筛 $k$ 和 $N-qk$，得到 $H_z^{\rm abs}\ll\mathfrak S(N)N(L/\log z)^2$。所需的消去出现在对同一 $v$ 的重组和普通主系数里。[短边换元与 Euler 乘积](../proofs/T11-rough-localization.md)

为得到 (5)，统一截断到 $r=\lceil C_A\log L\rceil$ 个小素数，取 $c_A C_A=1/400$。若直接把 $z$ 换成固定幂，会同时要求 $\gamma r<1/50$ 和 $r\to\infty$。(6) 另用 $y_j=N^{\gamma2^{-j}}$ 分档，第 $j$ 档截 $m+j$ 阶，所有保留除数至多 $N^{\gamma(2m+2)}$。在第一次展开误差处分解差值，较小各档仍用真粗指示。固定该处选出的 $w$，把 $w\mid qk$ 分配给 $q$ 与 $k$。带指定除数的双上筛给局部代价 $2^{\omega(w)}/\varphi(w)$。每档的倒素数和有绝对常数上界 $K$，故全部展开误差至多

$$
 \mathfrak S(N)N\left(C_K\gamma^{-2}K^m/m!+o(1)\right).
$$

取 $\gamma=1/(1000(m+1))$，增大固定 $m$ 就可把比例压到给定 $\eta$。取 $0<\eta<1/4$ 时，如能再证每个大偶数的 $H_{N^\gamma}\le(1-2\eta)\mathfrak S(N)|J_0|$，代入 (4)、(6) 即得一对，实际还得正比例下界。此处从模数求和中保留了原定符号，与下述逐模 CK 要求的范数不同。[固定幂筛限的分档证明](../proofs/T11-rough-localization.md)

若只指定相对 $o(1)$ 精度，还可明确两种尺度之间的选择。给任意随 $N$ 趋于无穷的 $g(N)$，在 (6) 依次取 $\eta=1/j$。第 $j$ 档的起点取得足够大，使该档估计已生效且 $g(N)\ge\gamma(1/j)^{-2}$。以这些起点分段选筛限，便得到 $H-H_z=o(\mathfrak S(N)N)$ 和 $H_z^{\rm abs}\ll g(N)\mathfrak S(N)N$，其中 $H=H_D(J_0)$。这条对角选取不给预定收敛速率，也不给符号。

这一归约也给出三路线的实质分界。取 $v=\ell s$ 为两个不同素数的积，$3\nmid v,\ \ell\le z$。模 3 余因子的真实读数是 $\mu(v)=+1$，而 (5) 借用的 $\mu^2(v)\Lambda(v)$ 在同一补数上为零。因而 (5) 没有消去 $T_{>U}$ 的全部非粗层。对偶零权中各真除数上的自由变量也不满足此处逐个 $v$ 的算术等式。

### 逐模混合分布的两个损失

**逐列 CK 与总和的区别。** 置 $E_q=\max_{y<N}|{\cal C}_N[1_{q\mid v}-1/\varphi(q);y]|$。[依赖预印本: Lin、Karalis–Cleveland K2，T5 的带模数组装] 对任意固定 $\delta,\eta,A>0$，任意 $\mathcal D\subset(D',2D']$ 中与 $N$ 互素、至多 $N^{1-\delta}$ 的模数，

$$
 \sum_{q\in\mathcal D} E_q
 \ll NL^{-1/2+\eta}\sum_{q\in\mathcal D}\varphi(q)^{-1}+NL^{-A}.
$$

每档 $O(NL^{-1/2+\eta})$。所有档相加付 $\log(2Q)$。$Q=\exp(L^\kappa),\,\kappa<1/2$ 才由此得 $o(N)$；$Q=N^\delta$ 时成为 $O(NL^{1/2+\eta})$。一档 $[cQ,Q]$ 的模数可以占自然密度的正比例，素模数合计甚至只付 $O(\log\log Q)$ 的倒 $\varphi$ 质量。这些子族的控制仍未覆盖 (1) 中的其他列。Huang–Li (8) 要全部平方自由单位模数到 $N^\beta,\ \beta>1/2$，总计 $o(N/L)$。若平均分预算给 $O(L)$ 档，每档需 $o(N/L^2)$，相差约 $3/2$ 个对数幂。这三个比较的范数不同。[T5 §2–3](08-mixed-level.md) · [R2 §1–2](../codex-tasks/R2-report.md)

**行列式究竟在哪一步失败。** 从 $mn+au=rs+bu=N$ 得 $bmn-ars=N(b-a)$。共同格的模数为 $N$；外加 $q\mid u$ 不蕴含 $q\mid b-a$，换基时不可再除一次 $q$。将 $q\mid u$ 留在 Cauchy–Schwarz 外面，单模只得 $(N/(qY))^{1/2}(XYL^{-E})^{1/2}$，累加至 $Q$ 付 $O(\sqrt Q)$。T5 合并取标后的 $u$ 权，利用 $\sum_{u\le N/Y}\tau(u)^2\ll(N/Y)L^3$，所以在**典型部分**能做到多项式大的模数。对各列都要求符号自由度时，§2 的二次抽取会把 $s_{ad}$ 带回能量内部。[Lin §§2.3–2.5](https://doi.org/10.5281/zenodo.24635814) · [T5 §1–2](08-mixed-level.md)

若硬让外模数充当一个大标记，$\log Y\ge\delta L$。Lin 的矩阶 $H_m$ 必须同时满足 $H_m\gg\log Y/\log L$（谱插值）和 $H_m\log Y=o(L)$（重构与 CRT）。代入即得 $H_m\log Y\gg\delta^2L^2/\log L$。在次幂标记上原式 (2.7) 也已经要求 $t+\iota<\rho<1-t-\iota$，故 $t<1/2$。Lin 命题 1.5 还给 $q=1$ 零命中的平方自由绝对质量 $\asymp N2^{-b_0}$。这是特定方法和绝对质量的限制，不能从中推出新的 $N^\delta$ 级混合分布不可能。[Lin 命题 1.5、§5.3](https://doi.org/10.5281/zenodo.24635814)

## 4　现有输入逐项接到哪里

下表中“逐 $N$”指每个充分大的目标都适用，常数只依赖明列的固定参数。$a=N$ 作为取样剩余类，与论文里记为 $a$ 的小乘数、固定移位是三个不同的变量。

| 外部输入、前件 | 原量词与精度 | 对 $a=N\bmod q$ 及本题的作用 |
|---|---|---|
| [已知定理+出处] 工程所采逐点 CK，Dirichlet GRH | 反射目标本身作格模，纯 $\lambda\lambda,\mu\mu$ 有逐目标抵消；混合版本给 $\sum_{p<N}\mu(N-p)=o(\pi(N))$，中间 dyadic 引理给最大前缀 $o(N)$ | 可用在 (1) 的终点。格模是 $N$，该声明没有额外 $q$ 上的绝对总和。12 月 8 日还登记了纯 Liouville、Möbius 全整数版本，未给粗双边 (W)。[混合终定理，固定提交](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626) · [项目更新](https://www.movan.tech/goldbach/?lang=en) |
| [依赖预印本: Lin，11 月 29 日] GRH | 对每个 $N$、有界变差 $w$，定理 1.1 给纯 $\mu\mu$ 的 $NL^{-1+\eta}$，1.2 给 $\Lambda\mu$ 的 $NL^{-1/2+\eta}$，均乘 $\lVert w\rVert_{\rm BV}$。1.3 对 $y=\exp(L^\alpha),\,0<\alpha<1/2$，$f=\mu,\lambda$，给粗化的 $\Lambda f$ 以 $N(\log y)^{-1}L^{-(1/2-\alpha)+\eta}$ 界。命题 2.5 需要粗 $\mu$ 第一系数、幂长双边、相隔的多带标记 | 可取中心窗，逐 $N$ 做 (3) 的多标记盒。对固定幂 $y=N^\delta$，定理 1.4 仅在 $X<N\le2X$ 求和，素数不加对数权的总偏差为 $-(3/2+o(1))\rho(1/\delta-1)X^2/\log^2 X$（无条件）。正确平均有负主项，不能逐目标置零。[Lin 定理 1.1–1.4、命题 1.5、2.5](https://doi.org/10.5281/zenodo.24635814) |
| [依赖预印本: Karalis–Cleveland K1 v4，12 月 7 日] 固定零自由半平面 $\Re s>\beta_0,\ \beta_0<1$ | 定理 2.6 给逐目标 $mn+au=N$ 的带标记双线性估计，容许有界余因子权。定理 1.20 将 $p+a\ell=N$ 的多对数乘数降至指定带内的七个不同素因子；是对乘数族求和，部分定理也可处理该族几乎所有乘数 | 可以利用 $N$ 作格模，典型支撑有实质进展。不能指定 $a=1$ 或任取一个 $q$ 并要求它替代七个标记。[K1 v4 定理 1.3、1.20、2.6](https://doi.org/10.5281/zenodo.24915629) |
| [依赖预印本: Karalis–Cleveland K2 v2，12 月 6 日] 同一零自由半平面 | 定理 1.6 对每个大 $N$、每档 $D'\le N^{1-\varepsilon}$，除 $O_A(D'L^{-A})$ 个单位模数，普通素数计数为 $\pi(N)/\varphi(q)\,(1+O(L^{-1/2+\varepsilon}))$，另有任意子集的误差和。对 ${\rm rad}(N)\le L^{A_\sharp}$ 有无条件版。1.1 对固定非零类的版本常数可依赖该类 | **1.6 确实准许 $a=N$**。本题还需 $\mu((N-p)/q)$ 或指定模数权的相关。普通侧真实系数 $c_\ell=\log\ell$ 在大素模数不消失；给好素模统一假想误差 $NL^{-1/2}/\varphi(\ell)$，其 $c_\ell$ 加权和在跨固定指数的区间可达 $N\sqrt L$。这是对界强度的反例，不是实际素数误差。1.7–1.8 的 Poisson–Dirichlet 极限及 $m\le N^\delta$ 的 $N-p=m\ell$ 比例 $\log(1/(1-\delta))+o(1)$ 也分不出 $m=1$。[K2 定理 1.1、1.6–1.11](https://doi.org/10.5281/zenodo.24891561) · [反例计算](08-mixed-level.md) |
| [依赖预印本: Lichtman，2611.28392] 无额外假设 | 定理 1.1 为固定 $+1$ 的 $\sum_{n\le x}\mu(n)\mu(n+1)\ll_\eta x(\log x)^{-1+\eta}$，1.2 为固定 $+2$ 的 $\sum_{p\le x}\mu(p+2)\ll_\eta\pi(x)(\log x)^{-1/2+\eta}$ | 给孪生对照的裸混合项提供定量基线。无法置 $2=N$，也未给粗商或带模数的指定列。[原文定理 1.1–1.2](https://arxiv.org/html/2611.28392v1#S1) |
| [依赖预印本: Lü–Wang–Wu，2610.20242 v2，11 月 19 日] | 定理 1 在固定 $+2$ 给 $o(\pi(x))$，平方自由的 $p+2$ 上正负号各半。备注 3 提到在 quasi-RH 下可处理大的正移位 $h\asymp x$，未列出本题的多模统一定理 | 正移位的两正斜率与反射不同。其定理不能直接取 $a=N$、也未加 $q\mid N-p$。[原文定理 1、备注 3](https://arxiv.org/html/2610.20242v2#S1) |
| [依赖预印本: OpenAI 普通二点 Chowla] 固定非比例仿射式 | 固定正整数斜率 $a_i$、非负截距 $b_i$ 的两式上，$\lambda\lambda$ 得 $O_{a,b}(X/\log^c X)$，$c>0$ 绝对。一般 Elliott 版对 1 有界乘性函数且至少一因子满足一致非装扮条件给 $o(X)$ | 图高矩沿固定差的带标记边行走。当差随着目标增至 $X$ 时，典型边长 $h d$ 可超整个窗口；$N-qk$ 还是负斜率，$\Lambda$ 也不满足 1 有界乘性条件。不能交换“先固定仿射式”和“对所有 $N,q$”。[作者论文 §1、§17](https://github.com/openai/math/blob/main/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf) · [量词声明](https://github.com/openai/math/blob/main/lean/docs/007.md) |
| [依赖预印本: Droll；Y. Wang，12 月 7 日] 项目接受 Dirichlet GRH | Droll 定理 1.1–1.3 给例外数 $O_\varepsilon(X^{29/225+\varepsilon})$，每个固定阶 $m$、每个例外子集 $B$ 有 $E_m(B)\ge(\#B)^{2m}X^{-29/225-\varepsilon}$。少于 $N/(768000\log^2N)$ 个有序素数对的例外指数 $83/641+\varepsilon$。Wang 定理 1.1 给纸面 $t=3087/25000$、$X^tL^C$ 及增长阶能量，1.2 给 $29/225$ 端点 | 保存每个坏子集的量词，取单点时只得 $1\ge X^{-t}L^{-O(1)}$。若另能将一个坏 $N$ 传播到足够多坏点才可用；上述定理没有此传播。稀释的适用域见 §6。[Droll 原文](https://doi.org/10.5281/zenodo.24664004) · [Wang 定理 1.1–1.2 及其前件](https://hexagonmath.org/2612.00686v1) |
| [依赖预印本: Akeno，2606.29559 v2，12 月 6 日] | 定理 1.1 对固定 $0<\vartheta<1/6,\ A,k$ 及离零光滑权，在 $X/2<N\le X$ 除 $O_A(X/\log^A X)$ 个 $N$ 外，带 $\tau(d)^k$ 的模数误差绝对和到 $X^\vartheta$ 为 $O(X/\log^A X)$。对象为真正的 Goldbach 两素数权。定理 3.1 允许一端为局部卷积 | 被取上确界的类 $\ell=\ell(N,d)$ **可以随目标变**，但须 $(d,\ell(N-\ell))=1$。取 $\ell=N$ 在每个 $d>1$ 都失败。还不能指定 $N$ 不在例外中。[Akeno 定理 1.1、3.1](https://arxiv.org/pdf/2606.29559v2#page=3) |

### 普通除数与近年的幂次、对数改进

| 输入与前件 | 到达的对象 | 对三角和的预算 |
|---|---|---|
| [已知定理+出处] Titchmarsh，Linnik 色散，BV，Fouvry、BFI | 固定 $h$ 的 $\sum_{p\le x}\tau(p-h)$ 由双曲线压到 $\sqrt x$。Linnik 去掉 GRH，Fouvry、BFI 给包含次主项且误差 $O_{h,A}(x/\log^A x)$ 的公式。Assing–Blomer–Li 定理 1.1 另处理移动目标，取 $\sigma=-1,f=N,X=N-1,Y=0$ 直接得 $\sum\Lambda(n)\tau(N-n)$ 的两项公式，误差 $O_A(N/L^A)$，GRH 下有某个绝对 $\delta>0$ 的 $O(N^{1-\delta})$ | 普通 $\tau$ 的反射确实可估。普通素数提高水平的 BFI $4/7$、Maynard $3/5$ 等对权或模数因子有条件；取均衡卷积分解时，相应良好可分解权在大素模数消失。固定 $a$ 的水平不能直接用于未经分解的随动权。[Assing–Blomer–Li 定理 1.1](https://arxiv.org/pdf/2005.13915#page=2) · [BFI](https://doi.org/10.1007/BF02399204) · [Maynard](https://arxiv.org/abs/2006.07088) · [Lichtman 的 Goldbach 权](https://arxiv.org/abs/2309.08522) |
| [已知定理+出处] Drappeau–Topacogullari；Matomäki–Radziwiłł–Tao | 前者展开 $\sum f(n)\tau(n-h)$，其中 $f$ 在素数上周期等；后者定理 1.3(iii) 对固定 $k$ 在 $x^{8/33+\varepsilon}\le H\le x^{1-\varepsilon}$ 的移位区间中除 $O(H/\log^A x)$ 个 $h$，给 $\sum\Lambda(n)\tau_k(n+h)$ 以多项式主项 | 二阶除数在另一侧或在位移上取平均都要保留；不能从这里取一个指定的反射 $N$。[Drappeau–Topacogullari](https://arxiv.org/abs/1807.09569) · [MRT 长位移](https://arxiv.org/abs/1707.01315) |
| [依赖预印本: Hu–Lü–Wang–Wu，2611.12756；Aquila；K2] | Hu 等定理 1.1 对每个固定 $k\ge2,h\ne0$ 给 $\sum_{x<n\le2x}\Lambda(n)\tau_k(n+h)\sim C_{k,h}x\log^{k-1}x$。Aquila 定理 A 用 QRH$(7/8)$ 与 §2.2 列出的分析引理，给每个大整数 $N$ 的反射主项。K2 定理 1.11(b) 在固定零自由半平面下逐 $N$ 给 $\sum_{p<N}\tau_k(N-p)=C_k(N)NL^{k-2}(1+O_{k,\varepsilon,\beta_0}(L^{-1/2+\varepsilon}))$；小根基版无需此假设 | $\tau_3$ 的逐目标无符号块已有定量进展。正卷积转移可用水平 $>1-1/k$ 的普通进展信息，不能把其中某些 1 换作 $\mu$。真素数补数只给每个 $k$ 的权 $k$；对 $k=3$，按 Hardy–Littlewood 预期，这层相对自然主量约 $L^{-3}$（有局部因子），比已给的相对精度小约 $5/2$ 个对数幂。Aquila B–D 另要未证的反射双线性假设 RE；D 还要普通素数误差省 $L^{1+\varepsilon}$ 到 $N\exp(-L^\alpha/2),\ 0<\alpha<1/5$。[Hu 等定理 1.1](https://arxiv.org/html/2611.12756v1#S1) · [Aquila A–D](https://hexagonmath.org/2611.00959v1) · [K2 §7](https://doi.org/10.5281/zenodo.24891561) |
| [已知定理+出处] 二元加性除数，正整数 $mn+rs=N$，四变量均无权 | 锐截断 $D_{2,2}=\sum_{v<N}\tau(v)\tau(N-v)$。Motohashi (1.15)、定理 6 (2.19) 给显式完整主项后 $O_\varepsilon(N^{1/2+\vartheta+\varepsilon})$，主项的首项是 $(6/\pi^2)\sigma_1(N)L^2$，须保留其余除数对数和才能用此余项。取 Maass Hecke 系数的 Kim–Sarnak 指数 $7/64$，得此题设下可引用的最强已定位锐界 $O_\varepsilon(N^{39/64+\varepsilon})$，本来即无条件 | 平方根余项还需 $\vartheta=0$ 的 Ramanujan 型输入，Dirichlet GRH 管不到该系数。固定差 $mn-rs=h$ 或光滑/平均后的余项是别的问题。即便有平方根余项，任意 Möbius 盒及素数检测也不能塞入无权定理。[Motohashi 定理 6](https://www.numdam.org/article/ASENS_1994_4_27_5_529_0.pdf#page=11) · [Kim–Sarnak，附录 2](https://doi.org/10.1090/S0894-0347-02-00410-1) |
| [依赖预印本: Karalis–Cleveland《The additive divisor problem at a target》v2，12 月 6 日] | 固定 $2\le k\le l$，逐 $N$，固定零自由半平面下 $D_{k,l}$ 的首主项相对误差 $O(L^{-l/(l+1)+\varepsilon})$。$k=2$ 或根基至多固定对数幂时可去零点前件 | 在 $k,l\ge3$ 有新内容；对 $2,2$ 给首项，未提高上述完整主项的余项。只给两端指定的正除数权。[定理 1.2、1.3](https://doi.org/10.5281/zenodo.24891649) |

**12 月的 Chen 型结果。** [依赖预印本: Wang–Zhu–Song，2612.04863] 定理 1.1 对每个大偶数给至少 $1.98819\,C(N)N/L^2$ 个 $p+P_2$，其中 $C(N)=\mathfrak S(N)/2$；另有 $p+r\ell$ 且 $r=1$ 或 $r\le\ell^{0.745928}$ 为素。此下界本身允许所有 $r>1$，可接入的是命题 4.1 对**正素数乘积盒**的上界系数 $6.78273257$，见 §5。[依赖预印本: Guo–Li–Luo–Shen–Yan，2612.04463] 定理 3.12 给显式大数范围内 $r\le\ell^{0.699998}$ 的正下界，仍保留 $r$ 为素的分支。[依赖预印本: Karalis–Cleveland，12 月 7 日] 对每个大偶数和 $5.59\le w_0<w\le7.48$，可得两个或三个不同素因子且最小者在 $N^{1/w}$ 与 $N^{1/w_0}$ 之间，端点选择给 $>0.053\,\mathfrak S(N)N/L^2$ 的渐近下界系数。取这一整族不能只留下一个素因子。K3 对固定 $\Omega=j$ 的另一套下界从 $j\ge8$ 开始。上述进展都有额外的因子槽。[Wang–Zhu–Song](https://arxiv.org/html/2612.04863v1#S4) · [Guo 等](https://arxiv.org/html/2612.04463v1) · [K–C 定理 1.1、引理 2.2](https://doi.org/10.5281/zenodo.24956994) · [K3 v4](https://doi.org/10.5281/zenodo.24925633)

**直接涉及对角类与粗反射的其他结果。** [依赖预印本: Cantarini，2607.09110] 在 Dirichlet GRH 及弱 Gonek–Hejhal 假设下，定理 22 的角色相位确为 $\overline\chi(N)$。对固定 $0<\epsilon<1/2$，模数到 $N^{1-2\epsilon}$ 的 Sobolev 光滑和为 $O_\epsilon(N^{2-\epsilon}E(f''))$。被光滑的是 $(n+m)/N$，不是给定一条 $n+m=N$ 的单点读数。即使另假设无平滑的终点对角界，(1) 还要随 $q$ 变化的截尾。Moya 具体指出原换序在哪一行少了这个条件。[Cantarini 定理 22](https://arxiv.org/html/2607.09110v1#S4) · [Moya 移动截断订正](https://doi.org/10.5281/zenodo.21939906)

[依赖预印本: J. Guo v2，按 K1 引述] 在零自由半平面及其额外前提 H2′（指定的 Lü–Wang–Wu 论证）下，对 $0<|h|\le x(\log x)^C,\ \pm p+h\ge1$ 的裸 $\mu,\lambda$ 和有 $O_C(\pi(x)/\sqrt{\log\log x})$。这条移动移位结果可取负号、$h=x=N$，仍没有筛限或额外模数。[依赖预印本: Ratliff；Daniel] 两稿分别在 $N^{0.2665-\varepsilon}$、$(N/2)^{0.267}$ 以上给 $p+P_2$ 的粗性保证，使用适合大剩余类及特定权的分布；Daniel 的补数在 $(N/4,N/2]$。这些逐目标结论允许两素因子。Arneth 十月稿 §14 的 $2P_1-P_3^{\rm cent}$ 也明确列为待证的固定比例下界。[K1 v4 对 Guo A、C 的前件说明](https://doi.org/10.5281/zenodo.24915629) · [Ratliff](https://doi.org/10.5281/zenodo.20377091) · [Daniel](https://doi.org/10.5281/zenodo.24457310) · [Arneth §14、20](https://zenodo.org/records/23215115)

**截至 12 月 9 日的例外与谱路线。** [依赖预印本: Karalis–Cleveland，等差数列上的双向偏差] GRH 下 $[X,2X]$ 中长 $m$ 的任何等差数列内，偏离 $n\mathfrak S(n)$ 超过 $\vartheta n$ 的偶数至多 $O(\vartheta^{-2}\sqrt m\log^3X)$，仍可包含一个指定点。[依赖预印本: Li–Liu] 对每个大偶数，若再有其辅助函数的零点禁区 S，则有真正的中心相关下界。12 月 8 日的 Lai 稿把未证前件写成 Dirichlet 零点的局部对关联衰减 LPCD。两种谱假设均需要超出项目已取 GRH 的信息。对上述公开稿的检索，没有定位到给出下节 (W) 全称下界的新定理。[K–C 数列偏差](https://doi.org/10.5281/zenodo.24943007) · [Li–Liu 原文](https://mrc.sdu.edu.cn/english/info/1018/1514.htm) · [Lai 假设 3.1、定理 4.1](https://doi.org/10.5281/zenodo.24982641)

## 5　把目标降到一对

写 $I=[\lceil N/3\rceil,\lfloor 2N/3\rfloor]\cap\mathbb Z$，它满足 $I=N-I$。$\Omega$ 计重数，$\lambda=(-1)^{\Omega}$。四次根截点下用 $M=\mathfrak S(N)\#I/L$，这是第一端加 $\log p$ 权时的归一化量。各个弱化的结果如下。

| 弱化 | 实际可用的信息 | 剩下的条件 |
|---|---|---|
| 只取正比例的模数，如 $Q/2<q<Q$ | T5 可控制此档总误差 $O_\eta(NL^{-1/2+\eta})$。素模数跨各档的倒 $\varphi$ 质量也小。K2 还给多数模数的普通素数分布 | (1) 的省略列有正负两号。一个档在模数个数上占常数比例，不能由此推出它给 $r(N)$ 的下界。若改在非负的表示数中预选首端的同余类，正性确实传回全体，但该类的素数补数仍要估 |
| 只取中心窗，保留原始符号 | (P2) 与 (P3) 给普通项和端段预算。改用固定比例中心 $I$ 或 $J_0$ 均可，(5)(6) 对 $I$ 沿用同证 | 若原始 $H_D(I)\le\mathfrak S(N)\#I-N/L^b$，选普通侧误差 $O_A(N/L^A),\,A>b$，即可胜过误差；仍比一个整数单位强。要从 (6) 代入，所留余量须另覆盖 $\eta\mathfrak S(N)N$ |
| Rosser 下界或 Selberg 权 | Rosser 对非负粗数筛余有效。普通水平 $D_{\rm sv}=N^{1/2}/L^B$ 下，$s=\log D_{\rm sv}/\log z$。线性下筛函数 $f(s)=0$ 于 $s\le2$。在 $z=N^{1/4}$ 到临界，在下述近立方根处 $s\to3/2$。取 $z=N^\alpha,\ \alpha<1/4$ 可过 $s=2$ | 过临界只给全部粗补数。即使给普通分布更高水平，粗补数的下界也可全落在偶数个素因子上。把筛余乘非负的 $(1-\lambda)/2$ 后再下筛，所需进展和中恰多出混合奇偶权；直接用 $\mu$ 乘上下筛不等式还会随项翻转。[Rosser 实测与权定义](08-mixed-level.md) · [线性筛函数](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/) |
| Chen 换元，容许常数损失 | $z=N^{1/4}$，设 $B_j=\sum_{p\in I}\log p\,1_{\{P^-(v)>z,\ \Omega(v)=j\}},\ v=N-p$，此处 $p$ 遍历素数。$O_z=\sum_{j\ {\rm odd}} B_j=B_1+B_3$ 精确成立。换三素因子为主变量，经典上筛给 $\limsup B_3/M\le4J<0.588883$。[依赖预印本: Wang–Zhu–Song 命题 4.1] 改为 $\limsup B_3/M\le 6.78273257\,J/2<0.49927925$，$J\simeq0.14722068$ | 原候选 $B_3\le3M/4$ 已有余量。把奇质量假设从 $O_z\ge7M/8$ 降到 $O_z\ge M/2$ 已够，因 $B_1=O_z-B_3$。所需的逐目标固定幂奇质量下界尚未得到。该常数判据还会推出正比例的中心素数对。[三因子常数与严格有理界](../proofs/T11-three-primes.md) · [正乘积盒上界](https://arxiv.org/html/2612.04863v1#S4) |

[依赖预印本: Lin 定理 1.3] 把四次根判据往回退，确有一个可证的奇质量下界。固定 $0<\alpha<1/2,\ y=\exp(L^\alpha)$，普通 GRH 定价无符号粗数，Lin 控制同一支撑的 $\lambda$，得到每个大偶数的

$$
 O_y=\frac{\#I}{2}\prod_{\ell\le y,\,\ell\nmid N}\left(1-\frac1{\ell-1}\right)
       +O_{\alpha,\epsilon}(NL^{-1/2+\epsilon})
     \sim \frac{e^{-\gamma_E}}{2}\frac{\mathfrak S(N)\#I}{\log y}.
$$

这里的乘积遍历素数。此时 $\Omega\ge5$ 的奇数层也贡献质量。想分出真素数补数，面对的参考量是 $M\asymp\mathfrak S(N)N/L$；单是上述奇质量的误差也比它多约半个对数幂。固定幂则须重新估算奇偏差本身。[次幂奇质量的证明](../proofs/T11-three-primes.md) · [Lin 原文](https://doi.org/10.5281/zenodo.24635814)

### 一个整数单位的混合命题

另选 $z_*=(N/4)^{1/3}$，使三个粗素因子仍可落入 $I$，并把它们各自限制在 $(z_*,8z_*/3]$。在 $I$ 内定义

$$
 A=\{n:P^-(n)>z_*,\ \lambda(n)=-1\},\qquad
 T=\{n:P^-(n)>z_*,\ \Omega(n)=3\},\qquad P=I\cap\mathbb P .
$$

写 $C(U,V)=\#\{n\in U:N-n\in V\}$，对权则作双线性延拓。对每个充分大的 $N$，唯一分解给 $A=P\sqcup T$，因为 $z_*^4>2N/3$。下面是本篇选取的**单一未证命题**。

> **[猜想] (W)。** 对每个充分大的偶数 $N$，有 $C(A,A)>2C(T,A)$。

等价的单端混合写法是 $\sum_{p\in I}1_A(N-p)>C(T,A)$。由 $I=N-I$ 及非负性，

$$
 C(A,A)-2C(T,A)=C(P,A)-C(T,A)
                =r_I(N)-C(T,T)\in\mathbb Z,\qquad r_I(N)=C(P,P).
 \tag{7}
$$

左边只要多 **1** 就有 $r(N)\ge1$。这给“最弱”限定了比较范围。固定这两个可由因子数识别的集合，只使用交叠下界 $C(T,T)\ge0$，严格大于是从 (7) 得出正性的最低门槛。若准许代入精确的 $C(T,T)$，继续减去它就还原为中心哥德巴赫。任意可选假设之间没有脱离这类限制的唯一最弱者。这里保留三因子支撑，能用独立上界衡量证书与真表示的差距。[有限恒等式与误判界](../proofs/T11-one-pair.md)

[猜想]（有证明草稿）令 $U_N$ 数 $z_*<a\le b\le c$ 的素数三元组，$abc\in I,\ P^-(N-abc)>z_*$。仅用普通素数因子盒、Dirichlet GRH 与上界筛，有

$$
 C(T,A)\le U_N\ll\mathfrak S(N)N/L^4,\qquad
 C(T,T)\ll\mathfrak S(N)N/L^5 .                                             \tag{8}
$$

三个因子的每条边长 $\asymp N^{1/3}$。证明第二界时再固定另一端的一个因子 $r\asymp N^{1/3}$，模 $rd$ 对三个素数槽各用 GRH，每模合计误差 $O(\sqrt N L^6)$。累加到 $d\le N^{1/10}$ 尚余 $N^{14/15+o(1)}$；主项因 $\sum_{r}1/\varphi(r)\ll1/L$ 再省一对数。故 (W) 距离真正中心素数对数至多是主量 $\mathfrak S(N)N/L^2$ 的 $O(L^{-3})$，实际只扣精确的交叠。这给出了一个更易比较但更强的入口 $C(P,A)>U_N$。若只能证明 $O_z\ge M/2$，由上表再用 (8)，也能推出 (W)。[误判与交叠的上筛证明](../proofs/T11-one-pair.md)

[依赖预印本: Akeno v2；Droll；Y. Wang 定理 1.1] 固定比例窗的 (W) 已对几乎所有偶数成立，在 $(X/2,X]$ 的例外至多 $O_{A_0}(X/(\log X)^{A_0})$，任给固定 $A_0>0$。用 Akeno 定理 1.1 的 $d=1$ 及有限组支撑在中心的光滑权，即有 $r_I\gg\mathfrak S(N)N/L^2$，大过 (8)。若窗取为 $J_0$，同一恒等式成立，因三因子坐标只扩到 $4z_*$，(8) 的指数不变。Droll 的全区间少表示定理扣掉 (P3) 证明中的窗外真素数对上界 $O(\mathfrak S(N)N/L^3)$，给宽窗判据以 $O_\epsilon(X^{83/641+\epsilon})$ 的例外数。取 Wang 的纸面少表示集定理，可进一步改用 $X^{3087/25000}(1+\log(2X))^C$。单个坏目标仍可容于任一上界。[两种窗的证明](../proofs/T11-one-pair.md) · [Akeno 定理 1.1](https://arxiv.org/pdf/2606.29559v2#page=3) · [Droll 定理 1.3](https://doi.org/10.5281/zenodo.24664004)

把 $C(A,A)$ 写开，令 $R(n)=1_{n\in I}1_{P^-(n)>z_*}$，得到

$$
 4C(A,A)=\sum_{n\in I}R(n)R(v)
       \{1-\lambda(n)-\lambda(v)+\lambda(n)\lambda(v)\},\qquad v=N-n .
$$

因此欲用纯 CK 估最后一项，必须保留两个固定幂粗指示；欲用混合 CK 攻 $C(P,A)$，至少须保留补数的固定幂粗指示和正确的单侧偏差。Lin 的目标平均偏差可以为负，不能逐目标假定粗层均值为零。(4)–(6) 与 (7) 分别给出了同一 $r_I$ 的对数加权及不加权检验，中心每对的对数权在 $[\log^2(N/3),\log^2(2N/3)]$ 中。两种检验都把真素数补数留在待估层。

## 6　三问、数值与概率

1. **孪生。** 在 $n,n+2\in I$ 上定义 $C_2(f,g)=\sum_n f(n)g(n+2)$。展开得 $C_2(A,A)-C_2(T,A)-C_2(A,T)=C_2(P,P)-C_2(T,T)$。左右两个混合项须分别扣除。若每个充分大的窗口都赢一单位，取互不交的窗口就推出无穷多孪生素数。这再次要求固定幂粗化后的奇质量。已有固定 $+2$ 的裸混合定理还未给这个量。[Lichtman 定理 1.2](https://arxiv.org/html/2611.28392v1#S1)
2. **Liouville 假权。** 将第一端换成与小轮互素、$\Omega$ 为偶数的合数集 $F$，再缩放到与 $P$ 等质量。$C(F,A)$ 可以很大，给两端都换假权也可得到 $C(F,F)>C(T,T)$。这些比较只给假集有配对。推出真对所需的算术识别是逐点的 $A-T=P$，它明确排除 $F$。即使让假集也满足完全相同的粗性门槛，仍可给出全由合数组成的配对。实验对这两种假集分别计算了双端相关。[假权的精确定义与分子](../experiments/T11-long/controls.csv)
3. **Droll 稀释权。** [依赖预印本: Droll §10] 真构造的 $g=w_N-\Lambda_1$ 只在两端均为素数的互补边上非零，并有 $\sup_x|\sum_{n\le x}g(n)|\le7L$。四次根的 $B_3$ 完全不变，$O_z$ 的差为 $O(L)$。在 $I$ 令 $w'(n)=w_N(n)/\log n$。分部求和给 $C(w',P)=r_I+O(1)$，这个误差在一单位的门槛处要保留；且 $C(w',T)=C(P,T)$。只稀释第一端的混合量可以继续为正。若两端都换成 $A_w=w'+1_T$，(7) 的左边却精确等于 $C(w',w')-C(T,T)=-C(T,T)\le0$。这说明从单端测试推到双端自相关必须保留第二端的真因子恒等式。[Droll 原文及构造](https://doi.org/10.5281/zenodo.24664004) · [支撑与前缀核对](08-mixed-level.md)

**[数值证据]** 连续扫描 $4\le N\le32768$ 的全部 16,383 个偶数，再取 17 个较大目标至 9,999,976，共 16,400 个互异目标。(W) 的非正例恰为 $16,20,44$，其中 $20=7+13$ 有两个有序中心素数对，恰被两个三因子配对抵去。$24,54$ 都只赢 1。在连续段 $1000\le N\le32768$，$\min O_z/M=0.609862$、$\max B_3/M=0.267136$；$N=74$ 则有 $B_3/M=0.914971$。所有读数都保留“充分大”的区别。21 个固定窗口中有 19 个孪生混合项两方向不等，20 个有定义的固定小轮假权中有 19 个通过双端比较，改用与真权相同的粗性门槛，21 个只含偶数个素因子的假权全部通过。21 个删边模型均通过单端比较而无一通过双端比较。删边实验只复现支撑与互补边规则。[逐目标数据与复算程序](../experiments/T11-long/RESULTS.md)

三角恒等式用原始 $n,q$ 与命中 $q,k$ 两种顺序在 13 个目标核对，所有对数误差小于 $6.60\cdot10^{-12}$。模 3 的短、长迹合计核对 13,848 个前缀，两种算法最大差小于 $2.11\cdot10^{-12}$。粗定位另做 24 组：在 $N=1048576,y=23$，非粗层若逐三元组取绝对值为 8593074.95，先按 $v$ 合并再取绝对值为 459419.48，带符号和为 230846.55，独立短除数和给相同结果。所试筛限固定，验证的是恒等式，没有从数表外推 (5)、(6) 的速率。[三角和与单列](../experiments/T11-long/identities.csv) · [粗化各层](../experiments/T11-long/rough-divisors.csv)

**主观概率。** 以 2026-12-09 为起点，我估计沿这条路线在两年内证明 (W) 或同样足以覆盖所有充分大偶数的单侧界，并通过独立整链审查的概率为 **0.5%**。依据是正素数乘积盒和非粗层已有独立预算，而保留下的固定幂粗层恰含所有真素数补数；目前逐点或逐模的输入都未控制其所需的方向。此数评估证明路线的期限和难度。
