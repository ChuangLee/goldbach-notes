# R6 独立审稿 · T19 的八份证明草稿

在工程的 Dirichlet GRH、[依赖预印本: 逐点二元 CK]、[依赖预印本: K3 复权混合 CK] 下，**每个预先指定的 $A>0$，每个充分大的偶数 $N$，同时对所有 $2\le k\le A\log\log N$ 存在 $N=p+u$，其中 $p$ 为素数且 $\Omega(u)=1+k\lceil(\log\log N)/k\rceil$。** 由解析起点定义的 $K(N)/\log\log N\to\infty$ 也成立。任意精度用到了冻结源码中的原始盒界。只取已经组装的终式，草稿单独证明了 $Q(\max(2,A))<3$ 的范围。逐式核查中有一处奇偶论域的直接引文缺口，另有两处公式或参数的适用范围值得明确。

记 $L=\log N,\ T=\log L,\ Q(x)=x\log x-x+1$，单点估计中相应地取 $L=\log x$。$R_k(N)$ 表示存在正整数 $a,b$ 满足 $a+b=N$ 且 $\Omega(a)\equiv\Omega(b)\equiv1\bmod k$，$\Omega$ 按重数计。

## 按严重程度排列的裁决

| 位置 | 裁决 | 影响 |
|---|---|---|
| [T19-extraction.md 第 5–10、20–32 行](../proofs/T19-extraction.md#L5) | **代数引理成立。第 8 行对奇目标的直接引用有缺口。** | 掩码恒等式、长变量扭转与 Hermitian 平方适用于任一正整数目标。该行指向的双例外基数声明显式要求偶目标。奇目标所缺的准确陈述及已有的独立依据列在下文。高度命题只取偶目标。 |
| [T19-height.md 第 5–17、19–31 行](../proofs/T19-height.md#L5) | **成立。** | 积分抽出每个精确层。第 13 行显示的离散公式抽余类 $1$，若照抄为任意余类的公式则错误。主命题恰用余类 $1$。去幂、固定精度推论、最小起点上界与对角化均通过。 |
| [T19-mixed-typical.md 第 23–52 行](../proofs/T19-mixed-typical.md#L23) | **成立。** | $D$ 固定后选标记数，再给统一于相位的起点。第 33 行的“盒长至少 $W$”适用于调用弧估计的二进盒尺度。解释为每个截断小区间的实际长度则错误。原始盒界已包含这个截断。 |
| [T19-typical-layer.md 第 5–32 行](../proofs/T19-typical-layer.md#L5) | **成立。** | 对同一 $N$ 和全部 $2\le k\le A\log\log N$，构造给出指定掩码中的互素、平方自由精确层，权下界一致。 |
| [T19-character-sums.md 第 5–49 行](../proofs/T19-character-sums.md#L5) | **成立。** | GRH 下的幂次界统一于非主特征、互素剔除、单位相位和实扭转。模一主特征反例无条件成立。 |
| [T19-principal.md 第 5–56 行](../proofs/T19-principal.md#L5) | **成立。** | 主投影、带局部因子的首项、余项、模四反演系数及非主项逐项取模的线性代价均成立。 |
| [T19-low-frequency.md 第 3–18 行](../proofs/T19-low-frequency.md#L3) | **成立。** | 两条不等式对全部整数 $k\ge2$ 有同一隐常数。$k/\sqrt{\log\log N}\to\infty$ 时指定的非平凡两端相关渐近于 $N$。 |
| [T19-omega-tail.md 第 5–32 行](../proofs/T19-omega-tail.md#L5) | **成立。** | 计重数的单点指数在 $A=2$ 转折。配对下界的量词是每个固定 $A>\sqrt2$ 存在无穷多个偶目标。 |

## 外部声明逐项核对

主库均取 `9be440f0e59a`。抽取稿第 20、30 行的链接实际指向独立 CK 库 `1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3`。两份 `ChowlaTypicalLiouvilleCancellation.lean` 均已打开，统一换行符后 20,375 行逐行相同。在下面所引的 CK、K3 声明及实现文件中，全文检索未见 `sorry`、`sorryAx`、`admit` 或另立 `axiom`。所用定理有证明体，原始盒界的分析前件在下表逐条对接。GRH 是章程允许的输入。此项核查是静态源码核对，传递导入的全部内核公理并未在本次重新验证。[章程第 5–23 行](../CLAUDE.md#L5) · [独立库原文件][ckalt] · [冻结主库同名文件][ckbody] · [GRH 入口第 10–22 行][grh]

| 草稿引用位置 | 冻结声明、实际前件及误差 |
|---|---|
| [notes/22 第 9、17–21 行](../notes/22-ladder-height.md#L9)，[extraction 第 3–8 行](../proofs/T19-extraction.md#L3) | 逐点纯 CK 的对象是实际的 $\lambda(n)\lambda(N-n)$、$\mu(n)\mu(N-n)$。全整数的 `AllN` 给 $\forall\delta>0\,\exists N_0(\delta)\,\forall N\ge N_0$ 的 $\delta N$ 界。主库对应包装另带一个未使用的统一无零半平面前件，独立库删去了它。偶目标定量终式的误差是 $O_\varepsilon(N/L^{1-\varepsilon})$，$0<\varepsilon<1$。任意 $L^{-P}$ 的**纯典型项**只估所列两种掩码和原算术权，标记数随 $P$ 选择。固定 $k=2$ 的计数用 $(N-1-2S_{-1}(N-1)+G_{-1,-1}(N))/4$ 即可。较早的素数与 $\mu$ 的混合终式也只给偶目标的 $o(\pi(<N))$。[工程口径第 13–22 行](../notes/06-corradi-katai-transfer.md#L13) · [主库全目标包装][ckallmain] · [独立库 $\lambda$][ckall] · [独立库 $\mu$][muall] · [偶目标 $\lambda$][ckeven] · [偶目标 $\mu$][mueven] · [典型项][cktyp] · [素数与 $\mu$][ckmuprime] |
| [extraction 第 5–8 行](../proofs/T19-extraction.md#L5) | 冻结的双例外定理先定 $\varepsilon,r$，再给 $C,X$，第 2275 行保留 `Even H`。若按“固定 $N$”直接涵盖奇数，需要的奇目标界是对每个 $0<\varepsilon<1,r\ge1$，存在 $C,X$，对所有奇 $N\ge X$，按该 $N$ 的原带定义的 $\#\{1\le n<N:E(n)E(N-n)=1\}\le CN/L^{1-\varepsilon}$。**另有依据**。工程第 77–79 行已写出从 $(N,r)$ 到 $(2N,2r+2)$ 的例外对注入及自由 $\varepsilon$ 的比较。冻结筛证明第 2293 行引入的 `_hEven` 也未再使用。缺的是将奇目标直接归给 §2① 的声明，计数本身有依据。[偶目标的声明及证明入口][exc] · [工程 §2⑥](../notes/06-corradi-katai-transfer.md#L77) |
| [extraction 第 12–32 行](../proofs/T19-extraction.md#L12)，[character-sums 第 45–49 行](../proofs/T19-character-sums.md#L45) | 纯 CK 的 I 型在 $q\le h^{3/50}$、$q\perp h$、$qN_2<h$、粗且互素的长变量上，以系数一测试反射的带掩码 $\lambda(h-qm)$，界为 $(N_2-N_1)L^{-A_t}+h^{0.85}$。原一维 `q9r` 对 **Möbius** 函数和所有特征成立，在 $\Theta=1/2$ 时为 $[qb(2+\lvert t\rvert)]^\eta x^{3/4+\eta}$。Ramaré 引理另需支撑、抽取恒等式及能量预算。抽取稿只移用代数部分。[纯 I 型][ckI] · [粗糙 Vaughan][ckv] · [余因子平方][ckcs] · [一维输入][q9r] |
| [mixed-typical 第 5–31 行](../proofs/T19-mixed-typical.md#L5) | $Z=\lfloor\exp(L^{63/128})\rfloor,\ W=\lfloor N^{1/40}\rfloor$，粗糙指所有素因子严格大于 $Z$。`F_J_val` 是命中 $J$、回避 Avoid 后乘 $z^{\Omega}$，$S0(Nu)=\mathfrak S(Nu)$。真实 $\Lambda$ 的复值 Vaughan 恒等式给 $T_1-T_2+T_3$。在 GRH 下，**各自固定** $r$ 和 $t\ge10$ 后有 $X_{r,t}$，随后量化 $N$、$\lvert z\rvert\le1$、$J,\mathrm{Avoid}\subset[0,B)$、$\#J=3r$。$T_1$ 减去 $1\le u\le N-W-1,(u,N)=1,\,2\mid Nu$ 的 $S0$ 加权和，及 $T_2$ 本身，各自模长 $\le N/L^t$。偶 $N$ 使 $2\mid Nu$ 自动成立。底边另固定 $s\ge10$ 后有相同量词的 $N/L^s$，还要求 $u_T\le2W,\ W\le lo\le hi,\ u_T hi<N$。[参数与掩码][param] · [粗糙定义][rough] · [局部权][s0] · [恒等式][vaughan] · [第一项][t1] · [第二项][t2] · [底边][sbot] |
| [mixed-typical 第 31 行](../proofs/T19-mixed-typical.md#L31)，[notes/22 第 28–30 行](../notes/22-ladder-height.md#L28) | 进展式对 $1\le q\le2W^2,(q,N)=1$、粗 $q$、$N_1\le N_2,\ qN_2<N$，以及指定区间上单调或反单调、$0\le w\le L$ 的实权成立。逐容斥项保留 $1/\varphi(qd)$、与 $Nqd$ 互素及 $2\mid Nu$ 的均值。单次误差为 $(N_2-N_1)/L^{t+20}+N^{91/100}$。组装后的 $T_1$ 才具有上行所述 $N/L^t$ 误差。$F_{-z}(m)$ 不自动属于该实权范围。[带主项进展式][charprog] |
| [mixed-typical 第 33–50 行](../proofs/T19-mixed-typical.md#L33) | 在 $\varepsilon=1/8$、两个系数参数均为 1 时，劣弧给 $\forall P>0\,\exists r\ge1,A_0\ge1,H_0$。盒面积为 $MN'$ 时，要求 $h/L^{P+5}\le MN'\le2h$，两尺度均至少 $h^{1/50}$，估计为 $MN'2^jL^{-P}$。$\alpha$ 在粗且与 $h$ 互素的数上，$\lvert\alpha\rvert\le1$，$\beta$ 有 $\lvert\beta\rvert\le L$ 及互素支撑。优弧在 GRH、同一 $r,A_0$、$MN'\le h$ 下允许另指定 $P\ge1$，给 $h2^jL^{-P}$。优弧中的 $\alpha$ 在 `majSum` 定义中已指定为互素粗 Möbius。原始盒引理的 `hMaj`、`hMin` 要求对满足界的每个 $\beta$ 成立，外部两弧的量词足够。[劣弧][minor] · [优弧][major] · [优弧系数][majdef] · [原始盒引理][rawbox] |
| [mixed-typical 第 52 行](../proofs/T19-mixed-typical.md#L52)，[height 第 17 行](../proofs/T19-height.md#L17)，[notes/22 第 48–59 行](../notes/22-ladder-height.md#L48) | `typical_vonMangoldt_z_asymp` 在 GRH 下给 $\exists r\ge1,X\ \forall N\ge X\ \forall\lvert z\rvert=1$，绝对误差 **$\le N/L^3$**。源码容许奇偶 $N$，主项带 $2\mid Nu$。掩码是命中至少 $3r$ 个不同带的全集。证明体第 1401–1409 行还在其固定参数下有每图式 $3N/L^{15}$ 的中间界。终式本身没有任意 $D$ 或指定首 $3r$ 带的参数。[冻结终式][terminal] · [固定参数的逐图式界][perj] |
| [notes/22 第 9–12、48 行](../notes/22-ladder-height.md#L9)，[RESULTS.md 第 3 行](../experiments/T19-height/RESULTS.md#L3) | 固定模数终式写成统一零自由前件 $\Rightarrow\forall k\ge2\,\forall c\in\mathbb Z\,\forall\delta>0\,\exists X(k,c,\delta)\,\forall N\ge X$，计数与 $\pi(N)/k$ 相差至多 $\delta\pi(N)/k$。左侧数 $p<N$，$\pi(N)$ 数 $p\le N$，在偶 $N>2$ 相同。该声明覆盖所有大整数。证明体弃置形式前件，在内部用 GRH，对固定 $k$ 的有限多个根取起点最大值。另一个固定层声明是零自由前件 $\Rightarrow\forall j\ge8\,\exists c_j>0,X_j\,\forall$ 偶 $N\ge X_j$，平方自由且恰 $j$ 因子的补数计数 $\ge c_jH_j(N)$，其中 $H_j(N)=\mathfrak S(N)NT^{j-1}/((j-1)!\,L^2)$。GRH 满足两处所写的临界带零点前件。固定 $k$ 取 $j=1+k\lceil7/k\rceil$ 合法，$k=4$ 时 $j=9$。两份终式都未给随 $N$ 选模数或选层的一致速率。[固定模数及其起点][fixedmod] · [内部 GRH 调用][modgrh] · [固定层][fixedlayer] · [R4 第 83 行](R4-report.md#L83) |

## 任意精度、正主项与实际见证

**单图式的误差。** 固定 $D$，令 $t=D+10,\ b=t+5,\ P=2(b+t+8),\ s=b+t+5$。先由该 $P$ 取 $r,A_0$，再取两弧及 $T_1,T_2$、底边在这些固定参数下的共同起点。取外部原目标与约化模 $H=h=N$，则 $h\mid H,\ H\exp(-L^{3/5})\le h$。$B=\lfloor(1/2-\varepsilon/4)T/\log 2\rfloor$ 最终足够大。$J=[0,3r)\cap\mathbb Z$，Avoid 为空，正好是 $I_r$，后面的带可以再命中。[mixed-typical 第 23–50 行](../proofs/T19-mixed-typical.md#L23) · [带与命中的定义][pooldef] · [两估计及池数据的连接][poolconnect]

第 $0,3,\ldots,3(r-1)$ 带的对数尺度 $\lambda_i=2^{3i}L^{1/64}$ 相邻比为 8。每池 $e^{\lambda_i}<p\le e^{2\lambda_i}$，从而池基数 $\le e^{2\lambda_i}$。固定 $r$ 后其上端对数为 $O_r(L^{1/64})\le L^{31/64}$，删去 $p\mid N$ 后倒数和为 $\log 2+o(1)$，满足 $[1/8,3]$。若调用源码的造池引理，其 Mertens 前件量化所有带 $j$，同一文件的带 Mertens 定理明确给出 $\exists X\,\forall N\ge X\,\forall j$ 的界。于是 $p^2\le W$，池素数积 $N^{o(1)}<2^{\lfloor2L\rfloor+1}$。池因子带出的 $z^r$ 独立于所选素数积。盒中的 $\alpha=1_{\rm coprime,rough}\mu$，$\beta=1_{\rm coprime,rough}\sum_{d\mid u,\,d>W}\Lambda(d)$，后者由 $\sum_{d\mid u}\Lambda(d)=\log u$ 控制。这里 $M,N'\ge W\ge N^{1/50}$ 指二进盒的尺度。例如首个几何小区间的宽仅为 $\lfloor(1+\kappa)W\rfloor-W<W$。外部证明第 506–524 行通过在母盒上把 $\beta$ 延零来调用两弧。[各带的统一 Mertens 界][poolmertens] · [池条件][pool] · [复相位抽取][fac] · [盒尺度和截断][boxcut]

原始盒界是文件内的 `private lemma`。第 779–785 行保留自由 $b,P,s$，后面的 `25,110,45` 是终式所用的一次特化。以稿中的 $H_{\rm box}=\lceil L/\log(1+L^{-b})\rceil+1\ll L^{b+1}$ 计盒，除以 $N$ 后，边界、开平方、面积不足、底边四项的对数因子分别为

$$
 L^{2-b},\qquad 3^rL^{b+3-P/2},\qquad L^{b-2-P},\qquad L^{b+1-s}.
$$

代入后第一、二、四项的指数为 $-t-3,-t-5,-t-4$，第三项更小。其余为 $O(L^2/W+rL^{b+3}e^{-L^{1/64}})$。起点可保证 $2/W\le L^{-b}$ 并吸收固定的 $3^r$。由 $T_1-M,T_2,T_3$ 的三角不等式及 $t>D$ 得绝对误差 $\le N/L^D$，对整单位圆取同一起点。这里只有一个 $J$。全典型集的误差不能靠取子集分给 $I_r$，草稿实际用了上述逐图式输入。[原始盒界][rawbox] · [固定数值的后续调用][boxuse]

**典型层。** $v=k\lceil T/k\rceil$ 在 $k\le T$ 时满足 $T\le v<T+k\le2T$，在 $k>T$ 时恰为 $k$，故 $1<v/T\le A$ 于后一情形成立。设 $s_0=3r,\ m'=v-s_0$。每个指定带恰选一个 $p_j\nmid N$，每带剔除的倒数和至多 $(L/\log2)e^{-L^{1/64}}$。其余素数取自 $(L^2,y]$，$y=N^{1/[10(R+1)T]},\ R=\max(2,A)$，剔除所有指定带和 $p\mid N$。$\log\log y=T-\log(10(R+1)T)$，扣下端的 $\log(2T)+O(1)$、整带的 $O_r(1)$ 与大于 $L^2$ 且整除 $N$ 的 $O(1/L)$ 后，剩余倒数和 $H'$ 满足 $T-O_{A,r}(\log T)\le H'\le T+O(1)$。有序选过 $j$ 个仅再损失 $j/L^2$，无序积倒数和至少 $(H'-m'/L^2)^{m'}/m'!$。[typical-layer 第 5–23 行](../proofs/T19-typical-layer.md#L5)

小素数积满足 $\log b\le O_r(L^{1/64})+m'\log y\le O_r(L^{1/64})+RL/[10(R+1)]<L/5$。故 $N/(4b)<q\le N/(2b)$ 的左端一致趋于无穷。素数定理在这个倍比为 2 的区间给 $\gg N/(bL)$ 个选择。左端超过 $\sqrt N$ 后最多删去一个 $q\mid N$。$q>b$ 是唯一最大素因子，指定带各有唯一标记，故没有重计。所得 $N/4<u=bq\le N/2<N-W$，平方自由、与 $N$ 互素、命中 $I_r$，且 $\Omega(u)=v+1$。Stirling 的对数误差为 $O_{A,r}(\log T)$，将 $m'$ 换成 $v$ 只动 $O_{A,r}(1)$，因为 $m'/T$ 落在正的紧区间内。于是

$$
 M[v+1]\ \ge\ c_{A,r} N L^{-Q(v/T)}T^{-C_{A,r}}
 \ \ge\ c_{A,r} N L^{-Q(\max(2,A))}T^{-C_{A,r}} .
$$

第一步用了 $\mathfrak S(Nu)\ge2C_2>0$，第二步用了 $Q'(x)=\log x\ge0$ 于 $[1,\max(2,A)]$，两个常数都与 $k,N$ 无关。[typical-layer 第 23–32 行](../proofs/T19-typical-layer.md#L23)

**Fourier 投影。** $E(z)=V_z-M_z=\sum_j e_jz^j$ 是有限多项式。掩码、求和域和局部权均与相位无关，$e_j=V[j]-M[j]$。$2^{\Omega(u)}\le u\le N-1$ 给次数上界 $\lfloor\log_2(N-1)\rfloor$。连续正交的范数为一，直接得到每个 $\lvert e_j\rvert\le\|E\|_\infty$。只知道任意两个函数的上确界差，尚须辨认其 Fourier 系数确是这些算术层。这里的有限和已完成辨认。误差估计无需任何次数与 $k$ 的比较。[height 第 7–15 行](../proofs/T19-height.md#L7)

第 13 行显示式中的因子 $e^{-2\pi ia/k}$ 专取余类 $1$。例如 $E(z)=1,\ k\ge2$，该式给 0 而余类 0 的系数和为 1。各余类的准确恒等式为

$$
 \sum_{j\equiv c\bmod k}e_j
 =\frac1k\sum_{a=0}^{k-1} e^{-2\pi iac/k}\,E(e^{2\pi ia/k}).
$$

右端每个权的模为 $1/k$，合计为 1，故其绝对值仍至多 $\|E\|_\infty$。即使 $k=k(N)$ 或同一余类含许多层，所合并的正是要取的层。对全部 $k,c$ 一致的是绝对误差。稿中得到相对渐近的是有上述质量下界的精确层与余类 $1$。

**去幂及端点。** 当 $D=Q(\max(2,A))+2$ 时，投影误差与主项之比为 $O_{A,r}(T^{C_{A,r}}/L^2)$。真素数幂 $p^e,\ e\ge2$ 的总对数权至多 $\lfloor L/\log2\rfloor\sqrt N\,L$，即便全落在所取一层也为 $o(M[v+1])$。余类投影中的幂亦只须扣这一次。$W>Z$ 最终成立，保留下来的 $n=p>W$ 是 $P^-(p)=p>Z$ 的真素数。$W<n<N$ 恰反射到 $1\le u<N-W$，且 $(u,N)=(n,N)=1$。正的对数权和给出该支撑中的实际见证，$\Omega(u)=v+1>1$ 并且同余于 $1$。平方自由和 $u\in(N/4,N/2]$ 是主项下界构造的性质，实际见证的定位只有投影所保留的条件。若用 $D=3$，改用全典型掩码，它包含计数构造所用的首 $3r$ 带交集。严格的 $Q(\max(2,A))<3$ 足以吸收 $T^C$，$Q(4)=2.54517744\ldots$，大根为 $4.31913656629\ldots$。[height 第 15–19 行](../proofs/T19-height.md#L15) · [冻结终式][terminal]

**起点。** $Y_A$ 由混合比较起点、层计数起点，以及 $N/L^D+C\sqrt N L^2$ 此后小于统一下界一半的解析起点取最大，均可向上取整。最小 $R_k$ 起点 $N_0(k)$ 仅用于陈述上界。对每个固定 $A$，第 22 行给 $\limsup_{k\to\infty}\log\log N_0(k)/k\le1/A$，再让 $A$ 任意大。对每个整数 $j\ge1$ 选上述充分起点 $Y_j$，则 $X_j\ge X_{j-1}+1$ 且每项有限。$N\ge X_1$ 时 $J(N)$ 是非空有限集的最大值，对每个固定 $j$ 在 $N\ge X_j$ 后有 $J(N)\ge j$。在偶目标 $N$ 处用的是已经对所有 $k\le J(N)T$ 同时成立的估计。故 $K(N)/T=J(N)+O(1/T)\to\infty$，而 $X_j\ge e^{e^j}$ 还给 $K(N)\le T^2$。无须求出 $R_k$ 的最后反例，也没有由 $K\le T^2$ 推得覆盖 $T^2$。[height 第 19–31 行](../proofs/T19-height.md#L19)

## 两端复相位与单点估计

**抽取稿。** 交换两端时也要交换 $z,w$。令 $d=(a,N),h=N/d$，提出 $(zw)^{\Omega(d)}$ 后，原带的 $p\nmid N$ 使其命中条件不变。由于 $|F_zF_w|=1$，原来按绝对值计费的大公因子尾部、过大光滑部分及粗因子含平方的误差仍受同一支撑界控制。$F_z=\lambda F_{-z}$ 对全部正整数成立，$\lambda(v)=\mu(v)$ 的替换只在粗平方自由部分使用。以粗素数平方 $p^2$ 检验，$\mu(p^2)=0$，不能将这个限制删掉。在 $v=d_1d_2m$ 的 I 型行上，全乘性确实将 $F_{-z}(m)$ 留给长变量。在 II 型行上也扭转原粗 Möbius 系数。对 $(i,i),(i,-i)$ 两个方向均如此，对 $(i,-1)$ 只有分解 $\lambda$ 的方向保留系数一。原掩码逐对决定典型侧。[extraction 第 7–20、32 行](../proofs/T19-extraction.md#L7) · [原 Vaughan 两个系数][ckv]

反射侧从 $r$ 个不同带各抽一素数得到 $A$，其 $\Omega(A)=r$。在 $(A,u)=1$ 的支撑上余掩码只依赖 $u$。在固定 $u$ 的标记和中可共同提出 $w^rF_w(u)$，平方用复共轭，常相位的模平方为一。碰撞给 $B(h-mn)=A(h-m'n')$。反向用 $(A,B)=1$ 及两积 $<h$ 恢复唯一的正整数 $u$，共标记和平方例外沿原支撑计费。原 Ramaré 引理的能量小量仍是一个单独前件。这里证明的是抽取和平方的恒等关系。[extraction 第 22–32 行](../proofs/T19-extraction.md#L22) · [源码的支撑、分解及能量前件][ckcs]

**特征和稿。** 本原非主 $\chi^*$ 的 Euler 积剥去 $L(s,\chi^*)^z$ 后，剩余局部对数从 $p^{-2s}$ 开始，在 $\Re s\ge3/4$ 一致有界。补回原模数及互素条件的有限因子正是 $\prod_{p\mid qb}(1-z\chi^*(p)p^{-s})$。GRH 允许延拓从右侧定支的 $\log L$。以 $2+iv$ 为心，半径 $23/16$ 仍在零自由半平面内，半径 $11/8$ 和 $1/2$ 上分别有 $O(\log(3q(2+|v|)))$ 和 $O(1)$ 的解析对数界。在半径 $5/4$ 插值得到 $\theta=\log(5/2)/\log(11/4)<1$，同时约束相位所需的虚部。Perron 用半整数截点 $x'$ 和高度 $(x')^2$，移至 $3/4$ 的竖边付一个对数，水平边付 $O(x'/(x')^2)$ 乘级数界。先取小于 $\eta$ 的指数，足够支付高度及扭转。故第 9 行的隐常数可仅依赖 $\eta$。[character-sums 第 5–36 行](../proofs/T19-character-sums.md#L5)

主特征处，经典 Selberg–Delange 适用于 $\zeta(s)^z H_z(s,1)$。单位圆上 $z\ne-1$ 时首系数为 $H_z(1,1)/\Gamma(z)$，对 $\pm i$ 非零。模一、无扭转的模长渐近于 $|c_i|x/\log x$，与把 $0<\eta<1/4$ 的幂次界推广到主特征矛盾。减去 $S_i(x/2)$ 的首系数为 $c_i/2$。对固定 $q,b,t$ 的主项，有限剔素给 $\prod_{p\mid qb}(1-z/p)$，分部求和给 $x^{it}/(1+it)$。误差常数允许依赖这些参数。$z=-1$ 时各阶逆 Gamma 系数为零，得到任意固定对数幂节省。这个反例检验一维输入，尚不能给带二元掩码的和定号。[character-sums 第 38–49 行](../proofs/T19-character-sums.md#L38)

**主投影稿。** 记 $\ell(h)=\log\log(10h)$。约化后每个单位代表 $u\in[1,h)$ 有唯一 $v=h-u$。特征正交给 $\chi(-1)A_z(h,\chi)A_w(h,\bar\chi)$，权 $F_w$ 本身保持原样，故第 9–11 行恰为主特征投影。$U_1=\varphi$，检验得到 $P_{1,1}=N-1,\ P_{z,1}=S_z(N-1)$。第 37 行将端点加到 $h$ 合法，因为 $h>1$ 时 $h$ 不是模 $h$ 的单位。容斥中 $e>\sqrt h$ 的 $O(\sqrt h\,\tau(h))$ 可吸收，较小 $e$ 的误差由 $\sum_{e\mid\operatorname{rad}h}(1+\log e)/e\ll \ell(h)^2$ 控制。这里先在 $h/e$ 用一维未剔素的渐近式，避免把固定模数余项用到动模数上。[principal 第 5–44 行](../proofs/T19-principal.md#L5)

在 $h>\sqrt N$ 除以 $\varphi(h)$ 并求和，$h/\varphi(h)$ 与 $\sum_{d\mid N}1/d$ 各至多付 $O(\ell(N))$。较小 $h$ 付 $O(\sqrt N\,\tau(N))$。于是得到第 22 行显式首项的余量 $O(N\ell(N)^5/L^3+\sqrt N\,\tau(N))$、$z,w=\pm i$ 时 $P_{z,w}\ll N\ell(N)^4/L^2$，以及一端为 $-1$ 的任意固定对数幂节省。对固定的非平凡 $z,w\ne-1$，同一代入给 $O_{z,w}(N\ell(N)^4L^{\Re z+\Re w-2}+\sqrt N\,\tau(N))$。模四的单平凡项在乘回 16 后为 $4\Im S_i-2S_{-1}$，总主投影为 $(N-1)/16+O(N/L)$。取 $h=N=2^\nu$，$(i,-i)$ 的非主绝对和经归一化恰为 $\varphi(h)-|U_i(h)|^2/\varphi(h)\sim N/2$。尚缺的是带 $\chi(-1)$ 的有符号抵消。[principal 第 13–22、44–56 行](../proofs/T19-principal.md#L44)

**低频稿。** 设 $x=N-1,\ y=x^{1/4}$。截断不同素因子数 $W(n)$ 的对角方差为 $O(T)$，不同素数的取整误差合计 $O((y^2+Ty)/x)$。大素因子至多四个。重数修正的二阶矩有界，同一 $p$ 的双指标按最大指数 $a$ 合并，系数恰为 $2a-3$。由此得 $x^{-1}\sum_{n\le x}(\Omega(n)-T)^2\ll T$。指数函数的 Lipschitz 界给 $|S_\zeta(x)/x-e^{2\pi iT/k}|\le (2\pi/k)(x^{-1}\sum_{n\le x}(\Omega(n)-T)^2)^{1/2}$。第二式由反射对称取实部，两端差的二阶矩至多前者的四倍，给 $0\le 1-G_{\zeta,\bar\zeta}/x\ll T/k^2$。均不需两端独立。该反例排除对动 $k$ 一律删去非零频率，与上文估计 $V_z-M_z$ 相容。[low-frequency 第 3–18 行](../proofs/T19-low-frequency.md#L3)

**尾部稿。** 精确层的矩上界为 $L^{b-1-A\log b}$，对 $0<b<1$ 也可用于等式层。$A<2$ 取 $b=A$，$A\ge2$ 先对每个固定 $b<2$ 取上极限，再从左趋于 2。下界先造奇平方自由的 $BT+O(1)$ 层。$A>2$ 时乘 $2^{\lfloor(A-2)T\rfloor}$，剩余尺度的双对数为 $T+o(1)$，付出的密度恰把 $Q(2)$ 改为 $A\log2-1$。下界集中在后半区间，上界原本就是前缀矩，故 $n\le x$ 的精确层具有同一指数。素数层的密度指数由素数定理给出 1。端点 $A=2$ 用平方自由下界和从左的上界。如 $A>1$，用 $1<b<2$ 的同一矩控制 $\Omega\ge k+1$，首合数层实现余类中全体合数的对数指数。$A=1/2$ 的第二个合数层可有指数零。[omega-tail 第 5–22、32 行](../proofs/T19-omega-tail.md#L5)

成对下界令 $B=\sqrt2,\ s=\lfloor(A-B)T\rfloor,\ y=x/2^s$。取 $\{AT\}=1/2$ 后，$A\log\log N$ 在 $[x,2x]$ 内的变动为 $O_A(1/\log x)$，故所有和采用同一整数层。$M^2$ 个有序对的和只能取至多 $2y$ 个值，且最终 $s\ge1$。得到的相对损失指数为 $(A-B)\log2+2Q(B)=A\log2-2(\sqrt2-1)$。相隔的区间给无穷多个偶数。$A=9/4$ 的损失约 $0.73115$，小于 $2I(A)\approx1.11916$，确能反驳“每个偶目标都取单点密度平方”的指数预测。[omega-tail 第 17–30 行](../proofs/T19-omega-tail.md#L17)

## 循环性与假世界

- **循环性。** 在所用外部接口和八稿的推导中，未发现二元哥德巴赫、00 系列的等价逐点下界或素数对计数正性作为前件。模型下界来自选择 $b,q$ 的普通素数定理，只要求 $bq$ 有指定素因子，没有要求 $N-bq$ 为素数。真素数端的正性到误差小于该模型质量时才出现。所有真素数幂都只有一种不同素因子，双 $\Lambda$ 的非零项完全落在双例外块。另在 $2^{k+1}\ge N$ 时，$1\le n<N,\ \Omega(n)\equiv1\bmod k$ 确实只容素数。此时的 $R_k(N)$ 就是该目标的哥德巴赫。所证高度满足 $K(N)\le T^2=o(\log N)$，实际给出的补数有 $1+k\lceil T/k\rceil$ 个素因子。固定层引用也只代入 $j\ge8$。[height 第 15、25–31 行](../proofs/T19-height.md#L15) · [notes/22 第 71–79 行](../notes/22-ladder-height.md#L71)
- **同 I 型的 $\Lambda^\sharp$。** 掩码划分、集合基数和在真实 $F_z$ 一侧的抽取等式仍适用。第一处停止在素数端的 Vaughan 恒等式。与 $\Lambda$ 有相同 I 型和没有给出对 $\Lambda^\sharp$ 的 $T_1-T_2+T_3$ 恒等式，也没有产生优弧所指定的粗 Möbius 系数。即使另给一个假权的正混合和，从其支撑剔除素数幂也不能读出真素数。假权支撑于 $\lambda=+1$，每个真素数的假权都为零。每个偶 $k$ 下，要求假权端也属于 $1\bmod k$ 的表示数严格为零。这不判定只筛补数的假权和的符号。[mixed-typical 第 25–33 行](../proofs/T19-mixed-typical.md#L25) · [障碍 B2](../notes/01-landscape.md#L38) · [真实恒等式][vaughan] · [指定优弧系数][majdef]
- **固定移位 $n,n+2$。** 抽取后 $mn+2=Au,\ m'n'+2=Bu$ 只给 $Bmn-Am'n'=2(A-B)$。原来固定和的关系给 $h\mid Bmn-Am'n'$，且 $h\mid H,\ h\ge H\exp(-(\log H)^{3/5})$。在长度趋于无穷的移位问题里取 $h=2$ 不能满足该尺度，也不能把同余提升到尺寸与目标相当的格。这一步不能调用原劣弧估计。若还要求两数都为素数，另一端同样没有 $3r$ 个带可命中。尾部稿的共同 $2^s$ 构造在 $s\ge2$ 时也不能给差 2 的一对。这里得不到孪生素数结论。[extraction 第 22–30 行](../proofs/T19-extraction.md#L22) · [notes/22 第 75–79 行](../notes/22-ladder-height.md#L75) · [劣弧尺度][minor]
- **其余障碍。** B1、B3 的额外节省来自每个真实目标内的带标记、余因子碰撞和两弧估计。主投影稿的 $N/2$ 例子具体说明了逐特征取绝对值的代价。B5、B7 涉及的描述长度及固定维线性递推未进入前件。B6 的独立密度乘法由尾部稿的子列检验排除。有限计数也未用作解析起点。[障碍表 §3](../notes/01-landscape.md#L30) · [principal 第 46–56 行](../proofs/T19-principal.md#L46) · [omega-tail 第 24–32 行](../proofs/T19-omega-tail.md#L24)

## 数值复算

原 `count.py` 实跑生成的 42 行与表逐行一致。另以最小素因子筛计算 $\Omega(1)=0,\ \Omega(n)=1+\Omega(n/\operatorname{spf}(n))$，取 $1\le a<N$ 的布尔数组 $B_a=[\Omega(a)\equiv1\bmod k]$。直接数 $B_aB_{N-a}$ 得 $C$，数 $[a\text{ 为素数}]B_{N-a}$ 得 $P$。独立计算未调用原脚本的素数幂倍数累加或二元直方图。六个目标、七个模数 $2,3,4,6,8,12,24$ 的全部 $C,P$，以及 $Ck^2/(N-1)$、$Pk/\pi(<N)$ 四位小数全部吻合。抽列如下。[原算法第 21–40、66–86 行](../experiments/T19-height/count.py#L21) · [原表第 7–50 行](../experiments/T19-height/RESULTS.md#L7)

| $N$ | $\pi(<N)$ | $C$（$k=4$） | $P$（$k=4$） | $16C/(N-1)$ | $4P/\pi(<N)$ | $C=P$（$k=24$） |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 78,498 | 47,120 | 15,243 | 0.7539 | 0.7767 | 10,804 |
| 1,000,018 | 78,499 | 41,565 | 14,838 | 0.6650 | 0.7561 | 8,121 |
| 1,048,576 | 82,025 | 47,784 | 15,397 | 0.7291 | 0.7508 | 8,478 |
| 9,699,690 | 646,029 | 533,526 | 248,361 | 0.8801 | 1.5378 | 248,360 |
| 10,000,000 | 664,579 | 467,375 | 124,789 | 0.7478 | 0.7511 | 77,614 |
| 10,000,022 | 664,580 | 434,873 | 125,591 | 0.6958 | 0.7559 | 58,065 |

六个 $N$ 均小于 $2^{25}$，末列是有序真素数对计数。表格只计模类，未测试动 $k$ 的精确典型层渐近。[RESULTS.md 第 3–5、52 行](../experiments/T19-height/RESULTS.md#L3)

[ckalt]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L15934-L15953
[ckbody]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L16413-L16439
[grh]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Migrated/lsernau/grh-lean/grh_show_term/src/Main.lean#L10-L22
[ckallmain]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcTargetThm15TwoLiouville.lean#L1526-L1541
[ckall]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcTargetThm15TwoLiouvilleAllN.lean#L1526-L1541
[muall]: https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/KcTargetThm15TwoMoebiusAllN.lean#L114-L129
[ckeven]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/BinaryChowlaLiouville.lean#L209-L218
[mueven]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/BinaryChowlaMoebius.lean#L18511-L18522
[cktyp]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L19090-L19108
[ckmuprime]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626
[exc]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaReflectedExceptionalPairs.lean#L2272-L2301
[ckI]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L14265-L14281
[ckv]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L16413-L16439
[ckcs]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L15934-L15953
[q9r]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/MoebiusShiftedPrimesLargeShift.lean#L1136-L1144
[param]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeICharZ.lean#L40-L56
[rough]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L428-L435
[s0]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/PrincipalMuPhi.lean#L33-L41
[vaughan]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L143-L167
[t1]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIBoundsZ.lean#L32-L49
[t2]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIBoundsZ.lean#L283-L301
[sbot]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIBoundsZ.lean#L521-L539
[charprog]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeICharZ.lean#L754-L778
[minor]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L12868-L12892
[major]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L7610-L7628
[majdef]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L6066-L6077
[rawbox]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L732-L785
[terminal]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1225-L1249
[perj]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1401-L1419
[fixedmod]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2.lean#L693-L723
[modgrh]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2.lean#L316-L331
[fixedlayer]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetLowerJ8.lean#L224-L241
[pooldef]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L2126-L2140
[poolconnect]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1449-L1458
[poolmertens]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L2299-L2303
[pool]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L17910-L17947
[fac]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L52-L80
[boxcut]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L500-L530
[boxuse]: https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1466-L1483

## 可升级为 `[本工程已证]` 的子命题（在所列依赖标签下）

- **Dirichlet GRH、[依赖预印本: 逐点二元 CK]、[依赖预印本: K3 复权混合 CK]。** 每个先固定的 $D\ge1$ 对一个首带图式的单位圆比较。每个先固定的 $A>0$ 对所有 $2\le k\le AT$ 的精确层真素数见证、相应掩码和局部权下的精确层及余类 $1$ 相对渐近。$\log\log N_0(k)=o(k)$ 及解析起点的统一 $K/T\to\infty$。只调用 $D=3$ 终式时可单列 $Q(\max(2,A))<3$ 的全典型集版本，含 $A=4$。固定模数、固定 $j\ge8$ 两条原定理保留外部来源标签，其固定 $k$ 的 $R_k$ 推论成立。[mixed-typical 第 23–52 行](../proofs/T19-mixed-typical.md#L23) · [height 第 5–31 行](../proofs/T19-height.md#L5) · [notes/22 第 9–12 行](../notes/22-ladder-height.md#L9)
- **无条件计数与代数。** 单图式典型主项一致下界。有限多项式的每层和模类无损投影。高次幂成本及由解析起点对角化的逻辑蕴含。两端 $F_z$ 的掩码划分、扭转长变量、Ramaré 共轭平方及行列式。双例外基数的偶目标版保留 [依赖预印本: 逐点二元 CK]。[typical-layer 第 5–32 行](../proofs/T19-typical-layer.md#L5) · [height 第 7–31 行](../proofs/T19-height.md#L7) · [extraction 第 5–32 行](../proofs/T19-extraction.md#L5)
- **一维及投影。** 非主特征扭转界取 Dirichlet GRH。经典 Selberg–Delange 下的主特征首项及反例、固定和的主投影及 Parseval 代价、最低频率估计、单点 $I(A)$ 和无穷多个偶目标的成对下界均可无条件升级。[character-sums 第 5–49 行](../proofs/T19-character-sums.md#L5) · [principal 第 5–56 行](../proofs/T19-principal.md#L5) · [low-frequency 第 3–18 行](../proofs/T19-low-frequency.md#L3) · [omega-tail 第 5–32 行](../proofs/T19-omega-tail.md#L5)

## 不可升级

- 任意奇 $N$ 的双例外界作为第 8 行所引**偶目标外部声明的直接特化**。奇目标的数学界另有上述工程依据。第 13 行不带余类参数的相位作为通用余类公式，以及把每一几何窄边的实际长度判为 $\ge W$，均有上述反例。[extraction 第 5–8 行](../proofs/T19-extraction.md#L5) · [height 第 13 行](../proofs/T19-height.md#L13) · [mixed-typical 第 33–35 行](../proofs/T19-mixed-typical.md#L33)
- 从单条 $D=3$ 终式直接宣称任意 $D$ 的单图式估计，或从固定模数终式直接宣称动 $k$ 的 $\pi(N)/k$ 一致渐近。已证的对角结论也未指定 $K=\lfloor T\log T\rfloor$ 或 $T^2$ 的增长率。[mixed-typical 第 3、50–52 行](../proofs/T19-mixed-typical.md#L50) · [height 第 25–31 行](../proofs/T19-height.md#L25) · [notes/22 第 97–99 行](../notes/22-ladder-height.md#L97)
- 两端非平凡纯复相位的全面逐点抵消、全体有序表示 $C_4(N)\sim N/16$ 或动模数 $C_k(N)\sim N/k^2$，以及每个偶目标的成对密度平方律。冻结的素数端比较亦未证明素数对或孪生素数正性。42 行复算保留 `[数值证据]`。[extraction 第 29–32 行](../proofs/T19-extraction.md#L29) · [principal 第 46–56 行](../proofs/T19-principal.md#L46) · [low-frequency 第 16–18 行](../proofs/T19-low-frequency.md#L16) · [omega-tail 第 24–32 行](../proofs/T19-omega-tail.md#L24) · [RESULTS.md 第 3–50 行](../experiments/T19-height/RESULTS.md#L3)
