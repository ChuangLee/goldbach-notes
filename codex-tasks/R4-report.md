# R4 独立审稿报告 · T11–T13、十二月时间线与总图

审查日为 2026-12-09。**T11 的粗层定位与半数充分条件、T12 的充分性和有符号目标平均、T13 的删格误差均成立。每个大偶数的 (W)、(D) 和四次根半数下界均有缺口。总图把三种不同强度的结论接成了等号。**

以下“成立”评判指定命题在所列前件下的推导。“有缺口”表示还缺输入或量词。“错误”表示原文的等同、范围或数值可以依定义或反例纠正。外部预印本按章程取其声明，只核对使用条件。项目的 RH、Dirichlet GRH 约定贯穿全文。数值为独立重算。原草稿均保留原貌。[章程](../CLAUDE.md) · [障碍 B1–B7](../notes/01-landscape.md) · [实验](../experiments/R4-check/RESULTS.md)

## 1　按严重程度排列的裁决

| 优先级 | 位置及裁决 | 对结论的影响 |
|---|---|---|
| 1 | **错误**。总图 §1 半素数行的“即” | $K_{22}>-M_*\iff T_{11}>0$ 是无对角的存在判据。(D) 要求对一个预选的合格分格控制缺额，推出 $T_{11}\ge M_*/4\asymp Q_N$。删格小量只把它联系到**定量**中心下界。一个素数对不能支付该预算。 |
| 1 | **错误**。总图 §1 把四次根半数条件与立方根 (W) 共用一个名称、一套失败集 | 前者在 WZS 输入下推出正比例中心表示，从而推出 (W)。后者只须赢一个整数。$N=20$ 过半数而 (W) 取等，$N=42$ 过 (W) 而未到半数。这检验的是有限谓词。渐近箭头有“充分大”的限定。 |
| 1 | **错误**。总图 §1 的六种写法等价，以及“三条路线是同一对象”的字面解释 | 固定权、窗、中心化、范数和余量后，只有若干单向箭头。T7 甚至改变权本身。精确关系见 §5 的 15 对。 |
| 1 | **有缺口**。逐点余量 | (7)、协方差恒等式和 $D_b$ 的边缘预算均给出差的精确定价或近似。决定符号的粗层、双真商或两端真素数下界仍缺。目标平均和三个单替换不能补这一步。 |
| 2 | **错误**。总图 §3“误差 $\ge N^{16/15}$”作为实际误差下界。§4“三周增量为 0”作为全称 | 前者界定 K1 的既有上界表达式在新参数下有多大。后者只能用于同口径的逐点混合指数、粗筛限或 (8) 的固定幂水平。纯反射与单端边际已有进展。 |
| 2 | **错误／有缺口**。轨迹第 52、54、55、61、63、65 行的特化、版本、前件或默认论域 | 八带系数需指定宽度。K2 v1 已含移动目标类。Neves 漏前件有反例。K1 的七带由定理构造。冻结的混合 Lean 声明限偶数。定理 1.6 还显式使用 $\mu$ 的 BV。各条见 §3。 |
| 3 | **错误／有缺口**。把三因子常数、机器覆盖范围、主观概率及“所有方法必须……”写得过宽 | WZS 给乘积盒系数，中心常数是工程推论。Y. Wang 新指数保留纸面解析输入和对数因子。不同期限、事件的概率不能概括为同一区间。见 §4。 |

## 2　内部逐式复核

统一记 $L=\log N$，$I=[\lceil N/3\rceil,\lfloor2N/3\rfloor]\cap\mathbb Z$，$H=\vert I\vert $，$Q_N=\mathfrak S(N)H/L^2$，$M=LQ_N$。$r_I$ 数有序真素数对，对角计一次。$J_0=[N/L,N-N/L]\cap\mathbb Z$ 比 $I$ 大。T12 两端互素、$E_2$ 只含两个**不同**素因子。T11 的 $\Omega$ 按重数计。

### 2.1　T11

| 命题 | 裁决与复核 |
|---|---|
| 三路线及式 (1) | **成立**的是 notes/14 §1 自己写的较弱陈述。令 ${\cal C}_N[K;y]=\sum_{n\le y}\Lambda(n)\mu(N-n)K(N-n)$。Huang–Li 的核是 $\sum_{q<v/D,(q,N)=1}\mu(q)(1_{q\mid v}-1/\varphi(q))\log(q/v)$。均值也取非除数，$q=1$ 在中心化核中消失，边界为 $n<N-Dq$。模 3 在 $3\nmid N$ 时是同一泛函族的另一核 $1_{3\mid v}-1/2$，再用 $b=\mu*\mu$ 的普通进展、单独前缀展开。$N=80,n=73,v=7,D=8,U=5$ 时前核为零、长迹系数为 $-2$。对偶改变 $w_i,M_{id}$，真权才有 $M_{id}=\Lambda(i)\Lambda(d)$ 以及各行残差恒零。改变 $N=98$ 的可行权不改变 $\mathcal L(98)$。三者共用反射，三标量相等的断言**错误**。 [notes/14 §1](../notes/14-long-quotient.md) · [T7 证书](../notes/10-tool-by-duality.md) |
| 短、长除数换元与粗层 | **成立，工程 GRH**。在单位支撑，$\mu(q)\mu(qk)=\mu^2(q)1_{(q,k)=1}\mu(k)$。把同一平方自由 $v=qk$ 的命中加完，得 $\mu^2(v)(A_D(v)-\Lambda(v))$，$A_D=-\sum_{d\mid v,d\le D}\mu(d)\log d$。删去的非单位首端只可能是底素数整除 $N$ 的幂，总成本 $N^{o(1)}$。若 $P^-(v)\le z<v$，则 $\mu^2(v)\Lambda(v)=0$。这一步使用真除数恒等式。模 3 的长迹和任意对偶权均无此消去。普通侧 (P1)(P2) 在共同区间 $J$ 给出带双对数权的真表示数 $\mathfrak S(N)\vert J\vert -H_D(J)+O_A(NL^{-A})$，高次幂成本可吸收。 [普通侧及端段](../proofs/T11-projections.md) |
| 任意对数精度与平方对数界 | **成立**。取 $D=\lfloor N^{12/25}\rfloor$，定 $A$ 后取 $z=\exp(c_A L/\log L)$。展开平方除数 $h\le L^{B(A)}$ 与非粗指示 $w>1,\ w\le N^{1/200}$。$R=[h^2,w]>1$ 时主系数级数含 $1/\zeta(1+s)$ 和 $\prod_{p\mid R}(1-p^{-s})$，所以 $G'_{R,N}(0)=0$。移至 $-1/4$ 后每项 $O_\epsilon(D^{-1/4}N^\epsilon)$，GRH 进展误差合计 $N^{0.985+o(1)}$。Bonferroni 阶数 $\lceil C_A\log L\rceil$ 的尾由阶乘压住。故 **带符号**的 $H_D-H_z=O_A(NL^{-A})$。对剩余 $k,N-qk$ 上筛，再用 $\sum_{P^-(q)>z,q<N/D}\mu^2(q)/\varphi(q)\ll L/\log z$，得 $H_z^{\rm abs}\ll\mathfrak S(N)N(L/\log z)^2\ll_A\mathfrak S(N)N(\log\log N)^2$。绝对值只作用于留下的三元组。 [粗层证明 §§2–4](../proofs/T11-rough-localization.md) |
| 固定幂、双标记及还缺什么 | **成立**的是 $\forall\eta>0\ \exists\gamma(\eta)>0\ \forall N$ 充分大，$\lvert H_D-H_{N^\gamma}\rvert\le\eta\mathfrak S(N)N,\ H_{N^\gamma}^{\rm abs}\ll\gamma^{-2}\mathfrak S(N)N$。分档 $y_j=N^{\gamma2^{-j}}$、阶 $m+j$、$\gamma=1/[1000(m+1)]$ 留 $w\le N^{1/500}$，总相对边界 $\ll C_K\gamma^{-2}K^m/m!+o(1)$。先选 $m$ 再放大 $N$。双标记论证也须保留原号，写 $q=ad,u=dk$ 后余权仅依 $u$ 且 $\ll L\tau(u)$。给每个 $q$ 再乘任意符号会留下 $s_{ad}$。从以上推出指定固定 $\gamma$ 有任意对数精度、逐模绝对和 (8) 或正性，均**有缺口**。 [分档 §§5.1–5.2](../proofs/T11-rough-localization.md) · [双侧标记](../proofs/T11-double-mark.md) |
| 恒等式 (7) / (W1) | **成立，无条件**。$z_*=(N/4)^{1/3}$，最终 $z_*^4>2N/3$。唯一分解给 $A=P\sqcup T$，其中三素因子可重。由 $I=N-I$，交叉项相等，故 $C(A,A)-2C(T,A)=C(P,A)-C(T,A)=r_I-C(T,T)$。严格大于零至少赢 1，足以推出中心 Goldbach，包括 $p=p'$。(W) 的全称本身**有缺口**。 [T11-one-pair](../proofs/T11-one-pair.md) |
| (W2)、(W3) | **成立，工程 GRH**。每个三素因子在 $(z_*,8z_*/3]$。放大成有标号盒，质量 $X\ll N/L^3$。以 $y=N^{1/5},D=N^{1/3}$ 筛 $N-abc$，主密度 $1/\varphi(d)$，非主特征三素数和的乘积 $\ll\sqrt N L^6$。总余项 $N^{5/6+o(1)}$，筛积 $\ll\mathfrak S(N)/L$，给 $C(T,A)\ll\mathfrak S(N)N/L^4$。两端均为 $T$ 时再标对端一个 $r\asymp z_*$，$\sum1/\varphi(r)\ll1/L$。$r\mid N$ 分支 $O(N^{2/3})$，其余在模 $rd,\ d\le N^{1/10}$ 上筛至 $N^{1/20}$，余项 $N^{14/15+o(1)}$。得 $C(T,T)\ll\mathfrak S(N)N/L^5$。盒可含负的 $N-abc$，整除计数仍包住原集合。 [W2、W3](../proofs/T11-one-pair.md) |
| $O_{N^{1/4}}\ge M/2$ 的常数 | **成立**。在四次根粗限只有 $B_1,B_3$ 为奇层。三元重复素因子的外权 $O(N^{3/4}L)$。中心外包秩三正盒有 $m<N,\ m\asymp N$，最小素片 $\ge N^{1/4}$、$\ll N^{1/3}$。取互不交多对数个盒，$\sum X_U/6\sim JH/L$，$J=\tfrac16\int_{u,v,1-u-v\ge1/4}du\,dv/[uv(1-u-v)]$。[依赖预印本: Wang–Zhu–Song，命题 4.1] 给 $(K+o(1))C(N)X_U/L+\varepsilon_U$，$\sum\vert \varepsilon_U\vert =o(C(N)N/L^2)$，$K=6.78273257$。可先固定盒宽容差，再取极限。除六、乘回外权 $L+O(1)$、用 $C(N)=\mathfrak S(N)/2$，正得 $\limsup B_3/M\le KJ/2$。独立有理计算给 $0.49927923610<KJ/2<0.49927924101$。于是半数条件给 $B_1\ge(0.00072075-o(1))M$，$r_I\gg Q_N$，从而 (W) 与 Goldbach。经典水平 $1/2$ 的上筛只有 $4J<0.588883$。该步的素数乘积进展可用普通卷积大筛。半数条件本身**有缺口**。 [T11-three-primes §§1–3](../proofs/T11-three-primes.md) · [WZS 命题 4.1](https://arxiv.org/html/2612.04863v1#S4) |
| Lin 次幂奇质量 | **成立**。[依赖预印本: Lin，定理 1.3] 固定 $0<\alpha<1/2,\ 0<\epsilon<1/2-\alpha,\ y=\exp(L^\alpha)$。在中心 BV 权上取 $f=\lambda$，剔去首端高次幂。无符号质量用阶 $C_A\log L$ 的容斥，$y^{C_A\log L}=N^{o(1)}$，普通 GRH 逐模估价。两者各占半系数，$O_y=HV_N(y)/2+O_{\alpha,\epsilon}(NL^{-1/2+\epsilon})\sim e^{-\gamma_E}\mathfrak S(N)H/(2\log y)$，$V_N=\prod_{\ell\le y,\ell\nmid N}(1-1/(\ell-1))$。$\Omega\ge5$ 可有质量。定理 1.4 对每个先固定的 $0<\delta<1$ 给出无条件的固定幂结果，是对 $X<N\le2X$ 的**无素数对数权、全区间**平均，偏差主项 $-(3/2+o(1))\rho(1/\delta-1)X^2/\log^2 X$。没有给四次根逐点的 $O_z$。 [T11 §4](../proofs/T11-three-primes.md) · [Lin 1.3–1.4](https://zenodo.org/records/24635814) |
| (W) 的例外集 | **成立，分别定窗**。[依赖预印本: Akeno v2，1.1] 取 $d=1$，以有限个固定光滑权覆盖 $N/(2X)$，双端支撑比小于 2，去高次幂 $O(\sqrt X\log^3X)$，得固定第三段 $I$ 除 $O_A(X/\log^A X)$ 个目标外有 $r_I\gg Q_N$。[依赖预印本: Droll 1.3、Y. Wang 1.1] 全域下界扣掉两端各 $N/L$ 的上筛成本，给宽窗 $J_0$ 以 $X^{83/641+\epsilon}$ 或 $X^{3087/25000}(1+\log(2X))^C$ 例外。该扣端法没有给 $I$ 这两个指数。 [Akeno 1.1](https://arxiv.org/pdf/2606.29559v2#page=3) · [Droll](https://zenodo.org/records/24664004) · [Wang](https://hexagonmath.org/2612.00686v1) |

### 2.2　T12 的代数、蕴含和平均

1. **式 (1) 成立，无条件有限等式**，分母须 $C>0$。令 $t=T_{11}$。由四格边际 $t=U+V-C+T_{22}$，代入 $M_*=UV/C$ 即得 $t=M_*+K_{22}$。样本中 $\lambda=-1,+1$ 分别标素数、半素数，所以 $K_{22}=C\,\mathrm{Cov}_{\rm 均匀}(\lambda(u),\lambda(v))/4$。两侧为素且不互素时只有对角，故充分大时 $t=r_I-1_{\mathbb P}(N/2)$。[T12 §1](../proofs/T12-semiprime-covariance.md) · [Huang §6.4 式 (13)](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=17)
2. **(D) 的充分性成立**。[依赖预印本: Cheng Huang，6.1、§7.1] 取 $a=1$、中心长窗，$Q_N/200\le U,V\le C\ll Q_N$，从而 $M_*\asymp Q_N$。行列边际 $\ll Q_N(1/b+1/L)$。补集的独立预测至多是末行、末列的边际加其余每行三列的预测，故 $D_b^{\rm out}\le P_{\rm out}\ll Q_N(1/b+1/L)$。先选同一个大 $b$，再取所有充分大 $N$，使之 $\le M_*/4$。全表缺额恰是 $M_*-t$，于是 (D) 给 $t\ge M_*/4$。立方根盒内 $\vert T\vert \ll N/L^3$，所以 $r_I-C(T,T)\ge t-\vert T\vert >0$，再由 (W1) 得 Goldbach。即使不用 (W3)，最后两步也通。缺的就是 $D_b\le M_*/2$ 这一条。[T12 §§1–2](../proofs/T12-semiprime-covariance.md)
3. **三个替换及 (2) 成立**。[依赖预印本: Cheng Huang，7.1] 在两固定、分离、离 $1/2$ 有固定距离的指数格，双代理及两种单真商各给 $Q_N(d_i d_j+o_b(1))$。展开得到 $H_{ij}=Q_Nd_i d_j+E_{ij}+o_b(Q_N)$。要控 (D)，还要比较同一 $N$ 上的 $A_i B_j/C$ 与预测。原文已写出协方差恒等式、去边格和无素数对时的缺额推论，归属宜保留给 Huang。[原文 §§6.4、7–7.1](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=18)
4. **式 (3) 的目标平均成立**。冻结较小因子指数于 $[a,d)\subset[1/6,1/2-\delta_b]$，令 $d_i=\int_a^d dt/[t(1-t)]$。PNT 与分部求和给物理小区间单端质量 $(\ell d_i+o(1))X/\log X$，其中 $\ell X$ 是区间长度。两端独立求和的归一化面积为 $\int_1^2 y\,dy/3=1/2$。对移动指数端点先以固定 $\epsilon$ 内外夹逼。端点全奇，和自动为偶。共因子损失 $\ll\sum_{h\gg X^{1/6-o(1)}}(2X/h)^2=o(X^2/\log^2X)$。得到 $\sum H_{ij}\sim d_i d_j X^2/(2\log^2X)$。展开奇平方自由除数 $g(d)=\prod_{\ell\mid d}(\ell-2)^{-1}$，$\sum g(d)/d=1/C_2$，故 $\sum_{2\mid N\le T}\mathfrak S(N)\sim T$。再按 $H=N/3+O(1)$ 部分求和，$\sum_{X<N\le2X,\,2\mid N}Q_N\sim X^2/(2\log^2X)$。代回第 3 步即得 $\sum E_{ij}=o_b(X^2/\log^2 X)$。绝对值平均、逐点下界、平均后控制非线性比值 $A_iB_j/C$ 都**有缺口**。[T12 §3](../proofs/T12-semiprime-covariance.md)
5. **边际足以推出正交叠的说法错误**。四格可为 $(0,m,m,m)$。甚至取 $(2,m,m,m)$，两个混合格各均分在 $b$ 格，半素数对均分在 $b^2$ 格。此时 $t>0$，而 $D_b/M_*=\frac{(b-2)(b-3)}{b^2}\frac{m(m-2)}{(m+2)^2}$。例如 $b=24,\ m=576$，补集小于 $1/4$，内区大于 $1/2$。这是满足对称性和整数性的列联表，揭示逆向推理缺少的算术信息。没有声称该表由某个偶数实现。

### 2.3　T13 的删格、色散与稀释

| 命题 | 裁决与复核 |
|---|---|
| $D_b=M_*-T_{11}+O(Q_N\log(2b)/b)$ | **成立**。[依赖预印本: Cheng Huang，式 (11)、§7.1] 固定 $i,j<b$，写 $k=b-j,\delta=k/(3b)$。单端半素数总数 $m_i\ll H/(bL)$。给另一端指定格内素因子 $s$，对商上筛至 $z=N^{\delta/20}$，以 $d\le N^{\delta/2}$ 作余项水平。$sd\le N^{1/2-\delta/2}$，筛积 $\ll\mathfrak S(N)/(\delta L)$。主密度 $1/\varphi(sd)$ 的非单位修正在原式 (11) 内，模 $sd$ 只有一个大于 $z$ 的素因子。由 $\sum_{s\in j}1/(s-1)\ll1/b$，$H_{ij}\ll Q_N/[b(b-j)]+O_{b,A}(N/L^A)$。末行列直接以边际控制，其余每列至多丢三格。得真实删格质量 $O(Q_N\log(2b)/b)$，独立删格质量 $O(Q_N/b)$，代入全表恒等式即得。主项常数可独立于 $b$，起点 $N_0$ 可依赖 $b$。 [T13 §§1–2](../proofs/T13-edge-and-dilution.md) · [Huang 式 (11)](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf#page=15) |
| “循环”、式 (5) | **成立**的是先 $N\to\infty$、后 $b\to\infty$ 的归一化极限关系。若有固定 $\epsilon>0$ 且逐点 $t\ge(1/2+\epsilon)M_*$，则每个充分细的固定分格均满足 (D)。若无穷多个目标 $t=0$，这些目标上细格缺额比可任意接近 1。原 (D) 量化一个合格的固定 $b$，只保证 $t\ge M_*/4$。把存在一个中心表示与 (D) 写成双向等价是**错误**。 [T13 式 (4)–(5)](../proofs/T13-edge-and-dilution.md) |
| notes/16 (2)–(5)、可行域表 | **成立**。保留格在固定 $b$ 下使 $r,s$ 分离一幂，$x,y>\max(r,s)$，若 $x=y$ 则 $r/s\in[1/2,2]$，最终不可能。两线性式的局部乘积为 $\mathfrak S(Nrs)$。(3) 及独立模型 $80.70\%$ 是**预测**。逐列预算指数 $(1+\alpha+2\beta)/2$，反向交换 $\alpha,\beta$。$(3/8,5/12)$ 得 $53/48,13/12$。在 $b=12$ 用整数比较 $36(t_i+2t_j)$ 与 36，45 格双方向逐项匹配。上端等于 1 为临界，下端等于 1 无正宽可用子盒。58/90 整格有至少一个可用方向，占保留预测质量 $0.7183264493$。只度量单真商投影。没有真四素数盒由此取得下界。 [可行域表](../notes/16-four-variable.md) |
| notes/16 式 (6) | **成立**。素模 $s\asymp S$ 的非主角色均本原，外权 $\ll1/S$。两次乘性大筛及 Cauchy 给 $\sqrt N\,\sqrt{(S^2+R)(S^2+X)}/S$ 乘对数，因两槽系数的平方范数各 $\ll R,X$，$RX\asymp N$。展开根号后除以 $N$ 为 $O(1/S+1/\sqrt R+1/\sqrt X+S/\sqrt N)$ 乘对数。半整数截窗的 Perron 扭曲不增平方范数。各保留列 $S\le N^{1/2-1/(3b)}$ 有幂余量。复合模数带小因子的三替换用 Huang 7.1。去掉商素性或以规定代理代换成立，同时保留两商的 $E_{ij}$ **有缺口**。 [式 (6)–(7)](../notes/16-four-variable.md) |
| 式 (8)、四次矩“差一 log” | **成立，须指明比较对象**。单位中心窗使模 $N$ 的反射就是整数和 $N$。$H_{ij}=\varphi(N)^{-1}\sum_\chi\chi(-1)F_i\overline{F_j}$，且 $\varphi(N)^{-1}\sum\vert F_i\vert ^2=(d_i+o_b(1))H/L$。于是抹去符号的 Cauchy 预算是 $(\sqrt{d_i d_j}+o_b(1))H/L$，与 $Q_Nd_i d_j$ 之比约为 $L/(\mathfrak S(N)\sqrt{d_i d_j})$。在 $N=2^m$ 和固定正宽格上确有一整个对数。逐个二倍盒的稀疏度可以再花对数。实际有符号误差的下界、所有色散方法的极限均未得。 [notes/16 §§3–4](../notes/16-four-variable.md) |
| notes/16 (9)–(11)、Chen 换元 | **成立，限既有界的直接代入**。两个方程相减保留差项 $ss'(y-y')$。强制共用两商只留下对角，共用一商仍须真正的方差估计。K1 命题 6.1 单矩阵类的归一化余项上界含 $m^4\tau(N)m_0^{-1/10+\epsilon}$，推论 6.3 指定直线条件的界含 $m^7$。$m\ge N^{1/6},\,m_0\le N$ 时 $m^7m_0^{-1/10}\ge N^{16/15}$。本不等式成立。实际误差可以小得多。Buchstab 分解需要粗项下界和扣项上界。普通水平给 $D_{\rm sv}\lesssim N^{1/2}/S$，筛商到 $\sqrt{N/S}$ 时参数至多 $(1-2\beta)/(1-\beta)+o(1)<2$，没有线性下筛常数。 [notes/16 §§4–5](../notes/16-four-variable.md) · [K1 §§6–7](https://zenodo.org/records/24915629) |
| T13 证明自己的式 (6)、(7) | **成立**。[依赖预印本: Droll，§10 的具体权] 改权只发生于互补双素边且端点权积变零。整端稀释时 $C'=C-t,U'=U-t,V'=V-t$，半素数行列与 $H_{ij}$ 完整保留。因此 $C'>0$ 时 $D'_b-D_b=t\sum_{\mathcal G_b}A_iB_j/[C(C-t)]$，$M'_*=(U-t)(V-t)/(C-t)$。厚目标段平均给其中至少一目标 $T_{12}=T_{21}\gg Q_N$，故 $M'_*\gg Q_N$。充分细的固定格上稀释 (D) 有无穷多个失败目标。若改为稀释四个因子，两次二维上筛分别给变动素数 $\sum1/p\ll\mathfrak S(N)/L$、每个因子的元组 $\ll Q_N/p$，总变动 $o(Q_N)$。这两种改权作用在不同位置。 [T13 §§3–4](../proofs/T13-edge-and-dilution.md) · [Droll §10](https://zenodo.org/records/24664004) |

**障碍检查。** B1 的绝对 Cauchy 和 B3 的逐角色 GRH 都留下有符号和。B2 的四格假权可保两个素端边际并消去双素边，Droll 的实权还检验了具体投影。B4 把反射改为 $n,n+2$ 时，(7) 须分别减 $C_2(T,A),C_2(A,T)$ 两项，而且失去模 $N$ 的互补正交式。B5、B7 的维数障碍限固定起点线性读出。B6 的抽样比例和 Hardy–Littlewood 预测没有逐点误差。因此上述通过的估计均未解除两端同时为素的逐点要求。[障碍表](../notes/01-landscape.md) · [T11 §5](../notes/14-long-quotient.md) · [T13 的假权检验](../proofs/T13-edge-and-dilution.md)

## 3　时间线的原文量词核对

逐行对应 [notes/15 §1](../notes/15-trajectory.md) 第 52–70 行。表内每条外部数学声明均按 **[依赖预印本: 该行作者与所列版本]** 使用。“Lean 声明”指该版本的声明和作者所列覆盖范围。此次没有重跑外部证明。WZS 在原表日期为 12 月 3 日，因直接用到其常数另列。

| 原行 | 裁决与可引用的范围 |
|---|---|
| 52 · 12-05 Cheng Huang | **有缺口，八带常数泛化错误，工程的 $a=1$ 应用成立。** 1.1 先固定 $Z(\sigma_0), k\ge8,q$，对大偶 $N$ 一致于 $(a(N-a),q)=1$ 的类。两类规定窗，$c_i>1$，指数 $0<\alpha_i<(k-7)/(2k+3)$ 严格递增，或按原文固定比率分隔。通式为 $(\prod_i\log c_i+o(1))M_q(N)$。推论 1.2 的规范八带取 $c_i=2,\lambda_i=8^{i-1}L^{1/500}$。在全局归一化下 $q=1$ 得 $(\log 2)^8$，$q=4,a=1$ 则少一半。6.1 的乘子是与 $N$ 互素、平方自由且 $\omega(a)\le K$，物理窗在固定内部。① $a\le L^A,H\ge N/L^B$ 无条件逐个成立。② $a\le A_N=\exp(L/\log L)$、同样长窗，无条件但除去倒数总重 $O_j(L^{-j})$ 的乘子，每个 $N$ 共用一个例外集。③ Dirichlet GRH 下 $a\le A_N,H\ge N^{1-1/100000}$ 的每个合格乘子。结论分别是 $U,V\ge Q_a/200,C\ll_{c,K}Q_a$。7.1 在固定内格距 $1/2$ 有 $\delta>0$，无条件用①。GRH 用 $H\ge N^{1-\nu},0<\nu\le1/100000,\nu<\delta$。只定价三个替换和。 [原文 1.1、6.1、7.1](https://zenodo.org/records/24861575/files/goldbach-preprint-v1.0.pdf) |
| 53 · 12-05 Yanhao Huang 等、Tinuviel | **成立**。前者的 $H=\lceil N^{697/800}\rceil$、首端开闭窗、平方自由、$P^-\ge N^{9/50}$、$q\equiv3\bmod4,\ 7\le q\le L^B,\ q\nmid N$ 均须同时满足。每一 $q$ 各自计数，二次非剩余因子决定符号，阈值 $N^{.185769}$。后者逐个允许的**正偶移位** $h\le X^{.2501}$，对 $p\in[1.1X,1.9X]$ 给粗搭档计数下界。函数域稿是另一论域。 [短窗定理 1](https://zenodo.org/records/24854295) · [移动粗搭档](https://zenodo.org/records/24861260) · [函数域](https://zenodo.org/records/24860219) |
| 54 · 12-05 K2/K3 v1、Wang | **有缺口，K2 版本须补正**。K2 v1 定理 1.1 只给固定 $a=\pm1$ 的速率，1.2 给奇模上的 $a=-2$ 无速率。作者明说未覆盖一般固定类。同时 v1 的 1.5、1.6 已在零自由前件下给 $a=N\bmod d$ 的几乎全模数结论，1.7–1.8 已有因子分布后果。K3 v1 的逐点正阶门槛确为先固定 $j\ge114$，保留零自由前件。Wang 首提交的较小指数为框架。OpenAI 当天的合并属另一题。 [K2 v1](https://zenodo.org/records/24866937) · [K3 v1](https://zenodo.org/records/24867496) · [Wang 首提交](https://github.com/wangyafu/goldbach-endpoint-29-225/commit/1e6f2ef) · [OpenAI 合并](https://github.com/openai/math/commit/231fff3d8465) |
| 55 · 12-05 Liu、Tinuviel、Neves | **错误**在 Neves 的省略。原引理 3.1、定理 4.1 取 $n\ge4,\ q>p_n$ 为素。由无小因子及 $p_{n+1}\le\lvert p_n\#-q\rvert<p_{n+1}^2$ 才能判素。按时间线字面，$p_n=5,P=30,q=2$ 给 $7\le28<49$，而 28 合数。**成立**的是 Liu 团队在规定周内的平台计分 7 个证明、4 次分解。四块簇稿在指定移动元组、有限积分证书的层次取 $<3.983336$，解析筛另有前件与推导。 [Neves 定理 4.1](https://zenodo.org/records/24864536) · [团队记录](https://zenodo.org/records/24873038) · [四块簇原件](https://zenodo.org/records/24875011) |
| 56 · 12-06 K2 v2 | **成立，须与 v1 区分**。在 $Z(\beta_0)$ 下，对每个大整数、$0<\epsilon<1/2,\ 1\le D\le N^{1-\epsilon}$，1.6(a) 的例外在 $(D,2D]$ 内与 $N$ 互素的模数中，数量 $O_A(DL^{-A})$。(b) 可取该档任意单位模数子集，对每模偏差取绝对值后求和，右端含其倒 $\varphi$ 和及 $N/L^A$。所数是普通素数。1.11(b) 先固定 $k\ge2$，(c) 的无条件族有 $\operatorname{rad}(N)\le L^A$。1.8 的正比例对 $0<\delta\le1/2$ 的 $m\le N^\delta$，不能指定 $m=1$。另稿正加性除数需 $2\le k\le l$，通常有零自由前件，$k=2$ 有无条件版。 [K2 v2](https://zenodo.org/records/24891561) · [正加性除数](https://zenodo.org/records/24891649) |
| 57 · 12-06 Lin | **成立，仿射范围及权须写全**。在 $Z(7/8)$ 下，对两种奇偶的 $N$ 都有纯 $\lambda\lambda,\mu\mu,\lambda\mu$ 界，仿射项特指固定整数 $a\ge1$ 的 $\lambda(n)\lambda(N-an)$。定理 2 原式是素数**无权**和 $O_\epsilon(NL^{-3/2+\epsilon})$。全区间换成 $\Lambda$ 时用 $\sum_{p<N}\log(N/p)\ll N/L$ 并删高次幂，才有表中归一化。另一稿无条件，固定差 $+1$，每个素模可自选避开 $0,-1$ 的类后取绝对和。PD 稿还需固定零自由区域及所列 Aquila 的四项输入。 [定量反射](https://zenodo.org/records/24868587) · [纯二点 BV](https://zenodo.org/records/24868581) · [PD 前件](https://zenodo.org/records/24868569) |
| 58 · 12-06 Akeno v2、Yu | **成立**。Akeno 固定 $0<\vartheta<1/6$、权和对数精度，对几乎所有目标作模数绝对误差和，所选类需 $(d,\ell(N-\ell))=1$。代 $\ell=N\bmod d,\ d>1$ 不合格。本审查只用 $d=1$。Yu 给普通／Liouville 除数检验的人工非负权，可删真素质量。每个给定对数精度可选相应 $B$，逐个目标与密度一族的水平不同。 [Akeno 1.1](https://arxiv.org/pdf/2606.29559v2#page=3) · [Yu](https://zenodo.org/records/24908337) |
| 59 · 12-06 K–C、Lin、Cong、平台 | **成立，三点 Chowla 只可读作充分归约**。小根基版先固定根基的对数幂和 $k\ge8$，对乘子族加权求和。可取八个不同标记。Lin 是对固定奇 $k\ge3$、固定互异移位组、长度 $R\ge R_0$ 的任意对数尺度窗口作绝对值平均。证明 $\inf_{\mathcal S}\alpha_3(\mathcal S)=0$ 足以推出真实连续三点 Chowla。原文“当且仅当”涉及抽象反模型。Cong 的三个例外限 $p\le1000,4\le N\le10^8$。16 个平台提交是建议性检查记录。 [小根基](https://zenodo.org/records/24891695) · [坏尺度](https://zenodo.org/records/24868579) · [三点归约](https://zenodo.org/records/24868591) · [有限例外](https://zenodo.org/records/24886884) · [提交记录](https://zenodo.org/records/24897875) |
| 60 · 12-07 Y. Wang | **成立**。$t=3087/25000$，全局 $E(X)\le D X^tL_*^C$，少和、少差两集合都取偶 $n\in[X,2X]$，后者有 $X<p\le2X<q\le4X$。遗传能量的分母为 $X^tL_*^{C+11k}$，量化每个非空少和子集及原 (1.6) 范围内的正整数 $k$。$29/225$ 有带对数的端到端 Lean。新端点有纸面的解析定理和有理证书。 [定理 1.1–1.2](https://hexagonmath.org/2612.00686v1) · [冻结代码](https://github.com/wangyafu/goldbach-endpoint-29-225/tree/0072732) |
| 61 · 12-07 K1/K3 v4 与两伴随稿 | **主体成立，七带量词有缺口，一处开端点与原文不符**。K1 1.20(i) 在 $Z(\beta_0)$ 下沿用 1.3 的构造，先定参数再选 $B$，第 $i$ 带为 $(L^{7^{i-1}B},L^{2\cdot7^{i-1}B}]$ 且去 $p\mid N$。$(\log p)(\log q)$ 加权渐近对整族 $a$，不能预指定任意七带或一个 $a$。另款有几乎所有乘子。记 $H_j(N)=\mathfrak S(N)N(\log\log N)^{j-1}/[(j-1)!\log^2N]$。K3 对每固定 $j\ge8$、每个充分大偶 $N$ 给拆成 $j$ 个不同因子的正比例 $c_jH_j$，保留 $Z(\beta_0)$。1.16 无零点前件，先固定 $j\ge2,A$，$H\ge(\log X)^{8B}$ 并选允许的辅助截点。$\log\log H\sim\log\log X$ 时每个这样的窗内除 $O_A(H/\log^A X)$ 个偶数得全主项。v4 合并标记事件后的半数／指数逼近门槛 50、60 有原文支持。单独优化的 55、68 属另一常数。固定差伴随稿给无穷多个素数 $p$ 的 $p+2$ 表示。大因子伴随稿 1.1 原文 $N^{1/w}\le p_1\le N^{1/w_0}$，下端闭。$5.59\le w_0<w\le7.48$，端点系数 $>0.053$。如要改成开下端，等号只涉一个 $p_1$，代价 $O(N^{1-1/w})$ 可另扣。 [K1 1.3、1.20](https://zenodo.org/records/24915629) · [K3 v4](https://zenodo.org/records/24925633) · [固定差](https://zenodo.org/records/24925514) · [大因子 1.1](https://zenodo.org/records/24956994) |
| 62 · 12-07 K–C、Shi、Lin | **成立，等差列须补论域**。弱零自由半平面给全局无表示例外 $O(X^{3/10})$。双侧偏差在 GRH 下取 **位于 $[X,2X]$** 的任意 $m$ 项等差列，计其偶数，$0<u\le1$，$R$ 取双对数权。Shi 的有向积分正余量有指定类比较 R5 前件才转成算术结论。Lin 的进展结果使用相容互素类及相应的 GRH。 [弱半平面](https://zenodo.org/records/24932714) · [等差列定理](https://zenodo.org/records/24943007) · [Shi 5.2](https://hexagonmath.org/pdf/2612.00670v1) · [Lin](https://zenodo.org/records/24950254) |
| 63 · 12-08 两个 CK 库 | **纯项成立，混合项有缺口**。全整数的两个冻结纯声明给 $o(N)$，母库两次合并依次为 03:41:38 UTC（Liouville）、04:52:04 UTC（Möbius）。定量 $O_\epsilon(NL^{-1+\epsilon})$ 的冻结版取偶目标。引用的混合定理有显式的 $\mathrm{Even}\,N$ 前件，结论是素数无权和 $o(\pi(N))$。若沿用行首“每个整数”即误引。Lin 有两种奇偶的纸面声明，需要独立署名。Visio 的提交不能代替另一库的声明。 [Liouville 合并](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/3eeabcce2a9e) · [Möbius 合并](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/a24c018717fd) · [纯项论文及源码](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/9736cebf6427/paper/main.tex) · [混合声明末行](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626) · [Visio](https://github.com/Visio-Vanitas/goldbach-chowla/commit/963361c85a99) |
| 64 · 12-08 Taylor | **成立**。对每个充分大偶数，$N/4<p\le N/2,\ \Omega(N-p)=27$ 按重数计。机器声明使用 QRH、de la Vallée Poussin 型 Möbius 控制与 $\psi$ 版 BV。八标记给 9 的版本属纸稿。均不能指定 $N^{1/4}$ 粗支撑。 [原件](https://zenodo.org/records/24985231) · [v1.0.0](https://github.com/batchatco/omega27-lean/tree/v1.0.0) |
| 65 · 12-08 Bansemer–Breyer、Lin | **有缺口**。进展定理 1.6 明列固定 $h\ne0$、T1$(h)$ **和** $\mu$ 的 BV (4.5)，$0<\epsilon\le1/5,A>0$。绝对值中的素数为 $h<p\le y,p\equiv h\bmod d$，坏集独立于 $y$，$d\le Q$ 内至多 $O_A(Q/\log^A Q)$，好单位模数须 $y\ge d^{1/(1-\epsilon)}$。前一篇部分声明另取带权 T1*。Lin 的多对数单位类 PD 与有符号推广保留各自前件。$.473,.499,.5$ 的奇阶界另假设普通仿射二点消去。 [进展 1.6](https://zenodo.org/records/24986379) · [带权 T1*](https://zenodo.org/records/24986033) · [Lin 的 PD](https://zenodo.org/records/24950480) · [奇阶界](https://zenodo.org/records/24950350) |
| 66 · 12-08 Lai、Zeng | **成立，限有前件的声称**。Lai 4.1 指充分大偶数且要 GRH 与 LPCD。Zeng 的蕴含把 A0–A5 一同放在前件，A3 是至 $4\cdot10^{18}$ 的有限验证，A4 是超过验证界的逐点要求。应用 A5 时须处理它同时要求的两个条件。原文字面取 $\phi\in C_c^\infty(0,1)$ 和 $\phi>0$ 遍及 $(0,1)$，紧支撑与后句不相容。若要实例化必须澄清权的定义。 [Lai 4.1](https://zenodo.org/records/24982641) · [Zeng 假设 2.6、定理 4.1](https://zenodo.org/records/24983810) |
| 67 · 12-06、08 Farland | **成立**。固定非零偶差，Fejér 和是归一化奇异级数减 1 的和，分开 $h=0,\pm k$，再乘 $\mathfrak S(k)$ 才是 $-\tfrac12\log^2 H$ 的归一化。$3\mid k$ 的退化平移另贡献一阶对数，两个不同固定间距时无二阶对数。没有由此对真实素数相关作逐点定价。 [原文](https://zenodo.org/records/24962315) · [形式化清单](https://zenodo.org/records/24885916) |
| 68 · 12-08 Pingyao Wang | **时间线的诊断成立，原稿这次套用错误**。1.9 确声称全域 $\Lambda*\Lambda=\mathfrak S(N)N+o(N)$。1.2 可取 $U_{\rm BV}=\sqrt N/L^B$，应用却取 $N^{3/4}/L^2$。按备注所给更宽的尺度计算对数比，仍为 $(1/4-(\log\log N)^{-B})L-2\log L\to+\infty$。这是对照输入范围即可定位的断点，不否定 Goldbach 本身。 [原稿 1.2、1.3、1.9](https://zenodo.org/records/24961516) |
| 69 · 12-09 Linnik、CK、Shoal、Merdy、B22 | **成立**。Linnik 对充分大偶数且仍需普通 EH。三个指数 $1\le\nu_i\le\ell(N)$，另有两个素数。CK 的 07:14 UTC 是论文对齐。Shoal 将平均 S 归约至未证的截断高乘积估计。Merdy 固定 $1<u<2,\ H=\lfloor z^u\rfloor$ 的小尾成立，方差律再用早先带权奇异级数主项。B22 的 $O(N^{125/128})$ 只为删项成本。 [Linnik 冻结库](https://github.com/Goldbach-Proofs/linnik-goldbach-k3-grh-eh/tree/04513a44dc84c4d52c2bd1334d27a481a6f7c765) · [CK 对齐提交](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/commit/9736cebf6427) · [Shoal 冻结说明](https://shoal.club/shoal/goldbach-spectral-bridge/blob/838183f3cba42626e5020c6150fd69e42a1d0f59/README.md) · [B22](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/164fbebb491b/research/ROADMAP.md) · [Merdy](https://zenodo.org/records/24989420) |
| 70 · 12-09 Gou、K3 母库 | **成立**。Gou 的 $O_\epsilon(N^{1-\omega+\epsilon})$ 要 GRH 和 $\mathrm{RC}(\omega),0<\omega\le1/2$。K3 为 $Z(\beta_0)\Rightarrow\forall j\ge8\ \exists c_j>0,N_0(j)\ \forall N\ge N_0(j)$ 偶，平方自由恰 $j$ 因子的计数 $\ge c_jH_j$。机器声明没有给统一 $c$、显式值、随 $N$ 变的 $j$ 或最小因子下界。09:19 的子题是另一次合并。 [Gou 源码](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7da8dfd8626a/lean/Conjectures/Goldbach/GouRatiosPointwiseContinuation.lean#L24-L36) · [K3 声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetLowerJ8.lean#L224-L243) · [同日子题](https://github.com/CGandGameEngineLearner/goldbach-proofs/commit/f61eac0f0356) |
| 45 · 12-03 WZS，专项 | **成立**。1.1 对全体充分大偶数给两条各自的下极限，$D_{1,2}/H_N>1.98819$、$D_b/H_N>1/400000$ 具有严格渐近余量，$H_N=C(N)N/L^2$。第二款为 $r=1$ 或素 $r\le q^{.745928}$。两者都允许没有素数补数。可用于 T11 的是正乘积盒 **4.1**。中心 $0.49927925$ 的推导见 §2.1。 [WZS 1.1、4.1](https://arxiv.org/html/2612.04863v1) |

## 4　总图逐行对账

行号取自 [notes/00-status.md](../notes/00-status.md)。表头、空行和 Markdown 分隔行没有数学命题。

| 行 | 裁决 | 与底层材料的对照 |
|---|---|---|
| 1、3 · 日期、轮数、总判 | **成立／有缺口** | 日志确有第 1–13 轮，工程尚未给出 Goldbach 证明。轮次和任务编号分别统计。13 个 T 加 R1–R3 为 16 个，计入本次 R4 才得到“十七个任务”，此外还有 E1–E3。六入口共指同一最终目标。若称同一精确未证命题，错误。 [轮次日志](../notes/log.md) · [任务目录](.) |
| 5 · 六种等价／近等价 | **错误** | 六行混有恒等变换、量化余量、充分准则与类比。逐对关系见 §5。 |
| 8 · 能量 | **恒等式成立，独立判据有缺口** | P2 对任意单位支撑的 $a$ 成立。要从“$>0$”读出双素，须指定真素数权。若取原 M4 的 $\Lambda w$，素数幂也会触发正性。偶奇能量相减恰能读出反射，P2 素数权的总能量与门槛之比约为 $(\varphi(N)/N)L$，在二的幂上才是固定常数倍的一整个对数。 [P2](../proofs/P2-energy-parity.md) |
| 9 · 零点对 | **成立** | 固定对称非负光滑 $w\ne0$ 及固定正余量 $\epsilon$。M4 给充分性和无表示时的必要误差带。M5 算对角项。留下的是能过门槛的非对角单侧界。 [M4](../proofs/M4-zero-pair-criterion.md) · [M5](../proofs/M5-offdiagonal.md) |
| 10 · 混合水平 | **充分性成立，现状表述错误** | (8) 要每个单位平方自由 $q$ 各自取最大前缀，再绝对累加，$\exists\beta>1/2$。工程组装至 $\exp(L^\kappa)$、$\kappa<1/2$ 只给 $o(N)$。到 $N^{1-\delta}$ 每个倍增档已有较弱的 $O_{\delta,\epsilon}(NL^{-1/2+\epsilon})$。两者均未达到 (8) 的 $o(N/L)$，甚至当前界对固定 $q=3$ 也不足。“现有只到……”把范围与精度混在一起。 [notes/08 §§1–3](../notes/08-mixed-level.md) |
| 11 · 长除数 | **成立，须指名对象** | $O_A((\log\log N)^2)$ 是所留三元组绝对质量相对 $\mathfrak S(N)N$ 的上界。非粗部分用原号，精度与筛限联动。单侧余量有缺口。 [定位证明](../proofs/T11-rough-localization.md) |
| 12 · 奇质量 | **错误** | 两个筛限、两种严格性、两种失败集见 §§1–2。(W) 的“几乎所有”成立。“仅 16、20、44”只适用于列明的 16,400 个样本。 [T11 判据](../proofs/T11-one-pair.md) · [复算](../experiments/R4-check/RESULTS.md) |
| 13 · 半素数协方差 | **错误** | 删除“即”。原始协方差严格门槛检测 $t>0$，分格半数门槛推出 $t\gg Q_N$。(D) 的循环要写成与定量中心表示的关系。放开一个商可估的是单边投影或指定代理。真实边际的比较和双真商仍缺。 [T12](../proofs/T12-semiprime-covariance.md) · [T13](../proofs/T13-edge-and-dilution.md) |
| 14 · “读出与运算律都已造出” | **有缺口** | T10 的循环置换可沿 $n\mapsto n+9,\ v\mapsto v-9$ 更新，迹读的是 $1_{9\nmid v}\mu(v/3^{v_3(v)})$。素幂链置换的符号才精确读 $\lambda$。必须区分反射定义、逐项更新和带素数权可估的长迹。 [notes/11](../notes/11-missing-definition.md) · [notes/13](../notes/13-cofactor-sign-object.md) |
| 16、17 · 已审范围、P2/M4 | **成立，限已审子命题** | P2 的恒等式、M4 的渐近式和两条推论、按零点索引的精确对角与 $\Delta_D$ 均有底稿。无逐点非对角正性结论。标题的“已审”不能给后续猜想或数值赋予定理等级。 [R1](R1-report.md) · [M5](../proofs/M5-offdiagonal.md) |
| 18 · Huang–Li 充分链 | **成立** | 普通 BV、逐点混合终点及 (8) 三项并用。普通侧截点取 $1-\beta<\theta<1/2$，三角端点 $n<N-Dq$，得每个大偶数的全区间渐近。§5 另说明取区间投影时用到的最大前缀。 [R2 §1](R2-report.md) · [notes/08 §3](../notes/08-mixed-level.md) |
| 19 · 可分解权与 K2 | **成立，限此套输入** | 普通侧实际大素模数系数为 $\log p$，不能直接套所引良好可分解权估计。K2 容许的坏模数可付费，现有好模数误差在该权下仍过大。这只限制该套加总上界。 [notes/08 §§5–6](../notes/08-mixed-level.md) |
| 20 · 稀释式 (9) | **成立** | Droll 的具体 $g=w_N-\Lambda_1$ 支撑在互补双素端点，$\mu(N-n)g(n)=-g(n)$。换首端的逐列检验仍通过。补数侧的真除数恒等式给 $w_N*\Lambda$。$w_N*w_N$ 为零不反驳这个结论。 [notes/08 §4](../notes/08-mixed-level.md) |
| 21 · T10、B7 | **成立** | 迹恒等式、$\lambda$ 的置换符号成立。取旧截点 $U=N^{2/5}$ 的短除数界为 $O_\epsilon(N^{9/10+\epsilon})$。B7 须固定起点和进展，在同质线性推进、线性读出、全连续位置平方误差条件下使用。任意移动窗版本已有反例。 [T10](../proofs/T10-cofactor.md) · [R3](R3-report.md) |
| 22 · T7 | **成立，限已给证书** | $Q=12$、指定 C1–C8、$N=98,512$ 的可行零权排除覆盖这些输入的普适正性，不能决定“所有充分大的 $N$”或加约束后的可行性。 [T7 §3](../notes/10-tool-by-duality.md) |
| 23、24 · 实验及待审清单 | **成立，限原快照** | E1 是到 $10^8$ 的分层统计。(W)、(D) 另有有限样本。第 24 行是 R4 之前的状态，升级只能落实到本报告逐条通过的命题。 [E1 回执](E1-receipt.md) · [实验复核](../experiments/R4-check/RESULTS.md) |
| 26、27 · 零点、Chebyshev、ABC、水平、例外集 | **局部判断成立，路线不可能性有缺口** | 零点充分条件仍可研究。Chebyshev/RH 的这套上界无法给每目标下界。[用 ABC] 的本次用法只限制相应高幂/小根基构型，不能把 ABC 自身的适用范围说成“只约束强幂数”。分布水平 $>1/2$ 的现成定理与所需权不兼容。遗传能量的单例下界被对角吸收。 [Chebyshev](../notes/05-chebyshev-pairs.md) · [ABC](../notes/07-abc-leverage.md) · [例外集](../notes/09-exception-structure.md) |
| 28 · 零权、定义、Chen、四变量和格误差 | **前三项限域成立，末项字面错误** | 零权和 B7 的量词同第 21–22 行。(D) 涉及定量中心缺额，仍是可用作猜想的充分条件。四次矩差一对数限于指定绝对预算。K1 的**误差上界表达式**代入后 $\ge N^{16/15}$，没有实误差下界。 [notes/16 §§3–4](../notes/16-four-variable.md) |
| 30、31 · CK、Lin、K1/K2/K3 | **加限定后成立** | 纯全整数与混合偶目标的 Lean 范围不同。Lin 须固定 $0<\alpha<1/2$。K1 七因子是在指定乘子族上求和。K2 的 $\tau_3$ 是定理 1.11 取 $k=3$。两者及 K3 的一般目标版本都带原零自由前件。K3 对每个**先固定**的 $j\ge8$ 是相对 $H_j$ 的正比例。如 $N=2^m$，$H_j/\pi(N)\asymp_j(\log\log N)^{j-1}/\log N\to0$。直接把“正比例”理解成所有素数的比例错误。 [K1](https://zenodo.org/records/24915629) · [K2](https://zenodo.org/records/24891561) · [K3](https://zenodo.org/records/24925633) |
| 32 · Huang、WZS、新指数、三周 | **前三项补限定后成立，概括错误** | Huang 的粗 Chen 给两条分别的边际。WZS 原件给的是盒上界，$B_3/M$ 的上极限是 T11 特化。$3087/25000$ 是 Y. Wang 在其解析输入下的例外集指数，保留对数因子。三周“增量为零”可落实到 notes/15 §3.2 的同口径混合指数/粗度/模数水平。纯 $\mu\mu,\lambda\lambda$ 的速率和前件、固定幂上的单端边际都发生变化。 [轨迹 §3.2](../notes/15-trajectory.md) · [WZS](https://arxiv.org/html/2612.04863v1#S4) |
| 34、35 · 概率与“等价地” | **错误** | T11 是两年证明率 $0.5\%$。T12 四周总事件 $0.10\%$，三条整链分别 $0.045\%,0.030\%,0.010\%$。T13 给 (D) 的真值信念 $98\%$，四周指定路线的证明率 $0.05\%$。$\chi(-1)$ 标特征奇偶，$\lambda(v)$ 标整数因子奇偶，没有逐项等价式。带符号正交式精确读取互补相关。需要抽小因子的是特定 CK 方法。 [T11 末段](../notes/14-long-quotient.md) · [T12 预测](../notes/15-trajectory.md) · [T13 评估](../notes/16-four-variable.md) |
| 36 · “必须找到” | **有缺口，方法判断** | 真素数对数本身已是非负整数，P2 也已有能读取它的有符号形式。缺少从独立输入得出的逐目标下界。没有证明所有未来路线都必须构造另一种非负量或刚性量。 |

## 5　六种写法的逐对逻辑关系图

总图没有规定能量行的 $a$，长除数行容许多种“余量”，奇质量行又放了两种条件。为使每条箭头可检验，以下采用底稿各自的窗、量词和筛限。所有渐近命题都量化**每个充分大的偶数**，所有正余量常数均与 $N$ 无关。

| 记号 | 本图中精确的命题 |
|---|---|
| $E$ 能量 | P2 取 $a=1_{I\cap\mathbb P}1_{(n,N)=1}$，要求带 $\chi(-1)$ 的能量和 $>0$。此时能量和 $=\varphi(N)t$。 |
| $Z$ 零点 | 对 M4 **预先固定**的 $w$，存在 $\epsilon>0$，有 $Z_w(N)\ge-I_w^2+\epsilon$。 |
| $B$ 混合水平 | notes/08 (8)，即存在固定 $\beta>1/2$，每目标 $\sum_{q\le N^\beta,(q,N)=1}\mu^2(q)\max_{y<N}\lvert\Delta_q(y)\rvert=o(N/L)$。配合项目已有普通 BV、GRH 与局部混合 CK。 |
| $L_0$ 长除数 | 在 notes/14 §3 的宽窗 $J_0$ 上，存在 $0<\eta<1/4$，用定位定理为该误差选取的固定 $\gamma(\eta)$，有 $H_{N^\gamma}(J_0)\le(1-2\eta)\mathfrak S(N)\#J_0$。 |
| $W$ 立方根 | $z_*=(N/4)^{1/3}$，$r_I>C(T,T)$。 |
| $D$ 协方差分格 | 存在预选的合格固定 $b$，$D_b\le M_*/2$，合格指 $D_b^{\rm out}\le M_*/4$ 对全部充分大目标成立。 |

单元格以**行命题在左、列命题在右**。例如 $Z,B$ 格的 ⇐ 表示 $B\Rightarrow Z$。“仅类比”表示这些原命题间没有由已审材料建立的任一方向，属于证明状态，不能用来宣称逻辑独立。换权或换窗引出的附加箭头列在矩阵下。

| 行 ＼ 列 | $Z$ | $B$ | $L_0$ | $W$ | $D$ |
|---|---|---|---|---|---|
| $E$ | ⇐ | ⇐ | 仅类比 | 仅类比 | ⇐ |
| $Z$ | — | ⇐ | ⇒ | ⇒ | 仅类比 |
| $B$ | — | — | ⇒ | ⇒ | 仅类比 |
| $L_0$ | — | — | — | 仅类比 | ⇐ |
| $W$ | — | — | — | — | ⇐ |

令 $P_I$ 表示存在固定 $c>0$ 使 $r_I\ge cQ_N$，$O$ 表示四次根半数条件。下图实线均是已审输入下的蕴含。看不到的逆向不能据图添加。

~~~mermaid
flowchart TD
    B["B · 混合水平 (8)"] --> HL["所有固定中心子窗的 HL 渐近"]
    HL --> Z["Z · 固定权零点余量"]
    HL --> O["O · 四次根奇质量至少一半"]
    Z --> PI["中心有正比例真素数对"]
    O --> PI
    D["D · 合格固定分格的半数缺额"] --> PI
    PI --> W["W · 立方根证书"]
    PI --> E["E · 真素数单位能量为正"]
    PI --> L0["宽窗长除数有相对余量"]
    E <-->|精确等价| K["原始 K₂₂ 大于 −M*"]
    E --> G["大偶数 Goldbach"]
    W --> G
    L0 --> G
~~~

**箭头的依据及未能逆推的位置**

- 要把 $B$ 的 HL 渐近局部化到每个固定中心子区间 $J$，可用普通侧 (P2) 针对共同区间。取 $1-\beta<\theta<1/2$ 做三角截断，并在移动端点与 $J$ 交截。分部求和每个 $q$ 的代价 $\ll L E_q$，中心化均值由局部 $\max_y\vert F_N(y)\vert \ll_\epsilon NL^{-1/2+\epsilon}$ 控制。得到局部双对数权主项 $\mathfrak S(N)\#J+o(\mathfrak S(N)N)$，对固定 BV 光滑权亦可部分求和。故 $G_w=(c_w+o(1))\mathfrak S(N)$，用 $(\varphi(N)/N)\mathfrak S(N)\ge C_2>0$ 得 $Z$。全 $I$ 上 $B_1\sim M$，故也有 $O$。这个局部化用到了前缀，单独知道全区间一个渐近值不能作这步推理。[notes/08 (8)](../notes/08-mixed-level.md) · [T11 投影](../proofs/T11-projections.md) · [M4 定理 A](../proofs/M4-zero-pair-criterion.md)
- 由 M4 可得 $Z\Rightarrow P_I$。其下界为 $(\varphi(N)/N)G_w\ge\epsilon/2$，高次幂贡献 $o(1)$，每个真表示权至多 $L^2/N$，且 $(\varphi/N)\mathfrak S(N)<1$。$O\Rightarrow P_I$ 用 WZS 的严格半数余量。$D\Rightarrow P_I$ 用 $t\ge M_*/4$。正比例中心表示同时压过 (W3) 和单个素数对角，并给宽窗正比例。由 (P1)(P2) 与任意小的定位误差，这个宽窗下界推出 $L_0$。反过来，$J_0$ 两端的对数都一致为 $(1+o(1))L$，所以 $L_0$ **⇔** $r_{J_0}\gg\mathfrak S(N)N/L^2$。这个下界的质量可以落在 $I$ 外。 [M4](../proofs/M4-zero-pair-criterion.md) · [T11 粗层](../proofs/T11-rough-localization.md) · [T12](../proofs/T12-semiprime-covariance.md)
- 精确的 **⇔** 有 $E\iff t>0\iff K_{22}>-M_*$ 及 $W\iff r_I>C(T,T)$。若把能量判据修为含对角的 $E^+\iff r_I>0$，则 $W\Rightarrow E^+$，逆向在 $N=20$ 失败。原来的 $W$ 允许只靠对角，例如 $N=6$，$E$ 为假。反向如 $N=20$，$E$ 为真而 $W$ 不过。若另知 $N/2$ 合数，则该目标有 $W\Rightarrow E$。若把 $a$ 改回 M4 的 $\Lambda w$，能量严格为正仅检测权支撑内的素数**幂**配对，例如 $N=16$ 的 $7+9$ 可取对称 $w$ 在两处为正。窄 $w$ 也可漏掉中心其他位置。对于这条字面版本 $E_{\Lambda,w}$，$Z,B$ 都推出它，与 $L_0,W,D$ 均没有由当前材料建立的双向或单向蕴含。$Z$ 的固定正余量足以删掉幂污染。 [P2](../proofs/P2-energy-parity.md) · [实验记录](../experiments/R4-check/RESULTS.md)
- $D$ 的下界不能定位到任意预先指定的光滑窗，$Z$ 的固定小余量也没有给出 $t/M_*$ 的半数控制。即使 $B$ 给 $t\sim Q_N$，现有边际估计也只给 $M_*\asymp Q_N$。要走 $B\Rightarrow D$ 还需足够强的常数或 $D_b$ 的直接估计。一个表示或 (W) 的一单位胜差更无法结算半数缺额。§2.2 的整数列联表显示了仅靠边际的限制。 [T12 §2](../proofs/T12-semiprime-covariance.md) · [T13 式 (4)–(5)](../proofs/T13-edge-and-dilution.md)
- 若把长除数条件换到**同一个 $I$**，并明确相对余量覆盖定位误差，如 $H_{N^\gamma}(I)\le\mathfrak S(N)H-2\eta\mathfrak S(N)N$，则存在此类固定 $\eta$ 的断言 **⇔** $P_I$。此版本推出 $W,E$，且由 $Z,D,O$ 推出。它与 $L_0$ 用的窗不同。若只在未定位的 $H_D(I)$ 留 $N/L^b$ 的余量，则只保证 $\gg N/L^{b+2}$ 对，任意固定 $b$ 都可保存在，取例如 $0<b<3$ 可由 (W3) 保证 (W)。相对余量、对数余量、一单位不能互换。 [notes/14 §§3、5](../notes/14-long-quotient.md)
- 固定 $w$ 后，M4 给出 $Z_w$ 带固定正余量 **⇔** 在该 $w(p/N)w((N-p)/N)$ 下中心真素数对加权个数 $\gg_w Q_N$。这用到对数在 $I$ 可比、素数幂可删及 $\mathfrak S(N)\varphi(N)/N\asymp1$。若将命题改为“**存在**一个与 $N$ 无关的这样的 $w$”，则它 **⇔** $P_I$。逆向可按 $P_I$ 的下界常数先定很薄的两个边条，普通二元上筛给每条宽 $\delta N$ 的成本 $O(\mathfrak S(N)\delta N/L^2)$，取固定平滑权在余下部分为 1 即可。因此换成存在权时 $D,O$ 确实都能推出零点条件。 [M4 定理 A](../proofs/M4-zero-pair-criterion.md) · [区间上筛](../proofs/T11-projections.md)
- 若以 $O$ 代总图第五行，其与其余五行的关系是 $B\Rightarrow O,\ O\Rightarrow E,\ O\Rightarrow L_0$，与 $Z,D$ 均仅类比。另有 $O\Rightarrow W$。若以原始 $K_{22}>-M_*$ 代第六行，其关系逐项与 $E$ 相同。以上各个存在或充分条件都可以推出普通大偶数 Goldbach。普通存在命题不指定在 $I$ 内、是否非对角或有多少对。

## 6　验收分级与复算

### 可升级

| 子命题 | 建议分级 | 验收边界 |
|---|---|---|
| T11 (7)/(W1)、T12 (1) 与全表缺额恒等式 | **成立 · 本工程已复核的有限等式** | 保留各自的窗、单位条件、重因子及对角约定。Huang 已有协方差表达式。 |
| T11 共同区间投影、带符号粗层定位、$H_z^{\rm abs}$ 的平方对数界与固定比例误差版 | **成立 · 工程 RH/GRH 下的推论** | 依 §2.1 的 $D,z,A,\eta,\gamma$ 顺序使用。 |
| T11 (W2)(W3) 与 (W) 的充分性 | **成立 · 上筛界用 GRH，存在蕴含无条件** | 三素因子盒限立方根筛限。 |
| 四次根 $B_3/M$ 的上界、半数条件的充分性 | **成立 · 经典 $4J$，较强常数 [依赖预印本: Wang–Zhu–Song 4.1]** | $KJ/2<0.49927925$ 为上极限估计。保留正乘积盒、盒误差总和及 $C(N)=\mathfrak S(N)/2$。 |
| 次幂 $O_y$ 渐近。(W) 的密度一版本 | **成立 · [依赖预印本: Lin 1.3、Akeno 1.1，分别使用]** | Lin 固定 $\alpha<1/2$ 且 $\alpha>0$。更小的幂次例外集限宽窗、另依赖 Droll 或 Wang。 |
| T12 的 (D) ⇒ (W) ⇒ Goldbach，固定格目标平均 | **成立 · [依赖预印本: Cheng Huang 6.1、7.1、§7.1]** | 平均无绝对值。两条蕴含对所有充分大的偶数。 |
| T13 删格两侧界、依次极限、整端与四因子稀释比较 | **成立 · [依赖预印本: Cheng Huang、Droll]** | 先定 $b$，整端稀释重算分母。单商大筛 (6)、可行域表与 (11) 的算式亦成立。 |
| 16,400 个 W 目标、144 张 D 表、盒分类及常数夹逼 | **成立 · 有限计算，常数夹逼另有有理证明** | 可分别重现每个整数计数、列联格、边界分类和有理上下界。 [实验报告](../experiments/R4-check/RESULTS.md) |

### 须降级

| 说法 | 裁决 | 可保留的结论 |
|---|---|---|
| 六种写法等价。三条路线是同一标量 | **错误** | §5 的 15 对方向。同一反射和不同投影。 |
| $K_{22}>-M_*$ 即 (D)，或中心有一对即 (D) | **错误** | 原始门槛精确等价于 $t>0$。细格的真实门槛跟踪 $t/M_*$。 |
| 四次根半数即立方根 (W)，两者只在 16、20、44 失败 | **错误** | 半数渐近充分，两个有限失败集不同。“仅”须附样本。 |
| 粗层绝对界已经定号。T12 目标平均、Huang 三替换或 58 个可行格已经证出逐点真交叠 | **有缺口** | 定号需要指定 $N$ 上的一侧预算，定价真实边际和双商误差。 |
| K1 直接给出实际误差下界 $N^{16/15}$。一切四次矩方法必损一 log | **错误** | 原有误差上界失效。指定绝对 Cauchy 预算在固定宽格及有界奇异级数族上损一 log。 |
| 时间线遗漏条件、全称零进展、统一概率或方法必要性 | **错误／有缺口** | 依 §§3–4 明列源版本、零自由条件、模数与目标两种例外、不同事件及期限。 |
| 对每个大偶数的 (W)、(D)、四次根半数、(8)、粗层或零点的逐点固定余量 | **有缺口 · 保留猜想** | 已审推导提供条件间的蕴含、有限数据和某些平均结论。 |

复算目录内保存源程序、原始 JSON、参数和抽查结果。数据集最大 $N$ 为 $10^7$。第 2 节的充分性与渐近判断均取自相应推导。[数值结果](../experiments/R4-check/RESULTS.md) · [复算程序](../experiments/R4-check/check.py) · [原始输出](../experiments/R4-check/results.json)
