# R2 独立审稿报告 · T1–T5

**裁决。** T5 的式 (8) 是充分条件。黄、李印本 (18) 的换序等号确实有错，补回截断后可以证明这个条件蕴含。T5 的式 (1) 也能从所引的解析输入推出，但它与 (8) 之间还差对数精度。T1 的反模型证明若干指定估计容许零相关。把它称为满足真实素数全部已知约束的反例是错误的。

按章程取 RH、Dirichlet GRH，并在使用约定的 ABC 时标 `[用 ABC]`。下文的“成立（条件蕴含）”裁定从所列前件到结论的推导。文献定理、项目自己的推论、有限实验分别归属。Lean 核对到固定提交的源码声明和参数。数值核验只运行本轮独立编写的程序。大型解析预印本按具名命题引用，内部引理未作全面重证。以下式号无作者名前缀时指草稿。独立抽查程序及结果列在末表之前。

## 1　严重 · Huang–Li 印本丢失三角截断，修复后可证 (7) 与 (8) 的充分性

**位置**　`notes/08-mixed-level.md` §3.1、§6 式 (7)、(8)、(10)，`notes/06-corradi-katai-transfer.md` §4、§6，Huang–Li v2 第 16 页 (18)。

记 $b_N(n)=\Lambda(n)\mu(N-n)$，$F_N(y)=\sum_{n\le y}b_N(n)$，$E_q=\max_{y<N}\lvert\sum_{n\le y,\,q\mid N-n}b_N(n)-F_N(y)/\varphi(q)\rvert$，均从 $n=1$ 起计。

**原文 (18) 末行的有限等式错误。** 置 $v=N-n$、$k=v/d$。$d>D_0$ 等价于 $n<N-D_0k$。原文前一行仍写 $k<v/D_0$，末行只写 $n<N,\ n\equiv N\bmod k$，(19) 也沿用了这个矩形。取 $N=10,D_0=3$，原大除数和与三角和均为 $3.486138172$，印本矩形为 $6.865891999$。例如 $k=1,n=7$ 对应 $d=3$，正好应当排除。此处影响后续的主项换序，改一个显示公式还不够。[Huang–Li v2，第 16–18 页](https://arxiv.org/pdf/2005.03811#page=16)

**成立，式 (7)。** 插入 $\mu^2(v)$ 的总代价来自高次素数幂，为 $O(\sqrt N L^3)$，$L=\log N$。在 $k\mid v$ 上，$\mu^2(v)\mu(v/k)=\mu(v)\mu(k)$。对单位模数在严格上端点前作 Abel 求和，$f_k(n)=\log(k/(N-n))$ 单调，末值的绝对值和总变差各至多 $L$。该列的中心化误差至多 $2LE_k$。外系数为 $\mu(k)$，因此只须在平方自由 $k$ 上相加。$(k,N)>1$ 的原始命中要求 $n=p^j,\ p\mid N$，每个 $n$ 只参加 $\tau(N-n)$ 个候选模数，这部分另计 $N^{o(1)}L^3$。式 (7) 界的是单位部分。

**成立，修复后的主项。** 再换序时上限随 $n$ 变化。令 $R=v/D_0$，系数为
$$
 -\sum_{k<R,\ (k,N)=1}\frac{\mu(k)}{\varphi(k)}
       \bigl(\log(R/k)+\log D_0\bigr).
$$
在 $D_0=N^\theta,\ v\ge N^{(1+\theta)/2}$ 时，$\log R\ge(1-\theta)L/2$。Huang–Li 引理 1 的两个和分别给 $\mathfrak S(N)$ 和 $0$，误差乘 $L$ 后仍节省任意固定对数幂。整数 $R$ 改用严格端点只花 $O(L/\varphi(R))$。其余 $v$ 连同拟减的主项合计 $O(N^{(1+\theta)/2}L^3)$。所得混合主项的符号为 $-\mathfrak S(N)F_N(N-1)$。原论文自己的 (7) 定义 $\mathcal A(N)=\prod_{p>2,\,p\nmid N}(1-1/[p(p-1)])$。(8) 是普通侧的引理 2。原 (8) 的欧拉因子乘回 $\mathcal A(N)$ 后，在 $p\nmid N$ 处是 $p(p-2)/(p-1)^2$，在 $p\mid N$ 处是 $p/(p-1)$，与偶数的奇异级数一致。[Huang–Li，引理 1–3、(13)、(16)、(22)](https://arxiv.org/pdf/2005.03811#page=5)

**成立，式 (8) 的完整前件。** 对每个大偶数，固定 $1/2<\beta<1$（更大的范围可截短），选 $1-\beta<\theta<1/2$。普通侧实际用模数 $[h^2,d]\le N^\theta L^{2A+8}$，端点为 $N-1$，含非平方自由模数。Bombieri–Vinogradov 留有固定幂次余量，足付 (16) 的 $\tau_3$ 权和任意固定对数损失。在章程 GRH 下也可逐模用 $O(\sqrt N L^2)$，乘 $L\tau_3(z)$ 累加至该截断，得到 $O_A(N^{1/2+\theta}L^{2A+13})=o(N)$。混合侧只需 $(q,N)=1$、$q\le N^\beta$、$a=N\bmod q$ 的平方自由模数，且**先对每列取全部前缀的最大值，再求和**。若该和为 $o(N/L)$，即得
$$
 R_\Lambda(N)=\mathfrak S(N)\bigl(N-F_N(N-1)\bigr)+o(N).
$$
用 CK 混合终点 $F_N(N-1)=o(N)$，将等式除以 $\mathfrak S(N)N$。因 $\mathfrak S(N)\ge2C_2>0$，比值趋于 1，即使 $\mathfrak S(N)$ 沿子列增长也成立。删掉至少一端为高次幂的 $O(\sqrt N L^3)$ 后仍为正。平方自由版不能再用 $q=p^2$ 证明这个终点。$\beta=1/2$ 没有上述选 $\theta$ 的空间。建议把“普通 BV、混合 (8)、无模数终点”一起印在命题框中，并把 (8) 本身标为 `[猜想]`。[Huang–Li 定理 1、推论 1 及单类备注](https://arxiv.org/pdf/2005.03811#page=4) · [CK 混合终定理，固定提交](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626)

**循环性检查。** §6 的有符号余项 (10) 在上述尺度正好满足 $R_\Lambda=\mathfrak S(N)(N-F_N)+\mathcal R_2+o(N)$。因此在 $\mathfrak S(N)$ 有界的子族（例如 $N=2^m$），已有终点后，$\mathcal R_2=o(N)$ 与该族的加权 HL 渐近等价。它是一个明确的待证估计。若把它当作一般的筛余项直接丢掉，就已假定了想要的主项。草稿把它列为目标，此处没有发现用哥德巴赫证明 (7) 或上述条件蕴含的循环。

## 2　严重 · T5 逐档推导可接上书面平方和，正幂范围的总误差仍达不到 (8)

**位置**　`notes/08-mixed-level.md` 开头表、§1、§§2.1–2.3 式 (1)–(6)、§6。**裁决为成立（以 Lin 命题 2.5、定理 1.2 和所列筛估计为前件）。固定参数的 CK 源码只支持下述较弱推论。** 具体说，$L=\log N$，$0<\delta<1$，$0<\eta<1/2$。对 $D<q\le\min(2D,N^{1-\delta}),\ (q,N)=1$ 中的任意子集 $\mathcal D$，(1) 的结论为 $\sum_{q\in\mathcal D} E_q\ll_{\delta,\eta,A} N L^{-1/2+\eta}\sum_{q\in\mathcal D}1/\varphi(q)+N L^{-A}$，其中 $A>0$ 可预给。

| 复核位置 | 判定及决定性的计算 |
|---|---|
| §2.1，分拆、式 (2) | **成立。** 典型性定义在 $\kappa=(N-n)/q$。取 $0<s<t<1/2,\ t-s>1/2-\eta/2$ 及 $t<\zeta<1$，粗筛限为 $z=\exp(L^\zeta)$。在商上取最先命中的 $3k$ 带，每隔三个命中带取一个，活跃尺度相隔至少 8 倍。$B_0= \lfloor(t-s)\log_2L\rfloor$，至多 $B_0^{3k}=L^{o(1)}$ 个图式。$R_z$ 完全乘性，在 Vaughan 恒等式各项乘 $R_z$ 即为 (2)。I 型的 $h\le U^2$、系数绝对值 $\le 1+\log h$，II 型两个变量均 $>U$，第二系数由 $\sum_{r\mid n}\Lambda(r)=\log n$ 界住。非单位、低底数和高次幂的原始列按 $\tau(N-n)$ 计重，总成本分别为 $N^{o(1)}$、$N^{o(1)}$、$N^{1/2+o(1)}$。 |
| §2.1，I 型、式 (3) | **成立。** $d_0\mid m,\ f\mid\kappa$ 给 $hd_0\mid n,\ qf\mid N-n$。这里必须用乘积 $qf$。非空时 $(hd_0,qf)=1$，CRT 计数至多 $N/(qhd_0f)+1$。两层容斥取 $r=\lceil c\log L\rceil$，边界倒数和由 $(\sum_{\ell\le z}1/\ell)^{r+1}/(r+1)!$ 控制，增大 $c$ 可吸收任意固定对数损失。计入 $+1$ 的组数至多 $U^2z^{2(r+1)}=N^{2\gamma+o(1)}$。非零主和中 $N-n=qfu$，余下是在一条单位类上、附 $(u,qfN)=1$ 的 $\mu(u)$ 区间和。特征正交系数的绝对值和为 1。 |
| §2.1，GRH 预算 | **成立。** 一档的幂次项为 $N^{2\gamma+\xi+o(1)}(N^\sigma D^{1-\sigma}+D)$。$D\le N^{1-\delta},\ 2\gamma\le\delta/5$。用 `q9r` 的 $\sigma=3/4$ 得指数至多 $1-\delta/20+\xi+o(1)$，乘模数与互素参数的小幂可通过缩小引理中的 $\xi$ 吸收。若用 $1/L(s,\chi)$ 的 GRH 移线，$\sigma=1/2$ 余量为 $3\delta/10$。可按长度 $N/(qf)\ge N^{\delta-o(1)}$ 重新选取多项式模数上限。此处 GRH 估计作用在扭转 Möbius 和上。 |
| §2.2，Ramaré 权、式 (4) | **成立。** $q\mid v,\ a\mid v/q$ 与 $a\mid v,\ q\mid v/a$ 对任意正整数等价。删掉整个 $v=N-mn$ 被活跃标记平方整除的情形后，抽取 $a$ 给 $(-1)^k\mu(v/a)$，分母 $1+\omega_j$ 恰好分摊选择数。写 $u=v/a$ 后，全部模数符号都进 $C_J(u)$，且 $\lvert C_J(u)\rvert\le\tau(u)$。只删商中的平方会错，例如单个活跃素数 $\ell$、$q=\ell,v=\ell^2$ 时 $\mu(v)=0$ 而 $\mu(v/\ell)\ne0$。整 $v$ 的坏集大小 $\ll N\exp(-cL^s)$，即使乘 $\tau(v)\tau(N-v)L^C$，两组四阶除数矩及 Hölder 仍给 $O_A(NL^{-A})$。 |
| §2.2，II 型、式 (5) | **成立。** 在 Lin 命题 2.5 中取行列式模数为 $N$，$N/(4L^2)\le X=MK\le N$，边长至少为 $N$ 的固定正幂（取略小于 $\gamma$ 的指数可容纳取整）。两边均为单位，第一系数为粗糙 Möbius 乘可容许的 Mellin 相位与 BV 因子，第二系数有对数界。$\sum_{u\le N/Y}\tau(u)^2\ll (N/Y)L^3$ 与**完整**平方和 $\sum_u\lvert S_Y(u)\rvert^2\ll V_J^2XYL^{-E}$ 配合，代价正是 $\sqrt{NX}L^{(3-E)/2}$。不需要把带符号的劣弧子和当作非负量。先定所需节省再选固定 $k$，盒、尺度、区间分离、图式及网格的固定对数成本可吸收。 |
| §2.3，少标记商 | **成立。** 对整个中心段 $I_0$ 用 K2 定理 2.5(ii) 的非负双筛。$\lvert I_0\rvert/q\gg N^\delta$，筛限 $(\lvert I_0\rvert/q)^{1/10}$ 超过所有标记，低于中心素数。对标记 $\ell\nmid N$，在素数条件下，漏击因子为 $1-1/(\ell-1)$（$\ell\nmid q$）或 $1-1/\ell$（$\ell\mid q$）。每带倒素数和为 $\log2+o(1/\log L)$，删去 $\ell\mid N$ 一致可忽略。$B_0\le\log L,\ (2B_0)^{3k}\le L$ 对充分大 $N$ 成立。豁免少于 $3k$ 个命中带只花 $O_k((1+B_0)^{3k})$，与 $2^{-B_0}$ 相乘为 $O_\eta(L^{-1/2+\eta})$。素数密度因子 $(q/\varphi(q))/L$ 与 $\log p$ 配平，逐模得到 $O_{\delta,\eta}(NL^{-1/2+\eta}/\varphi(q))$。这是绝对质量的上界。Lin 命题 1.5 的 $q=1$ 零命中质量也说明了这样处理的限制。 |
| §2.3，从共同区间到 $E_q$ | **成立。** 先固定网格节点，在各自选中该节点的模数子集上对偶取符号。至多 $O(L^C)$ 次的代价只付在可任取对数节省的典型项上。异常质量对每个 $q$ 只计一次。两端用 Brun–Titchmarsh 各付 $O_\delta(N/(\varphi(q)L))$，网格缝长 $H_0\asymp N/L^C$ 付 $O_\delta(H_0/\varphi(q))$。用 Lin 定理 1.2 的 BV 界对单个区间指示函数，得 $\max_y\lvert F_N(y)\rvert\ll_\eta NL^{-1/2+\eta}$。这给出中心化后的 (1)，没有用 BV 定理直接测试高变差的模类指标。 |

**输入归属。** Lin 的命题 2.5 明文给任意精度的全平方和，条件包括 $t+\iota<\rho<1-t-\iota$。定理 1.2 单独供应无模数前缀。其论文 §6 说明配套 Lean 的 `PrefixEstimates` 把典型、异常、丢弃项的估计作为前件，解析平方和写在论文中。“无 `sorryAx` 的组装”不能把这些前件消去。K2 在这里供应的 2.5(ii) 是逐模筛上界，与其关于普通素数分布的定理 1.6 分工不同。[Lin 命题 2.5、§4、§6](https://zenodo.org/records/24635814/files/QuantitativeReflectedChowla_RoughPrimeParity.pdf?download=1) · [K2 v1 定理 2.5(ii)、§3.5、注 4.6](https://zenodo.org/records/24866937/files/One-residue-class-for-almost-all-moduli.pdf?download=1)

**另行成立的 Lean 输入版。** CK 的 `q68_comp` 是平方和，`qe7_comp` 将其拆为优、劣弧。`qfy_comp` 对两边都要求单位和粗糙支撑，`qfx_comp` 还规定第一系数是纯相位乘粗 Möbius，第二系数也有粗糙支撑。式 (2) 的 II 型第二系数确实有 $R_z$。取 $\Theta'=1-\min(\delta,1/2)$，短边门槛为 $X^{(1-\Theta')/20}$，固定 $t_0>0$ 后 $x\asymp_{t_0}N,\ C_h=O(1/t_0)$。用半整数端点在虚轴截断区间指示，频率 $\le N^4\le X^5$、误差 $O(x/N^4)$、积分绝对质量 $O(\log N)$，保留了优弧要求的纯相位。原带的 $s=1/10,t=1/5$ 在中心只给少标记比例 $L^{-1/10+o(1)}$，两端付 $O_\delta(t_0N/\varphi(q))$。先令 $N\to\infty$ 再令 $t_0\downarrow0$，由 `qg2` 的定 $C_h$ 二分前缀得 $\max_y\lvert F_N(y)\rvert=o(N)$。因此每档 $o_\delta(N)$ 和 $q\le L^B$ 的逐模相对 $o_B(1)$ 可作为纸面推论。新模数和没有出现在 CK 最终声明中，把 $C_h$ 直接换成随 $N$ 增长的 $L$ 有量词缺口。[CK 优弧](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L3300-L3310) · [劣弧](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L15778-L15793) · [无模数 dyadic 声明](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17062-L17077)

**修订建议。** 给 (1) 的命题名加上“引用 Lin 的书面平方和与前缀界”。从任意子集版选取超出固定倍数阈值的坏模数，利用 $1/\varphi(q)\ge1/(2D)$ 并调大余项指数 $A$，确可得每档至多 $O_J(DL^{-J})$ 个例外。相加得到 (6) 的 $N\log(2Q)L^{-1/2+\eta}$。$Q=\exp(L^\kappa),\ \kappa<1/2$ 时可选 $\eta<1/2-\kappa$ 得 $o(N)$。在 $Q=N^\beta$ 时该预算为 $O(NL^{1/2+\eta})$，(8) 要求 $o(N/L)$。按 $O(L)$ 档均摊，目标是每档 $o(N/L^2)$。尚缺的有符号少标记项、端段和中心化误差，均不能用重新选择 $E$ 消除。

## 3　严重 · M5 的有限向量不能承担“满足全部已知约束却无素数对”的结论

**位置**　`proofs/M5-offdiagonal.md` §§1–2 式 (1)–(8)、§6.2 及结论。**有限向量存在性成立。题面引号内的强读法错误。** 草稿 §6.2 末尾已经限定了模型范围，应保留这个限定。

取 $N=2p$，每个单位反射轨道最多取一端，必有 $G(a')=0$。每端边际概率 $2/M$，$M=L+J_w/c_w$。非主特征的均值由模 $p$ 光滑完备化为 $O_w(1)$。独立轨道给振幅方差 $O_w(L)$、跳幅 $O_w(L/\sqrt N)$。奇扭转平方质量的均值为零，方差 $O_w(L^3/N)$、跳幅 $O_w(L^2/N)$。Bernstein 尾界在阈值 $K_wL$、$K_wL^2/\sqrt N$ 处足以对 $O(N)$ 个特征取并。$D'$ 的同阶方差给 $D'=c_wL+J_w+o(1)$。最后校准主质量的相对倍率为 $1+O_w(L/\sqrt N)$，保住各界。这个模型同时检验了主质量、整数对角、所有非主振幅及 (17) 的奇扭转内积。

**反例及修订。** 同一个 $N=2p$ 在整数中已有 $p+p=N$，$p$ 恰被单位条件剔除。对 $w(1/2)>0$ 的窗口它甚至是真实窗口表示。模型也可给合数赋正权，未复现 $\Lambda$ 的精确系数及其真正的 $L$ 函数显式公式。应写作“这些有限不等式允许单位窗口的反射质量为零”。固定种子样本 $N=20018$ 有 724 个正权位置，其中 568 个是合数，而 $10009+10009=20018$。

**成立，精确对角与 $\Delta_D$。** 设 $f(y)=e^{y/2}w(e^y)$，则 $h=|W|^2$ 的逆 Fourier 变换为 $H(v)=\int f(y+v)f(y)\,dy$。$H(0)=c_w$，$H(\pm\log n)=0$ 对 $n\ge2$ 成立，$n=2$ 的端点也无质量。对非主本原诱导特征、零点按索引计，Guinand–Weil 只留下 $c_w\log(d_\chi/\pi)+\Psi_a$。复特征要包括正负纵坐标，非本原 Euler 因子在边界的零点不计，若包含导子 1 则须补 ζ 极点。digamma 的反射式与双曲正割的 Fourier 变换给 $\kappa_w=\Psi_1-\Psi_0=\iint w(u)w(v)/(u+v)\,du\,dv$。[Liu–Ye，引理 2.1](https://www.impan.pl/shop/publication/transaction/download/product/83731)

导子整除 $m\mid N$ 的全族符号和为 $\varphi(m)\mathbf1_{m\mid2}$。把 $v_p(d_\chi)$ 按 $N/p^j$ 作差，只剩商 1、2，故 $\sum_\chi\chi(-1)\log d_\chi=-\Lambda(N)-\Lambda(N/2)$。去主后偶族比奇族少一个。M4 记号下准确的同一个数是
$$
 \boxed{\Delta_D=Z_{\rm diag}
 =-\frac{\varphi(N)}{2N}\kappa_w
   +\frac{c_w(\log\pi-\Lambda(N)-\Lambda(N/2))-\Psi_0}{N}.}
$$
式 (6) 是对单位反射的正交恒等式。式 (7) 的平凡零点和缺失 Euler 因子须加回到 $A_\chi$ 才成为 $B_\chi$。在交叉项里固定 $p^e\Vert N$，对模 $N/p^e$ 的全族正交，保留 $n\equiv-p^j\bmod N/p^e$，花 $O_w((\log p)L/N)$。去主项及修正平方也可吸收。这给 $e_N=O_w(L^2/N)$，配合主质量误差即得式 (1)。精确的 (8) 再扣高次幂 $U_N$、补非单位自配对 $J_N$，于是 $Z_{\rm off}=T_N$ 等价于窗口内无正权真素数对。$Z_{\rm off}=T_N^0+o(1)$ 只刻画 (8) 右侧含 $\theta_N/N$ 的窗口质量趋零，单个有序表示的质量至多 $O_w(L^2/N)$。建议交叉引用 M4 时始终保留精确门槛与窗口量词。[M5 §§1–2](../proofs/M5-offdiagonal.md) · [P2 正交恒等式](../proofs/P2-energy-parity.md)

## 4　依赖与量词 · ABC 限制重复因子，不能据此辨认素数

**位置**　`notes/07-abc-leverage.md` §1.1、§§2.1–2.2 式 (1)–(2)、§4、§5、§6 及附录。**“固定有限表最终至多两个强幂余数”成立 `[用 ABC]`。“ABC 只约束强幂数”按字面错误。**

`[用 ABC]` 对 $p\nmid N,\ b=N-p\ge2$，由 $N\le K_\epsilon(p\,\mathrm{rad}(N)\,\mathrm{rad}(b))^{1+\epsilon}$ 得到 (1)。它也限制含大平方因子的**非强幂数**。例如 $b=3r^2$，素数 $r\ne3$ 时 $b/\mathrm{rad}(b)=r$，而 $v_3(b)=1$。在 $N=2^m$、固定奇素数 $p$ 的情况下，(1) 的 $\mathrm{rad}(b)\gg_{p,\eta}N^{1-\eta}$ 排除了所有充分大的这种余数。反之，$b$ 为无平方因子的合数时 $\mathrm{rad}(b)=b$，$pb\ge p+b$ 已经满足单点检验。在中央窗口 $p\ge N/3$，$p\,\mathrm{rad}(N)\,\mathrm{rad}(b)\ge4p\ge N$。这两个自动通过的判别是初等的。

`[用 ABC]` 对固定 $P$ 取无重根 $g(X)=X\prod_{p\in P}(X-p)$，Granville 推论 1 给 $\mathrm{rad}|g(N)|\gg_{P,\eta}N^{|P|-\eta}$，于是 $\prod_{p\in P}(N-p)/\mathrm{rad}(N-p)\ll_{P,\eta}\mathrm{rad}(N)N^\eta$。三个强幂余数使左边至少为 $(N/2)^{3/2}$，而右边 $\ll N^{1+\eta}$。取 $\eta<1/2$ 即矛盾。$N$ 自身为强幂时右边再省半次幂，最多一个。常数依赖 $P$，不能同时让 $P$ 遍历所有 $p<N$。固定 $P$ 下的 Belyĭ 枚举原则上有效，需用约定的**显式**有理 ABC。映射次数、结式和由其给出的阈值均随 $P$ 变化。[Granville，推论 1、定理 7](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf#page=5)

**成立，无条件。** 固定 $P$ 的所有 $N-p$ 同为无平方因子合数的偶数有草稿所写的正自然密度（以全体整数为分母）。奇素数 $\ell$ 的类 $0\bmod\ell^2$ 永远可用，模 4 的偶类贡献为 $(2-\mathbf1_{2\in P})/4$。CRT 有限乘积的尾误差至多 $O_P(X/z+\sqrt X)$，除以 $X$ 后依次令 $X\to\infty,\ z\to\infty$。再删去有余数为素数或 1 的 $O_P(\pi(X)+1)$ 个 $N$。例如 $N=96$ 与 $P=\{2,3,5,11\}$ 给 $94,93,91,85$，同时 $96=7+89$。

**ABC 标签逐处裁定。** 行号对应本次审读版本。同一段内分别由初等论证和另一个定理得到的句子，应标到各句。

| 行与位置 | 标签裁决及修订建议 |
|---|---|
| 3、7、17–25、231 及附录前三项 | **成立。** 3 行的固定表结论、§1.1 的有理／定次／相对／任意次公式和附录的来源按 `[用 ABC]`。7 行为标签约定。原包 SHA-256 与草稿一致。定次加法常数依赖次数，任意次式另有根判别式和次数项。原包给出陈述，本审稿按题设取用。[作者原包](https://alpo.ge/statements_only.tar.gz) |
| 46、57、59、61、67、77、79、81、124 | **成立。** 逐点根基、$u^j\mid b$ 后代入的界、光滑三元组最大素因子、固定多项式、有效性、计数阈值和小根基处的应用保留 `[用 ABC]`。其中 $u^{j-1}\le b/\mathrm{rad}(b)$、61 行全体强幂数的 $O(\sqrt N)$ 计数、124 行 $4p$ 族的秩计算均独立于 ABC。§2.2 的 CRT 密度也独立。 |
| 83、§1.2、§3 的公告另项 | **成立，须分开标前件。** 83 行给了 (2) 的另一条推导，$\mathbb P^1$ 上 $\deg(K+D)=\lvert P\rvert$。这条推导引用 Vojta 条目。保留 Granville 途径的 `[用 ABC]`，Vojta、有效子空间定理、和积定理各自列来源。 |
| 155、157（§4.1） | **成立，须分开标来源。** Frey 族的普通判别式界可从有理 `[用 ABC]` 得到，且 $\lvert\Delta_{\min}\rvert\asymp(abN)^2$。显式有理常数与数域的截野导子、塔常数直接见独立 `SzpiroConjecture` 条目，应注明该条目。仅凭 §2 的两式没有导出这些精确常数。局部判别式计算和扩域不等式 $R_L+\delta_L\ge R_K+\delta_K$ 独立于 ABC。[原包 Szpiro 声明](https://alpo.ge/statements_only.tar.gz) |
| 181、198（§4.2）、219（§5 末行） | **GS 原条件蕴含成立。仅从章程 ABC 推出有缺口。** GS 式 (1) 要求常数仅依赖 $\epsilon$，同时覆盖无界次数。虚二次域的辅助类域次数可达 $2h(-d)$。不能将表中的 $C(d,\epsilon)$ 当作 $O_\epsilon(1)$，也不能丢掉任意次式的 $(1+\log d)^{b_t}$。正文已经指出这一区别，建议三处统一标“额外假设为 GS 强一致 ABC”，拆开 219 行的 Szpiro 与 GS。无 Siegel 零点只就 GS 的负基本判别式范围引用。工程 GRH 的独立推论按 GRH 标。[Granville–Stark，式 (1) 及定理 1–3](https://wstein.org/people/granville/seigel.pdf#page=2) |
| 214、215、216、217、218（§5 余五行） | **成立。** 依次为固定底数的非 Wieferich 素数下界、固定无重根多项式无平方因子值密度、$n!+1=m^2$ 解有限、固定域和曲线上的 Elkies 推导、固定素支撑／固定指数倒数和小于 1 的高度界。保留各自 ABC 推导的 `[用 ABC]`，Mordell 有限性另有 Faltings 的无条件证明。阶乘情形用 $\log m\sim n\log n/2$ 压过 $\vartheta(n)$。纯幂情形选 $\epsilon$ 使 $(1+\epsilon)(1/i+1/j+1/k)<1$。[Silverman](https://doi.org/10.1016/0022-314X%2888%2990019-4) · [Granville](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf) · [Elkies](https://doi.org/10.1155/S1073792891000144) |
| 227（§6） | **成立。** `[用 ABC]` 只随式 (2) 的固定位移结论。式 (4) 的秩界来自 Droll 的任意阶能量下界与 Evertse–Schlickewei–Schmidt 的单位方程定理。将有符号的 $2k$ 项分成极小零子和，每块选尺度后用共同秩 $r$ 的单位方程计数，得 $E_k\le e^{C_k(r+1)}\lvert A\rvert^k$。当 $\lvert A\rvert\ge X^\alpha$ 取 $k\alpha>29/225+\eta$ 才能逼出 $r\gg_\alpha\log X$，单个例外满足这两个界。[Droll 定理 1.2](../refs/droll-exceptional-0129.txt) · [单位方程定理 1.1](https://arxiv.org/abs/math/0409604) |

## 5　逻辑范围 · T2 的密度一结论与两种反例

**位置**　`notes/05-chebyshev-pairs.md` §4 式 (8)、反例 1–2，§2 式 (1)–(2)。**密度一推论与整数列反例成立。素数子集反例以真实素数满足 (U) 为条件。**

在 $I_X=(X,2X]\cap2\mathbb Z$，(U) 给 $\epsilon_X=\sup(r/H-1)_+\to0$。PNT 计有序素数点给 $\sum r\sim X^2/(2\log^2X)$（此处求和为 $N\le X$），奇异级数在偶数上的均值 2 给 $\sum H$ 同主项。二进差分后 $\sum_{I_X}(H-r)_+\le o(\sum H)+\epsilon_X\sum H$。由 $\inf_{I_X}H\gg X/\log^2X$ 得每个固定相对亏损的例外为 $o(X)$。只有上界时，恒零数列也满足它。平均匹配是必需的输入。

反例 1 按 $d_N=\mathbf1_{N/2\ \mathrm{素}}$ 取整，每项损失小于 2。在 $2^j,\ j\ge3$ 有 $d_N=0$，删除代价合计 $O(X/\log^2X)$。故抽象整数列确实同时满足精确上界、指定奇偶性、(8) 而有无限多个零。反例 2 用同一个素数子集 $S$ 删除每个二幂表示的较大端，每对必有较大端。涉及 $p\le X$ 的目标均小于 $2X$，上界筛给至多 $O(X/\log^2 X)$ 个删除点，涉及的有序对为 $O(X^2/\log^3X)$。$S$ 无条件保住平均与任意窗口 P2，逐点 (U) 则由 $r_S\le r$ **在假定原 (U) 后**继承。若要声称无条件存在满足全部这些性质的卷积，第二个构造缺少验证 (U) 的步骤。建议分别标明“无条件抽象整数列”和“条件共同集合”，并保留窗内 $G$ 上界给奇投影**下**界的方向。

## 6　方法范围 · T3 逐点 CK 的标记无法直接用于两个素数幂因子

**位置**　`notes/06-corradi-katai-transfer.md` §§3–4 式 (3)–(5)、§6。**成立，限于所审查的 CK 分拆、精度与检验族。**

- 每个 $p^j$ 至多命中一个带。典型侧要求命中至少 $3k$ 带。因此 $\Lambda(a)\Lambda(H-a)$ 的全部非零质量位于双例外块。直接乘两个 $\log H$ 后，原基数界只给 $O_\epsilon(H\log^{1+\epsilon}H)$。中心化的 $f_R(p)$ 在 $p\asymp X$ 仍为 $\log p-\log R+O(1)$，在典型分拆也缺少与抽出标记 $a$ 无关的分解系数。建议把“失效”固定为这一个接口，不推广成一切 CK 或一侧取素数均不可能。
- 裸除数和满足 $T_d(H)=T_{d/g}(H/g),\ g=(d,H)$，来自 $\lambda(g)^2=1$。当 $d\mid H$ 可用 $G_\lambda(H/d)$。$H$ 奇时反射另给 $T_2(H)=G_\lambda(H)/2$。在真素数对位置擦去整行的值，$d=1$ 最多改 $\pi(H)$ 项，任意 $d>1$ 最多改 $a=d$ 一项，故式 (3) 的归一化损失一致为 $o(1)$，只要 $d\le H^\vartheta,\ \vartheta<1$。$d=H-1$ 给出端点 $\vartheta=1$ 的反例。改后的行不再是两个完全乘性函数值的乘积。§4 式 (5) 中粗糙余数只有 1 和大于 $\sqrt N$ 的素数，符号分别为正、负。要求在这个筛限相对粗糙集质量仍作无偏抵消，会漏掉真素数对的负主项。
- §6 的终点换权成立，误差来自 $\sum_{p<N}\log(N/p)\ll N/L$ 及高次素数幂。$q=1$ 的混合中心化差恒为零。原始全模数 EH 取最小 $p\nmid N$ 的 $q=p^2$，原始列恒零，$p\ll L$，可推出任意对数精度的 $F_N$ 前缀界。这一步不能移到 T5 的平方自由假设。目标平均的 Davenport–Bessel 估计，以及 Droll 对例外数的界，均允许孤立零值。Droll 关于 $29/225$ 和 $83/641$ 的两个指数分别针对零表示和低表示数，不能换成每一目标。全称结论还需能与有限核验衔接的起点。[Droll 定理 1.1–1.3](../refs/droll-exceptional-0129.txt) · [CK 混合终点](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/MoebiusGoldbachComplement.lean#L17614-L17626)

## 7　适用范数 · 大素模数与 K2 的误差预算

**位置**　`notes/08-mixed-level.md` §§3.2–3.3，Huang–Li (16)。**支撑计算、例外集吸收、同号误差例均成立。排除一切超平方根方法的强读法有缺口。**

对水平 $Z$ 的良好可分解权，用允许的分拆 $Z=\sqrt Z\sqrt Z$ 即知 $\lambda_p=0$ 于素数 $p>\sqrt Z$，因为 $p=1\cdot p=p\cdot1$ 是唯一可能的因子形状。三重均分还给 $p>Z^{1/3}$ 时为零。另一方面在 $Z=D_0H_1^2$、$\sqrt Z<p\le D_0,\ p\nmid N$，$[h^2,d]=p$ 强制 $h=1,d=p$，真实 $c_p=\log p$。有限线性组合同水平权也补不出这一段。Lichtman 的大剩余类版本确实覆盖 $a=N$，其模数权仍有限制。建议结论写为“无法直接向 (16) 代入所列的良好可分解权定理”。重新分拆、另估大素模数或证明其他范数的结果，仍是不同的数学问题。[Lichtman，定义 1.3–1.4、定理 1.7](https://arxiv.org/pdf/2309.08522#page=3)

K2 v1 定理 1.5 的容差 $\rho$ 预先固定，1.6 给普通素数计数的相对误差 $O(L^{-1/2+\epsilon})$，含几乎所有模数版及任意子集版。若一档坏集 $|\mathcal B|\ll DL^{-J}$，由 $\sum_{q\sim D}\tau_3(q)^2\ll DL^8$ 得 $\sum_{\mathcal B}\tau_3(q)\ll D L^{4-J/2}$。乘 $L$、Brun–Titchmarsh 的 $N/\varphi(q)$ 和 $q/\varphi(q)\ll\log L$，一档为 $O_\epsilon(NL^{5-J/2}\log L)$。高次幂另外对 $q\mid N-p^j$ 求和，$\sum_{q\mid v}\tau_3(q)=\tau_4(v)$，总成本 $N^{1/2+o(1)}$。选大 $J$ 可付清所有档。好模数的误差却没有任意阶节省。用 K2 (4.11) 和端段界可换成对数权，一档 $O_\epsilon(NL^{-1/2+\epsilon})$。[K2 v1，定理 1.5–1.6、(4.11)](https://zenodo.org/records/24866937/files/One-residue-class-for-almost-all-moduli.pdf?download=1)

对 $N=2^m$，给 $\sqrt N<p\le N^\theta$ 赋形式误差 $e_p=N/((p-1)\sqrt L)$，其余置零。它满足上述模长与子集预算，且 $\sum c_pe_p=(N/\sqrt L)\big((\theta-1/2)L+O(1)\big)$。建议保留“形式误差向量”的限定。构造证明这些不等式无法强制线性型为 $o(N)$，未构造真实素数列，也未否定 K2 定理。

## 8　归一化 · Droll 逐列检验及卷积对象

**位置**　`notes/08-mixed-level.md` §4 式 (9) 及末段。**混合列 (9) 与卷积辨别均成立。普通 EH 的 $q=1$ 需另注中心。**

必须使用 Droll **具体构造**。在 $1\le n<N$，令 $g=w_N-\Lambda_1$。区块的两小端和两反射端都来自真素数对，未入块而删除的大端也有素数伴侣，另有可能的素数中点。于是 $g(n)\ne0\Rightarrow N-n$ 为素数，$\mu(N-n)g(n)=-g(n)$。$q>1$ 的原始命中只能有 $N-n=q$ 一点，改变量 $\le L$。混合总前缀改变量 $\le7L$，故从 $\Lambda_1$ 到 $w_N$ 的每列中心化差至多 $L+7L/\varphi(q)$。从 $\Lambda_1$ 换至 $\Lambda$ 的原始列误差按 $\sum_{p^j<N,j\ge2}\log p\,\tau(N-p^j)$ 累加，中心项再乘 $\sum_{q\le Q}1/\varphi(q)\ll\log(2Q)$，均为 $N^{1/2+o(1)}$。这证明 (9)，$Q\le N^{1-\delta}$ 时相对于 $N$ 可省任意固定对数幂。[Droll 的区块端点](https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2Blocks.lean#L53-L61) · [权、边界及删除项](https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2Weight.lean#L20-L95)

又有 $\max_y\lvert F_N^w(y)-F_N^\Lambda(y)\rvert\ll 7L+\sqrt N L^2=o(N)$，所以无模数终点也可转移。两种外权各自定义的混合 $\Delta_1$ 均为零。Huang–Li 的**普通** EH 以 $y/\varphi(q)$ 作中心，$q=1,y=1$ 时普通差值为 $-1$。比较两个普通权的差时相同的 $y$ 中心消去，普通前缀差仍有相应上界。建议写明中心的定义。

只替换外侧权，除数恒等式仍在补数上展开真实 $\Lambda$，因此条件结论计 $(w_N*\Lambda)(N)$。这个卷积的改变量也可直接算出，$\sum g(n)\Lambda_1(N-n)=\sum g(n)\log(N-n)=O(L^2)$，用 $7L$ 前缀界和单调对数作 Abel 求和即可。此处也可把 $\Lambda_1(N-n)$ 换为 $\Lambda(N-n)$，因为 $g$ 的支撑上补数为素数。要把第二因子也换掉，就失去了唯一确定 $\Lambda$ 的 Möbius 除数系数。$(w_N*w_N)(N)=0$ 与特类 EH 的转移可以同时发生。[Huang–Li，(10)–(12)](https://arxiv.org/pdf/2005.03811#page=11)

## 障碍检查与数值复核

**B1、B3。** P2 的正交公式给 $E_-=\varphi(N)(D-G)/2$。M5 的有限向量达到 $E_-=\varphi(N)D/2$，同时满足各个非主特征的振幅界。对平方和取模、对目标平均、对模数累加是不同操作，T5 每档省半次对数没有赢得 (7) 需要的全段一次对数。单特征 GRH 供给的移线没有给出固定目标上带符号余项的方向。

**B2。** 设 $\Lambda^\sharp$ 有相同的 I 型测试而支撑在 $\lambda=+1$。T1 的反射正交和正定性对任意实权仍成立。T2 的上界加平均推理对任何满足这两个前件的数列成立。T3 的 (3) 可以在任意有界行上擦去**真素数对**，换成擦去**假素数对**时却失去“$d>1$ 只可能 $a=d$”这一步。例如 $86=21+65=51+35$，四个加数都是无平方因子的半素数，指定 $d=3$ 已命中两个不同位置。一般的偶 $\Omega$ 数还可命中多个素数带。T4 的单个根基检验对素数与这种半素数同样给满根基。T5 仅凭相同 I 型和不能转移真实 $L$ 函数的显式公式、粗 Möbius 系数或精确除数反演。例如 $\Lambda^\sharp(p)=0$，而 $\sum_{d\mid p}\mu(d)\log(1/d)=\log p$。Droll 的 $w_N$ 甚至支撑在真素数上，仍可有零自卷积。

**B4。** 换到固定差 2，素数幂仍无多个可抽标记，根基和单边上界仍认不出双素数。反射问题的格用 $bmn-ars=N(b-a)$，单模正交用 $m+n=N$。固定差需另造这些输入。上述通过项均未预设孪生素数。

**B5、B6。** 没有使用复杂度假设，M5 的概率法只用于证明某个有限向量存在。

**`[数值证据]`** 在项目根目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B experiments/R2-check/check.py`。程序只读已有零点与列数据，自行枚举特征、导子、整除关系和前缀，另行构造模型。表中列出有限样本的结果。[独立抽查程序](../experiments/R2-check/check.py)

| 检验 | 结果 |
|---|---|
| T1 符号导子、对角 | $4\le N\le160$ 的全部偶模、2,628 个特征。由核求最小导子，式 (4)、(5) 最大浮点残差分别为 $2.22\cdot10^{-16}$、$1.30\cdot10^{-18}$。$\kappa_w$ 与独立 digamma 积分均为 $0.00552506565884$。模 10009 的三个双侧零点表在高度 360 截断，式 (2) 减截断和为 $4.91$–$4.97\cdot10^{-11}$。截断尾与零点表完备性没有区间认证。 |
| T2–T4 | $S$ 在 $8192$ 以下删去 208 个素数，$2^3,\ldots,2^{13}$ 的卷积全为零。T3 的 19,879 组 $(H,d)$ 通过公因子约化与擦除检查。粗糙端点等式在 $8\le H\le200$ 成立。T4 上例在 $22<N\le10^5$ 找到 4,960 个偶数。 |
| T5 (1)–(8) 的有限成分 | (2) 在 $U=16,z=5,n\le1500$ 逐项相合。两个人工活跃带下，(4) 在 4,144 个无活跃标记平方的 $v$ 上全合，忽略平方会多出 30 个不合的 $v$。$N=10^6$ 的八列逐前缀重算与原数据最大差 $4.55\cdot10^{-13}$。228 组截断的三角和均与直接大除数和相合，单位部分均满足 (7)。 |
| T5 模数权、(9) | $D_0=140,H_1=4$ 时有 19 个 $\sqrt Z<p\le D_0$，全得 $c_p=\log p$。$\theta=3/4$ 时同号例除以 $N\sqrt L/4$，$m=12,16,20,24$ 依次为 $0.96201,0.98438,0.99073,0.99544$。按区块定义取固定符号，四个目标均满足支撑与逐列检查。例如 $N=210,Q=14$ 的 (9) 左端为 $9.223619$，显式三角上界为 $20.779767$，同时 $w*w=0,\ w*\Lambda=694.774626$。此样本只检验上述代数与前缀性质。 |

## 可升级为 `[本工程已证]`

以下**本地推导**通过本次数学审查。正式登记时按章程在 `proofs/` 指向证明。表内的所有前件均须随命题保留，外部原定理仍按 `[已知定理+出处]` 或注明预印本来源。

| 位置 | 可以登记的命题 |
|---|---|
| M5 §§1–2、§6.2 | 在所给窗口、非主族和零点索引约定下的 (2)–(5)、$\Delta_D$、(1) 与有限门槛 (8)。在 $N=2p$ 的有限单位向量上同时实现所列范数界及 $G=0$。 |
| T2 §4 | (U) 加匹配一阶平均推出密度一相对渐近。保持精确上界、奇偶性和平均的整数列可有无限多个零。共同子集的继承版保留 (U) 前件。 |
| T3 §§3–4、§6 | 多带典型侧与素数幂支撑不交、(3) 擦除界、约化与 (5) 的符号。由混合 CK 得无模数终点，由全模数强 EH 得平方模数检验。 |
| T4 §2、§3 | 单点及固定表根基界、最终至多两个强幂余数 `[用 ABC]`。固定表同时为无平方因子合数的正密度。以 Droll 能量及单位方程为输入的秩推论，后二者独立于 ABC。 |
| T5 §2 | 以 Lin 书面命题 2.5、定理 1.2、GRH 和少标记上界筛为前件的 (1)、(6) 及子集推论。另可登记以固定参数 CK 能量、GRH 和上界筛为输入的逐档 $o_\delta(N)$ 纸面推论。 |
| T5 §§3–4 | 修正三角截断的 (7) 以及“BV、无模数终点、(8) $\Rightarrow$ 大偶数 HL”。良好可分解权的大素数支撑障碍。K2 坏模数吸收与形式同号例。Droll 指定类的 (9) 及混合卷积辨别。 |

## 必须降级或删除

| 位置 | 处理 |
|---|---|
| Huang–Li (18) 末行至 (19)，T5 §3.1 引用处 | 印本的矩形等式 `[已证伪]`。引用修正证明，保留严格不等号。 |
| T5 §§2、6 | 将近半次对数称为“CK 已形式化”或把它求和当成 (8) 均有缺口。(8) 及 (10) 作为逐点估计仍列 `[猜想]`，$\beta=1/2$ 和必要性均未证。 |
| M5 §§2、6.2 及转述 | “满足全部已知约束的真素数反例”和“渐近碰门槛当且仅当无表示”均错误。保留有限不等式反模型与精确的窗口判据。 |
| T4 §2、§4.2、§5 | 删除“只管强幂数”的绝对断言。固定表不可随 $N$ 扩张。GS 强一致式仅为额外前件，独立公告的显式 Szpiro 数值单列来源。 |
| T2 §4、T3 §§4、6 | 删除“精确上界单独推出密度一下界”“共同素数子集无条件已验 (U)”以及“裸 CK 达到某正幂即给素数对”的读法。 |
| T5 §§3.2–4 | 删去对一切超平方根方法的排除、将形式误差当真实列、从 $w*w=0$ 反推混合 EH 失败的读法。普通 EH 以 $y/\varphi(q)$ 为中心时不能声称 $q=1$ 恒零。 |
