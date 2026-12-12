# T31 · 第三次代入与旧稿核对

## 一　Furstenberg 的圆周引理

`[已知定理+出处]` 对整数乘法半群 \(\Sigma\)，按 Furstenberg 定义 IV.1，若其正元素不全是同一个整数的幂，称其非缺项。设 \(A\subset\mathbb T=\mathbb R/\mathbb Z\) 闭，对每个 \(s\in\Sigma\) 有 \(sA\subset A\)，且 0 是 \(A\) 的非孤立点。则 \(A=\mathbb T\)。原文的 IV.1（引理）给出正元素的相邻比趋于 1，IV.2（引理）作以下窗口论证。[Furstenberg 1967，pp. 47–48](https://mathweb.ucsd.edu/~asalehig/F_Disjointness.pdf#page=47)

**共同输入的验算。** `[已知定理+出处]` 设正元素递增排列为 \(s_1,s_2,\ldots\)。简证 \(s_{i+1}/s_i\to1\)。非缺项给出乘法独立的 \(u,v>1\)。事实上，将一个正元素 \(u>1\) 的素数指数向量除以其分量的最大公因子，得本原整数向量 \(w\)。若每个正元素与 \(u\) 乘法相关，则各指数向量均为 \(w\) 的有理倍数，因 \(w\) 本原，其倍数必为非负整数，违反非缺项。令 \(a=\log u,b=\log v\)。对每个 \(\varepsilon>0\)，模 \(a\) 可取有限多的 \(kb\)（\(0\le k\le K\)），使相邻的圆周间隙均小于 \(\varepsilon\)。例如抽屉原理给出一个正整数 \(k_0\) 使 \(k_0b\bmod a\) 距 0 为 \(d\in(0,\varepsilon)\)，取其前 \(\lfloor a/d\rfloor+1\) 个非负倍数即可。对 \(t\ge Kb+a\)，由紧邻其左侧的余数选 \(k\)，再取 \(m=\lfloor(t-kb)/a\rfloor\)。便有 \(ma+kb\in[t-\varepsilon,t]\) 且 \(m\ge0\)。因此 \(\log\Sigma^+\) 在充分远处的间隙趋零，取指数即得 IV.1。[原文引理 IV.1](https://mathweb.ucsd.edu/~asalehig/F_Disjointness.pdf#page=47)

**代入证明** `[猜想]`（工程草稿）。输入 \(x=(A,0)\)。取一列非零的 \(a_j\in A\) 趋于 0，用 \((-1/2,1/2)\) 内的代表并取同号子列，记符号为 \(\tau\)。初始对象取这列点，\(V_x=Z=\mathbb T\)，观察为恒等。\(S=\Sigma\) 乘法，标记是属于 \(A\)。模型一步是预先固定的无理旋转 \(P:z\mapsto z+\omega\)。取因子为恒等，\(h=b=0\)。

给定 \(0<\varepsilon<1\)，用 IV.1 选 \(i_0\)，使 \(s_{i+1}/s_i<1+\varepsilon\) 对所有 \(i\ge i_0\) 成立。再取一个初始点 \(a_j\)，使 \(s_{i_0}|a_j|<\varepsilon\)。对 \(v\in[0,1)\)，若 \(v\ge s_{i_0}|a_j|\)，选使 \(s_i|a_j|\le v\) 的最大 \(i\)。于是
\[
 0\le v-s_i|a_j|<(s_{i+1}-s_i)|a_j|<\varepsilon s_i|a_j|\le\varepsilon.
\]
若 \(v<s_{i_0}|a_j|\)，直接用 \(i=i_0\)，误差也小于 \(\varepsilon\)。在圆上以均匀的 \(t\) 为样本，对 \(v=\{\tau t\}\) 使用以上选择，令 \(z_\varepsilon(t)=s_i a_j\bmod1\)。这是取有限多个值的可测观测，取值全在 \(A\)，且 \(d_{\mathbb T}(z_\varepsilon(t),t)\le\varepsilon\)。

令 \(\varepsilon\downarrow0\)。样本一步 \(t\mapsto t+\omega\) 保持窗口概率，且
\[
 d_{\mathbb T}\big(z_\varepsilon(t+\omega),z_\varepsilon(t)+\omega\big)\le2\varepsilon.
\]
故 G1 成立，G2 由无理旋转唯一平稳（见切片证明 W2 的 Fourier 计算），G3 恒成立。由 (P) 得到集中在 \(A\) 的圆周 Haar 概率。每个非空开弧都有正 Haar 质量，故闭集 \(A\) 是整个圆。这里的权重来自采样 \(t\)，没有关于按大小排列的原始 \(s_i a_j\) 的等分布断言。

**压缩计数。** 同以 IV.1 为输入，每次选取、尺度估计、构造窗口、验证转移、调用引理或闭性读出各按下表的推理单元计。定义和 IV.1 的共同证明两边都不计。

| 推理单元 | 原文 IV.2（p. 48 的一个证明段） | 本次代入 |
|---|---|---|
| 1 | 固定 \(\varepsilon\)，取相邻比小的正半群尾部 | 同一步 |
| 2 | 在聚点序列中取足够小的非零点 | 同一步，显式记录符号 |
| 3 | 控制相邻乘积的间隙直至尺度 1 | 同一步，并以逐点选择 \(z_\varepsilon(t)\) 记录所得网 |
| 4 | 网在 \(A\) 中，令 \(\varepsilon\to0\)，用闭性 | 在网上比较一个旋转步，验证 G1–G3 |
| 5 | | 调用 (P)，得到集中于 \(A\) 的 Haar 律 |
| 6 | | 用 Haar 满支撑及 \(A\) 闭读出结论 |

**原证 4 步，本证 6 步，更长。** 第 3 步的网已足够让原证结束。额外的平稳律把同一批点组织成可供别处使用的带权分布。

## 二　PR、P5、P6 逐步核对

这里独立核对 [44 §3–4](../notes/44-propagation.md) 的陈述。`[猜想]` 是沿用工程验收分级，和下列每项推导的核对意见分列。

### PR

**原工程一般式** `[猜想]`，本次逐步核对成立。记 \(e=\mu(E)>0\)，\(r=P_V1_E\)，\(g=1_E-r\)。假设正的 Markov 核、\(T1=1\)、在 \(L^2(\mu)\) 上自伴，\(V\) 如旧稿，\(0\le\rho<1\)。Markov 的正性指保持非负函数。

| 步骤 | 核对 |
|---|---|
| 1. 分解二次型 | **成立。** 由自伴及 \(TV\subset V\) 得 \(TV^\perp\subset V^\perp\)，交叉项为零。 |
| 2. 范数界 | **成立。** 行核 Jensen 给 \(\lvert Tf\rvert^2\le T\lvert f\rvert^2\)，\(T^*1=1\) 给积分不变，故 \(\langle Tr,r\rangle\le\lVert r\rVert^2\)。余项至多 \(\rho(e-\lVert r\rVert^2)\)。 |
| 3. 遗传下界 | **成立。** 对 \(E\) 上的逐点下界积分得 \(\theta e\le\langle T1_E,1_E\rangle\)。 |
| 4. 投影下界 | **成立。** 移项并除以 \(1-\rho>0\)，得 \(\lVert r\rVert^2\ge e(\theta-\rho)/(1-\rho)\)。当 \(\theta\le\rho\) 时下界没有正的密度含义。 |
| 5. 找原子 | **成立。** \(V=L^2(\mathcal A)\) 时，令 \(d_a=\mu(E\cap a)/\mu(a)\)，则 \(\lVert r\rVert^2=\sum_a\mu(E\cap a)d_a\le e\max_a d_a\)。每点正质量保证非空 \(E\) 的 \(e>0\)。严格的逐原子上界与此矛盾。 |
| 6. 投影特例 | **成立。** \(\theta=1,\rho=0\) 时第 4 步给出 \(\lVert r\rVert^2=e\)，故 \(g=0\)，从而 \(E\) 是原子之并。仅由「存在一个满原子」还推不出这一点。 |
| 7. (R)、(W) 为 PR 的代入 | **不成立。** 两个自然作用都没有提供该有限自伴算子及其余空间范数界。特别地，圆旋转的每个非常数字符都是模一特征函数，连有限时间的普通平均也因 \(k\theta\) 可任意接近整数而在均值零空间的算子范数为 1。此判断仅涉及证明里实际使用的作用。 |

`[已知定理+出处]` **文献名称。** 最接近的是 *expander mixing lemma*（扩张图混合引理）的单集合形式，亦即 Alon–Chung 的诱导边数估计。在 \(d\)-正则图、均匀概率、\(T=A_G/d\)、\(V=\langle1\rangle\) 时，Alon–Chung 引理 2.3 上侧除以 \(dn/2\) 就是 \(\langle1_E,T1_E\rangle\le e^2+(\lambda/d)e(1-e)\)。Hoory–Linial–Wigderson 引理 2.5 用上述名称给出两集合形式。对等度划分，Crawford–Marchette–Maxwell–Mendelson §4、定理 4.7 给出相对该划分的混合界，其主项是划分给出的边数。所核文献中没有找到给「任意不变子空间、\(\theta\)-遗传、最大原子密度」整句专设的名字。PR 的计算是相对因子的 Rayleigh 商上界，旧稿的「传播 0–1 律」可作内部名称。[Alon–Chung 引理 2.3](https://web.math.princeton.edu/~nalon/PDFS/Publications/Explicit%20construction%20of%20linear%20sized%20tolerant%20networks.pdf#page=2) · [HLW 引理 2.5](https://www.cs.huji.ac.il/~nati/PAPERS/expander_survey.pdf#page=16) · [Crawford 等定理 4.7](https://arxiv.org/pdf/2311.07675#page=17)

### P5

**单位双射** `[猜想]`（旧稿，本次核对成立）。\(K\) 为全实数域，\(\alpha\in\mathcal O_K\) 全正，见证是有序的全正素元对。

1. **成立。** 在每个实嵌入下 \(0<\sigma(\pi_1)<\sigma(\alpha)\)。\(\prod_{\sigma}(T-\sigma\pi_1)\) 是首一整系数多项式，其系数有共同上界，故 \(\pi_1\) 只有有限种，\(\pi_2\) 随之确定。
2. **成立。** 全正单位 \(u\) 保全正，且 \((u\pi)=(\pi)\) 保素元。两项之和变成 \(u\alpha\)。乘 \(u^{-1}\) 是处处有定义的逆映射。
3. **成立，有域的约定。** 任意 \(\sigma\in\operatorname{Aut}_{\mathbb Q}(K)\) 置换所有实嵌入、保素性，给出到 \(W_K(\sigma\alpha)\) 的双射。两类作用合成 \(U^+\rtimes\operatorname{Aut}_{\mathbb Q}(K)\)，见证数沿轨道常值，空纤维成轨道之并。若「Galois 共轭」指任意嵌入，则同一 \(K\) 内的作用这一读法 **不成立**，其陪域是 \(W_{\sigma K}(\sigma\alpha)\)。

### P6

1. **成立。** 令 \(P=\prod_{p\le z}p\)，取 \(z\ge2\)。固定总和 \(N\)，合格的 \(a\) 满足 \(g_N(a)=1_{\gcd(a(N-a),P)=1}\)，它对 \(a\mapsto a+P\) 周期不变。整数对的作用是 \((a,b)\mapsto(a+P,b-P)\)。模 \(P\) 的单位 \(t\) 同时乘两项，双射到剩余类 \(tN\) 的模见证。
2. **不成立。** 旧稿由 \(N\mapsto tN+kP\) 读出模 \(P\) 的整个仿射群。模 \(P\) 时 \(kP=0\)，只留下单位乘法。任意非零剩余类平移也没有一般的保持性，例如 \(2\mid P\) 时，把偶和移到奇和后两项不能同时为奇数。整数组上的周期提升须与模作用分开。
3. **成立（精确窗口公式）** `[猜想]`（本次推导）。对任意整数 \(L\) 定义 \(A_N(L)=\sum_{1\le a<L}g_N(a)\)，空和为零。当 \(A_N(N)>0\) 时，保留比例恰为 \(A_N(N-P)/A_N(N)\)，因为存活的充要条件为 \(a<N-P\)。若 \(N>P\)，去掉的最后 \(P\) 个位置覆盖每个模类一次，故比例也等于 \(1-|\{r\bmod P:g_N(r)=1\}|/A_N(N)\)。\(N\le P\) 时无见证能留在窗内，原窗为空时比例未定义。
4. **不成立** `[已证伪]`。旧稿的 \(\max(0,1-P/N)\) 是连续区间的长度比。取 \(P=6,N=6k+2,k\ge1\)。两个加数都与 6 互素等价于 \(a\equiv1\pmod6\)，所以 \(a=1,7,\ldots,6k+1\)，保留比例为 \(k/(k+1)\)。它与 \(1-6/(6k+2)\) 的差为 \(4/((k+1)(6k+2))>0\)。最小例 \(N=8\) 的两对为 \((1,7),(7,1)\)，只有前者存活。这是精确反例。


## 裁决与勘误（R13，Levent 第 18 轮，2026-12-11）
通过并升级为 `[本工程已证，证明在 proofs/]`：圆周 IV.1–IV.2 及窗口代入；PR 1–6（**按下面补足的前件**）；P5 的域自同构版；P6 的周期与精确窗口公式（codex-tasks/R13-report.md §4）。
**缺口（已补入陈述）**：第 42 行 PR 的前件须写全——T V⊂V；对 f∈V^⊥ 有 ⟨Tf,f⟩≤ρ‖f‖²（或算子范数界）；在 E 上 T1_E≥θ；涉及原子的第 5–6 步要求 𝒜 由有限个正质量原子生成（可数无限划分须改写成平均论证）。只有「自伴 Markov 加一个数 ρ<1」时命题为假：等权两点、T=I、V=⟨1⟩、ρ=0、E 为单点、θ=1。
**错误（维持驳回）**：PR 7（把剪切、切片直接代入谱隙估计）；P5 把任意嵌入当作原域自作用；P6 的「整个模仿射群」与比例 1−P/N。三者 `[已证伪]`。
