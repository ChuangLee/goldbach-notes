# 40 · 转移引理是谁的实例：算术曲面上的交数；匹配多项式的 1-簇；Λ-Smith 分解

Levent 第 14 轮（2026-12-11）。除标了 `[已知定理+出处]`、`[本工程草稿，写全证明，未审]`、`[本工程已证]` 的条目外，全文是**指挥判断，未审**。类比不是证明；数值只是 `[数值证据]`；「没查到」只描述检索范围，不等于「是新的」。

## 0　一句话

第 13 轮的引理 T（算术读数 ≥ 解析读数，取等 ⇔ 首项是 p 进单位）不是 Katz–Mazur「Hodge ≤ Newton」的实例。它是一件更初等、也更大的事的实例：**行列式 P_A=det((1−T)^{a_ij}) 是二维正则局部环 Λ=Z_p[[T]] 的一个元素；「平坦极限的 ε 阶」是它的除子在分支 {T=0} 上的重数，「π 进赋值」是它的除子与分圆曲线 C_n={Φ_{p^n}(1−T)=0} 的交数；两条曲线在闭点横截相交（交数 1）。** 单位性条件 = 「除子没有别的分支过闭点」。失败时差多少 = 其余分支与 C_n 的交数——这就是上一轮字典里对不上的那一项，现在是一个对象（§3）。

同一个框架里，第 12 轮的定理 V（位势）、第 13 轮的引理 T、T28 的匹配公式 (10)、Iwasawa 的 μp^n+λn+ν 是同一张 Newton 多边形的四种读法。

## 1　同形表：「参数退化时的首项阶 = 某个算术/组合结构里的赋值」

抽象形状：**一个对象住在二维的底上（一个方向是形变参数，一个方向是算术/组合），沿两个方向各读一次阶；两次读数由一个不等式相连，取等 ⇔ 一个首项系数的非退化/单位性。**

| 分支 | 名字与出处 | 陈述的形状 | 核查级别 |
|---|---|---|---|
| p 进 Hodge 理论 | Mazur 1972；Katz, Slope filtration of F-crystals, Astérisque 63 (1979)，定理 1.4.1、2.3.1、推论 2.3.2、定理 1.6.1 | Newton 多边形在 Hodge 多边形之上，**两端点恒重合**；特殊化下多边形只升不降；折点相碰处直和分解 | Katz 原文（OCR），refs/katz-mazur-hodge-newton-excerpt.txt；Mazur 原文未读；「ordinary=两多边形重合」只到摘要级 |
| 热带/矩阵摄动 | Akian–Bapat–Gaubert arXiv:math/0402090 定理 3.8；arXiv:1601.00438 定理 4.4、7.1 | 特征值的赋值序列被热带特征值弱 majorize；系数 generic 时取等 | 原文，refs/akian-bapat-gaubert-excerpt.txt |
| 矩阵摄动（经典） | Lidskii 1965 / Vishik–Lyusternik 1960，经 Moro–Burke–Overton, SIMAX 18 (1997) 定理 2.1、3.1 | Newton 图的最低位置由 Jordan 结构定，det Φ_j≠0 时达到 | MBO 原文；Lidskii、V–L 原文未读 |
| Iwasawa 理论 | Weierstrass 预备、Λ-模结构定理、\|A_n\|=p^{μp^n+λn+ν}（Sharifi 讲义定理 2.2.3、2.2.13、3.2.14；Washington 第 7、13 章未读） | 一个 Λ 元素/模在各分圆层的赋值由 (μ,λ) 与根的位置决定 | 讲义原文 |
| 纽结理论 | Kadokami–Mizusawa arXiv:1204.4892 定理 2.1、2.2；Ueki arXiv:1605.09036 定理 4.9（Hillman–Matei–Morishita 2006、KM 2008 只见复述） | p^n 重分歧覆盖的 \|H_1\| 的 p 部分 = p^{λn+μp^n+ν}，μ、λ 由 Alexander 多项式在 t=1+T 的 Weierstrass 分解读出；S³ 中纽结 λ=μ=0 | 原文，refs/knot-iwasawa-formula-excerpt.txt |
| p 进分析 | Lazard, Publ. IHÉS 14 (1962) §1 (1.1)–(1.7) | v(f,μ)=inf_n(v(a_n)+nμ) 与 Newton 函数互为 Legendre 变换；斜率 = 零点赋值 | 原文（OCR；命题 2 只部分读到） |
| 表示论 | Kashiwara 晶体基（q→0 处的格 L 与 L/qL 的基） | 「q=0 处的格」是形变参数方向的整结构 | 只到讲义复述；Duke 1991 原文未读 |
| 幂等分析 | Litvinov arXiv:math/0507014 §2（Maslov 去量子化） | h→0 时 ⊕_h→max | 原文（公式前半行未见，引用前需再对） |
| 整值多项式 | Bhargava p-ordering（Monthly 2000 定理 5） | p-序列与 p-ordering 的选取无关 | 只到 Lagarias–Yangjit arXiv:2310.12949 的复述 |
| Chebotarev 的 Schur 证明 | Evans–Isaacs, Proc. AMS 58 (1976)；Mitchell 1881 | 子式/Vandermonde 之商是 Schur 多项式，s_A(1,…,1)=∏(a_j−a_i)/∏(j−i) 不被 p 整除 | 原文未读（403）；经 Emmrich–Kunis arXiv:2506.02947 §2 复述 |

没查的：Bruhat–Tits 建筑里格的相对位置、Schubert 退化、WKB。它们在形状上属于上表（相对位置 = 初等因子），本轮没读任何出处，不列。

## 2　提炼：共享的陈述是什么，引理 T 是谁的实例

**共享陈述（可证的部分，proofs/L14-lambda.md 引理 F，[本工程草稿，写全证明，未审]）：三层多边形。** 对 Λ 上的矩阵 K，前 j 个 Smith 指数之和有三种读法：只看元素阶的热带匹配界 τ_j；在 Q_p[[T]] 上读的形式值 α_j；在 𝒪_n=Z_p[ζ_{p^n}] 上读的算术值 β_j^{(n)}。恒有

  τ_j ≤ α_j ≤ β_j^{(n)}，

第一个取等 ⇔ 最优匹配上的首项系数和 ≠0（ABG/Lidskii 型的 generic 条件）；第二个取等 ⇔ 相应首项是 p 进单位。上一轮的 T_k ≤ G_k ≤ v 就是 j=k 的一列。

**是谁的实例。**
- 第一个不等式：是 Akian–Bapat–Gaubert / Lidskii–Vishik–Lyusternik 的同类陈述（他们对特征值，这里对 Smith 指数/行列式）。不是新的。
- 第二个不等式（引理 T）：是 Weierstrass 预备定理 + Lazard 的赋值多边形在 Λ 上的直接推论；用几何语言是 Spec Λ 上的局部交数（proofs/L14-lambda.md 引理 I）。纽结那一行（Alexander 多项式 ↔ 我们的匹配多项式 P_A；H_1 的阶 ↔ Fourier 子式的范数）是同一机制的已发表用法。**所以引理 T 是 Iwasawa 型公式的 n=1 层，不是 Katz–Mazur 定理的实例。**
- 与 Hodge ≤ Newton 差在哪一项：那里是一个环上一个 σ-线性映射的两种不变量（初等因子 vs 特征值斜率），端点**恒**重合；这里是一个二维环上的矩阵经两个一维商读同一种不变量，端点重合 ⇔ 单位性。同形的只有「上下关系 + 取等 ⇔ 单位条件」与 Grothendieck 特殊化的方向。对不上的一项：我们这边没有 Frobenius，也就没有「端点恒重合」。

**我们多看到了什么（如实）。**
1. 把核矩阵的平坦极限（数值分析）放进了这张表：ε 阶 = {T=0} 上的重数。检索里没见人把 Chebotarev/Fourier 子式与 Iwasawa 代数上的矩阵 ((1−T)^{rs}) 联系起来；最近的是 Akhiiarov–Koshelev–Kupavskii–Raigorodskii arXiv:2610.39460（F_p[[z]] 上 (T^{−ab}) 的 Smith 形，p=2、连续整数，目的是组合）与 Meshulam arXiv:1212.3421（F_p[G] 上）。都是 Λ 模 p 的一侧。检索不穷尽。
2. 引理 T 自动推到所有层 p^n，且「对某层取等 ⇔ 对所有层取等」（推论 I.1(b)）。
3. 引理 Λ：一维 Fourier 核在 Λ 上有 Smith 分解 K=C·diag(T^m)·N′（R、S 模 p 互异）。一条分解同时给出 Chebotarev + Stevenhagen–Lenstra 的赋值、T26 命题 1、平坦极限的奇异值阶，并推到 Z/p^n 的所有层。分解是 Newton 插值 + Vandermonde 的 LU，多半是常识。

## 3　新工具的核：匹配多项式的 1-簇（亏量对象）

**定义。** A∈M_k(Z)。匹配多项式 P_A(x):=det(x^{a_ij})=Σ_σ sgn(σ)x^{a(σ)}∈Z[x^{±1}]。它的 **p 进 1-簇** 𝒞_p(A) 是数据 (μ; 多重集{α∈C_p : P_A(α)=0, |α−1|_p<1})，μ=v_p(content)。等价地：P_A(1−T)∈Λ 的 (T,p)-Newton 多边形连同其不可约因子。

**四种读法（proofs/L14-lambda.md 推论 I.1，[草稿，未审]）。**
- g = α=1 的重数 = 平坦极限的 ε 阶（阿基米德一侧也读这个数）。
- λ = 簇的总点数 = P_A/p^μ 模 p 后 x=1 的重数 = 高层的稳定值：n 大时 v_n(M_n)=e_nμ+λ。
- 第 n 层赋值 v_n(det ζ_{p^n}^A) = e_nμ + Σ_α v_n(ζ_{p^n}−α)：簇在 ζ_{p^n} 处的位势（第 12 轮定理 V 的同一公式）。
- 真零：M_n=0 ⇔ ζ_{p^n} 在簇里 ⇔ Φ_{p^n} | P_A。

**亏量。** Δ_n(A):=v_n(M_n)−g = e_nμ + Σ_i e_i ι_n(P_i)（其余分支与 C_n 的交数）。性质：
- 夹逼：不取等时 Δ_n ≥ e_nμ + （不可约因子个数，计重）≥1；μ=0 且无根恰在半径 |π_n| 上时 Δ_n ≤ λ−g。即 **g ≤ v_n ≤ λ：特征 0 的重数 ≤ 赋值 ≤ 特征 p 的重数**。
- 可加：P_{A⊕B}=P_A P_B；若 a_{(i,i′),(j,j′)}=a_ij+b_i′j′ 则 K=K_A⊗K_B，P=P_A^{k_B}P_B^{k_A}。多边形作 Minkowski 和，Δ_n 可加。
- 不变性：转置；A↦A+α_i+β_j（乘单位）；x↦x^u（u∈Z_p^×，Galois）；x↦x^{−1}（对合）。多边形在这些变换下不变。
- 层间单调（generic 时）：g ≤ v_1 ≤ v_2 ≤ … ≤ e_nμ+λ。
- 与 Hilbert 函数的关系：T28 的最优单侧界 u(X)=min_I{b(I)+e·v_p(N_X(I))} 正是 (T,p)-多边形在方向 (1,e) 上的支撑函数——b(I) 是 T 方向的坐标，v_p(N_X(I)) 是 p 方向的坐标。Hilbert 权 w(X) 只看得见 p 方向高度为 0 的那些点；T28 的 F_2^6 反例（v=79<w=80）是多边形上一个高度 1 的顶点赢了。
- 一维 Fourier 核：P_{R,S}(x)=s_{λ(R)}(x^{s_1},…,x^{s_k})·∏_{i<j}(x^{s_i}−x^{s_j})（广义 Vandermonde=Schur×Vandermonde，Mitchell/Evans–Isaacs）。所以簇 = Vandermonde 因子的分圆根 ∪ Schur 多项式 s_λ(x^S) 在 1 附近的根；Chebotarev ⇔ 后者为空（k≤p，模 p 互异）。

**数值**（[数值证据]，experiments/L14-cluster/）：见文末 §6。

**在假世界里的标注。** 这件对象只读行列式的 p 进结构，不区分素数与 Liouville 假素数；它目前管的是「加法特征的子式」这一类对象的退化，没有碰奇偶性。

## 4　裁决

**R11**（codex-tasks/R11-report.md）：通过的条目已升级为 `[本工程已证]`——定理 V(1)–(4) 及 Smith 弱形式、P2 的普通 Vandermonde 奇异值界、P3 下界及 Q=xy 的精确赋值（notes/36 末尾）；T27 树形状充要条件、恰重闭式、重量递推、零点构造、普通支撑阶梯、两次下界重证（notes/37 末尾）；引理 T 与推论 1–3（proofs/L13-transfer.md 末尾）；T26 命题 1、3、4（notes/35 末尾）。错误已处理：「所有 Chebotarev 证明共用重数引理」改为「多数」；P3「一般取等」标 `[已证伪]`；复系数降域缺口指向 proofs/T27-trials.md。原文未删，勘误附在各文件末尾。

**T28**（notes/39，proofs/T28-*.md；全部草稿，未审）：猜想 H **被反例否定了一半**。
- H(a) 全称下界为假：F_2^6 中 36 阶子式 v=79<80=w(R)；对每个素数都有反例，差可任意大。
- k≤p（更一般 τ_X≤p）时 H(a) 成立；H(b) 的取等由显式双侧 Hilbert 配对 C_W 判定。
- (c)(d)：全部赋值层有匹配计数公式 (10)；k≥2 时零子式 ⇔ 每个内积总和类里奇偶匹配等数。两侧 Hilbert 函数相同仍可给出赋值 2、3、∞。
- 引理 T 的独立核对未见漏洞。两组点的实平坦展开 Schaback 2005 已有。
- 试运行无压缩力（2 步对 3 步）。
- 裁决：留作工具，不埋，不升级；待审。在 §3 的框架里，(10) 是 P_A mod (x^p−1) 的多边形读数，u(X) 是支撑函数。

## 5　没有做到的

- 没有任何已知定理被证得更短。引理 Λ 是「一条分解给三件事」，逐件比都不更短。
- 引理 I、Λ、F 未经独立审稿。
- (Z/p)^d 的情形 P_A 依赖整数提升；规范对象是 Z[Z/p] 里的匹配测度，那里 g 没有定义。「对提升取最优的 g 是否总能达到 v」没有答案。
- S 或 R 模 p 有重合时（真正的 Z/p^a 情形），Λ 上是否仍有 Smith 形不知道——这是 T29 的问题。
- 实点集上引理 Λ 的版本未写证明。
- Mazur、Evans–Isaacs、Bhargava、Kashiwara、Lidskii、Washington 的原文未读到；Turán–Nazarov、Langer、Descartes–Laguerre 仍未核。

## 6　数值（[数值证据]，experiments/L14-cluster/RESULTS.md）

p=3,5，k=2,3，层 n=1,2,3，四族共 329 个非零匹配多项式：多边形预测与用结式独立算出的赋值不符 0 次；链 g ≤ v_1 ≤ v_2 ≤ v_3 ≤ λ 违反 0 次；引理 T 不取等 7 例；斜率恰为 1/e_n 的层 137 个，只检验了 ≥。展示例：R=(0,1,5)、S=(0,1,2)、p=5 时 g=3、λ=7，簇里多出 Φ_5 的 4 个根，第 1 层真零，第 2、3 层赋值 7。规模小，μ>0 未覆盖。
