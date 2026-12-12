# 32 · 三条规律底下的一件对象：截断的对复形（指标、行列式线、消没）

Levent 第 10 轮（2026-12-11）。除标了 `[已知定理+出处]` 的条目外，全文是**指挥判断，未审**；标 `[本工程，平凡]` 的是写全了的一行证明；类比单列，不是证明。
（编号说明：任务指定的文件名是 31-*，但 31 号已被 T24 的报告占用，故用 32。）

## 0　一句话

notes/30 的三条规律不是三件事。它们是同一个两项复形的三个层次：

　　**对复形** C(A,B)：A ⊕ B → V，(x,y) ↦ x − y，其中 A 是窗，B 是被 a 搬过来的窗（B = a·k^{B₀}）。
　　h⁰ = dim(A∩B)（逐点量），h¹ = dim V/(A+B)，χ = h⁰ − h¹（平均量）。

| 层次 | 对象 | notes/30 的规律 | 在各分支的名字 |
|---|---|---|---|
| 零阶 | χ（指标） | —— | Fredholm 对的指标（Kato）；Riemann–Roch 的右端；有限维时 = dim A + dim B − dim V |
| 对偶 | h¹(A,B) = h⁰(A^⊥,B^⊥) | 规律二（互补对偶） | Serre 对偶；零度定理；拟阵对偶；穿孔↔缩短；T24 的互补公式 |
| 分裂 | 存在同时适配 A、B 的基 | 规律一（嵌套精确） | Wiener–Hopf/Birkhoff 分解；Grothendieck 分裂定理；LU；T24 的置换胞腔 |
| 一阶（行列式线） | 缺陷 ω 的迹的反对称部分 | 规律三的反对称半 | 指标上闭链；Tate 留数；Kac–Moody 中心扩张；互反律 |
| 一阶（度量） | 缺陷 ω 的迹的对称部分 | 规律三的对称半 | 强 Szegő 的 H^{1/2} 型；窗的变差函数 |
| **缺的一层** | 什么时候 h⁰·h¹ = 0（逐点 = 平均） | notes/30 没有 | Coburn 引理；P¹ 上线丛；Vandermonde/BCH；Chebotarev–Tao |

最后一行是本轮多看到的东西：**「平均已知、逐点未知」在这个复形里就是「χ 已知、h⁰ 未知」，把二者接起来的一类定理在四个分支各有一条，名字互不相同。** 派 T25 去问它们是不是同一条引理。

## 1　写全的部分（[本工程，平凡]；数值检验见 §4）

R 是带单位的环，p 是幂等元，q = 1 − p，Φ(a) = pap，ω(a,b) = Φ(ab) − Φ(a)Φ(b)。

**引理 1（缺陷是曲率，满足上闭链恒等式）。**
(i) ω(a,b) = p·a·q·b·p = −p[p,a][p,b]p。
(ii) Φ(a)ω(b,c) − ω(ab,c) + ω(a,bc) − ω(a,b)Φ(c) = 0。
(iii) R 上有迹 tr 时，tr(ω(a,b) − ω(b,a)) = tr(p[a,b])：反对称化的迹是泛函 φ(a) = tr(pa) 的上边缘。
证明。(i) 在 a、b 之间插入 1 = p + q 得第一式；[p,a] = paq − qap，故 [p,a][p,b] = −paqbp − qapbq，两侧乘 p 得第二式。(ii) 把 ω 的定义代入，八项两两相消。(iii) tr(pabp − pbap) − tr[pap,pbp]，后一项为零。∎
读法：(iii) 说有限维里指标上闭链恒为上边缘；只有当 p 本身没有迹（无限维）时它才可能是非平凡的类。「指标是窗没有迹的障碍」——这句话是已知的常识（Connes 的 Fredholm 模特征标，未核原文），这里只是用它排座次。

**引理 2（规律三的边分解）。** G = Z/M，I = [0,n)，a、b 为卷积算子（矩阵元 a(x−y)），支撑在 |h| ≤ r，r ≤ n/2 且 r ≤ M − n。记 L = [0,⌊n/2⌋)，Rt = I∖L。则
　　tr(χ_L·p a q b p) = Σ_{h>0} h·a(h)b(−h)，　tr(χ_Rt·p a q b p) = Σ_{h<0} |h|·a(h)b(−h)。
于是每一条边上，
　　反对称部分 τ_L(a,b) := tr χ_L(paqbp − pbqap) = Σ_{h∈Z} h·a(h)b(−h) = −τ_Rt(a,b)，
　　对称部分 σ_L(a,b) := tr χ_L(paqbp + pbqap) = Σ_h |h|·a(h)b(−h) = σ_Rt(a,b)。
证明。(paqbp)(x,x) = Σ_{y∉I} a(x−y)b(y−x)。x∈L 时，h = x−y 满足 |h| ≤ r：若 h<0，y = x+|h| < n/2 + r ≤ n，在窗内，无贡献；若 h>0，y = x−h 在窗外当且仅当 x < h（用 r ≤ M−n 保证不绕回窗内），这样的 x 有 h 个（h ≤ r ≤ n/2）。右边同理。∎
**推论（有限窗没有净指标）。** 对任意有限交换群的任意窗 I，γ_I(h) = γ_I(−h)（平移 I∩(I+h) 即得），故 tr(paqbp) 对 (a,b) 对称。区间时这等于「两条边的指标上闭链相反、相消；两条边的 Szegő 型相同、相加」，γ(h) = max(h,0) + max(−h,0)。

**引理 3（规律二 = 对复形的对偶；有限维）。** V 有限维，⊥ 取在 V^* 中。则 (A+B)^⊥ = A^⊥ ∩ B^⊥，所以 h¹(A,B) = h⁰(A^⊥,B^⊥)，χ(A,B) = dim A + dim B − dim V。
取 A = k^A、B = a·k^{B₀}：(a k^{B₀})^⊥ = a^{−T}k^{B₀^c}，即 T24 的互补公式 d_{a^{−T}}(A^c,B₀^c) = d_a(A,B₀) − (|A|+|B₀|−n)。零度定理是同一句话：ker(p_{A^c} a p_{B₀}) ≅ a k^{B₀} ∩ k^{A}（y ↦ ay）。∎
读法：T24 的秩型 d_a 就是 h⁰ 的表；互补公式是「有限维的 Riemann–Roch + Serre 对偶」。这只是改名，但它把 T24 的对象放进了一个有现成后续理论的位置：h⁰ 的跳跃轨迹在代数几何里叫 Brill–Noether 轨迹，用的正是两面旗的相对位置（Schubert 条件）——与 T24 的胞腔是同一件事。[指挥判断：Brill–Noether 这句只是对照，未逐项写]

## 2　推导梗概（每条都依赖一条已知定理，出处核对状态见 §5）

以下 T(a) 是 H² 上的 Toeplitz 算子，即 V = L²(T)、p = Riesz 投影时的 Φ(a)。Z 上半直线窗只有一条边，引理 2 的 τ_L、σ_L 就是全部。

**(a) Toeplitz 指标公式。** u 连续可逆，则 1 − T(u⁻¹)T(u) = ω(u⁻¹,u)，1 − T(u)T(u⁻¹) = ω(u,u⁻¹)。若二者迹类，Calderón–Fedosov 公式 [已知定理，未核原文] 给 ind T(u) = tr ω(u⁻¹,u) − tr ω(u,u⁻¹) = −τ(u,u⁻¹) = −Σ h·u_h·(u⁻¹)_{−h} = −wind(u)。数值：绕数 4 的单位模符号，在 Z/512 的长 256 窗上，左边 τ_L = 4.0000000000，右边 −4.0000000000（§4 B′）。有限窗上一条边就能读出整数；两条边相消。

**(b) 强 Szegő 常数。** a = e^s，s = s₋ + s₀ + s₊。规律一：T(e^{s₊}) = e^{T(s₊)}，T(e^{s₋}) = e^{T(s₋)}，T(a) = e^{s₀}e^{T(s₋)}e^{T(s₊)}；同样由 a⁻¹ = e^{−s₀}e^{−s₋}e^{−s₊} 得 T(a⁻¹) = e^{−s₀}e^{−T(s₋)}e^{−T(s₊)}。于是
　　T(a)T(a⁻¹) = e^{T(s₋)}e^{T(s₊)}e^{−T(s₋)}e^{−T(s₊)}。
Helton–Howe/Pincus 公式（[A,B] 迹类时 det e^A e^B e^{−A} e^{−B} = exp tr[A,B]）给
　　det T(a)T(a⁻¹) = exp tr[T(s₋),T(s₊)] = exp tr ω(s₊,s₋) = exp Σ_{h>0} h·s_h·s_{−h}，
其中 tr[T(s₋),T(s₊)] = tr(T(s₊s₋) − T(s₊)T(s₋)) 用了一次规律一（T(s₋s₊) = T(s₋)T(s₊)）。这是 Widom 1976 的证明路线。
读法：**Szegő 常数 = 指标上闭链在 Wiener–Hopf 两个因子上的值的指数。** 数值：log(D_n/Gⁿ) 在 n = 32 时与 Σ h s_h s_{−h} 以及有限窗上直接量出的左边缘 τ_L(s₊,s₋) 吻合到 10 位（§4 C）。

**(c) Tate 留数与留数和为零。** Tate 1968 把曲线上的留数定义成截断的换位子的迹（窗 = 局部整数环 O_x ⊂ K_x）。与引理 2 对照：k((t)) 上窗 k[[t]]，f、g 为乘法算子，「一条边」的反对称上闭链 Σ h·f_h·g_{−h} 就是 Res(g·df)（差一个符号约定）。留数和为零的证明：整体域 K 与窗 Π_x O_x 在 adèle 环里使 K ∩ ΠO 与 A/(K + ΠO) 都有限维（即 h⁰、h¹ 有限——对复形是 Fredholm 的），由此整体迹为零。即：**互反律 = 上闭链在整体子代数上是上边缘**，与引理 1 (iii) 同形。Arbarello–De Concini–Kac 1989 用同一个中心扩张推出 Weil 互反律。

**(d) 类比（写不出推导梗概，只列名）。** Kac–Moody 中心扩张的上闭链 Res(a·db)（Pressley–Segal，未核）就是 τ；Avron–Seiler–Simon 的一对投影指标；体–边对应；Levinson 定理的指标表述；Ehrhart 互反律作为多面体窗的 Serre 对偶。Bott 周期、Kramers–Wannier 对偶：我写不出与此框架的推导关系，不列为推论。

## 3　缺的一层：消没二择一

对复形给出平凡的下界 h⁰ ≥ χ。四个分支各有一条定理说 **h⁰·h¹ = 0**（因而 h⁰ = max(χ,0)，逐点值 = 平均值）：

| 分支 | 定理 | 窗与搬运 | 证明里用的结构 |
|---|---|---|---|
| 算子论 | Coburn 引理（1966）：非零符号的 Toeplitz 算子，核与余核至少一个为零 | H² 与 a·(H²)^⊥ | F. & M. Riesz（解析函数环无零因子型） |
| 代数几何 | P¹ 上线丛 h⁰·h¹ = 0 | 两个仿射片上的截面 | Serre 对偶 + 截面相乘 + H⁰(K_{P¹}) = 0 |
| 编码 | Reed–Solomon 是 MDS / BCH 界 | Fourier 矩阵，一侧等差 | Vandermonde（次数 < n 的多项式至多 n−1 个根） |
| 调和分析 | Chebotarev；Tao 的 Z/p 不确定性原理 | Fourier 矩阵，M 素，两侧任意 | 模 p 约化 |

[出处：Coburn、Chebotarev/Tao、BCH 凭记忆，未核；交 T25 核]
同形的证明骨架（前三行，指挥判断）：取 f ∈ H⁰、g ∈ (H¹)^* = H⁰(对偶对)，乘积 fg 落在两个互补窗的交里，那个交为零，而乘法无零因子，故 f = 0 或 g = 0。第四行看上去是另一种机制（特征 p 下群代数 F_p[x]/(x−1)^p 是单列环，窗退化成一条链）。**是不是一条引理、两条引理，我不知道**——这是 T25 的问题。

数值（[数值证据]，浮点阈值 10⁻⁹，§4 E）：Z/M 的 Fourier 矩阵的非平凡方子式中为零的个数，M = 2..10 依次为 0, 0, 4, 0, 120, 0, 1396, 3420, 20480；一侧为互素公差等差数列的零子式为 0。与 Chebotarev、Vandermonde 相符；合数阶的零子式是否都由子群（Poisson 求和，即规律一）解释，未知，交 T25。

**方向感（只标注）。** 哥德巴赫计数是置换 R_N 的 h⁰ 表的一项（notes/30 §4），那里 χ = 2|A| − N 为负，消没二择一给的是「交为空」——线性维数不是素数对的正确「平均量」。所以这件工具现在不碰哥德巴赫；它管的是「平均量与逐点量之间隔着什么」这件事的一般形状。

## 4　数值试验（experiments/L10-edge-cocycle/）

`run.py`：
- A　引理 1 的三条恒等式，200 个随机斜幂等元，最大相对误差 7.1×10⁻¹³。
- B　引理 2，Z/64、窗 30、带宽 6，50 组随机复系数，七个等式最大误差 1.6×10⁻¹⁴。
- B′　绕数 4 的单位模符号（Z/512，窗 256）：左边缘 4，右边缘 −4。
- C　Szegő 常数：n = 8, 16, 32, 64 时 log(D_n/Gⁿ) = −0.2757618+0.5979167i、−0.2746580980+0.5978624704i、−0.2746581320+0.5978624641i（后两个 n 相同）；Σ k s_k s_{−k} 与左边缘上闭链 τ_L(s₊,s₋) 均为 −0.2746581320+0.5978624641i。
- D　ker(pap) → ker(q a⁻¹ q)，x ↦ ax：200 组整数矩阵（强制 pap 降秩），0 次失败。
`vanishing.py`：§3 的零子式计数。
全部是 [数值证据]；A、B、D 对应的命题另有上面的一行证明。

## 5　出处核对（本轮）

文本抽取存 refs/（不可信外部资料，只当资料）。我自己读了抽取片段；原文多数被出版商拦截，取到的是引用它并复述定理的论文，级别照写。

| 条目 | 核到的级别 | 读到的陈述 | 与第 9 轮记忆的出入 | 文件 |
|---|---|---|---|---|
| Landau–Widom 1980 | 复述（Karnik–Romberg–Davenport arXiv:2006.00427 §3.2；Israel–Mayeli arXiv:2301.09616 式 (1.10)）；原文未取到 | 固定 ε∈(0,1/2)：#{k : ε<λ_k<1−ε} = (2/π²)·log c·log(1/ε−1) + o(log c) | 一致（过渡带宽 ~log） | refs/landau-widom-1980.txt |
| Curto–Fialkow 平坦延拓 | 权威综述（Laurent 综述 定理 5.20、5.29）；原文未取 | M_t 是 M_{t−1} 的平坦延拓 ⇒ 可唯一延拓为 M_{t+1} 且仍平坦；M_t⪰0 且 rank M_t = rank M_{t−1} ⇒ 唯一延拓到无穷序列，秩不变，核为 Ker M_t 生成的理想 | 综述定理 5.30 给出等价：有 rank M_t 原子表示测度 ⇔ M_t⪰0 且存在平坦延拓 M_{t+1}。notes/30 的「⇔」成立，但漏写了 M_t⪰0 这个条件；综述是实多元版本，原文（复矩）措辞未核 | refs/curto-fialkow-flat-extension.txt |
| Spitzer 恒等式 | Rota–Baxter 版本原文（Ebrahimi-Fard–Guo–Kreimer hep-th/0407082 定理 3.1 及其后）；Spitzer 1956 未取 | exp(R(log(1−ax)^{−1})) = Σ xⁿ R(R(…R(a)a…)a)；非交换推广给出 1+a 的唯一分解，文中称代数 Birkhoff 分解 | 该文全文没有「Wiener–Hopf」一词；notes/30 把它归入 Wiener–Hopf 是我的归并，仍是指挥判断 | refs/spitzer-identity.txt |
| Tate 1968 | **原文**（numdam，OCR 错字多） | 留数用有限势算子的迹定义；引言明写：留数和为零「直接来自 H⁰(X,O_X)、H¹(X,O_X) 的有限性」 | 与 §2 (c) 一致 | refs/tate-residues-1968.txt |
| Widom 的 Szegő 证明 / Helton–Howe–Pincus | 权威综述（Deift–Its–Krasovsky arXiv:1207.4990 式 (72)–(76) 及其后）；Widom 1976 原文未取 | det T_n(φ)/e^{n(log φ)₀} → det T(φ⁻¹)T(φ)；det e^A e^B e^{−A} e^{−B} = e^{tr[A,B]}（[A,B] 迹类）；由此得 e^{E(φ)} | 与 §2 (b) 一致（综述写的次序是 T(φ⁻¹)T(φ)） | refs/widom-szego-commutator.txt |
| Avron–Seiler–Simon | 同作者姊妹篇原文（CMP 159，§2 命题 2.2、2.3）；JFA 1994 原文未取到 | (P−Q)^{2n+1} 迹类 ⇒ Index(P,Q) = Tr(P−Q)^{2n+1}；Tr(P−Q)^{2n+3} = Tr(P−Q)^{2n+1} | 一致 | refs/avron-seiler-simon-1994.txt |
| 集合协方差图 | **原文**（Galerne, Image Anal. Stereol. 30 (2011) 摘要与定理 13、14） | g_A(y) = vol(A∩(y+A))；g_A 在原点的方向导数 = 方向变差；g_A Lipschitz ⇔ A 有有限周长 | notes/30 的 γ_I 就是离散的 |I|−g_I，已有名字：协方差图/变差函数（Matheron）。**改用此名。** | refs/galerne-covariogram.txt |
| Arbarello–De Concini–Kac | 只到二手描述（Takhtajan arXiv:0812.0169 引言；Anderson–Pablos Romo math/0207311 引言） | 把 tame symbol 解释为中心扩张里的换位子，按 Tate 的方式由 H⁰、H¹ 有限维推出 Weil 互反律 | —— | refs/adk-reciprocity.txt |

仍未核：Coburn 1966、Chebotarev/Tao、Calderón–Fedosov、Pressley–Segal、穿孔/缩短对偶、Gibbs、有限截面法。
「截断秩型」的先行工作：T24 已查到并读了陈述——它换算后就是可表示 bimatroid（Schrijver 的 linking system；Kung）的相对秩在两族下集上的限制；胞腔是 Bolognini–Sentinelli 的 (Q,P)-cell；单个条目是 Kim–Mémoli 的广义秩。**即日起改称「受限 bimatroid 相对秩」**，我们多看到的是：用两族窗上的数值等式识别置换胞腔的判据及 4rs+2r 的查询上界（草稿，未审）。

## 6　没有做到的
- 引理 1–3 都是一行恒等式；本轮的「统一」是把已知定理排进一张表，并指出表里缺的一层。**没有新的非平凡引理**；有没有，看 T25。
- §2 (a)(b)(c) 是推导梗概，每条靠一条已知定理（Calderón–Fedosov、Helton–Howe–Pincus、Tate），不是本工程的证明。
- 「Coburn = P¹ 线丛消没」很可能是行内常识（Birkhoff 分解 ↔ Grothendieck 分裂），未查到也未查否。

## 勘误（2026-12-11 第 12 轮，据 R10 审稿；原文未删）
- §1 引理 2 推论末句：γ(h)=max(h,0)+max(−h,0) 只在带宽内（|h|≤r，r≤n/2，r≤M−n）成立。反例：M=8，I={0,1}，h=3，越界数为 2。任意窗的偶性 γ_I(h)=γ_I(−h) 与总迹对称性不受影响。
- §1 引理 3 零度定理：ker(p_{A^c} a p_{B₀}) 须理解为矩形块的右核（定义域 V_{B₀}），且 a 可逆；按全空间取核为假（a=1，V=k²，A=∅，B₀={1}）。
- §1 引理 1 后的读法（Connes）与引理 3 后的 Brill–Noether 对照只是类比，R10 未予通过。
- 升级：引理 1 (i)(ii)(iii)、引理 2 带宽内各式、引理 3 的对偶与 Euler 式，按上述读法为 `[本工程已证]`（R10 通过；证明在本文件 §1）。
