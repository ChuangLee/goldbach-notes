# X54 · 独立审查 · 两张对数格上的全割下界

[推过] 读过题面 PARITY、CHAIN、AP。先独立推下界，收到主路的上界消息之后把下界推进到含奇异级数的量级。以下仅需光滑截断、两次正交、素数定理的 Siegel–Walfisz 形式、Vaughan 界和整数最大流。

## 1　量词与查询

$X$ 趋于无穷，$L=\log X$，取预定的 $Z=Z(X)$ 满足 $Z/(L\log L)\to\infty$ 与 $Z\le\sqrt X$，例如 $L(\log L)^2$。$N$ 为 $[1.5X,1.65X]$ 的偶数。记
$$
\mathfrak S(N)=\sum_{q\ge1}\frac{\mu(q)^2 c_q(N)}{\varphi(q)^2},\qquad
\mathcal P_N=\{X/2<x\le X:X/2<N-x\le X,\ N-x\text{ 是素数}\}.
$$
这里 $c_q$ 为 Ramanujan 和。除 $o(X)$ 个中心外，**同时对每个实数 $\sqrt X\le U\le X/Z$**，可在 $\mathcal P_N$ 取
$$
 T\gg\min\{U/L,\ \mathfrak S(N)X/L^3\}                                    \tag{1}
$$
条路径。每条由 $O(1+\log(U/\sqrt X))$ 个不同半素数行和一条素数行组成，所有行 $x\in(.67X,.98X)$。所有路径之间的行也互异。每条路径的两个端点均为大于 $U$ 的不同素数，不同路径端点互异。内部素数可跨路径重用。对路径的半素数行从左到右赋 $-,+,-,\dots,-$，另给素数行正号，得向量 $w_i$，满足

* $A_d(w_i)=\sum_{d\mid x}w_i(x)=0$ 对全部 $1\le d\le U$，$G(w_i)=1$。
* 对任一 $d>U$，所有 $w_i$ 中至多一个在某个 $d\mid x$ 的地址非零。因为除端点外，大于 $U$ 的因子只剩行本身。
* 对任一 $1<d<cX/U$，全部 $w_i$ 逐行均为零于 $d\mid x$ 的地址，其中 $c>0$ 绝对。对任一合数 $1<d\le .67X$ 同样如此。还可免费送出所有未被本次所选格子覆盖的真因子地址，行本身单独保留。

以各路径负号行和路径外所有合数行为 $F$，各 $E_S=F+\sum_{i\in S}w_i$ 仍为真实无重复子表，$G(E_S)=|S|$。因此 $T$ 个向量在任意域上线性独立，有 $2^T$ 张子表。负号总数随路径递增，不超过 $O(TL)$。按 (1) 的右边取足够小的固定比例，$E_S$ 均只比完整表少 $O(\mathfrak S(N)X/L^2)$ 条行。

给定所有 $d\le U$ 的整窗目标类计数，任问 $d>U$ 时甚至给出该 $d$ 所有满足 $d\mid x$ 的具体子表地址。沿 $F$ 的应答记录，少于 $T$ 问必有一个 $E_{\{i\}}$ 同答。任何双边错误概率 $\le\varepsilon<1/2$ 的随机算法，在 $F$ 上期望查询次数至少 $(1-2\varepsilon)T$。确实，对 $F$ 与 $E_{\{i\}}$ 用同一随机串，输出不同的概率至少 $1-2\varepsilon$，故在 $F$ 上至少以此概率问到第 $i$ 支。再对 $i$ 求和。

若所有查询仅给出 **计数**，固定小模免费范围降到任意 $U\le X/Z$ 时，可直接取 $U_0=X/Z$ 的同一族，得到 $\gg\mathfrak S(N)X/L^3$ 下界，只需再令 $Z=o(L^2/\log L)$，例如前述 $L(\log L)^2$。这里用了 $\mathfrak S(N)\ll\log\log X$。若查询附送具体地址，$U<d\le U_0$ 的内部顶点可以一次命中多支，须应用 (1) 的原阈值。对固定的 $U=X^u$，$1/2\le u<1$，(1) 的逐行结论为 $\gg U/L$。

## 2　两张网格覆盖全部实阈值

令 $a=.67X,b=.98X,W=\log(b/a),h=W/2$。$\sigma=\pm1$ 两种相位各取
$$
 D_\sigma=\sqrt{b e^{-W/4}}e^{\sigma h/8}.
$$
设 $A_j$ 与 $B_j$ 是以 $D_\sigma\exp(jh+h/16)$、$D_\sigma\exp(jh-h/16)$ 为中心、对数半径 $h/32$ 的开段中的素数。每张格内各段互不相交。用有向边
$$
 A_j\longrightarrow B_{-j},\qquad B_{-j}\longrightarrow A_{j-1}
$$
连接所有使 $p=N-dt$ 为真素数的点对 $(d,t)$。第一种边的积中心为 $b\exp(-W/4+\sigma W/8)$，第二种再乘 $e^{-W/2}$。积的对数误差小于 $W/32$，故所有积严格在 $(a,b)$，$p$ 总在 $(.52X,.98X)$。唯一分解保证所有边的原始行不重。

对任意 $U$，选一张格使 $\log U$ 到其每个 $\log D_\sigma+jh$ 的距离都大于 $3h/32$。两格相距 $h/4>6h/32$，故可选。取首个 $D_\sigma e^{kh}>U$ 的整数 $k$，此时 $k\ge1$。依次走
$$
 A_k,B_{-k},A_{k-1},B_{1-k},\ldots,A_{-k},B_k.
$$
恰有 $4k+1$ 条边，两端所有顶点大于 $U$，内部所有顶点小于 $U$。两端尺度 $\asymp U$，最小尺度 $\asymp X/U$。各相位预留至 $U=X/Z$ 所需的最大 $k$ 再加一层。所有 $U$ 合用的有序相邻段对连同反向只有 $O(L)$ 个，给定任一对的首段或末段尺度落在某个二倍段中只有 $O(1)$ 种可能。以下常数均与 $X,N,U,Z$ 无关。

## 3　核心读数与割

写 $\mathcal D,\mathcal Y$ 为任一有序相邻段，实尺度 $D,Y$，点数 $n_D,n_Y$。有 $DY\asymp X,\ D,Y\gg Z,\ n_D\asymp D/\log D,\ n_Y\asymp Y/\log Y$。对 $d\in\mathcal D$ 定义
$$
 H_{D,Y}(N,d)=\sum_{t\in\mathcal Y:\ N-dt\ {\rm prime}}\log(N-dt),\qquad
 e_{D,Y}(N)=\frac1{n_D}\sum_{d\in\mathcal D}\left|H_{D,Y}(N,d)/n_Y-\mathfrak S(N)\right|.
$$
下两节给出
$$
 \frac1X\sum_N\ \sum_{(D,Y)}e_{D,Y}(N)=o(1).                       \tag{2}
$$
因此除 $o(X)$ 个中心外，所有方向全部相加的误差为 $o(1)$。偶数的 $\mathfrak S(N)$ 有绝对正下界。

给源点到第一段和末段到汇点每个点各连单位容量边，全部原有边也给单位容量。对任意割，令 $f_i$ 是第 $i$ 段仍在源侧的点的比例，$n_i$ 为段点数。相邻两段的源侧诸点全部出边权与下一段源侧诸点全部入边权之差不超过跨割正向边的总权，而每边权至多 $L$。故第 $i$ 处的跨割正向边数 $C_i$ 满足
$$
 f_i-f_{i+1}\ \le\
 \frac{L C_i}{\mathfrak S(N)n_i n_{i+1}}+
 \frac{e_{i,i+1}(N)+e_{i+1,i}(N)}{\mathfrak S(N)}.
$$
首尾的割容量分别为 $n_0(1-f_0)$ 和 $n_m f_m$。求和得全割容量至少
$$
 (1-o(1))\min\left(n_0,n_m,\min_{i<m}\frac{\mathfrak S(N)n_i n_{i+1}}L\right).
$$
这就是 (1)。整数最大流分解成边互斥路径，端口也互斥。单独用素数指示与同一 $S$ 做 $d=1$ 的几乎处处估计，在 $(a,b)$ 有 $\sim (b-a)\mathfrak S(N)/L^2$ 个素数行，故每条路径可另配一行。这一步也可直接由 AP §1 的 $d=1,M=1$ 得到。

## 4　主弧只替换首端

取光滑函数 $\chi$ 紧支撑于 $(.5,1)$，在 $[.52,.98]$ 为 1。写
$$
 S(\alpha)=\sum_p(\log p)\chi(p/X)e(p\alpha),\qquad
 T(\alpha)=\sum_{t\in\mathcal Y}e(t\alpha).
$$
$H_{D,Y}$ 为 $S(\alpha)T(d\alpha)$ 的第 $N$ 个 Fourier 系数。取 $Q=L^{200}$，所有既约分数 $r/q,\ q\le Q$ 取半宽 $Q/X$ 的弧。只对 $S$ 应用 Siegel–Walfisz 和分部求和。主项为
$$
 \frac{\mu(q)}{\varphi(q)}\int \chi(v/X)e(v\beta)\,dv,\qquad
 \beta=\alpha-r/q .
$$
因主积分对 $X|\beta|$ 任意阶衰减，可对每个 $t$ 单独补至全实轴。弧的总长 $O(Q^3/X)$，SW 误差和 Fourier 尾可压至任意负对数幂。除以 $n_Y$ 后得到
$$
 \sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}
 \sum_{r\bmod q}^{*} e(-Nr/q)
 \frac1{n_Y}\sum_{t\in\mathcal Y}e(dtr/q)+O(L^{-50}).              \tag{3}
$$
这是光滑首端和真实小端分开的作用。小端可以比 $Q$ 小很多。

取 $R=\min(Q,(\log Y)^{32},D/3)$，尺度取段中心，故 $d>D/3$。对 $q\le R$，SW 用在 $t$ 上，因 $d$ 为素数且 $(d,q)=1$，其均值为 $\mu(q)/\varphi(q)$，总误差 $O((\log Y)^{-20})$。补齐奇异级数的平均绝对尾 $\ll R^{-1/2}$。例如用 $|c_q(N)|\le\sum_{s\mid q,\ s\mid N}s$，对 $1\le N\le 2X$ 平均上界为 $O(\tau(q))$，再对 $q$ 求和。

在 $R<q\le Q$ 的部分，直接对 $N$ 取均方。不同频率的距离至少 $Q^{-2}$，有 $O(Q^2)$ 个频率。展开几何和、用 $2|uv|\le |u|^2+|v|^2$，均方至多绝对常数倍的系数平方和，因 $Q^4=o(X)$。对每个 $q$ 扩至全部 $r$，正交给
$$
 \sum_{r\bmod q}^{*}\left|n_Y^{-1}\sum_{t\in\mathcal Y}e(dtr/q)\right|^2
 \le \frac q{n_Y^2}\#\{t,t'\in\mathcal Y:q/(q,d)\mid t-t'\}
 \ll q\log Y\left(\frac{(q,d)}q+\frac1Y\right).
$$
故该尾均方
$$
 \ll \log Y\left(\frac1R+\frac{1_{d\le Q}}d+\frac{\log(2Q)}Y\right). \tag{4}
$$
这里 $\sum_{q\le v}(q/\varphi(q))^2\ll v$ 来自把乘法函数展开为平方自由因子的和，每个素数新增系数 $O(1/p)$，平均时再除以 $p$。因此 $\sum_{q>R}1/\varphi(q)^2\ll1/R$，$\sum_{q\le Q}q/\varphi(q)^2\ll\log(2Q)$。对 $(q,d)>1$ 的项用 $d$ 素、$\varphi(dj)\ge\varphi(d)\varphi(j)$。

将 (4) 开方求和。$1/R$ 分成 $1/Q+(\log Y)^{-32}+3/D$。三项总贡献分别 $\ll L^{3/2}/\sqrt Q,\ (\log Z)^{-14},\sqrt{L/Z}$。其余两项总贡献 $\ll\sqrt{L/Z}+\sqrt{(\log Z)\log(2Q)/Z}$。这是由于每个对数尺度只出现常数次，负幂按几何级数求和。低分母误差和奇异级数尾也可求和。合计 $o(1)$。

## 5　小弧分三种尺度

有 $\int|S|^2\ll XL$。令 $V_{D,Y}$ 为 $H_{D,Y}$ 的小弧部分除以 $n_Y$ 后，对所有 $N\le2X,d\in\mathcal D$ 的均方，分母取 $Xn_D$。

**小端是 $Y\le L^{40}$。** 按 $N$ 用 Parseval，再把 $|T(d\alpha)|^2$ 按 $t,t'$ 展开。对角贡献 $\ll L/n_Y$。非对角出现 $\sum_{d\in\mathcal D}e(kd\alpha)$，其中 $0<|k|\ll L^{40}$。用 Dirichlet 取 $k\alpha$ 的既约近似分母 $q\le\lceil D/L^{80}\rceil$，误差 $\le L^{80}/(qD)$ 且 $\le q^{-2}$。若 $q\le L^{80}$，则 $\alpha$ 距某个分母 $\ll L^{120}$ 的有理点 $\ll L^{120}/X$，与小弧矛盾。故 Vaughan 素数指数和界、去素数高次幂、分部求和给非对角指数和 $\ll D L^{-35}$。于是
$$
 V_{D,Y}\ll L\log Y/Y+L^{-33}.
$$

**小端是 $D\le L^{40}$。** 小弧上对 $S$ 用 Vaughan 界 $\ll X L^{-90}$，再用 $\int|T(d\alpha)|^2=n_Y$，故 $V_{D,Y}\ll (X/n_Y)L^{-180}\ll L^{-139}$。

**两端皆大于 $L^{40}$。** 用 AP §3 的分块。选 $Q<q\le\lceil X/Q\rceil$ 的既约近似，误差 $\le q^{-2}$。扩至所有整数 $d\asymp D$，则
$$
 \sum_{d\asymp D}|T(d\alpha)|^2
 \ll Y\{D+(Y/q+1)(D+q\log q)\}
 \ll DY^2(L/Y+L/D+L/Q).
$$
乘 $\int|S|^2$，除以 $X n_D n_Y^2$，得 $V_{D,Y}\ll L^{-35}$。

于是所有 $V_{D,Y}^{1/2}$ 之和 $\ll\sqrt{L\log Z/Z}+o(1)=o(1)$。配上主弧即 (2)。

## 6　边界、可复核的反向观测

* 对只由平方自由半素数行和单素数行构成的单支，若要求支与支的 $d>U$ 地址互斥，则路径数 $\ll U/L$。手段是把每个可见顶点的相反符号边配起来，从奇长迹取端点。端点 $u>U$ 的首边邻点 $v$ 的下一条边必须通向 $\le U$ 的素数，除非该迹只有一条或两条边。奇长一条边会使积大于 $U^2\ge X$。故 $v>a/U$，$u<bU/a<2U$，端口总数至多 $\pi(2U)$。这一论证也给全体半素数单支的逐行查询上界。
* 任取格中某个固定内部尺度，若不要求大于 $U$，对该段逐素数索取全部地址可以一次命中全部路径。计数与逐行地址的量词在这里不可交换。
* $U$ 增至固定比例 $c_0X$ 时，几乎处处存在路径的断言会失败。取所有 $\le 1/c_0$ 素数的公倍数的偶倍数 $N$，正比例中心都在内。大端点的另一素因子只能 $\le1/c_0$，迫使 $N-x$ 被该素因子整除。

## 7　来源

* [Jordan Bell, Vinogradov’s estimate for exponential sums over primes](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/) 读导言、§2 的起始定义、末段 Theorem 7 的逼近条件及三项界。用于 §5。
* [Adam Harper, Elementary Analytic Methods Lecture Notes 2](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11) 第 11 页 §7 的 Siegel–Walfisz 公式，邻接的定理 7.1、7.2 只作比对。用于 §4 和素数计数。
* [MathWorld, Siegel-Walfisz Theorem](https://mathworld.wolfram.com/Siegel-WalfiszTheorem.html) 主式及模数范围交叉核查。
* [A higher-dimensional Siegel-Walfisz theorem](https://arxiv.org/abs/1607.06625) 阅读摘要、引言定理 1.1 前后及例 1.2、1.3 的题述。用于考虑 $Z\ll L\log L$ 时以两步共邻点替代一步度数的方向，本证明未使用。
* 其余检索摘要在 [sources-query.json](sources-query.json)。本网格、全割论证、平均顺序和阈值由本次推导，未作全面查新。

## 8　只给大模窗口时的两个反向公式

[推过] 以下窗口是另一种计费规则。取 $a=X/2,b=X$，也可用任意 $b/2\le a<b$ 的基本窗。$\sqrt b\le U<a$。给一张无重复子表 $E\subset(a,b]$，$A_d$ 是其整窗计数，$A_d(c,b]$ 是同时满足 $d\mid x$ 与 $c<x\le b$ 的计数。所有 $d\le U$ 只给整窗计数。对 $d>U$ 每问给一个任意区间的计数。式 (1) 仍成立，因同模全部逐行地址包含任意区间的答案。

**方自由半素数与单素数。** 若只许这两类行，记 $H$ 为含 $>U$ 素因子的半素数行数。下面 $p,q$ 只取素数。
$$
 H=\sum_{p\le a/U}A_p+
 \sum_{U<q\le bU/a}A_q(qa/U,b],\qquad
 G=A_1-\frac{H+\sum_{p\le U}A_p}2 .                               \tag{5}
$$
第一项的行自动有大素因子。剩余有大素因子的半素数恰为 $x=pq,\ p>a/U,\ q>U$，这就是第二项。因 $U<a$ 且本节的有价窗口可能包含素数行 $x=q$，须用 $qa/U>q$ 排除之，式中已经满足。若 $bU/a>U$ 很大则 $q$ 仍仅到 $O(U)$。最后一式把每个半素数计两遍。由此精确值仅需 $O(U/\log X)$ 个付费窗口。结合 (1)，固定 $U=X^u,\ 1/2\le u<1$ 时该域的查询数为 $\Theta(U/L)$。使用下界族时只将各支的负号行加入 $F$，不加入域外合数。

**任意子表。** 写 $\omega(x)$ 为不同素因子数。对每个 $r\le\sqrt b$ 取
$$
 y_r=\min(a/U,\sqrt a/r),\qquad
 B_r=2\sum_{d\le y_r} A_{r^2d}
    +\sum_{y_r<d\le b/(r^2 y_r)} A_{r^2d}(\max(a,r^2 d y_r),b].
$$
$B_r$ 等于对所有 $r^2\mid x$ 的行累加 $\tau(x/r^2)$。因为 $y_r<\sqrt{x/r^2}$，小因子及其补因子由第一项各计一次，两个因子都大于 $y_r$ 时由第二项计。若 $r^2d\le U$，则 $r^2d y_r\le a$，只需整窗。对 $r\le U/\sqrt a$，每个 $r$ 至多用 $O(U/r^2)$ 问。对其余 $r$ 至多用 $O(\sqrt X/r)$ 问。

由逐素数幂展开 $\sum_{r^2\mid x}\mu(r)\tau(x/r^2)=2^{\omega(x)}$，得
$$
 G(E)\equiv \frac12\sum_{r\le\sqrt b}\mu(r)B_r-
 \sum_{\substack{a<p^k\le b\\ k\ge2}}A_{p^k}\pmod2.                   \tag{6}
$$
先在整数中求和并除以二。最后一项至多 $O(\sqrt X)$ 问，因 $p^k>a\ge b/2$，整窗只可能包含它本身。共 $O(U+\sqrt X\log X)$ 问。此式对任意整数重数也成立。对固定 $u\in(1/2,1)$，它把任意表的奇偶查询上界降到 $O(U)$。与纯整窗模型的 $\gg \mathfrak S(N)X/L^3$ 相比，两种接口的幂次不同。

## 9　独立实验与证书

[数值] 生成用 python3 -B check.py 与 python3 -B upper.py，在各命令后加 --verify 直接验存档。只用标准库。cuts.json 每项提供 spec、paths、prime_rows、cut_source 和 checks。核验从真实整数重筛素数、重构允许图、逐条验证路径、全集原始行互异、窗口内首端真素性、每支所有 $d\le U$ 的残差、所有高模地址的分支数。检查割时只计算从所给源侧通往补集的真实边数并与路径数比较，无须重新运行最大流。割的极值针对所选图。

| 图 | X | N | U | 路径数与割容量 | 半素数边长 | 改动地址数 |
|---|---:|---:|---:|---:|---:|---:|
| 两格 | 100000000 | 150150000 | 11000 | 14 | 5 | 84 |
| 两格 | 100000000 | 150150000 | 15500 | 14 | 13 | 196 |
| 两格 | 100000000 | 160000002 | 15500 | 3 | 13 | 42 |
| 两格 | 100000000 | 150150000 | 294706 | 0 | 空层 | 0 |
| 宽图 | 100000000 | 150150000 | 294706 | 1373 | 47–57 | 70758 |
| 宽图 | 10000000 | 15015000 | 38493 | 194 | 35–43 | 7744 |
| 宽图 | 10000000 | 16216200 | 38493 | 204 | 37–43 | 8326 |

宽图把素数按固定哈希分左右。乘积高于几何平均数时朝右，低于几何平均数时朝左。两个外端口只允许高边，内部可使用所有合法边。每两步左点变小、右点变大。此图用于有限规模检验。第四例有空层，同输入换宽图后出现 1373 支。其 $d=281$ 的低模前缀 $x\le80321321$ 可同时检测 319 支。其余非空实例也分别保留最强低模前缀及具体截止位置。每个 $d>U$ 都只命中至多一支。

upper.json 按八种 $(a,b,N,U)$ 生成式 (5)、(6) 的查询表，先逐行核对低模没有使用窗口，再对共 275768 个整数逐行核对恒等式。式 (5) 在其定义域上核对，式 (6) 用模四整数核对。$a=50000,b=100000,N=159236,U=763$ 时基本窗内有 3602 行，596 行为真表示，半素数和单素数域共 1816 行。式 (5) 用 106 个有价窗口，式 (6) 合并同一窗口及删去模四零系数后用 1474 个有价窗口、1278 个大模数。

[灵感] 当 $X/U$ 降至 $L\log L$ 时，小端对角误差与主项同阶。下一次将小端两素数间的共同大端作为一次连接，优先统计占用不均与同一大端的重用。对一般表的区间上界，下一次试消去 (6) 中付费标签有小素因子的部分。
