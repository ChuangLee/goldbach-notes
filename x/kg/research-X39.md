# [B] 外部进展与固定和上的双合数相关

## X39　先问哪条结果能进入整数的逐目标估计

2026-12-15 · [B] · 树 36。数值试验的输入与两套对照见[原计划](../../experiments/X39/plan.json)。

### 1　从社区原件回到全树

[知乎原帖](https://zhuanlan.zhihu.com/p/2115910517739082842)是索引。按[主仓固定快照](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/877763f2819ed34b4be3d6cac0de9ba53e854ecb/research/gaps.json)重放现有的 [pull.py](gp/pull.py)。与本地 7cdbc5d 相比，59 → 64 轨，1,406 → 1,453 条。原有压缩记录逐条相同。[47 个新增编号](../../experiments/X39/upstream.json)分给高斯双点 6、高阶一致性 7、小域 14、薄素数 12、跨基配对 3、比值 3、有号因子窗 2。全表标有 claims_closed 的仍是 11 条。主仓任务、独立发布包和论文各有时间线，这次只刷新缺口图及下列阅读记录。

| 调研 | 复用 | 在什么地方停下 |
|---|---|---|
| [小域与特征二](surveys/X39-field.json) | [Du 的原文](https://hexagonmath.org/2612.02006v1)先在任意固定特征把孪生素数化到两端的光滑除数和。每端保留次数比例 $\le 1/2-\delta$ 的 $E$，在余因子 $F/E$ 上取 Möbius。 | [Lean 声明](https://github.com/OurGoldbachProofs/char2-twin-primes-goldbach/blob/main/Results.lean)给固定特征二有限域上次数 $n,n-1$ 的不可约分拆。$q=2$ 要求 $T(T+1)\mid H$。取 $X_0=X_*+\pi x^2$ 可冻结 $(\pi X_0)'$ 且余下约一半自由度，整数缺这个操作。 |
| [两点相关](surveys/X39-two.json) | [移动平移](https://github.com/OurGoldbachProofs/liouville-uniform-shifts/blob/main/Conjectures/Goldbach/ChowlaLiouvilleUniformShifts.lean)可让 $1\le h\le N$ 共用起点。[反射 CK](../../notes/06-corradi-katai-transfer.md)已有 $N-n$。[EPS](https://github.com/Visio-Vanitas/all-scales-eps-elliott/blob/main/lean/AllScalesEPSElliott/UnconditionalMain.lean)把两端粗数留在平移和内。 | $N-mk,N-m'k$ 的斜率不等。EPS 的 $z\le\exp((\log X)^{c_z})$ 够不到 $X^\eta$。[Aquila 定理 A](https://hexagonmath.org/pdf/2612.00985v1#page=1)允许大模，但取的是指定主剩余类，增强输入下 $c<1/2$ 的节省也盖不住 X18 逐段取绝对值的代价。 |
| [逐目标与例外集](surveys/X39-integer.json) | [11 号稿 RCI](https://github.com/OurGoldbachProofs/anon-manuscript/tree/main/conditional-reductions/11-rci-hardness-implies-goldbach-and-hl)的命中守恒接 X21、X22。[特殊素数加粗 P₆](https://github.com/OurGoldbachProofs/fi-prime-plus-p6)可借筛源。 | [Droll](https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier)无假设 Lean 表给 $\theta>29/225$。[Wang](https://hexagonmath.org/2612.00686v1) 的 .12348 带对数因子，[18 号稿](https://github.com/OurGoldbachProofs/anon-manuscript/tree/main/18-thin-prime-and-fixed-q-goldbach-exceptional-sets)报 .123479985，分别保留所需假设。一个漏点需能生成一族坏点才用得上。 |
| [社区在攻问题](surveys/X39-front.json) | 上游 1.1.4 的固定对称窗要求 $\lvert 1+\mathcal Q_N\rvert\ge(\log\log N)^{-1/6}$。3.5.1 在特定行列式生成的危险频段要求再省 .09。 | 两项都开放。对照 EO 须统一权、截高、导子和归一化。全算子范数比一个指定方向强得多。 |
| [旁支](surveys/X39-side.json) | 短区间光滑数、高斯素数平方和、素数间隔排序、递推零集等，保留各自对象与证据。 | 例如整数 Skolem 的有效零集与固定阶复杂度分开。 |
| [两端合数](surveys/X39-pairs.json) | 用 [Goldston–Yıldırım 的截断和](https://arxiv.org/pdf/math/0111212)做整数试验，反射、余项和配对依下文。 | 半素数表示的存在性保不住两端权和异号损失。 |

[依赖预印本: Du、Aquila、Wang、社区 17、18 号稿] 上表按原件的陈述、静态源码、验证清单或摘要分别登记，Lean 核验归发布者。下文第 2 至 5 节的整数计算独立于这些手稿。

[数值] 读全树时 79 条最小路线中 MKcenter 见于 7 条，MKupper 和 RFbase 各 5 条。SCbase 和 SCscreen 各在 4 条未分配的路线中。这里数的是前提复用，路线彼此重叠。

**第一选择，固定同一枚 $q$ 的条件偏差。** [推过] 11 号稿的守恒式说，若素数子集零命中，整组的命中必须由合数承担。把它落实到 [X22 的分组比较](research-shell-pair.md)。在 $N^{1/8}<q\le N^{.495}$ 内固定 $q$，只取 $n=qw$ 且 $P^-(w)>(\sqrt N/q)^{1/6}$。$H$ 表示 $q$ 为最小素因子，$C$ 表示另有更小素因子。对同一组的普通质量 $h,c$ 和反射端素数质量 $x,y$，保留原归一化。X22 已推出，在 SCbase、SCscreen 成立时，若中央表示相对稀少，则任意分组有
$$
 \liminf\sum_i\frac{(c_i x_i-\frac65 h_i y_i)_+}{c_i+\frac65h_i}\ \ge .023599 .
$$
攻上极限 $\le .02$ 即可。只需识别“同一 $q$ 成为最小因子”能否使 $N-qw$ 的素数命中率高出五分之一，以及有多少质量能出现这种偏差。无需对任意测试证明不可区分性。R20 询问的剩余类极大值见 [X27 的 max](surveys/X27-pattern.json)，固定指数格过渡和端点差仍需单审。

**第二选择，让合数在两端出现。** [灵感] 下文把 [X18](research-short.md)、[X19](research-even.md) 的截断放到两边，沿用 [X22](research-inverse.md) 的同和约束。新读数有非平方自由项，保留小公因子。与 X22 的 $C,B$ 非最小标记表分开定价。优先估有多少正权能盖过所有异号损失。

**第三选择，去掉一枚标记。** [灵感] 复用 CuOuter 的整除嵌入，把 [R20](../il/R20.il) 的 $K_0-1$ 条带保留在同一 $N$、同一 $\Omega$ 层。比较抽一枚和不抽的有号和。先让 MF 的无标记奇偶偏差或 ST 的固定幂粗层偏差改变这个读数，再尝试估计。两种对手定义在指定行上，套到双端表之前需要给出联合赋值。把非典型项按个数扔掉会丢失这一检验。

### 2　精确门槛和改截止点的限制

[证过] 偶数 $N$，开区间 $I=(N/4,3N/4)\cap\mathbb Z$，$X=|I|$，$L=\log N$，$2\le R<N/4$，$c=\log R$。用有序反射和 $[f,g]=\sum_{n\in I}f(n)g(N-n)$，$P$ 为素数指示。记
$$
 A(n)=\sum_{d\mid n,\ d\le R}\mu(d)\log(R/d),\quad
 C=A-cP,\qquad T=[A,A]-2c[A,P].
$$
在素数上 $A=c$，所以 $C$ 是把 $A$ 限在合数上的表。对称性给出
$$
 c^2[P,P]=[C,C]-T .
$$
设 $C_\pm=(\pm C)_+$，$D=C\,1_{\Omega=2}$，$D_v=D\,1_{P^-\le R}$。对 $n=pq$，$p\le q$，若 $q\ge R$ 或 $p=q$，则 $A(n)=\min(c,\log p)$。若 $p<q<R$，则 $A(n)=\log(n/R)>0$。故
$$
 W=[D_v,D_v]-2[C_+,C_-]\ \le\ [C,C].
$$
正项只拿两端都露出一个小因子的半素数，异号项全部付清。$W>T$ 就在该区间有解。有限门槛只用单端素数标签与短除数，判据的合数表另取精确分解。

令 $A_i,c_i,C_i$ 对应任意多个截止点，$F_i=A_i/c_i$。在同一个 $N,I$ 上
$$
 [C_i/c_i,C_j/c_j]=[F_i,F_j]-[P,F_i]-[P,F_j]+[P,P].
$$
前三项一经给定，剩下的是每格完全相同的一个数。任何系数总和为零的线性对比都把目标一并消去。新信息要从合数层里分别取得，单纯添加截止点无法决定这个量。

### 3　固定在半层以下

[推过] 沿充分大偶数，固定 $0<\alpha<1/2$，$R=\lfloor N^\alpha\rfloor$。以 [X17](research-comb.md) 的奇异级数 $S=\mathfrak S(N)$ 归一。此处使用普通 BV，换成 $\lfloor\sqrt N/2\rfloor$ 的数值组只比较精确门槛。
$$
 [A,A]=SX+o(X),\qquad [A,P]=SX/L+o(X/L),\qquad
 T/(SX)=1-2\alpha+o(1).
$$

展开第一式。令 $\ell_d=(\log(R/d))_+$，CRT 舍入总计 $O(R^2 L^2)$，主项除以 $X$ 得
$$
 \sum_{(d,e)\mid N}\frac{\mu(d)\mu(e)\ell_d\ell_e}{\operatorname{lcm}(d,e)}.
$$
第二式在 $p\equiv N\bmod d$ 上使用[最大端点 BV](https://arxiv.org/pdf/math/0412220#page=13)及部分求和。$p>R$ 使 $(d,N)>1$ 的贡献为零。因 $|\ell_d|\le L$，求和误差可取 $O_A(X/L^A)$，主项是 $\int_{N/4}^{3N/4}dt/\log t$ 乘 $\sum_{(d,N)=1}\mu(d)\ell_d/\varphi(d)$。两端点差异只花常数行的除数界。

两组无对数权系数的 Dirichlet 级数局部因子分别是
$$
 1-p^{-1-s}-p^{-1-t}+1_{p\mid N}p^{-1-s-t},
 \qquad 1-1_{p\nmid N}\frac{p^{-s}}{p-1}.
$$
对每个变量抽去 $1/\zeta(1+s)$ 型因子，余下 Euler 积在原点逐素数同为 $(1-2/p+1_{p\mid N}/p)/(1-1/p)^2$，乘积为 $S$。说明一致性。余下系数去掉首项后，按绝对值计的第 $j$ 次对数矩，对 $p\nmid N$ 为 $O_j((1+\log p)^j/p^2)$，对 $p\mid N$ 为 $O_j((1+\log p)^j/p)$。前者可和，后者以 $p=L^2$ 分段，用 Mertens 和 $\sum_{p\mid N}\log p\le L$。零阶绝对乘积和各固定阶全局对数矩均为 $(1+\log L)^{O_j(1)}$。在卷积中任一外因子 $>\sqrt R$ 的尾部用高阶矩压到 $o(1)$。余部逐变量用 PNT 推论
$$
 \sum_{k\le y}\frac{\mu(k)}k\log(y/k)=1+O_A((\log(2y))^{-A}),
$$
其中 $y\ge\sqrt R$，尾部只需全域有界。故两组加权和均为 $S+o(1)$。最后用 $S\ll 1+\log L$ 吸收对数积分的次项。

[灵感] 取 $\alpha=9/20$，可把问题定成
$$
 \liminf_{2\mid N,\ N\to\infty} W/(SX)>1/10 .
$$
待攻的是这个有号下界。试验比较的是各自的有限 $T$，没有把它换成 $SX/10$。

### 4　保留公因子的同和还原

[证过] 对每个合数写 $n=au$，$a=P^-(n)$，把 $a$ 和该端权挂在列 $u$。另一端写 $bv$。给一对列，设 $g=(u,v)$。若 $g\nmid N$ 则没有配对。否则只查
$$
 a\equiv (N/g)\overline{(u/g)}\pmod{v/g},\qquad
 \frac{N}{4u}<a<\frac{3N}{4u},\qquad b=\frac{N-au}{v}.
$$
模 1 时取全部整数。检查两列是否各有该条目，保留所有提升。每个真实有序配对出现恰好一次。每次检验也都满足整数和为 $N$。

[推过] 对 $W$，$\alpha=9/20$，可先丢弃 $g>N^{1/20}$。这些行的两端都是 $g$ 的倍数，故行数至多 $\sum_{g\mid N,\ g>N^{1/20}}N/g\le N^{19/20+o(1)}$。单行权绝对值至多 $L^2\tau(n)\tau(N-n)=N^{o(1)}$。剩下每格至多一个提升。

- 正项有 $u,v>N/(4R)$，所以 $uv/g\gg N^{1+1/20}$。
- 异号项的负端至少三枚素因子，余因子至少为原数的 $2/3$ 次幂。另一端的余因子至少为原数的平方根。所以 $uv/g\gg N^{7/6-1/20}$。

两种情形都有 $uv/g>N$，同余步长 $v/g$ 大于允许区间长度。正项的 $u,v$ 为素数。大 $N$ 时剩下的正项必有 $g=1$。异号项要保留所有小 $g\mid N$。下一步可分别估小公因子分组的负项与素数余因子上的正项，取同一 $N$ 结算。

**只查短因子能留下多少。** [证过] 记 $Z=1_{P^->R}$，$V=A-cZ$，$E=Z-P$。则 $C=V+cE$，且 $0\le E\le Z$。定义
$$
 B=[V,V]-2c[Z,V_-]\le [C,C],\quad V_\pm=(\pm V)_+ .
$$
$B$ 只需两端的短因子。精确门槛 $T$ 仍读单端素数。直接展开给出全损失
$$
 c^2[P,P]-(B-T)=c^2[E,E]+2c\big([E,V_+]+[P,V_-]\big).
$$
这与 $W$ 是两种不同的下界。$B$ 累加所有已见合数的同号项，也把负端对面的粗素数当粗合数扣掉。$W$ 只拿一类同号项，却只对真实合数付费。上式把进一步改进的空间限定在三个具体的配对量中。

### 5　固定输入、错位和可重放的反例

[数值] 取 [原组](../../experiments/X39/plan.json)的两个基准及 16 个迁移目标，再取 [可见组](../../experiments/X39/visible-plan.json)的另 16 个目标。上半窗按模 30 分组，将整条记录循环移一位，中点固定。用新配对重算门槛。错位保持各组的单端分布和模 2、3、5 的配合。

| 判据 | 截止点 | 真实过关 | 错位过关 |
|---|---|---:|---:|
| $W$ 改用全部 $D$，原组迁移 | $\lfloor N^{2/5}\rfloor$ | 8/16 | 8/16 |
| 同上 | $\lfloor\sqrt N/2\rfloor$ | 16/16 | 16/16 |
| $W$，可见组 | $\lfloor N^{9/20}\rfloor$ | 16/16 | 16/16 |
| $B$，同一可见组 | 同上 | 13/16 | 14/16 |
| $B$，$N=2^{22}+2i^2+6i+2,\ 0\le i<16$ | 同上 | 11/16 | 6/16 |

- $N=262346,R=147$，用 $D$ 的余量除以 $X$ 为 $-.0149268575$，换半平方根为 $+.1466996718$。可见组的 $\min (W-T)/X=.0216732883$，错位为 $.0288403110$。$B$ 在同地址先失去 $1572866,1572898,1572926$。两批 $B$ 的真实与错位通过数之差变号。通过数还分辨不出固定和的优势。
- [同读数异标签](../../experiments/X39/pairs.json)在原组全部 36 个表中找到。例取 $262346,147$。$65647+196699$ 是双素数，$66097+196249$ 是双半素数。四端都没有 $2,\ldots,147$ 的因子。交换右端两枚同余标签，全部短因子标志、$A$、$[A,A]$、$[A,P]$ 均不动，$[P,P]$ 少 2。这里变的是合成标签，真实地址上的因数分解仍用原表。
- 去掉异号损失会破坏逐项下界。$56+90=146,R=6$，权为 $\log2,\log(5/6)$。同一搜索在 $64\le N\le4096$ 的偶数全窗、$R=\lfloor\sqrt N/2\rfloor$ 没找到 $[D,D]>[C,C]$。
- [逆向小表](../../experiments/X39/inverse.json)的 6 组有序对与直接枚举逐地址一致。$N=840,R=20$ 时删去非互素余因子会漏掉 16 个异号项中的 12 个，包括 $231=3\cdot77,\ 609=3\cdot203$，$g=7$。$N=1504,R=26$ 时还漏去两个正项，含 $611+893$，两列都是 47。

复现用 Python 3、NumPy。四个脚本在标准输出给出同名 JSON。第一项图谱查询核对本次所有调研。第二项沿同一个事实读回条件。

~~~sh
python3 -B x/kg/reuse.py --audit-all X39
python3 -B x/kg state fact:X39-pairs.inverse
python3 -B x/kg prior '粗糙合数不可区分性'
python3 -B experiments/X39/pairs.py
python3 -B experiments/X39/visible.py
python3 -B experiments/X39/inverse.py
python3 -B experiments/X39/flags.py
~~~
