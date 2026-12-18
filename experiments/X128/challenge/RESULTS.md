# X128 · 让真素的每条指定配对都异色

[B] 独立挑战，先见题面，二色题由主路随后补入。[推过]

## 先留真素数和原来的元组表

令 $T_B(L;x)$ 计 $1\le n\le x$ 使 $k$ 个互异整数式 $L_i(n)=a_i n+b_i$ 都落在 $B$。以下对每个固定 $k,C\ge1$、所有 $1\le a_i\le x^C, |b_i|\le x^C$ 一致。记 $T_{\mathbb P,\sigma}$ 为额外指定颜色串 $\sigma$ 后的计数。

**删除。** 任给偶数列 $N_{j+1}\ge 2N_j$。从素数集删掉每个表示 $p+q=N_j$ 中较大的素数，等号时也删。余集 $A$ 满足
$$
N_j\notin A+A,\qquad
0\le T_{\mathbb P}(L;x)-T_A(L;x)
\ll_{k,C} x(\log\log x)^{k+1}/\log^{k+1}x .
$$
于是 $A$ 在每个固定既约余类内相对密度为 1。任何真素平移元组表在 $x/\log^k x$ 尺度的主项均传给同一 $A$。这里对真实表的偏差无条件，写成 Hardy–Littlewood 主项时才用真素相应猜想。

**证明。** 固定受损的槽 $i$ 和中心 $N$。须另有 $N-L_i(n)$ 素。窗口由 $N/2\le L_i(n)\le N-2$ 给出，长度记 $D$。同一 $i$ 的这些窗互斥，总长至多 $x$，有交的中心仅 $O_C(\log x)$ 个。$D<\sqrt x$ 直接加。其余把窗口平移到 $[1,D]$，用 [Ford §2.2.2，定理 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) 于这 $k+1$ 条式。非原始式只容一个参数，局部堵死的素数 $p\le k+1$ 迫使某式恰等于 $p$。余下各正斜率原始式不同即不成比例，负斜率的新增式若与其中之一成比例，不能同时取正。所以判别式 $0<\Delta\ll x^{O_{k,C}(1)}$。上筛只收
$$
O_k\left(\frac{D}{\log^{k+1}D}\left(\frac{\Delta}{\phi(\Delta)}\right)^{k+1}\right).
$$
用 $\Delta/\phi(\Delta)\ll_{k,C}\log\log x$ 求和即得。删掉的点可有 $x/\log^2 x$ 量级，这条估计传递主项，根号精度另问。

## 两色和成批的中心

固定 $0<\epsilon<1$ 和充分小的绝对常数 $c>0$，取充分大的 $X_1$、$X_{j+1}=X_j^3$。每块选 $4\mid M_j\asymp\sqrt{X_j}$，$4\mid r_j\in[cM_j,M_j)$。在 $[X_j,2X_j]$ 的 $r_j\bmod M_j$ 中任取至多 $\lfloor\log^{1-\epsilon}X_j\rfloor$ 个中心。所有真素数有同一二色着色，使这些中心的每个表示均异色，而且
$$
\max_{\sigma\in\{0,1\}^k}
|T_{\mathbb P,\sigma}(L;x)-2^{-k}T_{\mathbb P}(L;x)|
\ll_{k,C,\epsilon}
 x(\log\log x)^{k+1}/\log^{k+\epsilon}x .
$$

1. 先给每个真素独立公平色。不同式在至多 $\binom{k}2$ 个参数碰撞，余下的期望为原表的 $2^{-k}$。每个素数影响至多 $k$ 项，相关素数至多 $kx$ 个。有界差分在偏差 $x^{2/3}$ 给 $2\exp(-c_k x^{1/3})$，对多项式个式组及所有颜色串求并。Borel–Cantelli 再取可数个整数 $k,C$ 的交，固定一份原色。
2. 在该块连边 $p+q=N$。因 $4\mid N>4$，所有端点是奇素，模 4 的 1、3 两类给二分。每个分量里的素数模 $M_j$ 只在 $u,r_j-u$ 两类中。故每分量至多一个点小于 $cM_j/2$，否则两个小点要么相同，要么和小于 $cM_j$ 却同余于 $r_j$。让这一个小点保持本批开始前的颜色，据此确定整个分量的二分方向，其他非平凡分量任取方向。前批涉及的全部点小于该阈值，往后不再改变。孤点不改色。
3. 若某个 $L_i(n)$ 改色，所在批 $cM_j/2\le L_i(n)\ll x^{C+1}$，所以 $X_j\ll x^{2C+2}$，相关中心共 $O_{C,\epsilon}(\log^{1-\epsilon}x)$ 个。逐个把 $N-L_i(n)$ 加进上筛，这次可直接用全窗 $[1,x]$。连同第一步即得。

**可选中心确有很多表示。** 在 $[X/2,3X/4]$ 取 $p\equiv1\pmod4$，$q\equiv3\pmod4$，只保留 $p+q\bmod M\in[cM,M)$ 的配对。对每个 $p$，排除的 $q$ 落在 $O(X/M)$ 段长 $cM$ 的区间，Ford 定理 2.5 的一式版给总数 $O(cX/\log X)$。余下配对有 $\gg X^2/\log^2 X$ 个。低于 $c'X/\log^2 X$ 表示的中心共消耗至多 $O(c'X^2/\log^2 X)$ 对。其余每个中心至多 $X$ 对，必有一余类装下 $\gg X/(M\log^2 X)$ 个好中心，足供选择。

## 无条件的平移模型 [推过]

另造一集。按 $m\in[2^d,2^{d+1})$ 取 $z_d=\exp(\sqrt d)$，只在无 $\le z_d$ 素因子的整数按 $\prod_{p\le z_d}(1-1/p)^{-1}/\log m$ 独立试取，略去有限个小块。再从试中者删去每个 $N_j$ 的较大搭档与中点，$N_{j+1}\ge2N_j$。对 $0\le h_i\le x^C$ 互异，几乎必然一致有
$$
T_A(n+h_i;x)=\mathfrak S(H)\int_2^x\frac{dt}{\prod_i\log(t+h_i)}+o_{k,C}(x/\log^k x).
$$

截掉 $n<\sqrt x$，按各 $n+h_i$ 所在块分成 $O_{k,C}(\log x)$ 段。先看删除前的期望。每素数只禁相应的 $\le k$ 个余类。[Ford 定理 3.6(b)](https://ford126.web.illinois.edu/sieve2023.pdf#page=38) 取 $D=x^{1/3}$，相对误差胜任意对数次方，任一子段的余项总和 $\ll\sum_{d\le D}k^{\omega(d)}\ll D\log^{k-1}D$。分部求和装入抽取权。局部堵死则该段为零。对 $p>\min z_d$，归一化的局部因子对数为 $O_k(p^{-2})$，整除点差积者另收 $O_k(1/p)$，后者仅 $O_{k,C}(\log x)$ 枚。故接回完整奇异级数的相对误差胜任意对数次方，级数自身至多 $(\log\log x)^{O_k(1)}$。

每个位置至多一个较小搭档。元组内自撞、中点、某搭档低于 $\sqrt x$ 共 $O_{k,C}(\sqrt x\log x)$ 个参数。余下删改在给定原元组试中时的概率 $O_k(1/\sqrt{\log x})$。相关独立币至多 $2kx$ 枚，每枚影响 $O_{k,C}(\log x)$ 项，照二色版有界差分取并。这给全平移主项与指定禁和。

## 取舍与前例

- [Greg Martin 2014](https://mathoverflow.net/questions/163878/is-hardy-littlewood-k-tuple-conjecture-known-to-imply-goldbachs-conjecture)点到 $x=N$ 和反向式系数同增。新增一条反向式的费用由 Ford 现成定理直接给。删除版列为短推。
- [Banks–Ford–Tao §§1.2–1.5](https://ford126.web.illinois.edu/wwwpapers/gaps-model.pdf#page=4) 给 Granville 独立抽粗数与随机筛。定理 1.3 在 $k\le\sqrt{\log x}$ 时给 $x^{1/2+o(1)}$ 误差，位移至 $\exp(\sqrt{\log x}/\log\log x)$。真素删改允许多项式位移，保主项。对 $h\asymp x^C$ 应用 $\int_2^x\prod_i (\log(t+h_i))^{-1}dt$，任意无界 $h$ 下连固定 $x$ 的指标都可由 CRT 强制全合。
- [Reilly 2023 海报](https://people.math.osu.edu/reilly.201/images/Cycle_Poster_2023.pdf)提到正规二进制集的二重和未必余有限，来源为 Belkaïr 私信。只对应固定平移的定性缺口。
- [Alsetri–Shao 定理 1.1–1.2](https://arxiv.org/pdf/2405.18576#page=2) 的全局密度 $1-\eta$ 反例漏正比例，固定余类上统一高于一半时给几乎处处。[Aquila §1、§5](https://hexagonmath.org/pdf/2612.00171v1#page=1) [依赖预印本] 摘要与正文说明包含等号，网页公式提取作严格号。§5 转述的 Lean 任务允许单个半密度集合的例外比例任意慢趋零。二色版同时控制两色、同一批中心、每一阶正向颜色表。
- **下一次检验。** 把多加一式后的读数单列。若 $p+q=N$ 且 $p'+q=N'$，则 $p'=p+N'-N$ 必同色。这部分正向二点表只有在同时读 $N-p$ 为素时才全部显现。一个中心的删改可由旧上筛定价。先试同一位移由多对中心重复产生时，这些强制同色点能否合成足够大的同色偏差。
