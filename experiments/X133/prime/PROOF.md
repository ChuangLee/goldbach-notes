# 相邻整数清单的逐点估计

[B] X133 · [推过]。沿用 [主文](RESULTS.md)。证明中允许清单右端为 \(x+h\)，其中 \(1\le h\le T\) 是任意整数。固定 \(0<\varepsilon<1\)。写 \(L=1+\varepsilon\)，\(X=T^L\)。取

\[
   \max(\varepsilon,L/3)<\beta<L/2.
\]

所有隐常数只依赖 \(\varepsilon,\beta\)。

## 每个模一批真地址

取足够小的固定 \(\eta>0\)，再取足够小的 \(\xi>0\)。给任意素数集 \(F\subseteq[2,T^\xi]\)，记 \(V_F=\prod_{q\in F}(1-1/q)\)。对每个素数 \(p\le T,\ p\nmid h\)，有 \(\gg XV_F/p\) 个**不同整数**满足

\[
 \begin{gathered}
 X<x\le2X,\quad p\mid x+h,\quad P^+(x+h)\le T,\quad
 q\nmid x\quad(q\in F),\\
 P^+(x)\le
 \begin{cases}
 T^\beta,&p\le T^\beta,\\
 p^{1-\eta},&p>T^\beta.
 \end{cases}
 \end{gathered} \tag{2}
\]

以下可将 \(\eta\) 调小，使 \(\beta<1-\eta\)。若 \(p\in F\)，由 \(p\nmid h\) 已知 \(p\nmid x\)，筛前先从 \(F\) 去掉它，结果相差至多因子 2。

**选乘积范围。** 记 \(s=\log_T p\)，\(r=\max(s,\beta)\)。让 \(x=uvb\)，前两项取素数，末项取正整数。对每个 \(r\in[\beta,1]\)，能选 \(a_1,a_2\in(0,r)\)，满足

\[
 a_1+a_2=L-r,\qquad a_i/r\notin\{1/(2j):j\ge1\}.
\]

因为 \(0<L-r<2r\)，第一项有整段可选。可令两指数离开端点与上述禁值的距离有统一正下界。具体地，在每个 \(r_0\) 先选一对，局部固定第一项并按和调整第二项，最后取有限开覆盖。取很小的 \(\delta>0\)，令 \(u,v\) 的以 \(T\) 为底的对数分别在 \([a_i+\delta,a_i+5\delta/4]\)。各自再切成公比 \(\lambda=1.1\) 的完整小段 \((U,\lambda U],(W,\lambda W]\)，边角不用。令 \(B_0=X/(UW)\)，取

\[
                   B_0<b\le 1.4 B_0 .
\]

于是 \(X<x<2X\)，且 \(T^{r-5\delta/2}\le B_0\le T^{r-2\delta}\)。取 \(\eta\le\delta\) 可保证 (2) 对左端的要求。每批 \(u,v\) 都排除 \(p\)。

**右端的因子。** 若 \(p>T^{\varepsilon+\delta}\)，令 \(m=p\)，此时 \((x+h)/p<T\)。否则另取一枚素数
\[
              T^{\varepsilon+2\delta}/p < t\le T^{\varepsilon+3\delta}/p,
              \qquad t\nmid hp,
\]
并令 \(m=pt\)，也从 \(u,v\) 候选中去掉 \(t\)。要求 \(m\mid x+h\)，则 \(t,(x+h)/m\) 都小于 \(T\)。此处 \(t>T^\delta\)，它的倒数和 \(\gg1\)，因两端的对数之比与 1 有固定间隔，至多排除 \(O_\delta(1)\) 枚。取 \(\varepsilon+8\delta<\beta\)，此支 \(B_0/m\ge T^\delta\)。

**计一小段。** 记该段允许的素数数量为 \(K_U,K_W\)，各自 \(\asymp U/\log T,W/\log T\)。所求三元组数至少为常数乘
\[
                          K_U K_W B_0 V_F/m .                    \tag{3}
\]
只须在 \(b\) 上筛去 \(F\)。当 \(s<\beta-4\delta\) 时，\(B_0/m\ge T^\delta\)，对固定 \(u,v\) 在一条等差数列上直接筛即可。这里和下文均用 [Ford 定理 3.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=38)。具体取筛层 \(T^\rho\)，\(0<\xi\ll\rho<\delta/2\)，局部密度为 \(\mathbf{1}_F(q)/q\)，受全素数 Mertens 乘积的维数 1 条件控制。把 \(\rho/\xi\) 取成足够大的常数，主项上下均可取固定倍数。每个除数计数的取整误差至多 1，总和 \(O(T^\rho)\)，而 \(V_F\gg1/\log T\)。

当 \(s\ge\beta-4\delta\) 时，\(m=p\)。取 \(\delta\) 充分小，\(\lambda U,\lambda W<p\)，两端以 \(p\) 为底的指数仍统一远离上面的禁值。由 [Bourgain–Garaev 定理 8](https://arxiv.org/pdf/1211.4184#page=7)，有统一的 \(\sigma>0\)，对 \(p\nmid z\) 有

\[
 \left|\sum_{u,v}e_p(z\bar u\bar v)\right|
                    \ll UW T^{-\sigma}.
\]

这里 \(e_p(z)=\exp(2\pi i z/p)\)，横线取模 \(p\) 的逆。原文两区间从 1 起，系数可取绝对值至多 1，故能切出本段的允许素数。对每一端 \(Z=\lfloor\lambda U\rfloor,\lfloor\lambda W\rfloor\) 分别取 \(k\) 使 \(Z^{2(k-1)}<p<Z^{2k}\)，定理中 \(Z^{k-1}p^{-1/2}+p^{1/2}Z^{-k}\) 为负次幂。所用 \(k\) 有界。先在选好的紧范围取得 \(\sigma\)，再取 \(\delta<\sigma/10\)。

对筛中每个 \(d\le T^\rho\) 要数 \(b=dj\)，条件为 \(j\equiv -h\bar d\bar u\bar v\pmod p\)。把 \(j\) 的区间按模 \(p\) 展开，零频给 \(0.4K_U K_W B_0/(pd)\) 加 \(O(K_U K_W/p)\)。非零频的区间系数绝对值之和除以 \(p\) 至多 \(O(\log p)\)，故这一项总误差 \(O(UWT^{-\sigma}\log p)\)。对 \(d\) 求和后仍小于主项的 \(o(1)\) 倍，因为 \(B_0/p\ge T^{-5\delta/2}\)。再次用筛基本引理，得到 (3)。

**按真实地址去重。** 两个素数区间各有 \(\asymp_\delta\log T\) 段。把 (3) 对两套小段以及需要时的 \(t\) 加总，得到 \(\gg X V_F/p\)。每个 \(x\) 可作 \(u,v\) 的素因子、每个 \(x+h\) 可作 \(t\) 的素因子都只有有界多个，因为它们都大于 \(T^\delta\)。选定后 \(b\) 唯一，故 (2) 成立。

取 \(T=p,F=\varnothing\)，变动 \(h\) 覆盖全部非零类，得到每类在 \((p^{1+\varepsilon},2p^{1+\varepsilon}]\) 中都有 \(\gg_\varepsilon p^\varepsilon\) 枚 \(p^{1-\eta}\) 光滑数。这里允许重复素因子。[Munsch–Shparlinski–Yau 定理 1.1](https://arxiv.org/pdf/1810.02573#page=2) 要求平方自由，右端光滑界接近 \(p\) 时其逐模范围从 \(p^{3/2+o(1)}\) 上方起。上面在多个素数段累计真实地址，双线性估计直接取自旧定理。

## 合并所有删除

先令 \(F=E\cap[2,T^\xi]\)，\(V_0=V_F\)。由 (S) 有 \(V_0\asymp V\)。记 \(E'=\{p\in E:p\nmid h\}\)，\(H'=\sum_{p\in E'}1/p\)。只计左端避开 \(F\) 时，在长度 \(X\) 的区间中指定 \(x+h\equiv0\pmod m\)，若 \(m\le\max(T,T^{2\beta})\) 是一枚或两枚素数的积，行数至多 \(\ll XV_0/m\)。同理可换成 \(x\equiv0\pmod m\)，也可按两种条件分别指定两个不同素因子。这是上述基本引理的直接等差数列版本，遇到模数中已有的素数或冲突或去掉，代价至多 4。取 \(\rho<\min(\varepsilon,L-2\beta)/2\)。不设同余时界为 \(\ll XV_0\)。

由此 \(D\ll XV_0\min(1,H')\)。因 \(q\mid h\) 时 \(q\mid x+h\) 也必有 \(q\mid x\)，所以右端的新缺失只来自 \(E'\)。

**小素数。** 对 \(p\in E',p\le T^\beta\)，(2) 给出的地址中，若左端还被 \(q\in E\setminus F\) 抹去，则 \(q\le T^\beta\) 且 \(q\ne p\)。以上界合计，至多 \(\ll c XV_0/p\) 行。将 (S) 中的 \(c\) 取到足够小，每个 \(p\) 仍保留 \(\gg XV_0/p\) 行。写这些 \(p\) 的倒数和为 \(H_0\)，在各地址数保留的命中次数。一次矩 \(\gg XV_0H_0\)，二次矩由上述双模上界至多 \(\ll XV_0(H_0+H_0^2)\)。所以
\[
                           D\gg XV_0\min(1,H_0).
\]

**大素数。** 先从 (2) 的每批地址去掉左端含 \(q\in E\setminus F,q\mid h\) 的行。此时 \(pq\mid x+h\)，正倍数至多 \(3X/(pq)\)。这些 \(q\) 至多 \(1/\xi\) 枚，故总损失 \(o(XV_0/p)\)。其余地址如果左端也丢失，必有 \(q\in E'\setminus F\) 整除 \(x\)，且 \(q\le p^{1-\eta}\)。

从 \(b_0=1\) 起取 \(b_{j+1}=\max(\beta,(1-\eta)b_j)\)，到 \(\beta\) 即停。写 \(J_j\) 为 \(T^{b_{j+1}}<p\le T^{b_j}\) 中 \(E'\) 的倒数和。层数有界。一个地址的 \(x+h\) 至多有 \(O_\beta(1)\) 枚大素因子，遮去它的 \(q\) 总在更小层，每个 \(q\) 负责至多 \(O(XV_0/q)\) 个避开 \(F\) 的地址。故

\[
                  J_j\ll D/(XV_0)+H_0+\sum_{i>j}J_i .
\]

若 \(H_0\ge1\) 已够。否则从末层向前得 \(H'\ll D/(XV_0)\)。这就证得第二行。所有常数和筛参数先于 \(E,h\) 选定。

**不要求左端留下。** 取 \(h=1,F=\varnothing\)，对任何 \(E\) 都可将 (2) 原样计入 \(B\)。小素数直接用二阶矩，大素数用有界重数，不发生遮去。上界由每个 \(p\) 至多 \(2X/p\) 行及总行数给出。这证得第一行，整个论证没有使用 (S)。

## 留下的操作 · 灵感

若想从更短的初始素数段开始，小 \(p\) 支的辅助素数 \(t\) 可尝试另用一次。把 \(x\) 拆成接近 \(\sqrt X\) 的两块乘积，各由若干小素数与一个待筛的因子组成。对 \(t\asymp Q\) 的非主特征，在两块上利用公因子 \(p\) 的大筛，互异既约分数 \(a/(pt)\) 间距至少 \(1/(4pQ^2)\)。主特征再回到原模 \(p\)。这一步改变了辅助素数的作用，上文各结论只用已经列出的 \(\beta\) 范围。
