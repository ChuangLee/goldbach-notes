# [B] X51 · 公因子星形矩，端点与可移动的主项

[推过] 取偶数 $N$，$I=(N/4,N/3]$，顶点为 $v=N-p$，其中 $p\in I$ 是素数。顶点数记 $M$，素数顶点数记 $G_0$。**保留非平方自由顶点**。两点相异且公因子大于 1 时连边。记 $L=\log N$，用 [X50](../../X50/RESULTS.md) 的奇异级数 $S=S(N)$。本页 $G_0$ 为原计数，X50 的归一化 $G=12L^2G_0/(SN)$。

**研究取舍。** 只看整张简单图的普通度，正的多项式读数到约 $N^{1/4}$ 阶就能在主量尺度夹住孤点数。允许用每条边自己的公因子加权，降到
$$
 2\log\log N+O\!\left(\sqrt{(\log\log N)\log\log\log N}\right)
$$
阶。相同阶数的下界能在一个抽象容量类里证明。实整数上与普通筛的交界也能精确指出。只移动一个截止，已知的有号和能从零主项连续调到约 $2\log 3$ 倍的 $M/L$，但全星形读数只改变 $o(M/L)$。因此下一次检验要盯住**扣除已知段后，剩余大模数项能否得到有符号下界**。只报告已知段为正会误判。

## 一　简单图上无须素因子标记的界

[证过] 素数顶点必孤立，因它在 $(2N/3,3N/4)$，没有更大的倍数在窗内。按最小素因子把合数顶点分成至多 $r=\pi(\sqrt{3N/4})$ 个团。写 $d_v$ 为度。同一团内的 $1/(1+d_v)$ 之和不超过 1。于是孤点数、任意极大独立集大小、分支数及 Caro–Wei 和 $\sum_v1/(1+d_v)$ 都在 $[G_0,G_0+r]$ 内。

只许用普通星形矩 $\sum_v d_v^j$ 时，令 $T_\ell$ 为 Chebyshev 多项式，$\ell=k+1$，
$$
 F_k(x)=\frac{1-T_\ell(1-2x)}{2\ell^2 x},\qquad F_k(0)=1.
$$
这是次数 $k$ 的多项式。由 $\sin^2(\ell u)/(\ell\sin u)^2$ 取 $x=\sin^2 u$，
$$
 0\le F_k(x)\le\min\{1,1/(\ell^2 x)\}\quad(0<x\le1).
$$
所以
$$
 G_0\le\sum_v F_k(d_v/M)\le G_0+r(1+M/\ell^2).
$$
这里对合数用了 $(1+d)\min(1,M/(\ell^2d))\le1+M/\ell^2$。$k\gg N^{1/4}$ 足以将误差压到 $O(M/L)$，再乘趋于无穷的因子可得小量。若 $P(0)=1$、$P\ge0$ 于 $[0,1]$、$\deg P\le k$，则 $\max xP(x)\ge\ell^{-2}$。对值在 $[0,B]$ 的 $xP(x)$ 用端点 Markov 不等式，得 $1\le\ell^2 B$。这是该连续包络的严格最优，未对所有简单图统计宣称同一界。

## 二　把因子标记放在边上

令 $\lambda=\log L+10$，$m=\lceil\lambda+4\sqrt{\lambda\log\lambda}\rceil$，$R=\sqrt N/L^B$，取充分大的固定 $B$。不同顶点的权与加权度为
$$
 w_{vu}=\frac1M\sum_{\substack{q\ \mathrm{prime},\ q\le R\\ q\mid(v,u)}}(q-1),
 \qquad X_v=\sum_{u\ne v}w_{vu}.
$$
权只取自该边的公因子和公共常量。顶点的因子个数、各因子的实际团大小都没有当作额外输入。设 $H_m=\sum_{i=0}^m\lambda^i/i!$，
$$
 Q_m(x)=\frac{[z^m] e^{\lambda z}(1-z)^{x-1}}{H_m},\qquad P(x)=Q_m(x)^2.
$$
[推过] 对充分大偶数，
$$
 \boxed{\displaystyle \sum_v P(X_v)=G_0+o(M/L).} \tag{1}
$$
左端是正量，只用 $0$ 到 $2m$ 阶星形矩。起初允许各叶重复。若按有序互异叶计，$w_{\max}\le N^{-1/2+o(1)}$，$X_v\ll\log N$（见下文）。第 $j\ge2$ 阶剔除重复叶的误差至多 $\binom j2 w_{\max}\sum_v X_v^{j-1}$。在复数 $|x|\le1$ 上以 $|z|=1/2$ 估生成式，$P$ 的每个系数为 $L^{O(1)}$。故总差 $N^{1/2+o(1)}$。普通度和互异叶的无权星形矩可直接三角互换。

### 2.1　端点滤波

[证过] 写 $C_j(x)=[z^j]e^{\lambda z}(1-z)^x$，$h_s=\lambda^s/s!$。展开二元生成式得
$$
 \sum_{s\ge0}h_s e^{\lambda(z+w)} (1-z)^s(1-w)^s=e^\lambda e^{\lambda zw}.
$$
因此 $\langle C_i,C_j\rangle=\delta_{ij}e^\lambda h_j$，$C_j(0)=h_j$。这里内积按未归一化 $h_s$。这正是 Charlier 正交式。对任一次数不超过 $m$ 的 $F$，
$$
 \|F\|^2\ge |F(0)|^2 e^\lambda/H_m.
$$
Cauchy 取等给 $Q_m=\sum_{j\le m}C_j/H_m$。所以 $P(0)=1$，
$$
 \sum_{s\ge1}h_s P(s)=e^\lambda/H_m-1\ll\lambda^{-7}. \tag{2}
$$
最后用 Poisson 上尾 Chernoff，$m-\lambda\sim4\sqrt{\lambda\log\lambda}$ 给指数 $(8+o(1))\log\lambda$。

任意实多项式 $T\ge0$ 于 $[0,\infty)$ 且次数不超过 $2m$、$T(0)=1$，都有 $\sum_{s\ge1}h_sT(s)\ge e^\lambda/H_m-1$。对处处非负的 $T(t^2)$ 配对共轭根与实根，写成 $|D(t)|^2$。再对 $t,-t$ 平均得 $T(x)=|A(x)|^2+x|B(x)|^2$，$\deg A\le m$，$|A(0)|=1$。用上一条即得。

### 2.2　把加权度换成整数，付清误差

令 $A_q=\#\{v:q\mid v\}$，$D_v=\sum_{q\mid v,q\le R}1$ 只数不同素数。窗内 $p\nmid N$，故 $v$ 与 $N$ 互素。沿用 [X50 §3](../../X50/RESULTS.md) 的 Brun–Titchmarsh、最大端点 Bombieri–Vinogradov 与素数定理。$M\sim N/(12L)$，$A_q\ll M/(q-1)$，故 $X_v\ll D_v$。对任意先定的 $A$，把 $B$ 取得足够大，
$$
 \sum_v|X_v-D_v|
 \le\sum_{\substack{q\le R\\q\nmid N}} A_q
 \left|\frac{(q-1)(A_q-1)}M-1\right|
 \ll R+\sum_{\substack{q\le R\\q\nmid N}}\left|A_q-\frac M{q-1}\right|\ll_A NL^{-A}. \tag{3}
$$
这里区间两端之差与用 $M$ 代替对数积分的误差均由任意对数节省覆盖。

在实数 $0\le x\le C D_v$ 上，仍取 $|z|=1/2$，导数只多一枚 $\log(1-z)$。故 $|P'(x)|\le L^{C_1}C_2^{\omega(v)}$，常数绝对且不随 $B$ 增长。固定 $a>1$ 时，展开 $a^{\omega(n)}=\sum_{d\mid n}\mu^2(d)(a-1)^{\omega(d)}$ 得 $\sum_{n\le N}a^{\omega(n)}\ll_a N L^{a-1}$。由 (3) 和 $|X_v-D_v|\ll\omega(v)$，
$$
 \sum_v |P(X_v)-P(D_v)|
 \le L^{C_1}\big(\sum_v|X_v-D_v|\big)^{1/2}
       \big(\sum_v |X_v-D_v| C_2^{2\omega(v)}\big)^{1/2}
 \ll NL^{-4}.
$$
以下固定这样的 $B$，并留出同样的对数余量允许将 $R$ 放大 $O(L)$ 倍。

### 2.3　全部真实行的层容量

[推过] 先去掉 $\operatorname{rad}(v)<N^{1/2}$ 的行。它们有平方因子 $s^2\ge v/\operatorname{rad}(v)\gg N^{1/2}$，故至多 $O(N^{3/4})$ 行。由 $Q_m(j)=\sum_{i\le m}(-1)^i\binom ji H_{m-i}/H_m$ 得 $P(j)\le4^j$。$\omega(v)\ll L/\log L$ 由不同素因子之积至少为 $\omega(v)!$ 得到，故去掉的总质量为 $N^{3/4+o(1)}$。

在余行固定 $D_v=j\ge1$，令 $k=\omega(v)$。因 $R^3>N$，$j\le k\le j+2$。取最大素因子 $Q$，$v=bQ$，则 $Q\ge N^{1/(2k)}$ 且 $\omega(b)=k-1$ 或 $k$。按 [X50 §4](../../X50/RESULTS.md) 两线性式上筛，固定 $b$ 时 $Q,N-bQ$ 同素的行数
$$
 \ll \frac{S N}{\varphi(b)\log^2(N/b)}\ll\frac{S N k^2}{L^2\varphi(b)} .
$$
这里不要求 $b$ 平方自由。素数局部禁类数只依赖是否整除 $bN$。$b$ 为奇数且与 $N$ 互素。放开 $b$ 的乘积限制但保留各素因子不超过 $N$，按 $\omega(b)=i$ 汇总时
$$
 \sum\frac1{\varphi(b)}
 \le\frac1{i!}\left(\sum_{q\le N}\sum_{e\ge1}\frac1{\varphi(q^e)}\right)^i
 =\frac1{i!}\left(\sum_{q\le N}\frac q{(q-1)^2}\right)^i
 \le\frac{(\lambda-1)^i}{i!}.
$$
最后用 Mertens 素数倒数和及 $q/(q-1)^2-1/q\le2/(q-1)^2$。$i\in[j-1,j+2]$，把 $(1-1/\lambda)^j\le e^{-j/\lambda}$ 留下吸收 $j/\lambda$ 的固定次幂，得到
$$
 \#\{v:D_v=j,\ \operatorname{rad}(v)\ge N^{1/2}\}
 \ll \frac{S N}{L^2}\lambda^4 h_j. \tag{4}
$$
与 (2) 合起来，$j\ge1$ 的误收为 $O(SN/(L^2\lambda^3))+N^{3/4+o(1)}$。这里 $S\ll\lambda$，可将 $N$ 的素因子按 $q\le L$ 和 $q>L$ 分开用 Mertens 乘积。

$D_v=0$ 的合数必为 $qQ$，$R<q\le\sqrt N$，允许两素数相同。再用一次两线性式上筛，合计
$$
 \ll\frac{S N}{L^2}\sum_{R<q\le\sqrt N}\frac1{q-1}
 \ll_B\frac{S N\log L}{L^3}.
$$
所有素数顶点都有 $D_v=0$。这就给出 (1)。按 $D_v$ 的层分配并未假定各标记独立，也没有丢掉重复素因子。

## 三　只给层容量与全部前矩，哪一阶足够

[证过] 在抽象问题中，允许任意非负实表 $b_j\le h_j$，观测 $\sum_j j^i b_j$，$0\le i\le k$，目标估计 $b_0$。由 (2)，$k=2\lambda+O(\sqrt{\lambda\log\lambda})$ 足够把一致误差压到 $o(1)$。反向若
$$
 k\le 2\lambda-8\sqrt{\lambda\log\lambda},
$$
充分大 $\lambda$ 上存在两表，支撑包含在 $[0,J]$，$J=\lceil\lambda^2\rceil$，这些矩全同而零格为 0 和 1。允许任意非线性判决仅凭这些矩仍无法消除此差。下界不将这两张表当作真实整数图，亦不限制别类星形权。

### 3.1　绝对值逼近的极点

取 $p(0)=1,\deg p\le k$，最小化
$$
 U(p)=\sum_{j=0}^{J}h_j|p(j)|.
$$
这是有限维分段线性凸问题。小于等于常量的水平集有界，因为前 $k+1$ 个值足以插值。选极点最小解。若正整数零点少于 $k$ 个，可取一个非零多项式扰动，同时在这些点和 0 消失，次数不超过 $k$。向两边作足够小的扰动，未消失点的符号不变，目标在这一段仿射，故两端都最小，与极点矛盾。

所以 $p$ 有 $k$ 个互异正整数根。按升序将偶数序号根 $b_i$ 给 $F$，奇数序号根 $a_i$ 给 $D$，写
$$
 p(x)=F(x)D(x),\qquad F(x)=\prod_i(1-x/b_i),\quad D(x)=\prod_i(1-x/a_i).
$$
记 $m_0=\lfloor k/2\rfloor$。$F(j)F(j+1)\ge0$。若非零，则两端中至少一个 $s$ 不是 $p$ 的根，因为两枚 $D$ 的根中间必须有一枚 $F$ 的根。

在这样的 $s$ 上有 $|F(s)/D(s)|\le J$。确实，归一化常数 $\prod a_i/\prod b_i$ 至多为 1（偶次）或 $J$（奇次）。在 $s$ 左边的每个 $b_i$ 与前一个 $a_i$ 配对，右边的与后一个 $a_{i+1}$ 配对，分子的距离都不大于分母。仅偶次时最右边的 $b_i$ 可能没有配对，其距离至多 $J$。未用的分母距离至少 1。向相邻点走一步，$|F|$ 的增大倍数至多 $\prod_{h=1}^J(1+1/h)=J+1$，因为离开方向上的整数距离互异。于是
$$
 0\le F(j)F(j+1)\le J(J+1)(|p(j)|+|p(j+1)|).
$$
乘 $h_j$ 求和到 $J-1$，右端至多 $J(J+1)(1+J/\lambda)U(p)$。

### 3.2　相邻点的内积

由生成式，$\Delta C_i(x)=C_i(x+1)-C_i(x)=-C_{i-1}(x)$，$C_{-1}=0$。因此 $\|\Delta F\|\le\sqrt{m_0/\lambda}\|F\|$。在全体非负整数上
$$
 \sum h_j F(j)F(j+1)\ge(1-\sqrt{m_0/\lambda})\|F\|^2 .
$$
又 $\sum j h_j F(j)^2=\lambda\|F(\cdot+1)\|^2\le4\lambda\|F\|^2$。Cauchy 给 $j\ge J$ 的尾绝对值至多 $4\sqrt{\lambda/J}\|F\|^2$。结合端点评估，
$$
 J(J+1)(1+J/\lambda)\,U(p)
 \ge (1-\sqrt{m_0/\lambda}-4\sqrt{\lambda/J})\,e^\lambda/H_{m_0}.
$$
括号对充分大 $\lambda$ 至少为 $\sqrt{\log\lambda/\lambda}$。Poisson 左尾 Chernoff 给 $e^\lambda/H_{m_0}\ge\exp((\lambda-m_0)^2/(2\lambda))\ge\lambda^8$。左端系数 $O(\lambda^5)$，故 $U(p)>2$。

### 3.3　从下界取出两张表

对一切次数不超过 $k$ 的 $f$，齐次化得 $|f(0)|\le\sum_{j=1}^{J} h_j |f(j)|$。有限维对偶即给 $f(0)=\sum_{j=1}^{J}d_j f(j)$，$|d_j|\le h_j$。在 0 加系数 $-1$，把全体系数正负部分拆开即得两表。这个步骤允许实系数。若 $\lambda$ 是整数，有理线性规划也给出有理解。

[数值] [两组有限对手](graph-transfer.json)用重心插值直接给出有理数，$\lambda=8$ 时同到 12 阶，$\lambda=20$ 时同到 34 阶。两者的下一阶分开。支撑由有限搜索选出，各系数重新按有理式计算，逐项核对容量和全部矩。这两表与真实配对计数分开。

## 四　可连续调节的已知段

[推过] 令 $a_j=\Delta^jP(0)$。因为 $P(i)\le4^i$，有 $|a_j|\le5^j\le L^{O(1)}$，$j>2m$ 时系数为零。$A_d$ 表示满足 $d\mid v$ 的顶点数。对 $P^+(1)$ 取 1，作精确卷积
$$
 T(R)=\sum_v P(D_v)=\sum_{P^+(d)\le R}\mu^2(d)a_{\omega(d)} A_d .
$$
由 (1) 和 (3)，$T(R)=G_0+o(M/L)$。记 $b$ 为最小不整除 $N$ 的素数，故 $3\le b\ll L$。对任意 $1\le c\le b$ 取共同的模数截止 $Y=cR$。有
$$
 \boxed{\sum_{\substack{d\le cR\\P^+(d)\le R}}\mu^2(d)a_{\omega(d)} A_d
       =(2\log c+o(1))M/L.} \tag{5}
$$
这里可将 (3) 的 $B$ 一次取得足够大，使 $bR$ 仍在所需 BV 范围。

### 4.1　先看无需分析整个短和的差

把边截止从 $R$ 换成 $cR$，正交多项式不变。两个 $T$ 的总量差只有 $o(M/L)$。然而在 $d\le cR$ 内，互素于 $N$ 的新增模数只能是单素数 $R<q\le cR$。有第二个因子时它必须小于 $c$，故会整除 $N$。因 $-a_1=1-P(1)$，短和之差（先 $R$ 后 $cR$）精确为
$$
 (1-P(1))\sum_{R<q\le cR} A_q.
$$
由 (2)，$P(1)\ll\lambda^{-8}$。BV 和素数定理的对数节省给上式为 $(2\log c+o(1))M/L$，一致到 $c=b$。具体地，$\sum_{R<q\le cR}1/(q-1)=\log(1+\log c/\log R)+O(L^{-3})$，排掉整除 $N$ 的因子只损失 $O(L/R)$。因此 $d>cR$ 的两段必有相反主量。只要取 $c=2$ 就能检验任意把这两段同时算作小误差的方法。

### 4.2　共同短和本身的零主项

还要证明
$$
 \sum_{d\le Y}\mu^2(d)a_{\omega(d)} A_d=o(M/L).
$$
由 BV 与 $|a_j|$ 的对数幂上界，只需证明
$$
 \sum_{\substack{d\le Y\\(d,N)=1}}\frac{\mu^2(d)a_{\omega(d)}}{\varphi(d)}=o(1/L).
$$
下面的卷积说明为何 $d$ 截于乘积时会得到零。写 $g(n)=P(\omega(n))$。则 $(\mu*g)(d)=\mu^2(d)a_{\omega(d)}$。有平方因子的 $d$ 在该素数上配对消掉。令 $h$ 为完全积性函数，$h(q)=0$ 若 $q\mid N$，其余素数处 $h(q)=q/(q-1)$。只在平方自由 $d$ 上使用 $h(d)=d/\varphi(d)$。待估和为
$$
 \sum_{n\le Y}\frac{h(n)g(n)}{n}\,U_N(Y/n),\qquad
 U_N(z)=\sum_{a\le z}\frac{\mu(a)h(a)}a. \tag{6}
$$

**内核。** 令 $b_N$ 积性且 $b_N(q^i)=1-h(q)$ 对所有 $i\ge1$，则 $\mu h=\mu*b_N$。有
$$
 \sum_d\frac{|b_N(d)|}{d^{1-1/\lambda}}\ll\lambda .
$$
不整除 $N$ 的局部因子为 $1+O(q^{-2+1/\lambda})$。整除 $N$ 的素数在 $L$ 以下，用 Mertens 乘积，并以 $\sum_{q\le L}(\log q)/(\lambda q)=O(1)$ 控制指数移动。其余至多 $L/\log L$ 枚，各增量 $O(1/L)$。把 $b_N$ 的下标分在 $\sqrt z$ 两边，前段用 $\sum_{a\le t}\mu(a)/a\ll_A(1+\log t)^{-A}$，后段用以上绝对矩。于是
$$
 |U_N(z)|\ll_A\lambda(1+\log z/\lambda)^{-A}
$$
对 $z\ge1$ 成立。

**外层。** 对 $N^{1/5}\le x\le N$，有
$$
 \sum_{x/2<n\le x} h(n)g(n)\ll x/(L\lambda^6).
$$
先用 $\sum_{n\le x}h(n)^2\ll x$。把 $h$ 的零素数值改为 1 得完全积性上界 $h_*$。$h_*^2* \mu$ 非负，在 $1/d$ 下 Euler 乘积局部增量为 $(h_*(q)^2-1)/(q-h_*(q)^2)=O(q^{-2})$，因 $2\mid N$ 且奇 $q$ 处 $h_*(q)^2<q$。故由 Cauchy 和 $g(n)\le n^{o(1)}$，去掉 $\operatorname{rad}(n)<\sqrt x$ 的代价为 $x^{7/8+o(1)}$。

剩余行固定 $\omega(n)=j$，取最大素因子 $Q$，$n=uQ$。$Q\ge x^{1/(2j)}$，$h(Q)\le3/2$，素数定理上界给每 $u$ 至多 $O(jx/(u\log x))$ 枚 $Q$。$\omega(u)$ 为 $j-1$ 或 $j$，而
$$
 \sum_{q\le x}\sum_{e\ge1}\frac{h(q^e)}{q^e}\le\sum_{3\le q\le x}\frac1{q-2}\le\lambda-1.
$$
故每层 $h$ 总量至多 $O((x/L)\lambda h_j)$。这里用 $j e^{-j/\lambda}(1+j/(\lambda-1))\ll\lambda$。按 (2) 求和得到外层估计。

回到 (6)，$n\le\sqrt Y$ 时 $\sum h(n)g(n)/n\ll L^4$，由 $\prod_{3\le q\le Y}(1+4/(q-2))$ 即得。此段内核任意对数节省足够。$n>\sqrt Y$ 时按 $Y/2^i$ 切二倍段，$\sqrt Y\ge N^{1/5}$ 对充分大 $N$ 成立，合计
$$
 \ll (L\lambda^6)^{-1}\sum_{i\ge0}\lambda(1+i/\lambda)^{-3}
 \ll 1/(L\lambda^4).
$$
这证明零主项，连同 4.1 得 (5)。

### 4.3　能重开的量

[推过] 取 $N=2^h$，$b=3$，(5) 的系数可从 0 调到 $2\log3$。若 $N$ 为截至 $z$ 的素数乘积，$b\sim z$ 且
$$
 S=\prod_{q\le z}(1-1/q)^{-1}\prod_{q>z}(1-1/(q-1)^2)\sim e^\gamma\log z.
$$
此时取 $c=b$，(5) 与通常预测 $SM/L$ 的比值趋向 $2e^{-\gamma}>1$。这是一项由截止变形造成的真实算术主量，不以独立随机模型为前提。

若能对某个允许的 $c=c(N)$ 和固定 $\eta>0$ 一致证明
$$
 \sum_{\substack{d>cR\\P^+(d)\le R}}\mu^2(d)a_{\omega(d)} A_d
 \ge (\eta S-2\log c)\,M/L ,
$$
则 $\liminf G>0$。反过来有正的归一化下极限时，减小 $\eta$ 即可得到这一条件。它把原目标定位在跨越乘积截止的有号项。由 (5)，仅在 $[R,bR]$ 内重新选截点不会使这个条件变得更强。若估计舍去了 $-2\log c$，先在同一 $N$ 用 $c=1,2$ 对算。对这些模数的 AP 计数至多说明与所求项的分工，不能另算成独立配对信息。

## 五　小窗与复现

[数值] [原始数据与两张合成表](graph-transfer.json)由 [标准库程序](graph-transfer.py)生成。取 X50 两个旧目标，使用全体 $p$，不筛去 $N-p$ 的平方因子。有限窗有意另取 $R=\lfloor\sqrt{3N/4}\rfloor,\lambda=\lceil\log\log N\rceil=3$，以检查边权对真实频次的反应。这里不代入渐近证明中的大 $B$。

| $N$ | 顶点 | 素数顶点 | 孤点 | 逆度和 | 16 阶加权星形值 | 先取整 $D$ 的 16 阶值 |
|---|---:|---:|---:|---:|---:|---:|
| 262144 | 1940 | 202 | 202 | 216.03 | 202.79 | 202.22 |
| 1048578 | 6939 | 1382 | 1382 | 1423.40 | 1385.11 | 1382.67 |

同一程序用 $R=\lfloor\sqrt N/4\rfloor$ 对 $2R$，以 12 阶整数多项式逐项核对 4.1 的精确等式。两例的短段分别移动 $257.2981,804.8047$，长段反向移动 $209.2748,538.7231$。有限窗仍有净差，原数值见 shift。记录的星形矩为整分子，各阶除以 $M^j$ 即可复用。实窗、合成表、连续包络最优性分开检验。

~~~sh
python3 -B experiments/X51/reviews/graph-transfer.py --check
~~~

**本地前例。** 先运行 python3 -B x/kg recall '固定偶数反射的非互素图把素数变成孤立点估计独立集和连通分支' --work X51。随后以 prior 检索孤立点、coprime graph isolated vertices independence number、gcd graph sieve prime shifted divisibility、Poisson Charlier polynomial Christoffel endpoint、GCD star moment degree inverse、Selberg sieve Poisson approximation orthogonal polynomial、Selberg–Delange、X50-window、M65-moments。[X50 §3、4](../../X50/RESULTS.md)提供短模数与两线性式上筛输入。[M65](../../M65/RESULTS.md) 的 fact:M65-moments.lattice 可复用为等矩差拆正负与整数表核对。该处压的是首个歧义的整表长度，这里固定逐格容量。[fact:M66-priority.sieve](../../../x/kg/surveys/M66-priority.json)是最小因子分解，不能直接替代星形矩。端点多项式按经典 Charlier 生成式、Christoffel 端点评估、Chebyshev 与 Fejér 核使用。未作外部首创性判断。

