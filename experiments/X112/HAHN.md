# X112 · 一枚有界 Hahn 上筛给反射粗行刚性

[B] 推过。取 \(L=\log N,\ I=[N/3,2N/3]\cap\mathbb Z,\ N\) 大偶数，\(S_N=\prod_{p>2,\ p\mid N}(p-1)/(p-2)\)。乘固定的哥德巴赫常数后结论不变。写 \(P=1_{\mathbb P}\)。

**结论。** 任给固定 \(\delta>0\)，可预先指定一枚
\[
 W_N(n)=\sum_{d\mid n}\lambda_{d,N},\quad
 |\lambda_{d,N}|\le1,\quad d\le N^\delta,\quad(d,N)=1,
 \qquad 0\le W_N(n)\le 1\quad(1\le n\le N).
\]
对 \(0\le B(m)\le1\)，若每个固定 \(\epsilon>0\) 都有
\[
 \sum_{m\in I,\ m\ {\rm composite},\ P^-(m)\le N^{1/2-\epsilon}}B(m)
       =o(S_N N/L^2), \tag{Z}
\]
且只给一条有方向的比较
\[
 \sum_{m\in I}(P(m)-B(m))W_N(N-m)\le o(S_N N/L^2), \tag{H}
\]
则**同一组输入**对每个固定 \(\beta>0\) 都给出
\[
 \sum_{m\in I,\ P^-(N-m)>N^\beta}|B(m)-P(m)|=o_\beta(S_N N/L^2).
\]
原来的零类读数之和控制 (Z)，原来的正水平反射同余类绝对差之和控制 (H)，后者应含 \(d=1\)。若已知
\(\sum_m(P-B)(m)W_N(N-m)\) 的上界，其他反射读数可全部丢掉。比较容许任意负差。

## 1　离散多项式同时控制函数和除数系数

对充分大的整数 \(M\)，令 \(D=\lceil3\sqrt{M\log M}\rceil<M\)。在格点 \(0,\ldots,M-1\) 上取 Hahn 多项式
\[
 G(x)=Q_D(x;0,0,M-1)=\sum_{r=0}^D(-1)^r c_r\binom xr,\qquad
 c_r=\frac{\binom Dr\binom{D+r}r}{\binom{M-1}r}>0 .
\]
这是 [NIST DLMF (18.20.5)](https://dlmf.nist.gov/18.20#E5) 的终止超几何展开。[表 18.19.1](https://dlmf.nist.gov/18.19#T1) 给平方范数。取
\[
 H=G(-1)=\sum_{r=0}^D c_r
 =\frac{\binom{M+D}D}{\binom{M-1}D}
 =\prod_{i=1}^D\frac{M+i}{M-i},\qquad
 \sum_{x=0}^{M-1}G(x)^2=\frac{MH}{2D+1}.
\]
第一式中间等式可由 Vandermonde 求和，亦可把 \(G\) 写成
\((-1)^D\Delta^D[\binom xD\binom{x-M}D]/\binom{M-1}D\)，在 \(-1\) 仅一项存活。故 \(\log H\ge D(D+1)/M\ge9\log M\)。

取 \(e=M^{-3}\)，定义
\[
 R_M(k)=\frac{G(k-1)/H+2e}{1+2e}.
\]
于是 \(R_M(0)=1\)，而整数 \(1\le k\le M\) 时 \(|G(k-1)|/H\le M^{-4}\)，故 \(e/2\le R_M(k)\le3e\)。决定系数的移位恰好是一步。由 \(\binom{k-1}r=\sum_{i=0}^r(-1)^{r-i}\binom ki\) 得
\[
 R_M(k)=1+\sum_{i=1}^D(-1)^i a_{M,i}\binom ki,\qquad
 a_{M,i}=\frac{\sum_{r\ge i}c_r}{(1+2e)H}\in[0,1].
\]
无论整数 \(k\ge0\) 是否超出格点，均有 \(|R_M(k)|\le2^k\)。

## 2　按素因子的对数分带

固定 \(0<\eta<\min(\delta,1/4)\)。令
\[
 {\cal P}_j=(N^{2^{-j-1}},N^{2^{-j}}]\cap\mathbb P,\quad
 M_j=2^{j+1},\quad D_j=\lceil3\sqrt{M_j\log M_j}\rceil .
\]
取固定 \(J\) 充分大，使 §1 对所有 \(j\ge J\) 可用，且 \(\sum_{j\ge J}2^{-j}D_j<\eta\)。只计算非空带，令
\[
 W_N(n)=\prod_{j\ge J}R_{M_j}(\#\{p\in{\cal P}_j:p\mid n,\ p\nmid N\}),\qquad
 W_*(n)=\prod_{j\ge J}R_{M_j}(\#\{p\in{\cal P}_j:p\mid n\}).
\]
真实整数 \(1\le n\le N\) 的各带计数不超过 \(M_j\)。Newton 展开按互异素数子集计数，\(\lambda_d\) 仅在平方自由 \(d\le N^\eta\) 上出现，符号同 \(\mu(d)\)，绝对值是若干 \(a_{M_j,i}\) 的乘积，至多 1。若 \(P^-(n)>N^\beta\)，至多有限个固定的 \(j\) 有非零计数。因此 \(W_N(n)\ge c_{\beta,J}>0\)，与 \(N\) 无关。若 \(\beta\ge 2^{-J}\) 则下界为 1。

## 3　两枚筛权的联合代价

固定素数 \(u>N^{2^{-J}}\)，任给区间 \({\cal I}\) 满足 \(1\le v,N-uv\le N\)。则
\[
 \sum_{v\in{\cal I}}W_*(v)W_N(N-uv)
 \ll_J |{\cal I}| S_N/L^2 + O(N^{2\eta}). \tag{1}
\]
展开两次，每对模数 \((e,d)\) 要求 \(e\mid v,\ d\mid N-uv\)。因为 \((d,Nu)=1\)，相容恰当 \((e,d)=1\)，相容时每对取整误差至多 1。主项除以区间长度，恰是每个 \(p\le z=N^{2^{-J}}\) 独立均匀抽 \(v\bmod p\) 后的两权乘积期望。

每带令 \(K,K'\) 为两次命中数，\(T=K+K'\)。每个 \(p\) 有 \(\nu_p=1+1_{p\nmid N}\) 个互斥命中类，故
\(\mathbb ET=\sum_{{\cal P}_j}\nu_p/p\ll1\)，\(V_j=\mathbb P(T=0)=\prod_{{\cal P}_j}(1-\nu_p/p)\gg1\)，这里用 Mertens 且 \(2\mid N\)。在 \(1\le T\le M_j\) 时乘积绝对值至多 \(3M_j^{-3}\)。独立同余空间里 \(T\) 可能超过真实格点，此时用
\[
 \mathbb E[2^T 1_{T>M_j}]\le 2^{-M_j}\mathbb E4^T\ll 2^{-M_j}.
\]
于是联合主项密度至多
\[
 \prod_{j\ge J}V_j(1+O(M_j^{-3}))
 \ll\prod_{p\le z}(1-\nu_p/p)\ll_J S_N/L^2 .
\]
只付一份 \(S_N\)。相同证明对一枚 \(W_N\) 给均值 \(O_J(S_N/L)\)。

## 4　刚性

假阳性 \(m\) 先删去 (Z) 覆盖的部分，因权至多 1，代价仍为 \(o(S_N N/L^2)\)。对剩余部分先固定 \(0<\epsilon<1/6\)，必有 \(m=uv\)，\(N^{1/2-\epsilon}<u\le v\) 两者均素。此时 \(W_*(v)=1\)。按 \(u\) 用 (1) 给
\[
 \sum_{m\in I,\ m\ {\rm composite}} B(m)W_N(N-m)
 \ll_J \frac{S_N N}{L^2}
    \sum_{N^{1/2-\epsilon}<u\le\sqrt N,\ u\ {\rm prime}}\frac1u
    +O(N^{1/2+2\eta})+o(S_N N/L^2).
\]
素数倒数和为 \(O(\epsilon)+o(1)\)。先取 \(N\to\infty\)，再令 \(\epsilon\downarrow0\)，左端为 \(o(S_N N/L^2)\)。最后用
\[
 \sum_I|P-B|W_N=\sum_I(P-B)W_N+
             2\sum_{m\in I,\ m\ {\rm composite}}B(m)W_N
\]
及粗行上的正下界即得结论，所有权均取在 \(N-m\)。

## 意义与检索边界

[推过] 在有帽表中可用 (Z) 和一枚 (H) **转移**粗反射上的任何有界读数。若能从别处构造这样的 \(B\)，只需在 \(B\) 上取得正比例双素下界。一个表满足 (H) 对每个固定 \(\beta\) 同时起作用。它也排除一种反模型，保留上述两个约束就无法删去正比例的真双素。

经典前例是 Hahn 正交表、OR 函数的离散逼近、Brun 分带和线性筛。此处复用的关节点是向左移一格使 Newton 系数成为正尾概率，整体权和每个除数系数同时封顶，且格点外的同余期望仍可乘。检索状态和误中见相邻的 sources-hahn.json。

## 附　同时有界的下筛

记 \(R_j\) 为各带上筛，\(e_j=3M_j^{-3}\)，\(E=\sum e_j<1\)。取
\[
 W^-=\prod_j R_j-\sum_j e_j\prod_{i\ne j}R_i .
\]
若任一受筛素因子出现，则其所在带 \(R_j\le e_j\)，故 \(W^-\le0\)。全空时 \(W^-=1-E\)。于是 \(W^-\) 是点值在 \([-E,1]\) 的下筛，其除数系数为
\[
 \lambda_d^-\ =\ \lambda_d^+\left(1-\sum_{j:\,d\text{ 未使用第 }j\text{ 带}} e_j\right)
\]
且绝对值至多 1。独立同余模型下，每个带权的期望与空带概率相差 \(O(e_j+2^{-M_j})\)，由 §3 得上下两筛均在自然主项的 \(1+O(E)\) 范围内。该构造以同时点态控制为用途。

## 另查的邻近结果

[Granville–Koukoulopoulos–Maynard，定理 1.1–1.3](https://dms.umontreal.ca/~andrew/PDF/sieveweights.pdf#page=3) 研究平滑 Möbius 除数和的高矩。[Williamson 的离散逼近](https://drops.dagstuhl.de/storage/00lipics/lipics-vol219-stacs2022/LIPIcs.STACS.2022.59/LIPIcs.STACS.2022.59.pdf#page=8) 用同族多项式作对称布尔分布区分。[组合筛背景](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) 给出常用的分解语言。所读前例未直接给出上述双重封顶加任意固定门槛的一次反射检验。
