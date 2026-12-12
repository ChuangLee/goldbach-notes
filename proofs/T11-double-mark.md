# T11 · 在三角命中和的模数与商上分别抽取标记

**[猜想]（本工程证明草稿，待独立验收）**。以下依工程约定使用 Dirichlet GRH。定量平方和用 [依赖预印本: Lin《Quantitative Reflected Binary Chowla, Prime–Möbius Correlations, and Rough Parity》] 命题 2.5，异常商的上筛用 [依赖预印本: Karalis–Cleveland K2] 定理 2.5(ii) 的证明。证明对象是 T5 式 (10) 在中心区间的实际命中项，本文取正号 $\log\kappa$。[Lin 原文 §2、§4、§5](https://doi.org/10.5281/zenodo.24635814) · [K2 第一版 §3.5](https://doi.org/10.5281/zenodo.24866937) · [T5 式 (2)–(5)、(10)](../notes/08-mixed-level.md)

## 1　命题和量词

令 $N$ 为大偶数，$L=\log N$，$D=\lfloor N^{12/25}\rfloor$，$J=[N/L,N-N/L]$。定义

$$
H=\sum_{\substack{n+q\kappa=N,\ n\in J,\ \kappa>D\\
                  (q,N)=(q,\kappa)=1}}
      \Lambda(n)\mu^2(q)\mu(\kappa)\log\kappa .
\tag{1}
$$

其中 $q,\kappa$ 是正整数，$\Lambda$ 包括素数幂。固定 $0<s<t<1/2$，$h=t-s$，取 $B=\lfloor h\log_2 L\rfloor$。第 $j$ 带为

$$
\mathcal P_j=\{\ell\in\mathbb P:\ \ell\nmid N,\quad
 e^{\lambda_j}<\ell\le e^{2\lambda_j}\},\qquad
\lambda_j=2^{j-1}L^s,\quad 1\le j\le B .
$$

若整数有素因子落在某条带中，就称它命中该带。给定正整数 $k$，命中至少 $3k$ 条带者称为多标记，其余称为少标记。记 $H_{--}$ 为 (1) 限在 $q,\kappa$ 均少标记的部分，$H_{--}^{\rm abs}$ 为该部分先对每个三元组取绝对值所得的和。

对每个 $A>0$，可先选定 $k=k(A,s,t)$，使对所有充分大的偶数 $N$，

$$
 H=H_{--}+O_{A,s,t}(NL^{-A}),\qquad
 H_{--}^{\rm abs}\ll_{s,t,k} N L^{\,2-2h+o(1)} .
\tag{2}
$$

第二个估计对每个固定 $k$ 都成立。给定 $\varepsilon>0$ 可以取 $h$ 足够接近 $1/2$，将绝对包络写成 $O_\varepsilon(NL^{1+\varepsilon})$（固定 $A$）。用同一个 $h$ 只剔除多标记的商，原包络是 $NL^{2-h+o(1)}$。$k$ 随要求的误差精度选定，因而改变 $A$ 时剩余子集也可改变。命题保留 $H_{--}$ 内部的符号，没有得到 $H_{--}=o(N)$。

## 2　先估 $q$ 多标记、$\kappa$ 任意的部分

因 $\kappa>D$，$q<N/D\le 2N^{13/25}$。这个上界可用于计数，(1) 的系数中无需再放 $q$ 的上限。取 $t<\zeta<1$，$z=\exp(L^\zeta)$，$R_z(m)=1_{P^-(m)>z}$。将 $\Lambda$ 换为 $\Lambda_z=\Lambda R_z$，并要求 $(n,N)=1$。在 $J$ 中损失的真素数至多为整除 $N$ 的素数或 $p\le z$ 者，真素数幂总共至多 $N^{1/2+o(1)}$ 个。每个 $n$ 的除数对不超过 $\tau(N-n)$，连同对数，全部代价 $N^{1/2+o(1)}$。

用 T5 的 (2) 分解 $\Lambda_z$，取 $U=\lfloor N^{1/40}\rfloor$。短项在 $J$ 上为零。I 型写成 $n=h_0m$，外系数 $\ll 1+\log h_0$，$h_0\le U^2$，内系数为 $R_z(m)$ 乘 $1$ 或 $\log m$。II 型两边都 $>U$，第一系数为 $\mu(m)R_z(m)1_{(m,N)=1}$，第二系数 $\ll L$，也限于与 $N$ 互素的整数。

**I 型。** 固定 $q$ 即可决定它的所有命中带。在 $R_z(m)$ 的有限容斥中截到 $r=\lceil c\log L\rceil$ 个不同素因子，保留和边界的除数 $d_0\le z^{r+1}=N^{o(1)}$。对 $h_0d_0\mid n,\ q\mid N-n$，非空项有 $(h_0d_0,q)=1$，每组至多 $N/(q h_0d_0)+1$ 项。边界倒数和至多 $(\sum_{\ell\le z}1/\ell)^{r+1}/(r+1)!$，此处和只取素数。取 $c$ 足够大，含对数权的边界为 $O_C(N/(qL^C))+N^{1/20+o(1)}$。保留项中的商满足

$$
 \kappa\equiv Nq^{-1}\pmod{h_0d_0},\quad
 (\kappa,qN)=1,\quad D<\kappa\le N/q .
$$

$(n,N)=1$ 保证非空时 $(h_0d_0,N)=1$，故这是单位类。用特征正交及 GRH 的 Möbius 部分和界，对任意子区间得到 $O_\xi(N^\xi(N/q)^{3/4})$。这里可用 T5 §1 的 $q9r$ 界，特征模数、互素限制均为 $N^{O(1)}$。$\log\kappa$ 及可能的 $\log((N-q\kappa)/h_0)$ 用分部求和仅花 $O(L^2)$。因此逐 $q$ 的 I 型上界为

$$
 O_C\big(N/(q L^C)\big)
 +O_\xi\big(N^{1/20+\xi+o(1)}((N/q)^{3/4}+1)\big).
$$

对全部 $q\le 2N^{13/25}$ 累加，第二项指数至多 $1/20+3/4+(13/25)/4=0.93$ 再加 $\xi+o(1)$。任取固定的充分小 $\xi>0$，第一项取 $C>A+2$。任意模数子集，包括本节的多标记集合，均有 $O_A(NL^{-A})$ 界。[T5 式 (3) 及 GRH 输入](../notes/08-mixed-level.md)

**II 型。** 对一个多标记整数，记录最先命中的 $3k$ 条带 $j_1<\cdots<j_{3k}$，记图式为 $T$，活跃带是 $j_1,j_4,\ldots,j_{3k-2}$。从每条活跃带选一素数，其积记为 $a\in\mathcal A_T$。设 $\omega_j(d)$ 数 $d$ 在第 $j$ 带的不同素因子。定义 $g_T(d)$ 为下列乘积：要求其余 $2k$ 条已命中带各有因子的指示，要求至 $j_{3k}$ 的其余所有未命中带均无因子的指示，以及各活跃带上的 $1/(1+\omega_j(d))$。对平方自由 $q$ 有精确恒等式

$$
 1_{\{q\ {\rm 的图式为}\ T\}}
       =\sum_{\substack{a\in\mathcal A_T\\a\mid q}}g_T(q/a).
\tag{3}
$$

若活跃带共含 $u_j$ 个不同素因子，每次抽去一个后分母为 $u_j$，恰抵该带的选择数。

先去掉 $v=N-n$ 含标记素数平方的项。这样的 $v$ 不超过 $N\sum_{d>e^{L^s}}d^{-2}\ll Ne^{-L^s}$ 个。所有去除和恢复操作中，按 $n,v$ 汇总后的绝对系数均 $\ll L^C\tau_3(v)\tau(n)$ 乘图式数 $B^{3k}$：至多枚举 $v=ad\kappa$ 和 $n=m_1m_2$，两侧的有界标记权不超过 1。Hölder 及固定阶除数函数矩 $ \sum_{j\le N}\tau_r(j)^4\ll_r N L^{O_r(1)}$ 使这些项为 $O_{s,k,A}(NL^{-A})$。

写 $q=ad,\ u=d\kappa$，于是 $n+au=N$。在保留的 $v$ 上有 $(a,u)=1$。在 (3) 中换序后，内权恰为

$$
 C_T(u)=\sum_{\substack{d\kappa=u,\ (d,\kappa)=1,\ (d,N)=1\\\kappa>D}}
       \mu^2(d)\mu(\kappa)\log\kappa\,g_T(d),\qquad
       |C_T(u)|\le L\tau(u).
\tag{4}
$$

这是因为 $a$ 平方自由、$(a,N)=1$，而 $(q,\kappa)=1$ 在 $(a,u)=1$ 下只需检查 $(d,\kappa)=1$。$\kappa>D$ 完整留在 (4)，因此不依赖抽出哪几个素数。可按上一段的总成本恢复含重复标记的 $v$，把 (4) 用于完整的平方和。

将 II 型变量写为 $m_1\asymp M_1,m_2\asymp M_2$，$X=M_1M_2$。在中心区与 $J$ 相交的盒上 $N/(4L^2)\le X\le N$，$M_i\ge N^{1/50}$（必要时裁短端点）。Lin 的行列式模数取 $Q=N$。标记带以 $\lambda_{j_{a+3}}/\lambda_{j_a}\ge8$ 分隔；在 Lin 式 (2.7) 可取 $\iota>0,\rho$ 满足 $t+\iota<\rho<1-t-\iota$。第一系数须为粗 Möbius、与 $N$ 互素，并可乘有界变差权和 $m_1^{i t_0}$，$|t_0|\le N^K$，第二系数至多固定次对数。这些正是上述 Vaughan 系数。把 $m_1m_2\in J$ 用 Lin 命题 2.5 后的半整数端点 Perron 截断分离，$K=4$，花 $O(L)$ 核质量，点态误差 $O(N^{-3})$。

令 $Y$ 为标记积 $a$ 的光滑二进尺度，$V_T=\prod_{j\ {\rm 活跃}}\sum_{\ell\in\mathcal P_j}1/\ell\asymp_k1$。$S_Y(u)$ 是 Lin 的原盒和 $\sum_{m_1m_2+au=N}\eta_Y(a)\alpha_{m_1}\beta_{m_2}$。对预先指定的 $E$，选 $k$ 足够大，命题 2.5 给

$$
 \sum_{u\in\mathbb Z}|S_Y(u)|^2\ll V_T^2 X Y L^{-E}.
$$

因 $u>0$ 时 $u\le N/Y$，由 (4) 和 $\sum_{u\le x}\tau(u)^2\ll x(1+\log x)^3$，

$$
 \left|\sum_{0<u\le N/Y} C_T(u)S_Y(u)\right|
 \ll V_T\sqrt{NX}\,L^{(5-E)/2}.
\tag{5}
$$

这一步在模 $N$ 的完整非负能量外做 Cauchy–Schwarz。所有盒、Perron 核及 $Y$ 合计花固定次对数，$B^{3k}=L^{o(1)}$ 对固定 $k$ 成立。先按 $A$ 留够 $E$ 再定 $k$，即得多标记 $q$ 的 II 型为 $O_A(NL^{-A})$。若原命中项另乘任意逐模符号 $\sigma_q$，(4) 会出现 $\sigma_{ad}$，上式不能由该平方和直接推出。[Lin 命题 2.5、式 (2.7)–(2.9)](https://doi.org/10.5281/zenodo.24635814)

## 3　$q$ 少标记、$\kappa$ 多标记

设 $\mathcal Q=\{q<N/D:\mu^2(q)=1,\ (q,N)=1,\ q\text{ 少标记}\}$。对 $q\in\mathcal Q$ 记

$$
 T_q(y)=\sum_{\substack{n\in J,\ n\le y,\ q\mid N-n\\
                          (N-n)/q\ \text{多标记}}}
             \Lambda(n)\mu(N-n).
$$

在每一档 $q$ 内，对共同的 $y$ 和任意 $|\sigma_q|\le1$，T5 的式 (3)、(5) 给典型部分 $\sum_q \sigma_q T_q(y)=O_b(NL^{-b})$，其中误差指数 $b$ 可预先指定。I 型在商上对命中与避开的带作有限容斥，使用 T5 式 (3)。II 型从 $\kappa$ 上抽 $a$，余因子 $u=(N-n)/a$ 的权为 $(-1)^k\mu(u)\sum_{q\mid u}\sigma_q g_T(u/q)$，绝对值 $\le\tau(u)$。这里 $\mathcal Q$ 只是允许的 $q$ 子集。与 §2 同时取足够大的 $k$ 即可。[T5 §2.1–2.3](../notes/08-mixed-level.md)

为看清量词，先用步长 $N/L^b$ 的网格。对每个节点选择令该节点各列为非负的符号，再将所有节点的估计相加。节点之间每列由区间 Brun–Titchmarsh 控制在 $O(N/(L^b\varphi(q)))$，因为 $q\le 2N^{13/25}$。真素数幂的附加质量在全部列共 $N^{1/2+o(1)}$，每个 $q$ 必须整除同一 $N-p^j$。合并 $O(L)$ 档且 $\sum_{q\le 2N^{13/25}}1/\varphi(q)\ll L$，先择 $b>A+4$，再择更大的节点精度，得 $\sum_{q\in\mathcal Q}\sup_y|T_q(y)|\ll NL^{-A-2}$。

在实际命中处 $\mu(q)\mu(N-n)=\mu(\kappa)1_{(q,\kappa)=1}$。对 $T_q$ 取严格截断 $n<N-Dq$，再以 $\log((N-n)/q)$ 分部求和，端值与总变差各至多 $L$。故本节所有项合计为 $O_A(NL^{-A})$。结合 §2，得到 (2) 第一式。这里尚未将原 T5 式 (10) 的 $1/\varphi(q)$ 中心项或 $J$ 外的项拆到任一标记类别。

## 4　双少标记的绝对质量

每一带满足 $\sum_{\ell\in\mathcal P_j}1/\ell=\log2+o(1/B)$，这是大素数的 Mertens 公式及 $\sum_{\ell\mid N,\ \ell>e^{L^s}}1/\ell\ll L e^{-L^s}$ 的结果。因此
$\prod_{\ell\in\mathcal P_j}(1+1/(\ell-1))=2\exp(o(1/B))$。置 $Q_0=2N^{13/25}$，全部标记素数对充分大的 $N$ 都小于 $Q_0$。将平方自由数的倒 $\varphi$ 和展成 Euler 乘积上界，先指定至多 $3k-1$ 条可命中的带，再删除其他带的素因子，得

$$
 \sum_{\substack{q\le Q_0\\q\ {\rm 少标记}}}
       \frac{\mu^2(q)}{\varphi(q)}
 \ll_k \prod_{\ell\le Q_0}\left(1+\frac1{\ell-1}\right)
        (1+B)^{3k}2^{-B}
 \ll_k L^{\,1-h+o(1)} .
\tag{6}
$$

第一个乘积只取素数，恢复有限条允许命中的带仅引入 $O_k(1)$ 因子。

再固定这样的 $q$ 且 $(q,N)=1$。在长 $\asymp N/q$ 的商区间，K2 §3.5 的上界筛同时要求 $N-q\kappa$ 为素数且 $\kappa$ 避开指定带。对带中素数 $\ell\nmid q$，在素数条件产生的局部因子之外再损失 $1-1/(\ell-1)$；若 $\ell\mid q$，额外因子为 $1-1/\ell$。故放开至多 $3k-1$ 条带后，与单纯计素数相比多得 $O_k((1+B)^{3k}2^{-B})$。乘回 $\log p\le L$，每模的真素数质量

$$
 \sum_{\substack{p\in J,\ q\mid N-p\\ (N-p)/q\ {\rm 少标记}}}\log p
 \ll_{k,s,t} \frac{N}{\varphi(q)} L^{-h+o(1)} .
$$

筛限可取 $(|J|/q)^{1/10}$，一致大于所有标记素数；真实素数均超过筛限。这里将严格三角和补到整个区间只用于非负上界。乘 $\log\kappa\le L$，代入 (6)，真素数幂按 §3 一次性记账，即得 (2) 第二式。[K2 第一版 §3.5](https://doi.org/10.5281/zenodo.24866937) · [T5 的逐模上筛及端点处理](../notes/08-mixed-level.md)
