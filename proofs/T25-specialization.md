# T25　素数阶 Fourier 子矩阵的整模型

**[已知定理+出处]** 对复数上的本原 $p$ 次单位根 $\zeta$，$p$ 为素数，矩阵 $F_{r,t}=\zeta^{rt}$ 的每个方子式都非零（Chebotarev）。Tao 定理 1.1 给出复值函数的支撑和下界及精确支撑的可实现性，引理 1.3 给出方子式表述。 [Tao 原文](https://arxiv.org/pdf/math/0308286) · [Frenkel 原文](https://arxiv.org/pdf/math/0312398)

**[草稿，待独立审稿]** 固定任意 $s$ 列。用一个**与行集无关**的列基变换，把这 $s$ 列在剩余域上同时变成次数 $<s$ 的多项式求值。按任意行集限制后，直接使用[乘法引理及其换域条款](T25-product.md)。以下给出整性和全部乘法假设。

1. **整环和节点。** 取 $D=\mathbb Z[\zeta]\subset K=\mathbb Q(\zeta)$，$\pi=\zeta-1$。由 $\Phi_p(X)=1+\cdots+X^{p-1}$ 得 $D/(\pi)=\mathbb Z/(\Phi_p(1))=\mathbb F_p$（$\Phi_p(X+1)$ 在 $p$ 处 Eisenstein）。取互异列标 $t_0,\ldots,t_{s-1}$，令 $w_i=\zeta^{t_i}$。它们在 $K$ 中两两不同，在剩余域中全为 $1$。空行或空列的矩阵秩已是零，以下设 $1\le s\le p$。
2. **整的 Newton 系数。** 令 $N_j(X)=\prod_{i<j}(X-w_i)$，$N_0=1$。对每一行 $0\le r<p$，在 $D[X]$ 内有唯一表示
   $$
   X^r\equiv\sum_{j=0}^{s-1} C_{rj} N_j(X)\pmod{N_s(X)} .
   $$
   先除以首一的 $N_s$ 取余，再从高次到低次依次减去首一的 $N_j$，故没有引入分母。设 $B_{ji}=N_j(w_i)$，则 $F[:,S]=CB$。$B$ 为上三角，其第 $i$ 个对角元是 $\prod_{l<i}(w_i-w_l)\ne0$，所以列变换在 $K$ 上可逆。
3. **特殊纤维。** 约化后的 $N_j$ 就是 $(X-1)^j$。在 $\mathbb F_p[X]/(X-1)^s$ 中展开 $X^r=(1+(X-1))^r$，得到
   $$
   \overline C_{rj}=\binom rj,\qquad
   P_j(z)=\frac{z(z-1)\cdots(z-j+1)}{j!},\quad P_0=1 .
   $$
   对 $j<s\le p$，$j!$ 为单位，$P_j$ 构成 $\mathbb F_p[z]_{<s}$ 的一组基。行标 $r$ 是 $\mathbb F_p$ 中的互异点。因此对于任意行集 $R$，$\overline C[R,:]$ 逐项就是在 $R$ 上求值的矩阵。
4. **在此矩阵上检验引理。** 把列坐标 $u$ 识别为 $f=\sum_j u_jP_j$，用全对偶。$m(u,\ell)=f(z)\sum_{r\in R}\ell_r/(z-r)$。非零 $\ell$ 由其非零极点系数检测，故两个非零因子的乘积非零。两个窗是 $\mathbb F_p[z]$ 与 $z^{-2}\mathbb F_p[[z^{-1}]]$，交为零。模第一个窗的值只取决于 $f(r)\ell_r$。模第二个窗的值只取决于 $f$ 及前 $s$ 个矩 $\sum_r\ell_r r^j$，因为其余项乘上 $f$ 后次数至多 $-2$。这些矩正是转置泛函在单项式基上的值，由其在 $P_j$ 基上的值经可逆变换得到。这是同一对双线性恒等式。引理的换域条款给出 $\operatorname{rk}_K C[R,:]=\min(|R|,s)$。乘回 $B$、扩域到 $\mathbb C$ 都保持秩，Chebotarev 得证。∎

**[已知定理+出处] 由此得到 Tao 的两个方向。** 令 $\widehat f=Ff$，取非零 $f$ 的支撑 $S$ 和 $\widehat f$ 的零集 $R$。$F[R,S]$ 有非零右核，故 $|S|>|R|$，也就是 $|\operatorname{supp}f|+|\operatorname{supp}\widehat f|\ge p+1$。反过来，给定 $S,T\subseteq\mathbb Z/p$ 且 $|S|+|T|\ge p+1$，解空间 $\ker F[T^c,S]$ 的维数是 $d=|S|+|T|-p\ge1$。强令 $S$ 中任一坐标为零，相当于删一列，解维数变为 $d-1$。强令 $T$ 中任一谱坐标为零，相当于增一行，解维数也变为 $d-1$。在 $\mathbb C$ 上有限个真超平面盖不住此空间（各自的非零线性形式之积为非零多项式）。取余下的向量即可使两支撑恰为 $S,T$。 [Tao，定理 1.1](https://arxiv.org/pdf/math/0308286)

**[已知定理+出处] 与经典首项的关系。** 在 $|R|=s$ 时，$\det F[R,S]/\prod_{i<j}(w_j-w_i)=\det C[R,:]\in D$。这就是广义 Vandermonde 与普通 Vandermonde 的商。按所列行、列次序，它模 $\pi$ 等于 $\prod_{i<j}(r_j-r_i)/\prod_{j=0}^{s-1}j!$，因为 $P_j$ 的首项系数是 $1/j!$。这个商在所有节点为 $1$ 时的取值就是 Mitchell 公式。每个 $(w_j-w_i)/\pi$ 的剩余类是 $t_j-t_i$。乘回即得 Stevenhagen–Lenstra 所述的两个 Vandermonde 乘积与阶数 $s(s-1)/2$。此处复用的是它的矩阵形式。 [Evans–Isaacs，定理 5、6](https://mathweb.ucsd.edu/~revans/Vandermonde.pdf) · [Stevenhagen–Lenstra，pp. 28–29](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

**[草稿，待独立审稿] 单列环在证明中的位置。** 在 $\mathbb F_p[X]/(X-1)^p$ 中，每个非零元都是某个 $(X-1)^j$ 乘一个单位，因此理想确实成链。任意选列给的是线性子空间，未必是理想（如仅选 $1$ 所张的直线）。直接约化 $F$ 给全 $1$ 矩阵，子方阵大小大于一时秩为 $1$。真正进入引理的是第 2 步换基后保留的各阶 Taylor 系数，以及第 3 步中互异的行标和可逆的阶乘。原坐标函数代数的点乘有零因子，不能直接拿来验证条件 1。

**[草稿，待独立审稿] 系数域的反例。** 在 $\mathbb F_8$ 中取 $\alpha^3+\alpha+1=0$。这个三次式在 $\mathbb F_2$ 无根，因此不可约，$\alpha$ 的乘法阶为 $7$。它的三个根为 $\alpha,\alpha^2,\alpha^4$。于是 $7$ 阶 Fourier 块的行 $\{1,2,4\}$、列 $\{0,1,3\}$ 消去全 $1$ 系数向量。互异点 Vandermonde 的证明允许任意域，在这个域上任意指数窗已能降秩。
