# T26　傅里叶子矩阵的局部 Smith 型

取 $M=p^a\ge2$，$d=\varphi(M)$，$\pi=1-\zeta$，$v(\pi)=1$。行列标均取 $[0,M)$ 的整数代表。记
$$
W(T)=\sum_{\{x,y\}\subset T}p^{v_p(x-y)},\qquad
h_j(T)=\min_{\substack{U\subset T\\|U|=j}} W(U),\quad h_0=0.
$$
空子式为 $1$，其 Smith 指数列为空。以下等价矩阵均指在局部环 $\mathcal O$ 上左右乘可逆矩阵。

**命题 1 [草稿，待独立审稿]。** 若 $p\nmid\mu(S)$，则 $F[R,S]$ 与普通幂次 $0,\ldots,k-1$ 在相同行节点上的 Vandermonde 矩阵等价。其按非降序排列的 Smith 指数为
$$
                 e_j=h_j(R)-h_{j-1}(R)\qquad(1\le j\le k).
$$
交换 $R,S$ 同样成立。特别地，$M=p$ 时每个 $k$ 阶方块的型均为 $\operatorname{diag}(1,\pi,\ldots,\pi^{k-1})$。

**局部算术。** $d$ 个 Galois 共轭保持 $v$，因为 $1-\zeta^u$ 与 $\pi$ 相伴（$u$ 为单位，两个方向均用有限等比和）。对非零分圆整数 $z$，$v(Nz)=d\,v(z)=d\,v_p(Nz)$。若 $v_p(t)=b<a$，则 $\zeta^t$ 的阶为 $p^{a-b}$，$1-\zeta^t$ 在该子域中的范数是 $\Phi_{p^{a-b}}(1)=p$。再取到全域的范数得 $p^{p^b}$。故 $v(1-\zeta^t)=p^b$，普通 Vandermonde 的赋值即 $W$。

**证明。** 置 $x_i=\zeta^{r_i}$，$D_R(X)=\prod_i(X-x_i)$。用首一多项式 $D_R$ 除 $X^{s_j}$，把次数 $<k$ 的余式的系数作为 $C$ 的第 $j$ 列。全程在 $\mathcal O[X]$ 内。对节点求值得
$$
 F[R,S]=V_R C,\qquad V_R=(x_i^{j-1})_{i,j=1}^k.
$$
取行列式并除以非零的 $\det V_R$，得 $\det C=s_{\lambda(S)}(x_1,\ldots,x_k)$。在剩余域中每个节点都等于 $1$，故 $\det C\bmod\pi=\mu(S)\bmod p$。题设条件正是 $C\in\mathrm{GL}_k(\mathcal O)$。这里保留了同一个右乘矩阵对**全部**行列式理想的作用。广义 Vandermonde 商及其在全 $1$ 处的值是 Mitchell 公式。[已知定理+出处] [Evans–Isaacs，定理 5、6](https://mathweb.ucsd.edu/~revans/Vandermonde.pdf) · [Osgood–Siripuram–Wu，引理 1、2](https://arxiv.org/pdf/1204.0992)

$V_R$ 的任一 $j$ 阶子式在选定的节点 $U$ 上含因子 $\det V_U$，余因子为整系数 Schur 多项式。选前 $j$ 列就使这个余因子等于 $1$。所以全部 $j$ 阶子式生成的理想恰是 $(\pi^{h_j(R)})$。可逆左右乘通过 Cauchy–Binet 保持这些理想，逆变换给出反向包含。对 DVR 上的 Smith 对角阵，同一理想由前 $j$ 个初等因子的积生成。相邻两阶相减即得公式。若 $M=p$，分子与分母的各整数差均非零模 $p$，所以 $\mu(S)$ 为单位，同时每个非零节点差的阶均为 $1$，$h_j=\binom j2$。∎

**怎样只做一次贪心。** 任取 $r_0\in R$。已有 $r_0,\ldots,r_{j-1}$ 时，选使
$$
       D_j(r)=\sum_{i<j}p^{v_p(r-r_i)}
$$
最小的剩余点 $r_j$，记 $d_j=D_j(r_j)$，$d_0=0$。则所求序列也等于 $d_0,\ldots,d_{k-1}$。这是节点 $\zeta^R$ 在素理想 $(\pi)$ 的 Bhargava $P$-ordering，普通 Vandermonde 的这条 Smith 公式见 Künzer–Weber 引理 1.12。[已知定理+出处] [Künzer–Weber，§1.2](https://pnp.mathematik.uni-stuttgart.de/lexmath/kuenzer/dedekind.pdf) · [Bhargava，作者单位书目与摘要，1997 正文未核](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/)

直接验证如下。把单项式列换成首一 Newton 多项式 $N_j(X)=\prod_{i<j}(X-x_i)$，换基矩阵为整系数单位三角阵。按贪心顺序求值后，第 $j$ 列在前 $j$ 行为零，在其余各行的赋值都至少为 $d_j$，在行 $j$ 恰等。提取列因子 $\pi^{d_j}$ 后得到对角元全为单位的下三角阵。对下一轮的任一候选，原先代价至少为 $d_j$，增加一项正代价，故指数已经排好序。不同平局选择给出同一列指数，也由 Smith 型的唯一性得到。例如 $M=8$、$R=\{0,2,4,6\}$、$S=\{0,1,2,3\}$ 给 $0,2,6,8$。

**计算所用的下界 [草稿，待独立审稿]。** 设 $n_{h,b}(T)=|\{t\in T:t\equiv b\bmod p^h\}|$，$I_k=\{0,\ldots,k-1\}$。按每一对在哪些层仍同余展开，
$$
 W(T)=\binom{k}{2}
   +\sum_{h=1}^{a-1}(p^h-p^{h-1})\sum_{b\bmod p^h}\binom{n_{h,b}(T)}2 .
$$
固定和为 $k$ 时，将一个点从较大箱移到少至少两个点的较小箱会严格减小二项式和。因此每层的最小值恰在占数相差至多一时取得。$I_k$ 同时实现所有层的最小值。另一方面 $v_p(\prod_{x<y}(y-x))$ 是上述各层二项式和以系数 $1$ 相加，$\prod_{j<k} j!$ 是 $I_k$ 的差积。由此 $W(T)\ge W(I_k)$，等号等价于 $p\nmid\mu(T)$。这是 OSW 计数判据的同一层分解。全文的全表计算只用 $W(I_k)$ 作公共整除因子。[已知定理+出处] [Osgood–Siripuram–Wu，定理 4 的计数条件及引理 3](https://arxiv.org/pdf/1204.0992)
