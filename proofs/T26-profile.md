# T26　联合指数计数、取等条件与边际数据的反例

沿用 $M=p^a$，置 $q=M/p$，$d=(p-1)q$，$v_p(0)=+\infty$。规范代表在 $[0,M)$。写 $r_1<\cdots<r_k$、$s_1<\cdots<s_k$，$L=\max(W(R),W(S))$。

## 1　一个没有分圆数运算的闭式

**命题 2 [草稿，待独立审稿]。** 对 $0\le t<M$，取联合带符号计数
$$
 c_t=\sum_{\sigma\in\mathfrak S_k}\operatorname{sgn}(\sigma)
        \mathbf1_{\sum_i r_i s_{\sigma(i)}\,\equiv\, t\pmod M}.
$$
给出任意 $M$ 个整数 $c_t$，定义
$$
 A_i=c_i-c_{d+(i\bmod q)}\quad(0\le i<d),\qquad
 B_j=\sum_{i=j}^{d-1}\binom ij A_i .
$$
则对于上述置换计数，
$$
 \boxed{\quad\omega(R,S)=\min_{0\le j<d}\bigl(j+d\,v_p(B_j)\bigr).\quad} \tag{1}
$$
只需两个输入集合的 $a$ 位 $p$ 进数字。比如若 $r_i=\sum_u r_{iu}p^u$、$s_j=\sum_w s_{jw}p^w$，计数中的乘积和可以直接用 $\sum_{u+w<a}p^{u+w}\sum_i r_{iu}s_{\sigma(i)w}\bmod p^a$ 计算。式 (1) 减去 $L$ 给出全部超额，包括无穷。

**证明。** 置 $f(X)=\sum_t c_t X^t$。行列式的交错展开给 $f(\zeta)=\det F[R,S]$。由 $\Phi_M(X)=1+X^q+\cdots+X^d$，在每个模 $q$ 的类中，用前 $p-1$ 个幂消去最后的幂。因此 $A(X)=\sum_{i<d}A_iX^i$ 是唯一的次数 $<d$ 的余式。写 $X=1-\pi$，有 $A(1-\pi)=\sum_{j<d}(-1)^jB_j\pi^j$。每个非零项的赋值为 $d v_p(B_j)+j$。不同 $j$ 给出模 $d$ 不同的整数，故有限最小值只有一项，不能抵消。所有项为零时两边同为无穷。这个论证也适用于任意整数向量 $c$。∎

**可读出的两位信息 [草稿，待独立审稿]。** 取 $m=\min_i v_p(A_i)$。若 $m$ 有限，则
$$
 \omega=d\,m+\operatorname{ord}_{X=1}
       \bigl(\overline{p^{-m}A(X)}\bigr), \tag{2}
$$
横线表示取 $\mathbb F_p$ 系数。因为 $X\mapsto 1+Y$ 的系数变换是整单位三角变换，模 $p$ 后第一个非零系数给出上式的重数，恰在 $0,\ldots,d-1$ 内。若 $m=\infty$，则 $\omega=\infty$。特别地，
$$
 \omega=\infty\quad\Longleftrightarrow\quad
 c_b=c_{b+q}=\cdots=c_{b+(p-1)q}\quad(0\le b<q).
$$
最后这个零判据已在 T25 给出，是 Rédei–de Bruijn–Schoenberg 群环关系的素数幂情形。式 (1)、(2) 给同一余式的全部有限赋值。[已知定理+出处] [Lam–Leung，定理 2.2](https://arxiv.org/pdf/math/9511209) · [T25 的系数判法](T25-composite.md)

## 2　下界恰在哪里取等

**命题 3 [草稿，待独立审稿]。** 对每一对集合，
$$
 \begin{split}
 \omega=W(R)&\ \Longleftrightarrow\ p\nmid\mu(S),\\
 \omega=L&\ \Longleftrightarrow\ p\nmid\mu(S)\ \text{或}\ p\nmid\mu(R).
 \end{split}
$$
包括空集与全集，约定 $\mu(\varnothing)=1$。

**证明。** Vandermonde 非零，商 $s_{\lambda(S)}(\zeta^R)$ 是所在 DVR 中的元素。其剩余类恰为 $s_{\lambda(S)}(1^k)=\mu(S)\bmod p$。故商的赋值为零当且仅当 $p\nmid\mu(S)$。转置给 $\omega=W(S)$ 的条件，又 $\omega$ 至少为两者的最大值。等于两者之一时必为最大值，反过来最大值就是两者之一。∎

**直接计算差值的无符号版本 [草稿，待独立审稿]。** 选 $W(R)\ge W(S)$ 的方向，必要时转置。令 $\lambda_j=s_{k+1-j}-(k-j)$。对形状 $\lambda$、字母 $1,\ldots,k$ 的半标准杨表（行弱增、列严格增），记 $w_i(T)$ 为字母 $i$ 的出现次数。令
$$
 n_t=\#\{T:\ \textstyle\sum_i r_iw_i(T)\equiv t\bmod M\}.
$$
把 $c$ 换成 $n$，在 (1) 或 (2) 右边算出的恰是 $\omega-L$。确实，Schur 多项式的杨表展开给 $\sum n_t\zeta^t=s_\lambda(\zeta^R)$，乘回的 Vandermonde 赋值已是 $L$。$n_t$ 也是限制到循环群后的真正权重数。这说明差值读的是权重在每个模 $q$ 类的各提升之间相差多少，以及第一层非零差分的根重数。两套展开都有限，置换数或杨表数可能很大。[已知定理+出处] [Fomin–Grigoriev–Nogneng–Schost，§5.1 的 Schur 杨表公式](https://cs.uwaterloo.ca/~eschost/publications/fgns-cc.pdf)

## 3　哪些数据连零性也不能决定

**命题 4 [草稿，待独立审稿]。** 给定每侧在**每个真商** $\mathbb Z/p^h$（$0\le h<a$）上的全部带标签占数，再给定每侧点之间完整的 $p$ 进距离矩阵（允许侧内按匹配重编号），仍不足以决定 $\omega$，甚至不足以决定其是否有限。

**证明。** 取 $M=8$，$z=\zeta_8$，$i=z^2$。固定 $R=(0,1,2,5)$，两种列集为 $S_2=\{0,1,5,2\}$、$S_6=\{0,1,5,6\}$。把 $2$ 配到 $6$，另三点固定。这个配对逐点保持模 $4$ 及以下各层的标签，也保持每对不同点之差的 $2$ 进阶。列的模 $4$ 占数同为 $(1,2,1,0)$。两侧均有 $W=10$ 和 $v_2(\mu)=1$。

以 $e=2,6$ 统一计算，行依次为 $0,2,1,5$，列依次为 $0,e,1,5$。向第 4 行加第 3 行，再从第 4 列减第 3 列。沿第 4 列展开，并从剩余的最后一行提取 $2$，行列式至多差符号等于
$$
 4z\det\begin{pmatrix}1&1&1\\1&-1&i\\1&z^e&0\end{pmatrix}
      =4z\bigl(1+i+(1-i)z^e\bigr).
$$
$e=2$ 得 $8z(1+i)$，赋值 $12+2=14$。$e=6$ 得零。于是两组超额分别为 $4,\infty$。命题只排除了所写的边际资料。式 (1) 所用的带单位数字的联合指数仍能区分。∎

**二阶边界 [草稿，待独立审稿]。** $k=2$ 时两侧各只有一个距离，写其差的 $p$ 进阶为 $u,w$。提出单位因子后行列式为 $\zeta^{(r_2-r_1)(s_2-s_1)}-1$。故 $u+w\ge a$ 时值为 $\infty$，否则为 $p^{u+w}$。

**一般 Smith 型 [草稿，待独立审稿]。** 若还需一般子矩阵的初等因子，令 $m_0=0$，$m_j$ 为在 $R,S$ 内各取 $j$ 点所得 (1) 的最小值。取 $\rho=\max\{j:m_j<\infty\}$。前 $\rho$ 个指数为 $m_j-m_{j-1}$，其余对角元为零（指数 $\infty$）。这是各阶行列式理想的 Smith 描述，避免了对两个无穷量相减。

## 4　任意素数幂的单对复算

**[已知定理+出处]** 通用程序在 $\mathbb Z[C_M]$ 中用 Faddeev–LeVerrier 递推算 $c$，再用 (2)。令 $H=(X^{r_i s_j})$，$X^M=1$，写 $\det(I-uH)=\sum_{\ell=0}^k b_\ell u^\ell$。取 $D_0=I$，依次算 $P_\ell=H D_{\ell-1}$、$b_\ell=-\operatorname{tr}(P_\ell)/\ell$、$D_\ell=P_\ell+b_\ell I$。这是因为 $\operatorname{adj}(I-uH)=\det(I-uH)\sum_{j\ge0}u^j H^j$，其第 $\ell$ 系数正是 $D_\ell$，而行列式对 $u$ 的导数为 $-\operatorname{tr}(H\operatorname{adj}(I-uH))$。系数逐项整除 $\ell$，最终 $(-1)^k b_k=\sum c_t X^t$。每次矩阵乘法中的环乘只循环移位，故获取 $c$ 至多用 $O(M k^4)$ 次整数运算、$O(M k^2)$ 个整数存储单元。再于 $\mathbb F_p[X]$ 对非零余式反复综合除以 $X-1$，至多 $O(d^2)$ 次运算就能读出根重数。表格另用跨子式复用的 Laplace 递推。[Bär，§2 的 Faddeev–LeVerrier 恒等式](https://arxiv.org/pdf/2008.04247) · [通用程序](../experiments/T26-valuated/profile.py) · [全表实现与验证](../experiments/T26-valuated/RESULTS.md)
