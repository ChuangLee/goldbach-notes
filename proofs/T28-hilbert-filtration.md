# T28 · 整数评价子式给出的最优单侧界

[草稿，待独立审稿] 以下推导适用于两组点，各自任意排序。设 $G=\mathbf F_p^d$，$D_{R,S}=\det(\zeta^{r\cdot s})$，$v(0)=+\infty$。写 $e=p-1,\ \lambda=\zeta-1=-\pi$。赋值仍用 $v(\pi)=1$。用 $\lambda$ 写首项可使一维的 Vandermonde 公式带正号。空子式为 1，以下证明可取 $1\le k\le p^d$。

## 1　引理 T 的独立核对　[草稿，待独立审稿]

用 $z$ 表示形式变量，以免与分圆整数混同。对任意整数矩阵 $A$，置 $P(z)=\det((1-z)^{a_{ij}})$，$D(t)=\det(\exp(t a_{ij}))$。五处逐项检查如下。[原引理](L13-transfer.md)

1. 负整数次幂也在 $\mathbf Z[[z]]$ 中，因为 $1-z$ 的常数项为 1。
2. 在 $\mathbf Q[[z]]$ 中可作形式复合 $P(z)=D(\log(1-z))$，内层常数项为零。若 $D\ne0$ 且首项为 $d_g t^g$，复合后首项为 $(-1)^g d_g z^g$。因此 $d_g\in\mathbf Z$。
3. 在完备环 $\mathbf Z_p[\zeta]$ 中，整系数级数可在 $z=\pi$ 处求值。此映射把 $P$ 送到实际子式。这里求值的级数是 $P$。形式复合已在上一步完成。尤其无需在单位根处用指数和对数互逆。
4. 若 $p\nmid d_g$，该项的赋值为 $g$，所有尾项的赋值至少 $g+1$。若 $p\mid d_g$，该项的赋值至少 $g+e$，尾项仍至少 $g+1$。若 $D=0$，则 $P=0$，从而子式为零。
5. 结论对每组整数代表分别成立。反向推理“实际子式为零即形式行列式为零”会出错，例如 $A=\left(\begin{smallmatrix}0&0\\0&p\end{smallmatrix}\right)$。引理 T 本身无此漏洞。

即使只改**点的坐标代表**，$g,d_g$ 也能一起改变。取奇素数，行点依次为 $(0,0),(1,1),(2,2)$，列点为 $(0,0),(1,0),(0,2)$。原指数为标量 $0,1,2$ 两两相乘，形式首项为 $2t^3$。将最后一个行点提升到 $(2,2+p)$，一阶坐标组成的两个仿射面积行列式为 $p,2$，形式首项变成 $2p\,t^2$。实际子式相同，赋值为 3。

若将每个内积再单独取模 $p$ 的最小非负代表，引理 T 仍逐矩阵适用。这样选出的整数矩阵可能已经失去所选坐标提升的双线性结构，所以下面的 (1) 应用于提升点的整数内积。(6) 与 [匹配公式 (10)](T28-matching-layers.md) 都直接计算有限域问题。

## 2　两组点的平坦展开与次数　[草稿，待独立审稿]

给定整数坐标提升 $\widetilde R,\widetilde S$，记 $V_X(I)=(x^\alpha)_{x\in X,\alpha\in I}$，$b(I)=\sum_{\alpha\in I}|\alpha|$，$\alpha!=\prod_j\alpha_j!$。在特征零有

$$
 [t^n]\det\big(\exp(t\,\widetilde r\cdot\widetilde s)\big)
 =\sum_{\substack{I\subset\mathbf N^d,\ \#I=k\\ b(I)=n}}
 \frac{\det V_{\widetilde R}(I)\det V_{\widetilde S}(I)}
      {\prod_{\alpha\in I}\alpha!}.                                      \tag{1}
$$

将指数核展开为 $\sum_\alpha t^{|\alpha|}\widetilde r^\alpha\widetilde s^\alpha/\alpha!$，截断至总次数 $n$，再用有限矩阵的 Cauchy–Binet 恒等式，即得 (1)。因此形式阶正是第一项非零的**整层和**所在的 $n$，若层层为零则为无穷。两组实点相同且采用相同排序时各项非负。对不同的点集，同层的各项可以抵消。

[已知定理+出处] Cauchy–Binet 的经典式见 Knill, *Cauchy–Binet for Pseudo-Determinants*, §1 式 (1)（原文）。在任意交换环上，把乘积矩阵的每列按中间下标展开后，有重复下标的项因交替性为零。将其余下标按集合归组，各组内的排列符号恰给出第二个行列式。[原文式 (1)](https://people.math.harvard.edu/~knill/graphgeometry/papers/bi.pdf)

题中的 $h_X(m)$ 取评价矩阵的 **$\mathbf F_p$ 秩**。扩张这个域保持秩。在有限域上，$x_j^p=x_j$ 允许只取

$$
 \mathcal A=\{0,\ldots,p-1\}^d.
$$

约化不增总次数，所以在任何次数截断下都成立。总次数可高至 $de$。例如整个 $G$ 的最后一个新方向在 $de$ 次出现。盒中单项式在全网格上线性无关，逐变量用次数 $<p$ 的一元插值即可验证。个数为 $\#G$，故构成所有函数的一组基。令 $h_X(-1)=0,\ \tau_X=\min\{m:h_X(m)=k\}$。按次数逐层选独立列，得到

$$
 w(X)=\sum_m m\big(h_X(m)-h_X(m-1)\big)
      =\sum_{m\ge0}(k-h_X(m))
      =\min_{\det V_X(I)\ne0\ {\rm in}\ \mathbf F_p} b(I).                 \tag{2}
$$

任意基在 $m$ 次以前最多选 $h_X(m)$ 列，这也证明了最小性。同一论证对特征零的提升给出特征零的最小权重，(1) 的阶至少为两侧这种权重的最大值。§1 的例子说明为何不能将这一步的秩直接改成有限域秩。

## 3　最优单侧权重及取等量　[草稿，待独立审稿]

各坐标现在固定为 $0,\ldots,p-1$ 中的代表。对 $\alpha\in\mathcal A$，置

$$
 B_X(x,\alpha)=\prod_j{\binom{x_j}{\alpha_j}},\qquad
 N_X(I)=\det B_X(:,I),\qquad q_X(I)=v_p(N_X(I)).
$$

零行列式的 $q$ 为无穷。以下求和只用非零的整数行列式。定义

$$
 u(X)=\min_{\substack{I\subset\mathcal A\\\#I=k}}\{b(I)+e\,q_X(I)\}.      \tag{3}
$$

按固定次序取各 $I$ 的列。则

$$
 \min_{\#Y=k}v(D_{X,Y})=u(X),\qquad
 v(D_{R,S})\ge U:=\max(u(R),u(S)).                                       \tag{4}
$$

从达到最大值的一侧取 $X$，另一侧取 $Y$。定义 $\mathbf F_p$ 中的量

$$
 L_X(Y)=\sum_{b(I)+e q_X(I)=u(X)}
   (-1)^{q_X(I)}\,\overline{N_X(I)/p^{q_X(I)}}\ \det V_Y(I).             \tag{5}
$$

有 $v(D_{R,S})=U\iff L_X(Y)\ne0$。更一般地，任取一侧均有
$L_X(Y)=\overline{D_{X,Y}/\lambda^{u(X)}}$，包含实际子式为零的情形。

**推导。** 写 $z(t)=(\zeta^t-1)/\lambda$，其中 $z(0)=0$，且 $z(t)\equiv t\bmod\lambda$。整数二项式定理逐坐标给出精确分解

$$
 F_{X,G}=B_X\,\operatorname{diag}(\lambda^{|\alpha|})\, Z_G^{\,T},
 \qquad Z_G(y,\alpha)=\prod_j z(y_j)^{\alpha_j}.                          \tag{6}
$$

模 $\lambda$ 后 $Z_G$ 就是全网格的单项式评价矩阵，故 $Z_G$ 在 $\mathcal O=\mathbf Z_p[\zeta]$ 上可逆。Cauchy–Binet 给出界 $v\ge u(X)$。反过来右乘 $(Z_G^T)^{-1}$，每个加权评价子式也是整系数的 Fourier 子式线性组合。因此两类子式生成同一个理想，最小赋值相等。对换行列得到 (4)。这也证明 $u(X)$ 固有，仿射变换只会在另一侧置换字符、乘上单位。

由 $\Phi_p(1+\lambda)=0$ 得 $v(p)=e,\ p/\lambda^e\equiv-1\bmod\lambda$（中间的系数都是 $p$ 的倍数）。将 (6) 的子式展开除以 $\lambda^{u(X)}$ 后约化，仅剩成本 $b+eq=u(X)$ 的项，各项的整数部分恰贡献 (5) 的符号和单位。这个符号对 $p=2$ 同样成立。

## 4　Hilbert 权重何时给出首层　[草稿，待独立审稿]

总有 $u(X)\le w(X)$。若 $\tau_X\le p$，则 $u(X)=w(X)$。若 $\tau_X\le p-1$，(5) 进一步成为纯粹的有限域配对

$$
 C_{w(X)}(X,Y)=
 \sum_{\substack{I\subset\mathcal A,\ \#I=k\\ b(I)=w(X)}}
 \frac{\det V_X(I)\det V_Y(I)}{\prod_{\alpha\in I}\alpha!}.              \tag{7}
$$

特别地，令 $W=\max(w(R),w(S))$。只要权重最大的某一侧满足 $\tau\le p$，就有 $v\ge W$。若该侧满足 $\tau\le p-1$，则 $v=W\iff C_W(R,S)\ne0$。这覆盖所有 $k\le p$，无须假设 $W<p-1$。固定这样的行集，总存在一组列点达到它的单侧权重，由 (4) 即得。

**推导。** 约化后的二项式基与单项式基按次数三角互换，首项系数 $1/\alpha!$ 为单位。因此整数单位子式的最小 $b$ 为 $w(X)$。若某组 $I$ 的模 $p$ 列秩为 $k-t$，则 $p^t\mid N_X(I)$（将列的 $t$ 个独立模 $p$ 关系补成可逆模 $p$ 变换，再提升至整数）。保留一组独立列，若常数列在 $I$ 中就优先保留，所弃的 $t$ 列每列次数至少 1。用次数至多 $\tau_X$ 的列补成基，故

$$
 w(X)\le b(I)+t(\tau_X-1),\qquad b(I)+e q_X(I)\ge b(I)+et .
$$

当 $\tau_X\le p$ 时第一式不超过第二式。当 $\tau_X\le p-1,\ t>0$ 时严格小于第二式，首层没有模 $p$ 奇异的子式。对于 $b(I)=w(X)$，展开二项式列中的低次项，每个降次项的总权重都 $<w(X)$，其评价行列式由 (2) 为零。这就得到 (7)。最后，对每个 $x\in X$，对其余每个点选一个在那里为零、在 $x$ 不为零的一次多项式。乘积次数 $k-1$，给出点指示函数的非零倍数，故 $\tau_X\le k-1$。

**任意点集仍有只用 Hilbert 函数的界**

$$
 \sum_{m=0}^{p-1}\big(k-h_X(m)\big)\ \le\ u(X)\ \le\ w(X).
$$

左端是把独立基每列的次数截成 $\min(|\alpha|,p)$ 后的最小总权重，按 (2) 的逐层选基即可看出。对上面的 $I$ 保留 $k-t$ 列再补成基，所补列的截断成本至多 $pt$，被弃的列原成本至少 $t$，其整数亏秩另支付至少 $et$。这证明左式。由 (3)–(4)，固定的 $X$ 能对所有列集保证原单侧界 $w(X)$，当且仅当每个 $b(I)<w(X)$ 都满足 $p^{\lceil(w(X)-b(I))/e\rceil}\mid N_X(I)$。

[已知定理+出处] 当 $d=1$ 时，(7) 只有 $I=\{0,\ldots,k-1\}$ 一项，按给定行列次序得到 $V(R)V(S)/\prod_{j=0}^{k-1} j!\ne0\bmod p$，$V(X)=\prod_{i<j}(x_j-x_i)$。赋值为 $\binom{k}{2}$。Stevenhagen–Lenstra 1996 作者稿 pp. 5–6 的一维论证已核到原文，采用的均匀化元也是 $\zeta-1$。[作者稿](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf)

## 5　免枚举子集的首层计算　[草稿，待独立审稿]

在 (6) 的整数矩阵 $B_X$ 上做 $\mathbf Z_{(p)}$ 的行消元。在尚未处理的行中，选使 $|\alpha|+e\,v_p(a_{i\alpha})$ 最小的非零项为主元，交换到首个未处理行。记本行成本为 $m_i$。同列下方元素与主元之比都在 $\mathbf Z_{(p)}$，故可逐个消去。最终行变换为 $T$，其行列式是 $p$ 进单位。对每一行写

$$
 P_i(y)=\sum_{|\alpha|+e q=m_i,\ q=v_p((TB_X)_{i\alpha})}
    (-1)^q\,\overline{(TB_X)_{i\alpha}/p^q}\,y^\alpha ,
$$

略去零项。则 $u(X)=\sum_i m_i$，$L_X(Y)=(\det T\bmod p)^{-1}\det(P_i(y_j))$。事实上每行均可提取 $\lambda^{m_i}$。在选中的主元列上约化后的系数矩阵为对角非零的上三角矩阵，故某个加权子式恰取此阶。代回 (6) 就是所列配对。计算中只需枚举 $|\alpha|\le\tau_X$，因为这些列模 $p$ 已满行秩，任一可逆行变换后每行仍有一个单位项来自这些列，故各步 $m_i\le\tau_X$。这一消元也适用于 Hilbert 界失效的点集。
