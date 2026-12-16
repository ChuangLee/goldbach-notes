# X100 · 理想列的支撑下界

[推过 · 待复核] 此处是有理线性相关。二元平方依赖见 [主稿](PROOF.md)。动机是 [FRONT.md](FRONT.md) 的自动光滑插值。

## 命题 D1 · 平方自由标记的确定性限制

设 \(a_1,\dots,a_r\) 是 \(r\ge2\) 个不同整数。对各 \(a_i\) 有非零平方自由标记 \(m_i\)。素数 \(p\mid m_i\) 在列 \(i\) 上各给出一个标签 \(\rho(i,p)\)，允许任意细分，只要
\[
      \rho(i,p)=\rho(j,p)\quad\Longrightarrow\quad p\mid a_i-a_j .
\]
例如代数数域中，标签为整根所在的同余类。若某些素数完全删去，先从 \(m_i\) 中除去它们。矩阵的行是各个标签的出现指示，列是这些标记，记为 \(V\)。令
\[
 b_i=\log |m_i|,\qquad D_{ij}=\log|a_i-a_j|\quad(i\ne j),\qquad
 R=\max_{i\ne j}|a_i-a_j|.
\]
对 \(Vx=0\) 有
\[
              \sum_i b_i x_i^2
   \le \tfrac12\sum_{i<j}D_{ij}(x_i-x_j)^2
   \le \tfrac r2 (\log R)\sum_i x_i^2.                        \tag{D1}
\]

证明对每个非空标签行取列向量 \(u\)，支撑数 \(h\)。令
\[
                     G=\sum_{p,\rho}\frac{\log p}h uu^\top .
\]
则 \(G{\bf1}=b\)，且 \(Gx=0\)。两个不同列同时出现时 \(h\ge2\)，从而 \(0\le G_{ij}\le D_{ij}/2\)。用
\[
 x^\top Gx=\sum_i b_i x_i^2-\sum_{i<j}G_{ij}(x_i-x_j)^2,\qquad
 \sum_{i<j}(x_i-x_j)^2=r\sum_i x_i^2-(\sum_i x_i)^2
\]
即得。若只保留一列且 \(|m_i|>1\)，也没有非零核。

**实际参数**　[gldanoob 的固定参数稿，§§Fixed parameters、The grid、All required progression estimates](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-deterministic-two-thirds.md) 给 \(\log |f_i(a)|=(100001+o(1))V\)，\(\log A=(10000+o(1))H_0\)，\(H_0=L^{1/3}Z^{2/3}\)，\(d\sim V/H_0\)。此处 \(H_0\) 与 [主稿](PROOF.md) 带系数的 \(H\) 有别。这里使用 [整数标记的去重、非零及平方自由](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/formal/cogentic/Cogentic/Marking.lean#L214-L225)，并取按素数和模根细分的实际入射矩阵。只取一侧，删去目标素数 \(\ell\) 的全部行，损失至多 \(\log \ell=O(H_0)\)。凡非零关系在其余**全部**此侧理想行上消失，就有
\[
         \#\operatorname{supp}x\ge (20.0002-o(1))d .
\]
这是按行直接推出的关系支持下界。在提取器中只需最终的有理关系在所有非目标行上消失，无需要求中间矩阵始终保留这些行。此下界与 [命题 B](ADAPTIVE.md) 的跨模板计数方向不同。

## 命题 D2 · 任意重数的根估值版

令 \(f(X)=c\prod_{\sigma=1}^d(X-\alpha_\sigma)\in\mathbb Z[X]\)，\(a_i\) 仍取不同整数。假设 \(f(a_i)\ne0\)。对每个素数 \(p\) 在 \(\overline{\mathbb Q}_p\) 中取全部根并用 \(v_p(p)=1\)。保留一个有限素数集，对每个 \(p\) 只取指定的整根多重集 \(\mathcal R_p\)。令
\[
       w_{\sigma i}=v_p(\alpha_\sigma-a_i)\ge0,\qquad
       b_i=\sum_p(\log p)\sum_{\sigma\in\mathcal R_p}w_{\sigma i}.
\]
现在 \(V\) 是这些 \(w_{\sigma i}\) 的叠加矩阵。对每一标记和每一深度 \(t\ge0\)，假设
\[
  \sum_{\sigma\in\mathcal R_p}\min(t,w_{\sigma i})
     \le \sum_{j=1}^r \min(t,v_p(a_i-a_j)),\qquad v_p(0)=+\infty.       \tag{D2}
\]
则对任意 \(Vx=0\) 有
\[
        \sum_i b_i x_i^2
        \le\sum_{i<j}D_{ij}(x_i-x_j)^2
        \le r(\log R)\sum_i x_i^2.                                  \tag{D3}
\]
特别地，任意非零关系的支持大小至少为 \(\min_i b_i/\log R\)，这里 (D2) 须在该支持上检查。若只知道全集的 (D2)，则 (D3) 中仍用全集的 \(r\)。

### 证明

固定一个 \(p\)。把所有标记和选中根的射线从深度 0 开始，\(s,t\) 两点的射线在深度 \(v_p(s-t)\) 后分开。超度量性保证这给出一棵有根树。记 \(K(u,v)\) 为两点共有路径长度。对原始叶子 \(K(s,t)=v_p(s-t)\)，相同叶子视为无穷深。记
\[
      U(u)=\sum_{\sigma\in\mathcal R_p}K(u,\alpha_\sigma),\qquad
      H(u)=\sum_i K(u,a_i).
\]
(D2) 即所有标记射线上 \(U\le H\)。删去对所有标记都无正贡献的根，其他根各自最后离开标记射线的点记为 \(v\)，有 \(U(v)\le H(v)\)。从 \(v\) 沿该根走，\(H\) 恒定，\(U\) 严格增且无界。取唯一的 \(U=H\) 点 \(\theta_\sigma\)，其深度至少为 \(v\) 的深度。截去其后的部分不会改变任何 \(w_{\sigma i}\)。

合并相同截点，记截点为 \(\theta_1,\ldots,\theta_q\)，原根重数为 \(\mu_j\)。不同截点互不为严格祖先。确实，截点之后沿任何仍有根的枝，\(H\) 已恒定而 \(U\) 严格上升，不再有相等点。令
\[
       S_{kl}=K(\theta_k,\theta_l),\qquad W_{ik}=K(a_i,\theta_k).
\]
因此 \(S\mu=W^\top{\bf1}\)。截点深度正。沿有限树上各边的路径指示，以边长为权写 \(S\) 为 Gram 矩阵，互不相交的末段给正定性。令
\[
                              G_p= W S^{-1} W^\top .
\]
由于 \(W^\top x=0\)，有 \(G_px=0\)，且 \(G_p{\bf1}=W\mu\)。没有任何截点时取零矩阵。

对 \(i\ne j\)，有 \((G_p)_{ij}\le K(a_i,a_j)\)。以下给出不依赖概率论的解释。把所有标记射线截到比所有分叉和所有截点都深的有限高度。只保留分叉、截点、终点及根。对非根顶点，矩阵 \(\mathcal K=(K(u,v))\) 的逆所对应的二次型是
\[
      \sum_{\text{边 }u\to v}(h_v-h_u)^2/\operatorname{length}(u,v),
                         \qquad h_{\rm root}=0 .
\]
这是把边增量沿路累加再逆变换。再把所有截点的 \(h\) 固定为零，剩余二次型的矩阵正定，逆矩阵逐项非负。确实，当右端逐项非负时，若解有负的极小值，在该点的加权邻差和非正，故所有邻点同为负极小值，反复沿路抵达已固定的零点，矛盾。由分块求逆，这个逆矩阵在两个标记上的项正是
\(K(a_i,a_j)-(G_p)_{ij}\)。得证。

最后 \(G=\sum_p(\log p)G_p\) 满足 \(G{\bf1}=b,\ Gx=0\)，且非对角 \(G_{ij}\le\log|a_i-a_j|\)。用 D1 的二次型恒等式得 (D3)。

### 不用 (D2) 的删根版

对任意首一、无重根 \(f\)，取全部 \(p\mid\prod_i f(a_i)\)。每个 \(p\) 把每个根派给与它最近的一个标记，等距任意。每个标记只留派给它的根中最贴近自己的一个。若根 \(\alpha\) 被派给 \(a_j\)，则 \(v_p(a_i-\alpha)\le v_p(a_i-a_j)\) 在 \(i\ne j\) 时由超度量性成立。保留根故满足 (D2)。

被删根 \(\alpha\) 的最大深度 \(v_p(a_j-\alpha)\) 至多其与该标记保留根 \(\beta\) 的互距深度 \(v_p(\alpha-\beta)\)。不同删根产生不同无序对。对 \(p\) 和删根求和，任一标记的 \(b_i\) 损失至多 \(\tfrac12\log|\operatorname{disc} f|\)。故 (D3) 可直接用于原矩阵的任意关系，把 \(b_i\) 换为 \(\log|f(a_i)|-\tfrac12\log|\operatorname{disc} f|\)，负数可替换为零。

## 应用到插值标记

在 [FRONT.md](FRONT.md) 的模型 \(f(X)=N\prod_{i\le d}(X+z_i)+X^e\) 中，取 \(a_i=-z_i\)，令 \((N,\prod z_i)=1\)。在 \(p\mid\prod z_i\) 时只有 \(p\mid z_i\) 的标记有非零估值，首项为单位。对这些标记，深度 \(t\) 处 \(P(X)=\prod(X+z_i)\) 与 \(X^e\) 的盘上 Gauss 赋值分别为
\[
                       \sum_j\min(t,v_p(z_i-z_j)),\qquad
                       e\min(t,v_p(z_i)).
\]
Gauss 赋值指在 \(X=-z_i+Y\) 展开后取系数赋值加次数乘 \(t\) 的最小值。它在乘积下相加，可先取有理 \(t\)，缩放并约化单位系数后由剩余域无零因子推出，再用连续性。两值不等时，\(f\) 的盘上赋值为二者较小。若 \(t>v_p(z_i)\)，常数项来自 \(X^e\)，也没有全部抵消。若 \(0<t<v_p(z_i)\)，两值在一个开区间相等只可能恰有 \(e\) 个 \(z_j\) 被 \(p\) 整除。此时消去的可能性必须单独核对。下文给出无需局部无消去假设的替代证明。


**命题 D3**　这个模型中即使有消去，仍可在全部 \(r=d\) 个标记上用 (D3)，其中 \(b_i=e\log z_i\)。不需要 \(z_i\) 平方自由或各素数覆盖数的假设。因而
\[
         d\log\max_{i\ne j}|z_i-z_j|< e\min_i\log z_i
                \quad\Longrightarrow\quad \ker V=0 .
\]

证明仍对每个 \(p\) 构造具有相同三条性质的 \(G_p\)，这次直接用幂函数的单个斜率。令 \(v_i=v_p(z_i)\)，
\[
        t_*=\max\{t\ge0:\ \sum_j\min(t,v_j)=et\}.
\]
右端集合包含 0 且有界。令 \(x\in\ker V\)，由各标记取范数得 \(\sum_j x_j v_j=0\)。逐个处理高于 \(t_*\) 的不同高度 \(v\)，从大到小。设 \(J_v=\{i:v_i=v\}\)，
\[
              \rho_v= ev-\sum_j\min(v,v_j)>0 .
\]
对 \(i\in J_v\)，令 \(s_i>0\) 唯一满足
\[
      \sum_{j\in J_v}\min(s_i,v_p(z_i-z_j)-v)=\rho_v .
\]
左端有 \(j=i\) 的一项，故严格增到无穷。令 \(E_{ij}\) 为左端各项，区块外取 0。这是对称矩阵。若 \(s_i\le v_p(z_i-z_j)-v\)，超度量性使两行的截断和在 \(s_i\) 处相同，所以 \(s_i=s_j\)。否则同理排除 \(s_j\le v_p(z_i-z_j)-v\)，这时两项也相同。

在中心 \(-z_i\) 和深度 \(v+s_i\)，上述两种 Gauss 赋值恰相等。附近深度较小时 \(NP\) 主导，较大时 \(X^e\) 主导。故 \(f\) 的盘上赋值在此处斜率严格下降，由线性分解必有一个根 \(\alpha\) 满足 \(v_p(\alpha+z_i)=v+s_i\)。此根有 \(v_p(\alpha)=v\)。对每个 \(j\)，
\[
                   v_p(\alpha+z_j)\ge \min(v,v_j)+E_{ij}.
\]
右边求和得 \(ev\)，而根方程给左边和也为 \(ev\)。故每项等号成立。

归纳假设所有更高组上的 \(x_j\) 和为零。于是 \(\sum_j\min(v,v_j)x_j=0\)。对刚构造的根使用 \(Vx=0\)，即得这一组的 \(Ex=0\)。块对称且行和为 \(\rho_v>0\)，故 \(\sum_{j\in J_v}x_j=0\)。下降归纳完成。

写 \(u_i=\min(v_i,t_*)\)、\(h_i=(v_i-t_*)_+\)，则 \(\sum_j u_j x_j=0\)。令
\[
             (G_p)_{ij}=\frac{u_i u_j}{t_*}+\min(h_i,h_j)+E_{ij}
\]
其中 \(t_*=0\) 时第一项取 0。三项均消灭 \(x\)，中间项使用各高组的和为零。第一项行和为 \(e u_i\)，高组的第二项行和为 \(\sum_j\min(v_i,v_j)-et_*\)，补上 \(\rho_{v_i}\) 正好得到 \(e v_i\)。非对角中前两项之和不超过 \(\min(v_i,v_j)\)，最后一项仅在等高组内补上至多 \(v_p(z_i-z_j)-v_i\)。所以仍有 \((G_p)_{ij}\le v_p(z_i-z_j)\)。沿 D2 的最后一步得到 D3。

## 取舍

D1 只用入射列。D2 的截点把有重数的估值列改成一个行和固定、非对角可控的实对称矩阵。D3 处理临界斜率上可能的恒等消去。若改变插值扰动，先测 (D2) 失效的射线及相应残余多项式。只有改变标记族或使大面积消去真正释放理想秩，才值得继续计算单位关系。
