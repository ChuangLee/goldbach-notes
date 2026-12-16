# X100 · 射影模根和商环模根

## 射影无穷远 [推过]

令 \(f(X)=c_dX^d+\cdots+c_0\in\mathbb Z[X]\) 不可约，\(N\mid c_d,\ (N,c_0)=1\)。令 \(\theta\) 为根，\(\mu=\theta^{-1}\)。因为倒数多项式的常数项是 \(c_d\)，\(\mu\mapsto0\bmod N\) 给出
\(\mathbb Z[1/c_0][\mu]\to\mathbb Z/N\mathbb Z\)。这还可延伸到所有 \(1-a\mu\) 的逆元。若找到了整数关系
\[
                      \ell^E\prod_i(a_i-\theta)^{v_i}=\pm1,
                      \qquad \sum_i v_i=0 ,
\]
则 \((-\theta)^{\sum v_i}\) 消失，留下 \(\prod_i(1-a_i\mu)^{v_i}\)，每项像为 1，故直接得到 \(\ell^{2E}=1\bmod N\)。这条出口只用一个场。

[灵感] 在构造中取首项为 \(N\) 的倍数，扰动改为 \(P_0\ell(u_0+u_1X)\)，则标记算术步长与 \(m-a\) 脱钩，交错估计的奇部只有 \(B^{O(1)}\)。首项至少为 \(N\)，要保留原高度表须另取辅助量 \(\mathcal L\) 使 \(V(\mathcal L)\asymp\log N\)，此时 \(H(\mathcal L)\asymp\sqrt{\log N\log\log N}\)。还需重新证明该构造下的矩和秩，不直接调用原 C1。

更一般地，若一族标记的范数为 \(F(a)=\operatorname{Norm}(s-a t)\in\mathbb Z[a]\)，次数 \(d\)，首项为 \(N\) 的非零倍数，那么在任意 \(d+1\) 个不同整数处，至少一个绝对值 \(\ge N/(d+1)\)。由 Lagrange 插值，首项是各值分别除以 \(d\) 个非零整数差的乘积再求和。因而把同一个标记直线映为常数、并要求全部范数只有 \(e^{O(V)}\) 的办法受限。

## 商环整除 [证过]

令 \(f,G\in\mathbb Z[X]\) 次数分别为 \(d,r\)，且 \(1\le r\le d\)。若 \(G\) 的首项模 \(N\) 可逆且 \(G\mid f\bmod N\)，则
\[
                            N^r\mid\operatorname{Res}(G,f).      \tag{1}
\]
事实上在 \(\mathbb Z[1/\operatorname{lc}(G)][X]/(G)\) 中乘以 \(f\) 的矩阵模 \(N\) 为零。其行列式为 \(\operatorname{Res}(G,f)/\operatorname{lc}(G)^d\)，分母与 \(N\) 互素。由 (1) 和 Sylvester 矩阵的 Hadamard 界，结式非零时
\[
                 r\log N\le r\log\|f\|_2+d\log\|G\|_2.          \tag{2}
\]
因此原参数 \(d\asymp(L/\log L)^{1/3},\ \log\|f\|_2=O(V)\) 下，必有 \(\log\|G\|_2\ge(1-o(1))rL/d\)。若 \(r+1\) 个 \(|a|\le e^{O(H)}\) 的标记都满足 \(|G(a)|\le e^{O(H)}\)，Lagrange 插值直接给 \(\log\|G\|_2\le O(rH)\)，矛盾。这里假定是实际整数值。

**允许全局比例与模数回绕。** 设 \(f\) 不可约，\(r<d\)，在 \(r+1\) 个等差整数 \(a_i=a_0+i h\) 上有 \(y_i\equiv\lambda G(a_i)\pmod N\)，\((\lambda h r!,N)=1\)，\(\log^+ |a_i|,\log^+|y_i|=O(H)\)。以整数 \(r!h^r\) 同时清除所有插值分母，得到 \(Q\in\mathbb Z[X]\)，次数至多 \(r\)，满足
\(Q\equiv r!h^r\lambda G\bmod N\)。
其首项仍可逆，且 \(\log\|Q\|_2=O(rH)\)。因为 \(r<d\) 且 \(f\) 不可约，结式非零。(2) 作用于 \(Q\) 即得矛盾。对任意 \(r+1\) 个不同整数标记，若所有差模 \(N\) 可逆，用全部成对差的乘积清分母，给 \(O(r^2H)\) 的界，当 \(r=o((L/\log L)^{1/3})\) 时仍矛盾。

这些结论限制取小整数提升的方案。允许 \(G(a)\) 很大且预先知道分解、或只用很少的离散标记时，(2) 仍可成立。

## 下一次换对象 [灵感]

取 \(D=(L/\log L)^{1/3}\)，尝试 \(d\asymp D^2,\ m\asymp e^{O(H)}\)，标记换成 \(\deg g\asymp D,\ \|g\|_\infty\le L^{O(1)}\) 的首一多项式。共有 \(e^{\Theta(H)}\) 个。若 \(\log\|f\|_2=O(H)\)，则
\[
     \log^+|g(m)|\ll DH,\qquad
     \log^+|\operatorname{Res}(g,f)|\ll DH+d\log L=O(V).
\]
两侧的高度都合适，根本身降到 \(e^{O(H)}\)。对每个 \(g\) 的标记条件变为 \(\mathbb Z[X]/g\) 中一个范数的光滑性，扰动 \(f+(X-m)h\) 落在指数 \(|g(m)|\) 的理想陪集中。现有同胞类引理仅处理一次线性式，尚不能把这里的范数查询代入。
