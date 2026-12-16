# 在零点平均间距处，把极小值的影响隔离在任意对数薄的例外集

2026-12-16 [B] X86。[推过，使用 Dirichlet GRH]。应用见 [SHORT](SHORT.md)。一部分费用支付给短素数和，另一部分支付给同高度的近零点拥挤。两者用不同的矩阶。

## 1　所用形式

设 $L=\log Q$，$H=\log L$。对任意固定 $A,B>0$，存在 $C=C(A,B)$，使模 Q 的全部特征中，除去比例 $O_{A,B}(L^{-A})$，其余特征的本原导子 $q\ge Q^{3/4}$，并且相应的本原特征 $\xi$ 同时满足
\[
       L^{-C}\le |L(1/2+1/L+it,\xi)|\le L^{C}
                    \qquad (|t|\le L^B).                             \tag{1}
\]
奇特征单独平均也成立。无需调节 Q 的因子。结论针对本原 L 函数。对例外集外的一个特征，所有所需高度可同时使用。

作为背景，[Bui–Florea–Heycock 的 ζ 函数小值稿](https://arxiv.org/abs/2610.27591) 给 RH 下在零点间距尺度的若干负矩锐界，平均变量是高度。[Hughes 的 Dirichlet 辐角稿](https://arxiv.org/pdf/2611.29424#page=1) 研究给定特征在高度上的分布。本篇只需固定模数的粗尾界，以下直接用显式公式和特征正交。

## 2　固定一个 t

先取 $Q^{3/4}\le q\le Q$，估计模 q 的本原非主特征的例外数，除以 $\varphi(q)$。若素数多项式长度为 x，$x^k<q$，则
\[
       \frac1{\varphi(q)}\sum_{\xi\bmod q}
             \left|\sum_{p\le x}a_p\xi(p)\right|^{2k}
                   \le k!\left(\sum_{p\le x}|a_p|^2\right)^k .       \tag{2}
\]
这是正交性和唯一分解。左边可限制在本原特征。

令 $K=\lceil C_0 H/\log H\rceil$，$C_0$ 为大常数，
$x=Q^{4/K}$，$u=K/L$，$s=1/2+u+it$。写 $F=-L'/L$，以及
\[
  D_u(t)=\sum_\gamma\frac u{u^2+(t-\gamma)^2}.
\]
非平凡零点按重数计。由完成函数的 Hadamard 分解及 Gamma 因子，
\[
 |\Re F(s)+D_u(t)|\ll_B L,\qquad
            |F'(s)|\le D_u(t)/u+O(1).
\]
将 $F(s+w)x^w/w^2$ 的积分移线，初始实部取 2，有
\[
  \sum_{n\le x}\frac{\Lambda(n)\xi(n)}{n^s}\frac{\log(x/n)}{\log x}
       = F(s)+\frac{F'(s)}{\log x}
           -\frac1{\log x}\sum_\rho\frac{x^{\rho-s}}{(\rho-s)^2}.     \tag{3}
\]
这里 $\rho$ 还包括平凡零点。重数计入极点留数。可先固定左边垂线，沿离各零点纵坐标 $\gg1/\log(q(2+|T|))$ 的水平线取极限，用标准单位高度零点计数和对数导数局部展开，其上 $F\ll \log^2(q(2+|T|))$，隐常数可依左端。再使左垂线从平凡零点之间趋向负无穷，函数方程及 $x^{\Re w}$ 给收敛。平凡零点对 (3) 右端之和贡献 $O(1/\log x)$。

在 (3) 中 $u\log x=4$，所以
\[
 D_u(t)\le C_B L+\left|\sum_{n\le x}
   \frac{\Lambda(n)\xi(n)}{n^s}\frac{\log(x/n)}{\log x}\right|
          +\frac{1+e^{-4}}4D_u(t).
\]
高次幂的绝对和 $\ll\log x$。素数项在 (2) 中方差参数 $\ll(\log x)^2$。取 $k=\lfloor K/8\rfloor$，素数项绝对值超过 L 的比例至多
\[
            (C_1/K)^k\le \exp(-(1/8+o(1))C_0H).
\]
下文可在此集外使用 $D_u(t)\ll_B L$。

## 3　向临界线移动

将 (3) 沿实部从 $1/2+u$ 积分到无穷并取实部。导数项至多 $O_B(L/\log x)$，非平凡零点项至多
$e^{-4}D_u(t)/(u\log^2x)$。故
\[
 \log |L(s,\xi)|=
       \Re\sum_{n\le x}\frac{\Lambda(n)\xi(n)}{(\log n)n^s}
                   \frac{\log(x/n)}{\log x}+O_B(K).
\]
高次幂总和 $O(H)$。以 $R=\lceil H\rceil$，$y=Q^{1/(4R)}$ 将素数项分段。短段 $p\le y$ 的方差参数 $O(H)$，在 (2) 中用 R 阶，超过 $C_2H$ 的比例至多 $(C_3/C_2^2)^R$。长段 $y<p\le x$ 的方差参数
$\ll1+\log((\log x)/\log y)\ll1+\log\log H$，
由 Mertens。仍用 $k=\lfloor K/8\rfloor$，超过 H 的比例至多
\[
      \left(\frac{C_4 k(1+\log\log H)}{H^2}\right)^k
                         \le \exp(-(1/8+o(1))C_0H).
\]
所需阈值指数给定后，取 $C_0,C_2$ 足够大。

最后令 $b=1/L$。实部从 $1/2+u$ 到 $1/2+b$，Gamma 和导子的贡献 $O_B(K)$，零点贡献绝对值
\[
 \frac12\sum_\gamma\log\frac{u^2+(t-\gamma)^2}{b^2+(t-\gamma)^2}
                \ll (1+\log K)\,u D_u(t)\ll_B K\log K\ll H .
\]
首个估计对 $|t-\gamma|\le u$ 与其余分别直接成立。这说明用 $K$ 阶时能支付最坏的单个近零点对数，同时尾概率已有任意固定对数节约。固定 t 的 (1) 成立。

## 4　同时控制全部高度

在 $1/2+b\le\sigma\le2$ 上用单位高度零点计数 $O(\log(q(2+|t|)))$ 和对数导数局部展开，$|F(\sigma+it)|\ll_B L^2$。因此 (1) 可在步长 $L^{-3}$ 的网格上先按 $A+B+7$ 的精度证明，再用导数界延拓。若不去掉任何特征，对本原非主特征也有粗界 $|\log|L(1/2+b+it,\xi)||\ll_B L^2$，由积分到 2 即得。对全部 $q\mid Q$ 使用 $\sum_{q\mid Q}\varphi(q)=Q$ 和 $Q/\varphi(Q)\ll\log(2L)$，小导子至多 $Q^{3/4}\tau(Q)$ 个，合计仍满足所需比例。偶数或奇数特征单独计至多付因子二。
