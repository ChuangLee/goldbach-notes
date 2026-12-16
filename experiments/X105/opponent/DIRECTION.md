# X105 [B] 反向 · 跳到任意一步，还是只读一个方向

## 推过 · 固定输入也有一道秩障碍

在 X104 的普通约化一侧，取较小素因子 $q\equiv3\bmod4$，令 $m=(q-1)/2$，$b_n=P_{2n+1}(a)$。由[不变导子的幂公式](https://w3.impa.br/~hossein/myarticles/ModularFormsEllipticCurves.pdf#page=243)，$b_{n+m}=h_q b_n$，其中 $h_q\ne0$。前 $m$ 个 $P_{2n+1}$ 的次数依次为 $0,\ldots,m-1$。因此在代数闭包拆成

$$b_n=\sum_{\lambda^m=h_q}w_\lambda(a)\lambda^n$$

时，每个权都是次数小于 $m$ 的非零多项式。随机代入 $a\bmod q$ 后，以常量概率仍有正比例的频率存活。

令 $R$ 为不小于 $m$ 的最小二次幂。把步号低位和高位分开，取矩阵 $(b_{i+Rj})_{0\le i,j<m}$。用到的实际步数都不超过 $N$。因 $m$ 是奇数，$\lambda\mapsto\lambda^R$ 不合并频率，左右两个 Vandermonde 阵迫使秩达到 $q$ 量级。

所以，即使固定 $N$、曲线和代入点，允许每个二进制位使用不同矩阵，能复用来精确读任意步的[矩阵乘积表示](https://arxiv.org/pdf/1407.2042#page=4)仍要如此宽。这给出一族实在输入上的障碍。只读预定一步，或改读同一消失信息的其他量，仍有空间。

## 灵感 · 把未知步数藏进同阶相消

设 $N$ 平方自由，$F(T)=(1+T)^N-1$。对每个未知的 $\ell\mid N$，它在剩余域中的首项为 $(N/\ell)T^\ell$。令 $\alpha^2=\Delta$，$\Delta$ 与奇数 $N$ 互素。只取两条快速幂电路在零点的方向比

$$\left.\frac{F(\alpha T)}{\alpha F(T)}\right|_{T=0}=\alpha^{\ell-1}=\left(\frac{\Delta}{\ell}\right)\pmod\ell.$$

这个记号要求先在各剩余域消去公因子。若能直接读出合并后的模 $N$ 坐标，按 X104 选判别式，减一取 gcd 即可。它把[分圆扩张中一次普通幂运算](https://www.cse.iitk.ac.in/users/nitin/papers/integerFact.pdf#page=2)留下的余指数同时约掉。半素数上还有更小的试题。取 $F(T)^2/F(T^2)$ 的同一读数，在两侧分别得到另一因子，合起来恰是 $p+q\bmod N$。

**下一步先淘汰低阶试探。** 任何维数低于最小素因子的幂零代入，两个幂差都已经归零。在特征零先取极限再约化也会错。值得投入的是能在这两个短电路上直接延拓商值的操作，只输出常数项，不构造余下级数。现有[低次数分母的除法消去](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CCC.2021.25)与[局部首项归一化](https://srfp311t1.com/arithmetic_information)尚未给出这种操作。
