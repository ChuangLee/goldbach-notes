# X111 · 一个低描述成本的素数分隔

[B] **推过**。先解任意两素数分隔，暂时不问能否把整次判别式计算写得很短。让素数进入同一棵复乘同源树。某些特征下整棵树可以一直长，另一些特征下所有结点都挤在同一个很小的域里。

取负基本判别式 \(D<-4,\ D\equiv5\bmod8\)。令 \(P=2^L\)，\(t=2L+2\)，
\[
      \Delta=4^tD,\quad H_\Delta(X)=\prod_{[\mathfrak a]}(X-j(\mathfrak a)),
      \quad A(D,L)=\operatorname{disc} H_\Delta.
\]
对 \(p<P,\ p\nmid 2D\) 有
\[
                         p\mid A(D,L)\quad\Longleftrightarrow\quad (D/p)=-1 .
\]

* 分裂时 [Cox 推论 13.22(ii)](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf#page=311) 直接排除碰撞。导子只有素数 2。
* 惰性时复乘约化全为超奇异，所有 j 值落在 \(\mathbf F_{p^2}\)，见 [Sutherland §3.2](https://msp.org/obs/2013/1-1/obs-v1-n1-p25-s.pdf#page=20)。环类数公式给 \(h(\Delta)=3\cdot2^{t-1}h(D)>P^2\)。在同一素位约化全部根，必有两个重合。

去掉小素因子后，取 \(D=-r\)，r 为 \(3\bmod8\) 的小素数。要让不同 p、q 的取值相反，可在 \((r/p),(r/q)\) 上指定两位，和模 8 条件合成固定指数的陪集。Dirichlet GRH 的素数特征和界给出 \(\operatorname{poly}(L)\) 范围内的 r。因而只需预列一组这样的 A，在 N 上取 gcd 就能区分所有不同素因子。

**价格。** 深度只有 \(O(L)\)，根的个数已超过 \(2^{2L}\)。按根、系数或逐支作结式都没有直接的时间优势。[火山法](https://msp.org/obs/2013/1-1/obs-v1-n1-p25-s.pdf#page=20)在给定有限域时能沿很少路径判定，未知特征下要付判根所属域的成本。[七点法](COMPILE.md)另找一个允许短运算直接取值的族。保留这条分路的理由是，类多项式只用少数层描述就把全部素数的零集写对了。重开指标是对整层同时求碰撞判据，无需列全层，也无需知道 p。
