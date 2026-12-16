# X105 · 相位全丢掉时能读到什么

[B] [推过]。这是另一种可行性归约。和[奇偶读数](RESULTS.md)并列。取 \(L\) 为 \(N\) 的位长，\(\ell\nmid N\) 为小素数，\(\chi\) 遍历其乘法特征。观察
\[
 Y_\chi=\log\left|\sum_{d\mid N}\chi(d)d^{-1/(10L)}\right|.
\]
每个 \(\ell\) 允许不同的未知常量 \(c_\ell\)。只要读取表满足
\[
 \mathop{\rm avg}_{\chi}|\widetilde Y_\chi-Y_\chi-c_\ell|\le0.04
\]
就能从多项式次读取恢复全部素因子。误差指对数尺度，幅度本身可以很小。

## 为什么只看大小就够了

[倒谱方法](https://www.cs.tau.ac.il/~turkel/imagepapers/oppenhein.pdf#page=7)把卷积变成加法。这里先按素因子写成几何级数的乘积，再对绝对值取对数。对 \(p^e\parallel N\)，记 \(z=p^{-1/(10L)}\)。在特征群上做归一化逆傅里叶变换。来自这个素数的信号落在 \(p^{\pm j}\bmod\ell\)，每个位置的系数为
\[
 \frac{z^j}{2j}\left(1-(e+1){\bf1}_{e+1\mid j}\right),\qquad j\ge1.
\]
素数和倒数的正峰都大于 \(0.45\)。正向高次峰至多 \(1/4\)。重数改变的是负峰。偏移只污染单位元，其余每个位置的误差至多 \(0.04\)。

保留前 \(L^3\) 层，尾和趋于零。避开这些有符号幂互相重合或成为单位元的小素数。坏素数都整除一个明确的非零整数差，差的个数及位长均为多项式。随机从足够高固定次幂的区间抽取足量模数即可。保留实部大于 \(0.35\) 的非单位元，得到全部 \(p,p^{-1}\)。把这些位置乘 \(N\) 作为根，就直接得到
\[
 \prod_{p\mid N}(X-Np)(X-N/p)
\]
的逐模像。按系数合并，恢复整数根，最后试除并检查素性。反向已知分解时，从各条短几何级数能直接估计所需对数。整个读数族与分解只相差多项式开销。

## 用途和反例

* 对半素数，只有 \(\chi(N)\) 会把两个局部输入合成一个位置。真正的约数和保留了两个位置。估计所有特征的总均值会把新信息再次消掉。
* [Bach、Miller、Shallit](https://www.cs.cmu.edu/~glmiller/Publications/Papers/SumsofDivisorsPerfectNumbersandFactoring.pdf#page=1)用精确约数和。[Bach、Charles](https://arxiv.org/abs/0708.1192)研究给定本征形式在合数指标上的系数。这里把对单个整数的高精度要求换成一张表的粗相对读数。
* [灵感] 去掉轻微衰减后，奇特征给出权一 Eisenstein 系数。会遇见真零，且只读奇特征会把 \(a\) 与 \(-a\) 的贡献相减。可用大阶模数压低真零密度，另记重素因子带来的反向峰。Kudla、Rapoport、Yang 的[导数公式](https://www.math.uni-bonn.de/people/rapoport/myalggeom/preprints/tinynew.pdf#page=5)也展示了一种更直接的取样，只有一个惰性素因子的半素数在适用的判别式下会留下这个素因子的对数。
* 以后若用统计模型，先说明读数从哪来。仅用真因子构造标签，再在同一批上拟合，不能回答表是否比直接分解便宜。
