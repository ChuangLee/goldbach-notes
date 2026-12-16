# [B] X105 · 只读窗口里非单位个数的末位

**取舍。** 我会保留全局真假检测，同时让检测区间可移动。[Drinfeld 模的前例](https://cs.uwaterloo.ca/~eschost/publications/supersingular_drinfeld_factoring.pdf#page=10)已实现超奇异因子过临界点后始终消失，跨段借助已知的 Frobenius。整数这边，能在不同窗口读一位就够用。要争主幂，先看能否让窗口长度从计算代价中消失。

**推过 · 直接对照 X104。** 取奇合数 $N$，令 $\Delta$ 与 $N$ 互素。[多项式欧拉函数](https://arxiv.org/pdf/2508.19103#page=3)给出

$$
M_\Delta=\sum_{x\bmod N}\left(\frac{x^2-\Delta}{N}\right)^2
=\prod_{p^b\parallel N}p^{b-1}\left(p-1-\left(\frac{\Delta}{p}\right)\right).
$$

惰性素因子整幂都在。最大的分裂素因子 $q$ 恰少一幂，其他分裂因子给出的 $p-2$ 都小于 $q$。因此混合两种符号时，取一次 gcd 就能分开，重因子也适用。

**推过 · 再换成线性窗口。** 令 $B(t)$ 为 $1$ 到 $t$ 中与 $N$ 不互素的整数个数。它的奇偶就是 $t-\sum_{x=1}^{t}(\frac{x}{N})\bmod 2$。若 $t<N$ 且 $B(t)$ 为奇数，二分保留非单位有奇数个的那一半，最后单点与 $N$ 取 gcd。均匀取 $t<N$ 有常数概率成功。非单位稠密时奇偶频繁翻转。稀疏时取长度约为 $1/(4\sum_{p\mid N}1/p)$ 的随机环形窗口，同一素数最多命中一次，不同素数按中国剩余定理两两独立。恰命中一次有常数概率，排掉绕回的窗口后，两个端点中有一个前缀为奇数。窗口长度只用于分析。

**推过 · 半素数还可只用短周期。** 若 $N=pq$，$p\ne q$，对小奇素数 $e$ 定义

$$
C(a)=B(\lfloor aN/e\rfloor)+\lfloor a/e\rfloor
=\lfloor ap/e\rfloor+\lfloor aq/e\rfloor .
$$

只问 $C(a)\bmod 3$。差 $C(2a)-2C(a)$ 只取 $0,1,2$，恰为 $\{ap/e\},\{aq/e\}$ 两个小数部分的首个二进制位之和。沿 $a=1,2,4,\ldots$ 读至略过 $2e$，足以恢复 $(p\bmod e)+(q\bmod e)$。换小模数直到乘积超过 $N$，就能拼出 $p+q$。[广义欧拉函数](https://www.aimspress.com/aimspress-data/math/2024/5/PDF/math-09-05-609.pdf#page=1)已有固定分母的奇偶分类，公式中用到了素因子。

**灵感 · 下一个问题。** 能否直接合并两个未知素因子分别落在小圆周哪一半的信号？只见 $pq\bmod e$ 的乘性特征会丢掉这个信息。另一个对照是[阶乘倍数的短程序](https://arxiv.org/pdf/2610.36588#page=17)，它允许区间外的素数一起命中。下一步应当要求窗口内外可区分，并把可用输入固定为 $N,a,e$。上述变换给出了读数目标，尚缺跨段求值法。
