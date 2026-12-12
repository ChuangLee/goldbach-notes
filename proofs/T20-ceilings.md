# T20 · 奇补数的上限与双合数例外集

[猜想]（待独立审稿）　工程依赖标记为 [依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]，阶梯定义沿用 [T19 高度草稿](T19-height.md)。本页计数本身只用初等估计与素数定理。

**引理。** 偶数 $N$ 的奇素端合数见证满足 $3^{k+1}\le N-p$。若 $p\nmid N$，还满足 $\ell(N)^{k+1}\le N-p$。对每个 $\delta>0$，在 $X\le N\le 2X$ 中，存在某个 $k>(1/2+\delta)\log_2N$ 的双合数见证的偶数个数为 $O_\delta(X^{1-2\delta}(\log(2X))^6)$。底数下标在此页均表示对数的底。

普通奇整数也有如下定量检验。设 $1\le t\le\lfloor\log_3 X\rfloor,\ Y=X3^{-t},\ L_X=\log(2X)$，记 $A_t(X)=\#\{n\le X:n\text{ 奇},\Omega(n)=t\}$。则

$$
 Y/L_X\ll A_t(X)\ll Y L_X^4,\qquad
 \#\{n\in A_t^*:\Omega(n/3^{v_3(n)})\ge s\}
 \ll Y L_X^4(3/4)^s, \tag{1}
$$

其中 $A_t^*$ 是所计的整数集合，$s\ge0$ 为整数。

**证明。** 奇数 $N-p>1$ 的每个素因子至少为 3。$(p,N)=1$ 时 $(N-p,N)=1$，故其每个素因子至少为 $\ell(N)$。合数端的 $\Omega$ 同余于 $1\bmod k$ 则至少为 $k+1$。对 $p=2$，取 $N=3\cdot2^a+2$，此时 $\ell(N)=3$，$N-2=3\cdot2^a$ 实现 $k=a$，可超过 $\log_3 N$。奇素数 $p\mid N$ 也要从 $\ell(N)$ 的加强界中单列。

取 $\sigma=1+1/\log(2X)$。在 $\sum_{n\ge1}2^{\Omega(n)}n^{-\sigma}$ 的 Euler 积中，$p=2$ 的因子为 $O(L_X)$，其余乘积 $\ll\zeta(\sigma)^2\ll L_X^2$。后一界由局部对数一次项相同、二次项绝对可和得到。故 $\#\{n\le 2X:\Omega(n)\ge t\}\ll X L_X^3\,2^{-t}$。双合数表示的每端都在这一个尾集中，取 $t=\lceil(1/2+\delta)\log_2 X\rceil$。用有序对的总数上界不同目标数，平方即得所述估计。这只用加法映射的像不超过定义域，允许两端在固定 $N$ 上相关。比如 $N=2^{a+1}$ 取 $2^a+2^a$，确有远高于半高的双合数见证。

对 (1) 的下界，可取 $n=3^{t-1}P,\ 5\le P\le 3Y$ 为素数。对大 $Y$ 用素数定理，对有界 $Y\ge1$ 用 $3^t$。上界与尾界可同时证明。写 $n=3^{t-h}b,\ (b,6)=1,\ \Omega(b)=h,\ b\le Y3^h$。对 $1\le U\le X$，Rankin 界给

$$
 \sum_{\substack{b\le U\\(b,6)=1}}4^{\Omega(b)}
 \le U^\sigma\prod_{p\ge5}(1-4p^{-\sigma})^{-1}
 \ll U L_X^4 .
$$

此处 $U^\sigma\ll U$，Euler 积在 $p\ge5$ 上与 $\zeta(\sigma)^4$ 的比有一致上界。对 $h\ge s$ 取 $U=Y3^h$（$h\le t$），用 $4^{-h}$ 并求几何级数即得 (1)，$s=0$ 给总上界。特别地，除去相对 $O(L_X^5(3/4)^s)$ 的部分后，去掉全部 3 的幂只剩少于 $s$ 个素因子，$s=\lceil30\log L_X\rceil$ 已给 $o(1)$。∎

因此在 $t/\log\log X\to\infty$ 时，普通奇整数的精确层密度为 $3^{-t}\exp(O(\log\log X))$。在 $t\asymp\log X$ 才达到固定幂次稀疏。靠近固定倍数 $\log\log X$ 时，对数因子影响密度指数。式 (1) 的集中结论限于全部奇数。把样本筛成 $N-n$ 为素数、再把 3 换成随 $N$ 变化的 $\ell(N)$，需要新的逐目标输入。
