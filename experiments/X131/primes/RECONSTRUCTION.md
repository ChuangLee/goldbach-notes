# X131 · 模 n 能否认出 n 本身是不是生成元

[B] 接[同余密度配平](NORMALIZATION.md)与[整体密度判据](RIGIDITY.md)。两张正有理数的乘法整基可以在任意预先指定的有限组模数上精确配平生成整数的剩余类密度，同时在一个更远的加法目标上作出不同回答。漏掉的那一行究竟要求哪些同余数据已经不同？

[推过] 设 $C\subseteq\{2,3,\ldots\}$ 乘法独立，所生成的正整数 $M(C)$ 有自然密度 $\delta_C\ge0.9$。**每个 $n\ge2$，单独知道 $M(C)$ 在模 $n$ 各剩余类中的相对比例，就能决定 $n\in C$ 与否。** 甚至只需 $d\mid n$ 各个 $d$ 的倍数比例。对任意 $\delta_C>0$，所有模数合在一起仍唯一决定 $C$。

特别地，若两张密度均至少 0.9 的表对和 $N$ 的有无给出不同答案，则至少在一枚 $2\le n\le N-2$ 的模数上，生成整数的同余比例必有不同。若好表在 $N$ 有 $g$ 种无序表示，则至少要有 $g$ 个不同的这种模数，因为互异表示不能共端。对[主文单点操作](RESULTS.md)前后的两张表，若两者密度均至少为 0.9，一切被翻倍的较大端都给出这样的模数。

## 1　从同余比例直接计算

令 $m$ 在 $M(C)\cap[1,x]$ 中等概率取值，再令 $x\to\infty$。记 $\mathbf G_n$ 为 $\gcd(m,n)$ 的极限分布，写进以 $[t]$ 为基、$t\mid n$ 的实代数，乘法为
$$
 [t][u]=[\gcd(tu,n)] .
$$
知道每个 $d\mid n$ 的倍数比例就能以有限容斥求出这个分布。写 $\mathbf I=[1]$。计算
$$
 \mathbf L_n=\int_0^1(\mathbf G_n-\mathbf I)
     \bigl(\mathbf I+u(\mathbf G_n-\mathbf I)\bigr)^{-1}\,du,
 \qquad \lambda_n=(\mathbf L_n)_n .
$$
下标 $n$ 表示取 $[n]$ 坐标。结果有统一分隔
$$
 \begin{aligned}
 n\in C &\quad\Longrightarrow\quad n\lambda_n\ge1,\\
 n\notin C &\quad\Longrightarrow\quad
 n\lambda_n\le 4\log 2-2-2\log\delta_C<0.984
                  \qquad(\delta_C\ge0.9).
 \end{aligned}                                                    \tag{1}
$$
0.9 只是一条方便的充分条件。

### 该实对数为何存在

暂只需 $\delta_C>0$。在生成元分解中，任意有限组的指数 $\nu_c$ 有独立几何极限分布。事实上，对固定的非负整数 $e_c$，
$$
 \Pr(\nu_c\ge e_c\ \text{对所选各枚同时成立})
 =\frac{M(C;x/\prod_c c^{e_c})}{M(C;x)}\ \longrightarrow\ \prod_c c^{-e_c}.
$$
同[整体密度文](RIGIDITY.md)式 (1)，与 $n$ 有公因子的生成元倒数和收敛，仅有限枚可能为真素，其他合数的总倒数和有限。尾项可由 $x\sum_{c>Y,\ \gcd(c,n)>1}1/c$ 控制。故极限存在，且以 $T(b)=\gcd(b,n)$ 记，
$$
 \mathbf G_n
 =\prod_{c\in C,\ T(c)>1}\frac{(1-1/c)\mathbf I}{\mathbf I-[T(c)]/c}
 =\exp(\mathbf X),\qquad
 \mathbf X=\sum_{c\in C,\ T(c)>1}\sum_{k\ge1}
    \frac{[T(c^k)]-\mathbf I}{k c^k}.
$$
各项都在系数绝对值之和的范数中收敛。

按约数从小到大排序，乘以任意代数元素的矩阵都是实三角矩阵。乘以 $\exp(t\mathbf X)$ 的矩阵对角元全正，$0\le t\le1$。因此从 $\mathbf I$ 到 $\exp(t\mathbf X)$ 的线段每点都可逆。将积分公式中的 $\mathbf G_n$ 暂换成 $\mathbf E_t=\exp(t\mathbf X)$，对 $t$ 求导，在交换代数中得到
$$
 \mathbf E_t'\int_0^1(\mathbf I+u(\mathbf E_t-\mathbf I))^{-2}\,du
 =\mathbf E_t'\mathbf E_t^{-1}=\mathbf X.
$$
中间用到 $u(\mathbf I+u(\mathbf E_t-\mathbf I))^{-1}$ 的导数。$t=0$ 时结果为零，故 $\mathbf L_n=\mathbf X$。特别有
$$
 \lambda_n=\sum_{c\in C,\ k\ge1,\ n\mid c^k}\frac1{k c^k}.          \tag{2}
$$

## 2　所有额外因子中至多一枚可以不付缺素代价

令 $Q=\mathbb P\setminus C$。由[整体密度文第一节](RIGIDITY.md)的有限子集上界，
$$
 \sum_{q\in Q}\frac1{2q-1}\le -\log\delta_C.                        \tag{3}
$$
对 (2) 中能作出贡献的每枚 $c$，取 $k_c$ 为满足 $n\mid c^{k_c}$ 的最小正整数，再令 $h_c=c^{k_c}/n$。

[推过] 任取有限批这样的 $c$，除至多一枚外，均可配上**互异**的 $q_c\in Q$，满足 $q_c\mid h_c$。

证明。把普通素因子指数向量投影到 $Q$ 的行，记为 $v_Q$。所有合数生成元的列在投影后仍线性无关，否则可用保留着的真素消掉其余行。先看这批全是合数的情况。
$$
 v_Q(h_c)=k_c v_Q(c)-v_Q(n).
$$
右边同时减去一列公共向量，秩至多降 1。若批中有一枚真素 $p$，则 $n$ 是 $p$ 的幂，真素最多这一枚，且 $v_Q(n)=0$。这时合数列的秩完全保留。两种情况下都从满秩子式的一个非零展开项取得所需匹配。证毕。

匹配上的 $c$ 满足 $q_c\mid c$，且 $q_c\notin C$，故 $c\ge2q_c$。它在 $n\lambda_n$ 中的贡献至多
$$
 \frac1{h_c}\sum_{j\ge0}\frac{c^{-j}}{k_c+j}
 \le \frac1{q_c}\frac c{c-1}\le \frac2{2q_c-1}.
$$
若 $n\notin C$，未匹配的一枚在 $k_c=1$ 时 $h_c\ge2,\ c\ge4$，贡献至多 $2/3$。若 $k_c\ge2$，则贡献至多
$$
 \sum_{j\ge0}\frac{2^{-j}}{2+j}=4\log 2-2 .
$$
后一个界在 $c=2,n=4$ 达到。用 (3) 对任意有限批求和得到 (1) 的上界。若 $n\in C$，仅 $c=n,k=1$ 已给下界 1。

## 3　密度很小时的两件事

**所有模数仍可恢复。** 取 $P_Y=\prod_{p\le Y}p$，只要 $\delta_C>0$，对任意 $n\ge2$ 有
$$
 n\lim_{Y\to\infty}\sum_{d\mid P_Y}\mu(d)\lambda_{nd}
 =\sum_{c\in C,\ k\ge1,\ c^k=n}\frac1k.
$$
在 (2) 中有限容斥，去掉所有使 $c^k/n$ 有不超过 $Y$ 的素因子的项，再用 $\lambda_n<\infty$ 控制尾和。右边最多一项，因同一整数的两种不同生成元幂违反独立性。右端等于 1 恰好判出 $n\in C$。

**单一模数会失手。** [推过] 两张表甚至可以都是正有理数的乘法整基，总密度相同、模 2 的每类密度完全相同，一张有 2，另一张没有。先选一个由大于 3 的真素组成的集合 $Q$，使
$$
 \sum_{q\in Q}-\log(1-1/(2q))=\log(5/3).
$$
因全体这些项趋于零且总和发散，按从小到大枚举素数，当前项不超过余量就取，必精确达到。$\sum_{q\in Q}1/q<\infty$。第一张表去掉 2 换成 6，保留 3，将每个 $q\in Q$ 换成 $2q$。可以先恢复 $2=6/3$，再恢复各 $q$。对偶生成元作乘积，得到奇数比例 $(1-1/6)\cdot3/5=1/2$。其总密度为 $\delta=\prod_{q\in Q}(1-1/q)>0$。

第二张表保留 2、3，另选素数集 $U\subset\mathbb P\cap(3,\infty)$，把 $q\in U$ 换成 $3q$。以同样的贪心使
$$
 \sum_{q\in U}\log\frac{1-1/(3q)}{1-1/q}=-\log\delta.
$$
总密度即为 $\delta$。仅 2 是偶生成元，奇数比例仍为 $1/2$。这两张表说明，去掉整体密度的下界后，即使总密度和模 2 的全部主项都给足，也还分不出 2 的有无。

[灵感] 固定 $n$，使模 $n$ 的相对分布能判断第 $n$ 枚生成元的最低总密度是多少？另一个方向是只给小于 $N/2$ 的模数时，哪类漏和还能被同时隐藏。这里的前向构造允许 $F$ 任意预先固定，门槛依赖 $F$，没有给 $F$ 随 $N$ 增长时的最优范围。

## 有限重放

[数值] 运行 `python3 -B experiments/X131/primes/invert.py | cmp - experiments/X131/primes/invert.json`。把每张表的几何指数分布先折叠到约数代数，随后只给反读函数相对分布和约数乘法表，用双曲反正切的幂级数算实对数。另按式 (2) 直接计各生成元的贡献，两者在 5 张表、每张 259 个模数上相差均小于 $10^{-9}$，生成元有无及[坏模数](MODULI.md)逐项符合。表中包括把 23、29 换成 $23\cdot29$、$23^2\cdot29$，以及只删除 13 不补回的情形。见[程序](invert.py)和[机器原件](invert.json)。
