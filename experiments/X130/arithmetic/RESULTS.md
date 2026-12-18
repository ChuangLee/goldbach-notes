# X130 · 固定一个整数，换掉素数所在的空间

[推过] 给偶数 $N\ge4$，令 $r(N)$ 为正素数有序解数。问题是 $r(N)=0$ 到了别处究竟留下什么。下列三个操作分别会丢掉全部整数解、保留它们为固定点、迫使别的配对偏多。全程只假想这一个例外。

## 同一个量，两个极限

[推过] 让 $p,q$ 独立均匀取遍 $T$ 以内素数。对素数 $h$ 置
$$
M_z=\prod_{h\le z}h,\qquad D(T,z)=M_z\Pr(p+q\equiv N\pmod {M_z}).
$$
先放开 $T$，真素数在每个固定模的单位上趋于均匀。[等差数列素数定理，可取 BV 的固定模特例](https://people.math.ethz.ch/~kowalski/fouvry-iwaniec-on-a-theorem.pdf#page=1) 与中国剩余定理给出
$$
\lim_{z\to\infty}\lim_{T\to\infty}D(T,z)
=\mathfrak S(N)=\prod_h\frac{h(h-2+1_{h\mid N})}{(h-1)^2}>0 .
$$
反序时，一旦 $M_z>\max(2T,N)$，同余就是等式。对固定的 $T\ge N$，$D(T,z)=M_zr(N)/\pi(T)^2$。故反序极限在坏点为 0，在好点为 $+\infty$。即使每个整数都可表，两种顺序仍不交换。

[推过] 这也解释了为什么即使解在所有模数上彼此相容也还不够。由 [Demangos–Longhi 定理 3.2、注 3.3](https://arxiv.org/pdf/2009.04229#page=12)，正素数在 $\widehat{\mathbb Z}$ 中的闭包为 $\mathbb P\sqcup U$，$U=\widehat{\mathbb Z}^{\times}$。每个正素数由模自身隔离，极限概率却全在 $U$。对每个素数 $h$ 分别避开 $0,N\bmod h$ 选取 $x_h\in\mathbb Z_h$，便有 $x,N-x\in U$。这些解无一是整数素数解，因 $U\cap\mathbb Z=\{\pm1\}$。先取正素对中和为 $N$ 的纤维再闭包，则只有原来的有限集。参看 [R63 的顺序对照](../../R63/order.md)。

## 扩张后无固定点，仍可有很多解

[数值] 在 $\mathbb F_3[T]$ 取两个首一不可约二次式，数有序解。用 [Pollack 的同次问题，定理 1.2](https://pollack.uga.edu/gcremarks-ijnt.pdf#page=3) 中 $\alpha=\beta=1$ 的约定。

| 目标 | 原域 | 扩至 27 个元素 | 扩至 9 个元素 |
|---|---:|---:|---:|
| $2T^2$ | 0 | 52 个三元轨道，无固定点 | 10 个二元轨道，无固定点 |
| $2T^2+1$ | 2 | 58 个三元轨道，2 个固定点 | 9 个二元轨道，无固定点 |

[推过] 扩张次数为素数 $\ell$，让 Frobenius 逐系数作用。原域的 $n$ 次不可约式在扩域分为 $\gcd(\ell,n)$ 块，见 [Lidl–Niederreiter 定理 3.46、推论 3.47](https://djvu.online/file/2xcgvSoQJrUVr)。当 $\ell\nmid n$，固定点精确对应原解，故新旧解数模 $\ell$ 相同。当 $\ell\mid n$，旧解的两项都可约，固定点消失，连有解的目标也会如此。

[推过] 对整数也能直接造作用。在 $\mathbb Z[T_1,\ldots,T_\ell]$ 取
$$
A=b+\sum a_iT_i,\qquad 2\le b\le N-2,\quad |a_i|\le H,\quad\sum a_i=0.
$$
计 $A,N-A$ 均为不可约元的解，记 $L_{\ell,H}(N)$。当 $a\ne0$，一次式只能有常因子，故只需 $\gcd(a_1,\ldots,a_\ell,b(N-b))=1$。对每个 $b$ 都能取 $a=(1,-1,0,\ldots)$，$H\ge1$ 即可。循环置换变量时，固定点必须各坐标相等，因而全零，恰为整数解。由轨道分解，
$$
L_{\ell,H}(N)=r(N)+\ell K_{\ell,H}(N).
$$
所以单个坏点会使**每种**这样的扩张只有自由轨道。所有非零向量的总贡献本来就是轨道大小的倍数，单算它们得不到固定点。这里取环内不可约，[Pollack 定理 1](https://citeseerx.ist.psu.edu/document?doi=390f1460a4ca4947d86b590a047e67b9ec90a5d4&repid=rep1&type=pdf#page=1) 处理的是目标次数至少为一的情形。

[数值] $N=10,\ell=3,H=1$ 共 45 个解，3 个固定点。删掉零和条件后出现 17 个固定点。换 $N=38,\ell=5,H=2$，12403 个解中 3 个固定点。把整条轨道填成一个单纯形也会多出固定点，例如取 $N=10,b=4,a=(1,-1,0)$ 的轨道，重心给出 $4+6$。

[灵感] 反过来问能否找到一条来自算术的相容规则，使解构成有限单纯复形，既禁止所有完整的自由轨道成为面，又能独立算出欧拉示性数模 $\ell$ 非零。前者保证固定点只能来自原解，后者会迫出固定点。[Björner–Matoušek–Ziegler 引理 4.4、定理 4.5 后的 Floyd 同余](https://arxiv.org/pdf/1409.7890#page=41) 已给出拓扑步骤。上面的一次式计数没有给出这种独立计算。

## 留在真素数里，缺席可以迫出过量

[推过] 仍用第一节的 $\mathfrak S(N)$。设 $z=N^{1/10}$、$B(N)=\mathfrak S(N)N/(6\log^2 N)$。令 $C(N)$ 计 $N/3<p<N/2$ 内的素数，要求 $m=N-p$ 是最小素因子至少为 $z$ 的**合数**。则
$$
r(N)=0\quad\Longrightarrow\quad C(N)/B(N)\ge 5\log3-o(1),
\qquad
\frac{\sum_{X<N\le2X,\ 2\mid N}C(N)}{\sum_{X<N\le2X,\ 2\mid N} B(N)}
\longrightarrow 10\omega(10)-1\le5<5\log3 .
$$
右式是无条件的、按 $B$ 加权的跨偶数均值。$\omega$ 为 Buchstab 函数。没有用某个固定斜率上的素对猜想。

1. 先计全部粗数。对 $m=N-p$，素模 $h$ 的筛密度在 $h\mid N$ 时为零，其他为 $1/(h-1)$。区间内 $p$ 不整除 $N$。[BV 式 (1)](https://people.math.ethz.ch/~kowalski/fouvry-iwaniec-on-a-theorem.pdf#page=1) 对两端相减给分布级 $2/5$。相对通常的 Mertens 乘积，各局部比恰是 $\mathfrak S(N)$ 的因子，截尾相对误差为 $o(1)$，因大于等于 $z$ 的 $N$ 的不同素因子至多十个。去掉 $h\mid N$ 的筛因子也符合一维筛的单边维数条件。[Matomäki–Zuniga-Alterman 定义 2.4、式 (2.5)、引理 2.5](https://doi.org/10.1017/S0305004125000258) 取 $s=4$，下界系数为 $10e^{-\gamma}f(4)=5\log3$。若 $N$ 坏，全部粗数都落入 $C$。
2. 反过来先数粗合数 $m$，再数 $m/2<p<m$。在 $X<p+m\le2X$ 内，以 $X^{1/10}$ 与 $(2X)^{1/10}$ 夹住阈值。由同文引理 2.3 取 $J=2$，任一固定比例子区间内粗合数密度为 $(10\omega(10)-1+o(1))/\log X$。两数自动为奇，素数定理和区域面积 $\int_X^{2X}t\,dt/6=X^2/4$ 即给分子主项。分母用偶数上 $\mathfrak S$ 的均值 2。将奇素数的校正因子 $1+1_{h\mid N}/(h-2)$ 展开，均值乘积 $\prod_{h>2}(1+1/(h(h-2)))$ 绝对收敛，与常因子逐项抵消。由 $2\le u\le3$ 上 $\omega(u)=(1+\log(u-1))/u\le0.6$ 及 $(u\omega(u))'=\omega(u-1)$ 延续此上界。

[推过] 唯一剥去 $m$ 的最大素因子 $q$，余下 $d=m/q\ge z$，便得到同截距、跨斜率的真素对 $p+dq=N$，其中 $P^-(d)\ge z$，$q\ge P^+(d)$。这些配对的普通和 $p+q<N$。改写成斜率本身只是双射。筛下界与横向均值的分离才是受迫异常。所有配对仍共享 $N$ 的筛后总数，不能把各斜率当作互相独立的异常，更未推出任一个较小和的总表示数偏多。与 [X109 的合数总量](../../X109/RESULTS.md) 及上述筛文 (3.8)–(3.9) 同源。

## 对主路回拉反例的复核

[推过] 固定 $0\le k<l$、两个相应位宽的非负偶余数 $u,v$ 和有限距离 $H$。令 $r=1$，$v=0$ 时取 $s=2^l-1$，否则取 $s=v-1$，记 $r+s=v+c2^l$。对每个 $|a|\le H$ 与 $0\le j<2^k$ 取不同奇素数 $h>|r-2^{l-k}(2^ka+j)|$，在模 $h$ 下令 $2^k(X+a)+j=0$。新数 $2^l X+r$ 的剩余是上式绝对值内的非零奇数，故与 $h$ 互素。对 $Y,s$ 同作。另固定 $X,Y$ 各自的奇偶性使 $X+Y+c$ 为偶数。这不妨碍两个新的奇数取素，且覆盖 $k=0$ 的情形。CRT 给出两个固定的等差类，其上新数分别为与模互素的等差列。$X,Y$ 充分大时所有指定旧数都合。

[推过] 还能保证**两个目标都有解**。在 $[T,2T]$ 内各有 $\gg T/\log T$ 个 $X,Y$ 使新数为素，故 $t=X+Y+c$ 至少有 $\gg T/\log^2T$ 个不同取值，每个重数至多 $T+1$。由 [Montgomery–Vaughan，见 Bhowmik–Grimmelt 定理 5.1](https://arxiv.org/pdf/2607.27282#page=17)，旧目标 $u+2^k t$ 无解的至多 $O(T^{1-\delta})$ 个。留下任意大的 $t$，给定新解的两段高位附近均无旧解端点。这里先给定半径，允许它决定模数。结论针对该新解的有界位移回拉。另见 [Chirre–Hagen 定理 1](https://link.springer.com/article/10.1007/s40993-026-00767-6)，RH 下限制整段坏点长度，未给两条表示之间的对应关系。

[复现](replay.py) 运行 `python3 -B experiments/X130/arithmetic/replay.py`。输出应与 [原件](replay.json) 一致。有限域枚举三种域和原域全部九个目标，编码见程序。数论不等式及回拉按上文手推。[出处和误命中](sources.jsonl)。
