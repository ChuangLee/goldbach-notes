# 每个小素数只留一个余数，再进位一次

[推过] 给 $X\ge16$ 和偶数 $N$。给定互异奇数的子列 $P$，满足 $x=N-p\in(X/2,X]$。第一端 $p$ 可以是真素数，也可以是[交换试验](SWAPS.md)的合成输入。记
$$
 U=\lfloor\sqrt X\rfloor,\quad M=2^{\operatorname{bitlength} X},\qquad
 G=\#\{p\in P:N-p\text{ 为素数}\}.
$$
这里 $X$ 取整数。用单个目标类的计数
$$
 A_d=\#\{p\in P:p\equiv N\bmod d\},\qquad
 C=\sum_{d\le U}\mu(d)A_d=\sum_{p\in P} B(N-p),\qquad
 B(x)=\sum_{d\mid x,\ d\le U}\mu(d).
$$
令 $a_x$ 为 $x^3\bmod M$ 的居中代表，$-M/2\le a_x<M/2$。对每个奇素数 $\ell\le U$，取 $Q_\ell$ 为不超过 $X$ 的最大 $\ell$ 幂。另存
$$
 R_\ell=\left[\sum_{\substack{p\in P,\ x=N-p\\\ell^v\parallel x,\ v\ge1}}
 B(x)a_x(Q_\ell/\ell^v)^3(x/\ell^v)^{-3}\right]_{Q_\ell^3}.
$$
$[\,]_{q}$ 表示最小非负剩余。逆元模 $\ell^{3v}$ 就够。令
$$
 S=\sum_{\ell\le U,\ \ell\text{ 奇素数}}R_\ell/Q_\ell^3,\qquad
 K=\operatorname{nint} S.
$$
若 $16M |P| U<X^3$，则
$$
                 \boxed{G=\left[C-\sum_\ell R_\ell(Q_\ell^3)^{-1}+K\right]_M.}       \tag{1}
$$
该条件对一切充分大的 $X$ 自动成立。最后的逆元模 $M$。$K$ 可以把每一项各自向下截到 $1/(16M)$ 后求和取最近整数。

**证明。** 令 $Z=\sum_{p\in P}B(x)a_x/x^3$，$Z_c$ 为其中的合数项之和。$|B(x)|\le U$ 给出全体项绝对值之和至多 $4M|P|U/X^3<1/4$。若合数 $x$ 含有大于 $U$ 的素因子，则 $B(x)=0$，见[分母式](RESIDUE.md)第 1 节。其余合数的所有素因子都在上式求和范围内。

对每个 $\ell$，把 $Z_c$ 和 $S$ 同乘 $Q_\ell^3$ 后模 $Q_\ell^3$。两边有理数的分母均与 $\ell$ 互素，且都得到 $R_\ell$。所以 $Z_c-S$ 在这些素数处均无分母，因而是整数。$|Z_c|<1/4$ 决定 $Z_c=S-K$。总截断误差小于 $1/16$，不会影响 $K$。

模 $M$ 时所有分母均可逆，$a_x\equiv x^3$ 使 $Z\equiv C$，且每个素数项贡献恰为 1。因此 $G\equiv C-S+K$。最后 $G\le |P|\le X<M$，得 (1)。整段只用了逐项粗界。

**读数成本。** 每个余数 $O(\log X)$ 位，所有余数共 $O(\sqrt X)$ 位。收集 $R_\ell$ 时用到各行的 $B(x)$、局部幂次和余因子的逆元。这些是带地址的输入。总位数衡量汇总后的表，不能用来代替读过的原始信息量。[同目标交换](SWAPS.md)给出保留全部 $A_d$、改变 $G$ 的真素数子列。

[数值] [carry.py](carry.py) 的 observe 逐个模数收集输入，decode 只读 $X,C,(R_\ell,Q_\ell^3)_\ell$，trial 再查直接素性。[结果](carry.json)含原例、删尽真表示的对照和异窗迁移。$X=250000,N=390000$ 时 $C=920$，进位 $49$，去掉进位得 $2881$，完整读取得到 $2930$。$X=100000,N=158122$ 时 $C=-30$，得到 $446$。删掉所有真表示，$C=-476$，进位仍为 $28$，得到零。$X=65536$ 专查 $X$ 为二次幂时仍取 $M>X$。
