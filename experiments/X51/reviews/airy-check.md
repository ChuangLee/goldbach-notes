# [B] X51 · 在整数点非负的 Poisson 零项估计

独立评审。题面给出 Bessel 反向和光滑截断的方向，以下正向构造独立得到。主证明只用生成函数、正交性和实变量积分。没有以另一份 Airy 稿为输入。相邻前例和检索边界在 [查新卡](airy-check-prior.json)。

## 1　结论

[推过] 设 $\lambda\to\infty$，$w_j=\lambda^j/j!$，$J=\infty$ 或 $\lceil\lambda^2\rceil$。任取实表 $0\le x_j\le w_j$，已知精确的 $\sum_{j=0}^J j^r x_j$，$r=0,\ldots,k$，共 $k+1$ 个数。记 $W_{k,J}$ 为两张同读数表的 $x_0$ 之差绝对值的上确界。最坏绝对误差最小为 $W_{k,J}/2$，因为在每组读数的可行区间上可取中点。则

$$
 W_{k,J}=o(1)
 \quad\Longleftrightarrow\quad
 \frac{k-2\lambda}{\lambda^{1/3}}\longrightarrow+\infty .
$$

正向只需一个 $q(0)=1$ 且在所有非负整数上 $q(j)\ge0$ 的实多项式，次数至多 $k$。由给定矩可算 $Z=\sum_j q(j)x_j$，从而
$$
 \max(0,Z-R)\le x_0\le\min(1,Z),\qquad
 R=\sum_{j=1}^\infty w_j q(j).
$$
取这个区间中点即可。有有限上限时可直接改用 $R_J$。这里非负指对每枚地址的权值。把 $Z$ 写成各个已知矩的线性组合后，组合系数允许有负号。

该估计在临界带有精确极限。令 $K=2\lfloor k/2\rfloor$，$\Delta=K-2\lambda$，当 $\Delta/\lambda^{1/3}\to s\in[0,\infty)$ 时，下面构造给出
$$
 R\longrightarrow e^{-2s^{3/2}/3}.
$$
这是所给估计的尾价。并未把它等同于临界带上的最优误差。若 $\lambda^{1/3}\ll\Delta=O(\lambda)$ 且 $\Delta/\lambda^{1/3}\to\infty$，则最优表宽和本构造有相同的对数主项，见第 5 节。

## 2　先消一段连续整数，再解一个平方问题

取任意非负整数 $m$ 和非负偶数 $\ell$，$2m+\ell\le k$。按 [DLMF (18.23.5)](https://dlmf.nist.gov/18.23.E5) 的归一，

$$
 C_m(t)=\sum_{i=0}^{m}\binom mi\frac{(-1)^i(t)_{\underline i}}{\lambda^i},
 \qquad
 \sum_{m\ge0}C_m(t)\frac{u^m}{m!}=e^u(1-u/\lambda)^t.
$$

于是 $\sum_t w_t C_m(t)v^t=e^{\lambda v}(1-v)^m$，所有 $t$ 求和从 0 起。对 $v$ 在 1 处取导可知 $C_m$ 正交于次数小于 $m$ 的多项式。$C_m(-\ell-1)$ 每项为正。取

$$
 \boxed{\ q(j)=\binom{j-1}{\ell}
        \left(\frac{C_m(j-\ell-1)}{C_m(-\ell-1)}\right)^2 \ }.\tag{1}
$$

用广义二项式，$q(0)=1$，$1\le j\le\ell$ 时为零，$j>\ell$ 时非负。偶数条件不可漏，否则 $q(0)=-1$。平移 $j=t+\ell+1$ 给出

$$
 w_{t+\ell+1}\binom{t+\ell}{\ell}
   =\frac{\lambda^{\ell+1}}{\ell!}\frac{w_t}{t+\ell+1}.
$$

若在 (1) 中将归一后的 $C_m$ 换成任何 $\deg P\le m$、$P(-\ell-1)=1$ 的平方因子，则差 $P-C_m/C_m(-\ell-1)$ 可被 $t+\ell+1$ 整除。展开平方，交叉项由正交性消去，剩下严格正的差平方代价，除非二者相同。因此 (1) 在这个固定前缀、单平方因子族内唯一最优。对 $J=\infty$ 证明，有限截断只继承上界。

把平方中的一个因子换成 1，差项同样消去。对 $1/(t+\ell+1)$ 用 $\int_0^1 v^{t+\ell}\,dv$，再用生成函数。另一方面，将 $(1+v)^m$ 展开积分得

$$
 D=\int_0^\infty v^\ell e^{-\lambda v}(1+v)^m\,dv
   =\frac{\ell!}{\lambda^{\ell+1}}C_m(-\ell-1).
$$

故有精确正项公式

$$
 \boxed{\ R=
 \frac{\int_0^1 v^\ell e^{\lambda v}(1-v)^m\,dv}
      {\int_0^\infty v^\ell e^{-\lambda v}(1+v)^m\,dv}\ } .\tag{2}
$$

## 3　Padé 等式和整数证书

令
$$
 P_{a,b}(z)=\frac1{(a+b)!}\sum_{i=0}^a\binom ai (a+b-i)!\,z^i .
$$
这是指数函数 $[a/b]$ Padé 的分子，分母为 $P_{b,a}(-z)$，见 [Canad. J. Math. 47 (1995)，式 (1.2)](https://www.math.vanderbilt.edu/saffeb/texts/144.pdf#page=1)。把 (2) 分子加上分母，利用偶数 $\ell$ 将积分合并为 $\int_{-\infty}^1 v^\ell e^{\lambda v}(1-v)^m\,dv$。令 $t=1-v$，展开 $(1-t)^\ell$，与分母各乘 $\lambda^{m+\ell+1}/(m+\ell)!$，得到

$$
 1+R=e^\lambda P_{\ell,m}(-\lambda)/P_{m,\ell}(\lambda).\tag{3}
$$

即使两个 Padé 下标不同，此等式也逐值成立。$R$ 是指数函数除以对应有理逼近再减 1 的值。无需用浮点做大数相消。

[数值] [程序](airy-check.py) 仅用整数和有理数，[原始证书](airy-check.json) 可用 `python3 -B experiments/X51/reviews/airy-check.py` 重建。另例 `python3 -B experiments/X51/reviews/airy-check.py 19/2 27 --coeff --finite 91`。结果含 $Z$ 在 $\binom ji$ 矩上的整数分子序列与公分母，以及精确有限尾价。对于 $\lambda=a/b$，公分母可取 $[a^m C_m(-\ell-1)]^2$。程序按次数和按格点分别用两种递推核算，在测试例用
$\sum_j w_j\binom ji=e^\lambda\lambda^i/i!$ 独立复核 (3)。

无穷尾价按 (3) 记成一个精确的指数表达式，再用有理数包围。$e^\lambda$ 的第 $n$ 阶 Taylor 下和记 $v/d$，其中 $d=b^n n!$。当 $(n+2)b>a$ 时，尾不超过
$$
 \frac1d\frac{a^{n+1}(n+2)}{(n+1)((n+2)b-a)}.
$$
这是从首个遗漏项起的几何级数。程序验证两端在尾价上的相对差不超过指定值，再向外取整。输出 `interval` 乘 $10$ 的 `factor10` 次方即有理包围。另对小例直接以 (2) 分子正项级数
$$
 \sum_{i\ge0}\frac{\lambda^i}{i!}\frac{(\ell+i)!\,m!}{(\ell+i+m+1)!}
$$
交叉核对。$J<\infty$ 时在给定有理 $\lambda$ 下，$R_J$ 是精确分数。$J=\infty$ 时所给十进区间没有浮点舍入假设。

## 4　两鞍点相消

取 $m=\min(\lceil\lambda\rceil,K/2)$，$\ell=K-2m$。当 $\Delta=K-2\lambda\to\infty$ 时定义
$$
 \eta=\operatorname{arcosh}(K/(2\lambda)),\quad
 I(K)=K\eta-2\lambda\sinh\eta .
$$
则即使 $\Delta/\lambda$ 无上界，也有
$$
 \boxed{\ R=(1+o(1))\,\exp[-I(K)-3\eta/2]\ } .\tag{4}
$$

证明如下。先把 $(\ell,m)$ 替为实数 $(\Delta,\lambda)$。分子和分母的对数被积函数依次为
$$
 F_+(t)=\Delta\log t+\lambda t+\lambda\log(1-t),\qquad
 F_-(t)=\Delta\log t-\lambda t+\lambda\log(1+t).
$$
驻点依次为 $a_+=1-e^{-\eta}$ 和 $a_-=e^\eta-1$。它们满足 $a_+a_-=\Delta/\lambda$，$a_+/a_-=e^{-\eta}$。直接代入得
$$
 F_+(a_+)-F_-(a_-)=-I(K),\quad
 h_\pm=-F_\pm''(a_\pm)=\lambda(e^{\pm\eta}+e^{\pm2\eta}).
$$
实际 $m=\lambda+d$，$0\le d<1$。两式各添 $d\log((1\mp t)/t^2)$，在两个驻点的值相同，故相消。

为核对鞍点逼近的一致性，令 $t=a_\pm+y/\sqrt{h_\pm}$。有 $a_\pm\sqrt{h_\pm}\ge\sqrt{\Delta}$，$(1\mp a_\pm)\sqrt{h_\pm}\ge\sqrt\lambda$。故任意固定有界 $y$ 区间最终都在积分域内。展开两个对数，原函数相对中心的变化为 $-y^2/2+O(|y|^3(\Delta^{-1/2}+\lambda^{-1/2}))$，附加项变化在紧集上为 $o(1)$。实际对数函数在整个域上凹。在 $y=0,\pm2$ 的收敛给出统一的两侧指数尾界，例如 $|y|\ge2$ 时可用 $\exp(-|y|/2)$。故两积分各自除以中心值再乘 $\sqrt{h_\pm}$ 后都趋于 $\sqrt{2\pi}$。曲率比平方根为 $e^{-3\eta/2}$，即 (4)。

因为 $I(K)=\int_0^\Delta \operatorname{arcosh}(1+v/(2\lambda))\,dv$，当 $\Delta=o(\lambda)$ 时
$$
 I(K)=\frac{2\Delta^{3/2}}{3\sqrt\lambda}(1+O(\Delta/\lambda)).
$$
所以 $\Delta/\lambda^{1/3}\to\infty$ 时 $R=o(1)$，临界带上正的 $s$ 给第 1 节极限。$s=0$ 且 $\Delta\to\infty$ 同样由 (4) 得出。若 $\Delta$ 有界并且 $\ell>0$ 有界，对固定 $\ell$ 子列在 (2) 取 $t=y/\sqrt\lambda$，两边同趋 $y^\ell e^{-y^2/2}$ 的积分，公共尺度约去。大 $y$ 仍由对数凹性给指数尾。若 $\ell=0$，则 $1+R=e^\lambda/\sum_{i=0}^m\lambda^i/i!$，在 $m-\lambda=o(\sqrt\lambda)$ 时由 Poisson 中心极限定理得 $R\to1$。

| $\lambda$ | $s=0$ | $s=1$ | $s=2$ | $s=4$ |
|---:|---:|---:|---:|---:|
| 8 | .687629 | .225662 | .051822 | .001243 |
| 64 | .875543 | .345903 | .088677 | .002349 |
| 512 | .954075 | .423450 | .116150 | .003340 |
| 4096 | .983515 | .466862 | .132819 | .004009 |
| 极限 | 1 | .513417 | .151735 | .004828 |

表中 $\ell=s\lambda^{1/3}$，$m=\lambda$。这里的价格没有乘任何模型外容量因子。

## 5　反向复核及同指数

[推过] 这里直接给出一条不依赖 Airy 函数渐近式的反向论证。记 $U(z)=e^{\lambda(z-z^{-1})}=\sum_{n\in\mathbb Z}J_n z^n$，其中 $J_n=J_n(2\lambda)$。对任意次数至多 $k$ 的 $p$，
$$
 \sum_{j\ge0}(-1)^jw_jp(j)z^j=e^{-\lambda z}P(z),
 \qquad \deg P\le k
$$
由下降阶乘基直接得到。乘 $U$ 后为 $e^{-\lambda/z}P(z)$，所有次数 $n>k$ 的系数为零。故 $(-1)^jw_jJ_{n-j}$ 是消去前 $k$ 阶矩的方向。

单项只能直接得到 $|J_n|$。改取 $r>k$ 和整数 $b\ge1$，置
$$
 c_j=\sum_{\nu=-(b-1)}^{b-1}(1-|\nu|/b)J_{r+b-1+\nu-j}.
$$
这是在圆周上以非负 Fejér 核 $b^{-1}|\sum_{h=0}^{b-1} e^{ih\theta}|^2$ 平均模为 1 的函数，故每个 $|c_j|\le1$。取 $z_j=(-1)^jw_j c_j$。它的正部与负部绝对值给出两张可行表，所有已知矩一致，零项差为 $|c_0|$。

**鞍点下界。** 对整数 $n>2\lambda$，设 $\eta_n=\operatorname{arcosh}(n/(2\lambda))$，$H_n=2\lambda\sinh\eta_n$，$I(n)=n\eta_n-H_n$。在半径 $e^{\eta_n}$ 取 Laurent 系数，得
$$
 J_n=\frac{e^{-I(n)}}{2\pi}\int_{-\pi}^{\pi}
 e^{-H_n(1-\cos\theta)}\cos(n(\sin\theta-\theta))\,d\theta .
$$
当 $H_n\ge1$，不含余弦相位的积分在 $|\theta|\le H_n^{-1/2}$ 上至少为 $2e^{-1/2}/\sqrt{H_n}$。相位带来的总损失至多
$$
 \frac{n^2}{72}\int_{\mathbb R}\theta^6
                 e^{-2H_n\theta^2/\pi^2}\,d\theta
 \ll n^2 H_n^{-7/2}.
$$
所以 $n^2/H_n^3$ 低于一个绝对正阈值时，$J_n\gg e^{-I(n)}/\sqrt{H_n}>0$。

若沿某子列 $k\le2\lambda+C\lambda^{1/3}$，取充分大的固定 $B>C+1$，$r=\lceil2\lambda+B\lambda^{1/3}\rceil$，$b=\lfloor\lambda^{1/3}\rfloor$。整个频带中 $H_n\asymp_B\lambda^{2/3}$，$n^2/H_n^3\ll B^{-3/2}$，$I(n)=O_B(1)$。三角权总和为 $b$，故 $c_0\gg_B1$。任意精确读数的恢复误差都不可能一致趋零。

若 $s=(k-2\lambda)/\lambda^{1/3}\to\infty$ 且 $k=O(\lambda)$，取 $r=k+1$，$b=\max(1,\lfloor1/\eta_r\rfloor)$。频带上 $H_n\asymp H_r$，$I(n)=I(r)+O(1)$。事实上 $I'=\eta$，$\eta'=1/H$，且 $b^2/H_r=O(1)$，$n^2/H_n^3=o(1)$。因此
$$
 W_{k,\infty}\gg\frac{b}{\sqrt{H_r}}e^{-I(r)}
 \gg s^{-3/4} e^{-I(K)}.
$$
常数可依赖于 $k/\lambda$ 的固定上界。结合 (4)，得
$$
 \log W_{k,J}=-I(K)+O(1+\log s).
$$
这同时控制了任意恢复器和要求整数点非负的线性上界的对数主项。

**有限截止。** 上面的反向构造原在全轴。设 $k\le C\lambda$，$J=\lceil\lambda^2\rceil$。对 $j>J$，在 $0,\ldots,k$ 上的 Lagrange 多项式满足
$$
 \frac{|L_i(j)|}{w_i}\le\frac{j^k}{\lambda^i(k-i)!}\le j^k .
$$
丢弃 $z_j$ 后给第 $i$ 个系数加 $\sum_{j>J}z_j L_i(j)$。矩完全恢复，每格相对于其上限的增量不超过 $\epsilon=\sum_{j>J} w_j j^k=\exp(-\Omega(\lambda^2\log\lambda))$ 的上界。用 $j!\ge(j/e)^j$ 并检查相邻比即可。所有项除以 $1+\epsilon$ 后恢复可行性，零项绝对差至少 $(|c_0|-\epsilon)/(1+\epsilon)$。临界和同指数下界均保留。正向只需丢去非负尾。若 $k\ge J$，本来已能完全插值。所有陈述假定实数精确矩，未把噪声和组合系数相消的成本算入问数。

## 6　对比要求实半轴上非负的权

[推过] 同样要求 $q(0)=1$，但要求所有实数 $t\ge0$ 上 $q(t)\ge0$。此时无穷 Poisson 总成本的最小值恰为
$$
 \min\sum_{j\ge0}w_j q(j)
    =\Pr\{\operatorname{Pois}(\lambda)\le\lfloor k/2\rfloor\}^{-1}.
$$
证明是将 $q(u^2)$ 写成两个实多项式的平方和，再分离奇偶部分。这样 $q(t)$ 是若干个次数至多 $\lfloor k/2\rfloor$ 的平方因子之平方和，加上 $t$ 乘其他平方和。对每个平方因子用 0 点的 Christoffel 不等式。由两份 Charlier 生成函数相乘再对 $w$ 求和，
$\sum_j w_j C_r(j)C_s(j)=1_{r=s}e^\lambda r!/\lambda^r$。
因 $C_r(0)=1$，对次数至多 $m$ 的多项式作 Cauchy 即给分母 $e^{-\lambda}\sum_{r\le m}\lambda^r/r!$，等号由相应再生核在 0 处归一后平方取得，也即 (1) 取 $\ell=0$。有限截断在 $k=O(\lambda)$ 时由第 5 节的 Lagrange 界损失至多 $1+\epsilon$ 的总成本因子。因此实半轴非负的尾价趋零需要且只需 $(k-2\lambda)/\sqrt\lambda\to\infty$。

例如 $k=2\lfloor\lambda\rfloor+\lfloor\lambda^{2/5}\rfloor$，整数点构造的尾价趋零，实半轴非负的最小尾价趋于 1。在整数点非负、在实半轴非负、幂矩的组合系数非负是三个不同条件。末种若以 $q(0)=1$ 归一，则 $q(j)\ge1$，无法达到目标。

[取舍] 改变的关键条件是输入只落在整数点。先用连续整数上的零点，再做一次正交投影，能使正权与有号估计共享同一临界尺度。若实际应用只有带误差的矩，应另报 $\sum_i|\Delta^i q(0)|\,\epsilon_i$。这里 $\epsilon_i$ 是对应二项矩的误差界。前缀消零和 Padé 公式均不保证这一项小。
