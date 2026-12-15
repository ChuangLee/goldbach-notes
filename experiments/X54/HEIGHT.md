# 逐项清分母的两个最优高度

[推过 · 待独立复核] 取 $U=\sqrt X,\ L=\log X$，以下下标 $d\le U$ 都取正奇整数。对奇数 $X/2<x\le X$，考虑同一组整数系数
$$
 C(x)=\sum_{d\mid x,\ d\le U}w_d,\qquad w_1\ne0,\qquad
 h(w)=\log\max_d |w_d|.
$$
要求每条选中的合数行都满足 $x\mid C(x)$。设 $H(X)$ 是选中全部奇合数时 $h$ 的最小值。另取 $3X/2\le N\le 33X/20$ 偶，只选中同窗内 $N-p$ 为合数的行，$p$ 必须是 $(X/2,X]$ 的真素数，系数可依 $N$ 选择。记此最小值为 $H_N(X)$。

令 $\alpha=(\sqrt{13/3}-1)/2$，即 $\alpha(1+\alpha)=5/6$。则
$$
 \boxed{\quad H(X)=(1+\alpha+o(1))\sqrt X,\qquad
 H_N(X)=(1+o(1))\sqrt X\quad\text{对几乎所有上述偶数}.\quad}       \tag{1}
$$
第二式的量词是对每个固定 $\delta>0$，误差超过 $\delta\sqrt X$ 的偶数有 $o(X)$ 个。两套上界构造都让 $w_1$ 的素因子不超过 $U$，故可直接代入 [RESIDUE.md](RESIDUE.md) 的分母读取。那里使用的统一 Möbius 权高度首常数为 $1+1/\sqrt3=1.577350\ldots$，此处最优统一常数为 $1.540832\ldots$。

若允许在原行用整数系数多项式 $w_d(p,N)$，逐项整除模 $x=N-p$ 时可直接换为 $w_d(N,N)$。因此 (1) 同样约束对角值的高度。换成有理函数、逐行自适应的系数，或只要求合数项的总和为整数，条件会改变。

## 1　统一上界

令 $D_*$ 含每枚不超过 $U$ 的奇素数一次。对 $\ell\le\alpha U$ 的奇素数，把指数补到 $\lfloor\log_\ell(X/3)\rfloor$。先取 $w_d=D_*\mu(d)$。由素数定理 $\log D_*=(1+\alpha+o(1))U$。

大素因子 $>U$ 存在的合数及小素数真幂原和为零。其余合数的每个素幂块不超过 $X/3$。唯一可能漏掉的素幂是 $\alpha U<\ell\le U/\sqrt3$ 的平方。因 $1/\alpha^2<5$，对应漏项只能是 $x=3\ell^2$，其原和为 $-D_*$。

对每枚这样的 $\ell$ 令 $Y=X/\ell$，置
$$
 m_\ell=\ell\operatorname{lcm}\{t\in(Y/2,Y]\text{ 奇}:t\ne3\ell\}.
$$
窗口内唯一的奇数 $\ell$ 倍数为 $3\ell$，故 $v_\ell(m_\ell)=1$。取 $0\le c_\ell<3\ell$ 使 $c_\ell m_\ell\equiv D_*\pmod{3\ell^2}$，因最大公因数整除 $3\ell\mid D_*$ 可解。只改 $w_\ell\gets w_\ell+c_\ell m_\ell$。每个改动在所有其他行上都是该行 $x$ 的倍数。

奇数 $t\in(Y/2,Y]$ 的素因子必在 $[3,Y/3]\cup(Y/2,Y]$，高次素幂对最小公倍数的对数贡献为 $O(\sqrt Y\log Y)$。于是
$$
 \log m_\ell\le(5/6+o(1))Y\le(1+\alpha+o(1))U.
$$
这给统一上界。整数构造及逐行复算见 [uniform.py](uniform.py)。

## 2　两种乘积共同钉住大素数

先用全部奇合数行，设 $h(w)\le2U$。设 $2\le d\ll U^{2/3}$ 为奇数。以区间 $(.78X/d,.80X/d)$ 中的每个素数 $u$ 作 $x=du$。这些 $u$ 均大于 $U$。于是全部 $u$ 都整除 $\sum_{e\mid d}w_e$。它们乘积的对数 $\gg X/d\gg U^{4/3}$，而此和绝对值至多 $d\,e^{2U}$，只可能为零。逐个真因子归纳即得
$$
                       w_d=\mu(d)w_1.                                \tag{2}
$$
式中上界 $d\le C U^{2/3}$ 可用任一固定常数 $C$。

固定任意充分小的 $\epsilon>0$。对每枚 $\epsilon U<r<(1-\epsilon)U$ 的素数，取 $t>U$，使 $.70X<rt<X$。可取成 $s=2,3$ 枚互异素数的乘积，各因子 $\asymp_\epsilon U^{1/s}$。具体地，将 $\rho=r/U$ 放在 $[\epsilon,1-\epsilon]$，在非空开区间 $(\max(1,.70/\rho),1/\rho)$ 内选一个实数。将它写成 $s$ 个不同正常数的积，稍微加宽为不交小区间，同时容许 $\rho$ 在一个小邻域内变化。紧性给有限套选择，素数定理给足够多的素数。

$t$ 的真因子均在 (2) 范围内，$r$ 乘任何非平凡因子均超过 $U$。因此
$$
 C(rt)=w_r+\sum_{\substack{d\mid t\\d<t}}\mu(d)w_1
       =w_r-(-1)^s w_1\equiv0\pmod r.
$$
对两种 $s$ 使用同一 $r$ 即得
$$
                   r\mid w_1,\qquad r\mid w_r.                       \tag{3}
$$

## 3　统一下界中的平方

设 $h(w)\le(1+\alpha)U$，否则已经得到所需下界。固定 $\delta>0$ 足够小。对每枚 $\delta U<\ell<(\alpha-\delta)U$ 的素数，证明 $w_\ell=-w_1$。令 $\rho=\ell/U$，$Y=X/\ell$。我们将给 $w_\ell+w_1$ 找足够多的不同素因子，使乘积超过 $2e^{(1+\alpha)U}$。

- 若 $\rho\le .30$，全部 $(Y/2,Y]$ 中的素数 $\pi$ 都大于 $U$，用 $x=\ell\pi$ 即得 $\pi\mid w_\ell+w_1$。它们的对数总和至少 $(5/3+o(1))U$。
- 若 $.30<\rho\le 1/3$，同一步至少给 $(1.5+o(1))U$。再对 $.4U<\pi<.5U$ 用 $x=5\ell\pi$。窗内条件成立，$w_5=-w_1$，故该行仅剩 $w_\ell+w_\pi$。由 (3) 又给出 $(.1+o(1))U$。
- 若 $1/3<\rho<\alpha-\delta$，需要两个素数段 $(Y/2,Y]$ 和 $[3,Y/3]$。取 $\epsilon$ 比 $\delta$ 充分小，在两段中都排除 $\pi\le\epsilon U$、$\pi=\ell$，以及存在正整数 $f$ 使 $(1-\epsilon)U\le f\pi\le U$ 的素数。后者只需用 $f\le1/\epsilon$。按固定有限个区间用素数定理，损失为 $O(\epsilon\log(1/\epsilon))U+o_\epsilon(U)$。

在最后一种情形，对第一段用 $x=\ell\pi$。若 $\pi\le U$，另有 $w_\pi$ 一项，由 (3) 模 $\pi$ 为零。对第二段取奇数 $m\ge3$，使 $Y/2<m\pi\le Y$。当 $3\le Y/\pi<6$ 可取 3，其余情形区间长度至少 3。这里 $m\ll1/\epsilon$。因 $\ell>U/3$，在 $x=\ell\pi m$ 的所有允许因子中，含 $\ell$ 的只有 $\ell$ 本身。不含 $\ell,\pi$ 的贡献为 $\sum_{e\mid m}w_e=0$。

余项为 $w_{\pi f}$，其中 $f\mid m$ 且 $\pi f\le(1-\epsilon)U$。对每个 $g\mid f$，选素数
$$
             \max(U,X/(2\pi g))<u\le X/(\pi g).
$$
区间长度 $\gg_\epsilon U$，可用素数定理。由 $x=\pi g u$ 的整除条件，得 $\sum_{e\mid g}(w_e+w_{\pi e})\equiv0\bmod\pi$。按 $g\mid f$ 反演，得 $w_{\pi f}\equiv-w_f\equiv0\bmod\pi$，最后用 (2)、(3)。所以第二段也有 $\pi\mid w_\ell+w_1$。

这样得到的对数总和至少
$$
 \big(5/(6\rho)-O(\epsilon\log(1/\epsilon))+o_\epsilon(1)\big)U
    >(1+\alpha)U+\log 2
$$
因为 $5/(6\alpha)=1+\alpha$ 且 $\rho<\alpha-\delta$。三种情形都迫使 $w_\ell=-w_1$。

最后选奇素数 $v$ 满足 $1/(2\rho^2)<v\le1/\rho^2$ 和 $v\ell>U$。$\rho\le1/3$ 时对左端取整用 Bertrand，另两段 $1/3<\rho\le1/\sqrt6$、$1/\sqrt6<\rho<\alpha$ 分别取 5、3。$v$ 的大小只依赖 $\delta$，故 $w_v=-w_1$。行 $\ell^2 v$ 恰余 $w_\ell=-w_1$，因此 $\ell^2\mid w_1$。与 (3) 合并，再令 $\epsilon,\delta$ 趋零，给出统一下界。

## 4　实际素数地址的上界

在统一 Möbius 权中只保留奇素数 $\ell\le U$ 的一次方，另补足实际行 $x=N-p$ 中每个这样的小素数的高次幂，乘积记 $D_N$。构造时只需试 $N-v\ell^j$ 的第一端素性。大素因子 $>U$ 的行和纯素幂仍由 Möbius 权消去。故 $w_d=D_N\mu(d)$ 可用。

三次及以上幂的额外对数为 $O(X^{1/3}\log X)$，$\ell\le\epsilon U$ 的额外平方对数 $\le(\epsilon+o(1))U$。若 $\ell>\epsilon U$，平方出现需要 $x=v\ell^2$，$v\le\epsilon^{-2}$。每对 $(\ell,v)$ 所对应的 $N$ 至多有 $O(X/L)$ 个，因为 $N-v\ell^2$ 必是素数。故这段平方的额外对数按 $N$ 平均是 $O_\epsilon(U/L)$。先用 Markov，再令 $\epsilon$ 趋零，得 (1) 的几乎处处上界。

## 5　乘积参数和中心同时取平均

为将第 2 节的强迫移到真素数地址，使用以下均方估计。给 $L=\log X,\ DY=X$，$D,Y$ 均为 $X$ 的固定正幂。$d$ 取 $\asymp D$ 的整数，且所有素因子均大于 $X^\eta$，其中 $\eta>0$ 固定。令 $\mathcal T$ 是 $s$ 枚素数的乘积集，$1\le s\le3$，每枚素数来自独立指定的、互不相交的固定比例区间 $I_i$，各尺度为 $X$ 的固定正幂，乘起来为 $Y$。取 $N$ 为本节目标区间的偶数，并规定盒子和 $d$ 的范围，使每个实点 $t=\prod v_i,\ v_i\in I_i$ 都满足 $N-dt\in(X/2,X)$。

[推过] 任意固定 $A>0$，除 $O_A(XD/L^A)$ 对 $(N,d)$ 外，有
$$
                  \#\{t\in\mathcal T:N-dt\text{ 为素数}\}
                     \gg Y/L^{s+1}.                                  \tag{4}
$$
隐常数可依盒子和固定幂。这里也允许只观察可用 $d$ 的任一子集，排除数按全长 $D$ 计。

令 $S(\theta)=\sum_{X/2<p\le X} e(p\theta)$，$T(\theta)=\sum_{t\in\mathcal T}e(t\theta)$，$e(u)=\exp(2\pi i u)$。所求计数为 $S(\theta)T(d\theta)$ 的第 $N$ 个 Fourier 系数。置 $Q=L^B$，$B$ 依 $A$ 充分大。大弧为所有既约 $a/q$，$q\le Q$，半宽 $Q/X$。

**小弧。** 由 Dirichlet 逼近，有 $Q<q\le\lceil X/Q\rceil$ 且 $|\theta-a/q|\le1/q^2$。扩充 $d$ 的范围，展开平方，因 $\mathcal T$ 无重，任一差值的重数 $O(Y)$，得到
$$
 \sum_{d\asymp D}|T(d\theta)|^2
 \ll Y\bigg(D+\sum_{1\le h\ll Y}\min(D,1/\|h\theta\|)\bigg)
 \ll Y\big(D+(Y/q+1)(D+q\log q)\big).
$$
第二步按长度 $q/2$ 分块，每块内的圆周间距至少 $1/(2q)$。因 $D,Y$ 都有固定正幂长度，最右侧 $\ll D Y^2 L^{1-B}$。对 $N$ 作 Parseval，再用 $\int|S|^2\le X$，小弧系数平方和 $\ll XD Y^2 L^{1-B}$，故除所需规模的例外外，小弧项为 $o(Y/L^{s+1})$。

**大弧。** 在 $\theta=a/q+\beta$ 上，$q$ 与所取 $d$ 互素。由 [Siegel–Walfisz，Harper 第 11 页 §7](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)，对 $\beta$ 的权分部求和，
$$
 S(\theta)=\frac{\mu(q)}{\varphi(q)}I(\beta)+O_C(X/L^C),
 \qquad T(d\theta)=\frac{\mu(q)}{\varphi(q)}J_d(\beta)+O_C(Y/L^C)
$$
对任意固定 $C$ 成立。这里 $I=\int_{X/2}^X e(\beta v)\,dv/\log v$，$J_d=\int_{\prod I_i}e(d\beta\prod v_i)\prod(dv_i/\log v_i)$。第二式对每个素数变量逐个分剩余类，至多 $Q^s$ 组，权的变差 $O(1+Q)$。可逆类的乘积在单位群均匀，故只出现一次 $\mu(q)/\varphi(q)$。令 $C$ 依 $B$ 足够大即可吸收全部大弧误差。

主项等于
$$
 \sum_{q\le Q}\frac{\mu^2(q)c_q(N)}{\varphi(q)^2}
       \int_{|\beta|\le Q/X} I(\beta)J_d(\beta)e(-N\beta)\,d\beta.
$$
其中 $c_q$ 为 Ramanujan 和。两个积分分别有上界 $O((X/L)/(1+X|\beta|))$、$O((Y/L^s)/(1+X|\beta|))$，后者只需对一个实变量积分一次。补成全实轴误差 $O(Y/(Q L^{s+1}))$，全积分由 Fourier 反演等于盒内对 $1/\log(N-d\prod v_i)$ 的加权积分，$\asymp Y/L^{s+1}$。

偶数 $N$ 的无穷奇异级数各 Euler 因子为 $\ell\mid N$ 时 $\ell/(\ell-1)$，否则为 $1-1/(\ell-1)^2$，故有绝对正常数下界。截断尾绝对值的均值满足
$$
 \frac1X\sum_{N\le2X}\sum_{q>Q}\frac{\mu^2(q)|c_q(N)|}{\varphi(q)^2}
 \ll\sum_{ab>Q}\frac{1}{a\varphi(a)\varphi(b)^2}\ll Q^{-1/2}.
$$
取 $a=(q,N)$、$b=q/a$，平方自由 $q$ 上有 $|c_q(N)|=\varphi(a)$，再计 $a$ 的倍数。末式给每项乘 $(ab/Q)^{1/2}$ 后可分成两个收敛和。因此除 $O(XQ^{-1/2})$ 个 $N$ 外，截断奇异级数仍有绝对正常下界。合并得 (4)。

## 6　实际素数地址的下界

保留第 2 节按 $r/U$ 划出的有限套盒子。令 $s=2,3$。对每个盒子的每个非空真子积 $d$，尺度 $D=U^{j/s}$，$1\le j<s$，有 $D\le U^{2/3}$。将盒子略缩并加密有限覆盖，使每个子积尺度的上下端比小于 $1.01$。因而可选择一个尺度为 $X/D$ 的固定比例素数区间，使每个 $u$ 满足 $.78X<du<.80X$。对这些 $d$ 用 (4) 的单素数情形。另对每个盒子的 $d=r$ 和 $s$ 因子乘积 $t$ 用 (4)。

取 $A$ 充分大，按中心用 Markov 并合并有限个例外集，对于除 $o(X)$ 个 $N$ 外的每个中心，各子积中至多 $O(D/L^{10})$ 个 $d$ 不合格，各大因子段中至多 $O(U/L^{10})$ 个 $r$ 不合格。合格 $d$ 给出的 $u$ 的对数总和
$\gg X/(D L)\gg U^{4/3}/L$，故在 $h(w)\le2U$ 时强迫 $\sum_{e\mid d}w_e=0$。删除含有不合格真子积的全部 $t$，每种子积至多删去 $O((D/L^{10})(U/D))=O(U/L^{10})$ 个，因每个 $d$ 只有 $O(U/D)$ 个倍数。合格 $r$ 在两种盒子里各有 $\gg U/L^{s+1}$ 个可用 $t$，删除后仍各有一个。每个留下的 $t$ 的所有真因子都满足归纳所需的方程，于是 (2)、(3) 同时成立。

由素数定理，除去 $O(U/L^{10})$ 个 $r$ 的代价为 $o(U)$。故 $h(w)\ge\log |w_1|\ge(1-2\epsilon+o(1))U$。让 $\epsilon$ 趋零，即得第二式下界。这个均方论证只用真合数行，完全删除真表示行也不改变任何强迫条件。

## 7　有限检验和方向

[数值] [height.py](height.py) 直接从合数 $x$ 列出真素数 $N-x$。假设 $\max|w_d|\le 2^b$，依次对每个 $d$ 累乘可用的 $u>U$，超过 $2^b\tau(d)$ 后可强迫该行系数和为零。若一条合数行的所有系数都已定为 $\mu(d)w_1$，直接给 $w_1$ 的整除条件。若只剩同一个未知系数，将两行的同余式模两行最大公因数相减，也给 $w_1$ 的整除条件。所有必要因子取最小公倍数，超过 $2^b$ 即排除此上界。二分只记录确实排除的高度。上界由 $\operatorname{lcm}_x x/\gcd(x,B(x))$ 乘 Möbius 权给出，这里 $x$ 只取实际合数行。

[实测](height.json) $X=10^6,N=1501500$，22938 条合数行，排除所有绝对值不超过 $2^{1456}$ 的权。固定 Möbius 形状时可用 1645 位高度，原通用权为 2298 位。不同输入的有限下界有显著差别。

[灵感] 下一步把逐项整除放宽到合数项相加为整数。此时同一素数在不同分母里能相互消去，第 2、3 节的单行强迫不再逐项成立。小高度与是否能由一端已知读数选出这些权，需要分别判断。


[数值] [uniform.json](uniform.json) 对统一权逐行验算。$X=10^6$ 检过 213040 个奇合数，绝对值的最高位数从 2298 降到 2234。$X=1600,65536$ 则分别从 79、568 增到 80、572。有限输入可在原权与修正权之间直接选小者。
