# X48 · 哪些比较只剩平方根量级的例外

[B] [推过 · 待复核] 下文取项目的 Dirichlet GRH。沿用 [Montgomery–Vaughan §21.3，式 (21.25)、(21.30)–(21.31)](https://public.websites.umich.edu/hlm/math775/ch21.pdf#page=18) 的二元均方框架与 [Lagarias–Soundararajan 引理 5.3、命题 6.1](https://arxiv.org/pdf/1102.4911#page=21) 的乘法扭和、按最大公因数拆分的方法。这里把输入换成有固定因子层和下限的整数。最方便的对照是 [单筛与半素数](research-X48.md)，其固定偶数入口均不需要本页作为前提。

## 1　交付的范围

$M<N\le2M$，$N$ 偶，$I_N=(N/3,2N/3)$，$L=\log N$。令 $B_{k,T}(n)$ 指示所有素因子大于 $T$ 且 $\Omega(n)=k$，计重。固定 $k,\ell\ge1$ 和 $0<\alpha,\beta<1$。令 $A_j$ 为[第 2 节的普通层质量](research-X48-sieve.md)，在支撑下方取零。记 $b_{j,T}(x)=A_j(\log x/\log T)/\log x$。对每个固定 $C,\epsilon>0$，除了 $O_{C,\epsilon}(M^{1/2+\epsilon})$ 个偶数，有

$$
 \sum_{x\in I_N} B_{k,N^\alpha}(x) B_{\ell,N^\beta}(N-x)
 =\mathfrak S(N)\int_{I_N}b_{k,N^\alpha}(x)b_{\ell,N^\beta}(N-x)\,dx
   +O_C(M/L^C). \tag{1}
$$

可以同时指定固定多组参数。筛限是固定幂，故求和给同一批目标上 $R_i,Z_i,P$ 的任意两端配对。端点换成固定比例的中窗，左、右分别用该窗和其反射，证明相同。式 (1) 给出绝对计数的误差。把密度直接取在 $N$，一般会产生一阶 $1/L$ 的相对误差。

[推过] 三个直接用法如下。

* $u=13/2$，以 $[Z_u,Z_u]$ 为分母，$[R_u,R_u]$ 的份额在例外外趋于 $(1-1/(u\omega(u)))^2>.52705$。$u=8$ 时极限大于 .60429。因而一半和 $4/7$ 两条充分比较各自都只剩上述量级的例外。这个量级在素数对本身已有先例。[短轴稿](research-X48-short.md) 进一步用最小素因子把 $k\ge 2$ 的一端压到 $O(M^{1/k}\log^D M)$ 例外，窗口和两个粗度都能事后选择。
* 取 $R_j$ 的反射配对，$j>2$ 固定。对于 $0<\beta<1/2$，记 $B=B_{2,N^\beta}$。在相同意义下
$$
 \frac{[R_j,B]}{[R_j,P]}=
 \log\frac{1-\beta}{\beta}
 +\frac{c_I}{(1-\beta)L}+O(L^{-2}),\qquad
 c_I=3\int_{1/3}^{2/3}\log t\,dt<0. \tag{2}
$$
因为 $b_{2,N^\beta}(y)/b_{1,N^\beta}(y)=\log((\log y-\beta L)/(\beta L))$，而分母给的 $y$ 概率密度在缩放后为常密度加 $O(1/L)$。特别地，$\beta=.271$ 或 $.2715$ 时要求追平在几乎所有偶数失败。$\beta=1/(1+e)$ 时，精确的逐个追平仍在几乎所有偶数失败，但下极限门槛保留。$\beta=1/5$ 时，$5/4$ 有固定裕量。
* 截掉平衡半素数带，$N^{1/4}<q=P^-(y)\le N^\gamma$，$\gamma<1/2$，用两次 (2) 作差。主项为 $\log(3\gamma/(1-\gamma))$，第二项为 $c_I(4/3-1/(1-\gamma))/L$，方向与只加下限相反。有限样本中整数截断与更高阶项仍可占优。

对不存在正裕量的等式，不能从极限直接判断有限符号。同理，只要有一个例外还可能无解，式 (1) 自己就不能交付每个大偶数的断言。

## 2　先把阈值和区间冻住

用两个固定区间 $J,J'\subset [M/4,2M]$ 和 $M^\eta\le T,T'\le M^{1-\eta}$，$\eta>0$ 固定。令
$$
 S(\xi)=\sum_{n\in J} B_{k,T}(n)e(\xi n),\qquad e(t)=\exp(2\pi i t).
$$
推广到 $(cN,dN)$ 时，两处固定下端 $M/4$ 统一改为 $c_0M$，其中 $0<c_0<\min(c,1-d)$。第二端同记 $S'$。下面逐步给出一个共振项 $V(\xi)$，满足
$$
 \|S-V\|_\infty\ll M^{3/4}(\log M)^{O_k(1)},\qquad
 \int_0^1|V|^2\ll M(\log M)^{O_k(1)}. \tag{3}
$$
在分母上界约 $\sqrt M$ 的有理频率分解里，$q$ 可能含源的素因子。把这些项直接按个数丢掉会在 $T<M^{1/4}$ 时花去超过 (3) 的误差。

### 乘法分解和实数密度

取 $Q=\lfloor\sqrt M\rfloor$，$\xi=a/q+\delta$，$(a,q)=1$，$q\le Q,\,|\delta|\le1/(qQ)$。按 $d=(n,q)$ 拆，$n=dm,\ b=q/d,\ (m,b)=1$。只取 $d$ 通过粗筛的项，$d=1$ 通过。$r=k-\Omega(d)$，若 $r\le0$ 因 $d\le Q$ 没有贡献。**即使 $m,d$ 重因子也有 $\Omega(dm)=\Omega(d)+\Omega(m)$**。在模 $b$ 的单位群展 $e(am/b)$，主特征系数 $\mu(b)/\varphi(b)$，全部系数绝对值之和至多 $\sqrt{\varphi(b)}$。

写 $*$ 为正实数的乘法卷积，$\delta_x$ 为点质量。所有轴素数截在 $T<p\le 4M$，不影响目标区间。令
$$
 \Pi_j(\chi)=\sum_p\chi(p)^j\delta_{p^j}.
$$
在乘法卷积代数中，用形式幂级数取系数
$$
 \sum_m B_{r,T}(m)\chi(m)\delta_m
 =[z^r]\exp_*\!\left(\sum_{j=1}^r\frac{z^j}j \Pi_j(\chi)\right) . \tag{4}
$$
等式在 $m\le 4M$ 使用。逐素数展开几何级数即可。只用 $\Pi_1^{*r}/r!$ 会把重因子的权算小。

主特征 $\chi_0$ 时，把 $\Pi_1(\chi_0)$ 写成 $\lambda+\nu_b$，$\lambda=1_{T<x\le4M}dx/\log x$。所有含至少一枚 $\lambda$ 的项构成实数密度 $D_{r,b}(y)$。其余项与非主特征留作误差。若 $r=2$，这份密度为 $\Pi_1(\chi_0)*\lambda-\lambda*\lambda/2$。$\Pi_2$ 留在误差内。对 $M/(4d)\le y\le2M/d$，
$$
 \sup |D_{r,b}(y)|+\operatorname{Var}(D_{r,b}(y))
 \ll_{k,\eta}(\log M)^{O_k(1)} . \tag{5}
$$
只取一枚 $\lambda$ 出来，剩余卷积绝对测度的 $1/x$ 矩由各轴矩之积控制。对固定余积 $v$，相对于 $dy$ 的密度核是 $1_{T<y/v\le4M}/(v\log(y/v))$，上界和总变差皆为 $O(1/v)$，给出 (5)。特别地 $r=1$ 时密度在支撑内为 $1/\log y$。同一做法还给几乎处处的估计（密度在 $y=T$ 的单点值任取）
$$
 D_{r,b}(y) = b_{r,T}(y)+ O(M^{-\eta/2}(\log M)^{O_k(1)}). \tag{6}
$$
其中 $\lambda^{*r}/r!$ 的密度恰是 $b_{r,T}$，因为对 $r\ge2,\ u=\log y/\log T$，该密度为
$$
 \frac1{r!\log y}\int_{\sum z_i=1,\ z_i>1/u}
       \frac{dz_1\cdots dz_{r-1}}{\prod z_i}.
$$
对 $u$ 求导时有 $r$ 个相同的边界面，余下 $r-1$ 个坐标按 $1-1/u$ 缩放，得到分子系数的递推 $A_r'(u)=A_{r-1}(u-1)/(u-1)$。其余项或含 $j\ge2$ 的轴，$1/x$ 矩 $\ll1/T$，或含 $\nu_b$。后者的 $1/x$ 加权区间质量为 $O(T^{-1/2}\log^{O(1)}M)$，由 RH 下的素数定理和部分求和，另删 $p\mid b$ 至多 $O(\log M/T)$。将这枚有号测度最后积分，固定其他余积时上述截断函数对该轴同样有界变差。这一步不对 $\nu_b$ 先取绝对值。

### 其余项的统一估计

在 $\Re s=1/2,\ s=1/2+it$，$\nu_b$、非主 $\Pi_1$ 的 $\int x^{-s}$ 为 $\ll\log^{O(1)}(M(2+|t|))$。[Lagarias–Soundararajan (5.4)–(5.5)](https://arxiv.org/pdf/1102.4911#page=21) 先给 $\Lambda(n)n^{-it}$ 的主极点和平方根误差，删高次幂和诱导特征的缺失 Euler 因子，再对 $x^{-1/2}/\log x$ 部分求和。$j\ge2$ 的轴由 $\sum p^{-j/2}$ 直接控制。故每个剩余卷积的 Mellin 变换也只有对数代价。

令 $Y=M/d$，窗口 $m\in J/d$ 的两端各向内平滑绝对长度 1（窗长不足 2 时直接估计），损失 $O(\log^{O(1)}M)$，离散侧用 (4) 原系数有界，连续侧用 (5)。对窗口乘 $e(\delta d m)$，Mellin 反演在半线上花费
$$
 \ll Y^{1/2}(1+M|\delta|)^{1/2}\log^{O_k(1)}M.
$$
具体地以 $u=\log(m/Y)$ 变换。$|t|\le C_0(1+M|\delta|)$ 用 Cauchy 和 Plancherel。其外相位一阶导数 $\gg |t|$，振幅变差有界，一次分部得 $O(1/|t|)$ 至 $M^3$。再往外两次分部得 $O((1+Y+M^2\delta^2)/t^2)$，足以支付对数因子。硬截断直接在整个实轴积绝对值会出问题。

乘 $\sqrt{q/d}$ 后对 $d\mid q$ 求和，因 $\sum_{d\mid q}1/d\ll\log M$ 且 $q(1+M|\delta|)\ll\sqrt M$，得到 (3) 第一条的余项。留下与分子 $a$ 无关的
$$
 V_q(\delta)=
 \sum_{d\mid q,\ d\ \text{粗},\ r=k-\Omega(d)>0}
 \frac{\mu(q/d)}{\varphi(q/d)}
 \int_{J/d}D_{r,q/d}(y)e(\delta d y)\,dy .
$$
由 (5) 对积分分部，每项 $\ll M\log^{O(1)}M/(q(1+M|\delta|))$。满足条件的 $d$ 只含大于 $M^\eta$ 的素因子，故个数以 $\eta$ 为参数有界。

## 3　放回同一偶数

仅在互不交的对称短弧 $|\delta|\le 1/(2qQ)$ 上取 $V=V_q(\delta)$，其余为零。每个漏点还有 Dirichlet 逼近，且此时 $q(1+M|\delta|)\gg\sqrt M$，刚才的上界可并入 (3) 的余项。平方上界按 $q$ 先乘 $\varphi(q)$ 再积分，给出 (3) 第二条。于是
$$
 \int_0^1 |SS'-VV'|^2 \ll M^{5/2}\log^{O(1)} M \tag{7}
$$
由 (3)、$\int |S'|^2\ll M$ 得到。对 (7) 的所有整数 Fourier 系数用 Parseval。

主项逐 $N$ 合并。对称弧宽不依赖 $a$，故有 Ramanujan 和 $c_q(N)$。$q\ge M^\eta$ 的总贡献
$$
 \ll M\log^{O(1)}M\sum_{q\ge M^\eta}\frac{(q,N)}{q^2}
 \ll M^{1-\eta+o(1)}
$$
由分组 $d\mid N$ 得出。这里可先减小 $\eta$ 至小于 $1/2$。对 $q<M^\eta$ 两端均只有 $d=1$ 且无被删源素数，$D_{r,q}=D_{r,1}$。把弧上积分延至全实轴，代价 $\ll Q\log^{O(1)}M\sum_{q\le Q}(q,N)/q=M^{1/2+o(1)}$。补齐 $\sum_q c_q(N)\mu(q)^2/\varphi(q)^2=\mathfrak S(N)$ 的尾部仍按上式估计。实轴变换反演给两个密度的**加法**卷积，最后按 (6) 换成普通层密度，总误差 $O(M^{1-\eta/2+o(1)})$。这一步解决了 $q$ 带大源素因子的共振。

把 $[M,2M]$ 划成 $\log^{C+10} M$ 个等长小段，各段用左端点冻结两个阈值、两个区间。$N$ 在加法和式中仍取实际值。移动端点每端最多影响 $O(M/\log^{C+10}M+1)$ 行，移动筛限影响的倍数行至多 $O(M/\log^{C+10}M+M^{1-\eta})$，按阈值间的全体整数直接估计。连续主项同理或用 $A_j$ 在有关区间的 Lipschitz 性。由 (7) 和 Chebyshev，每段例外为 $O(M^{1/2}\log^{O_C(1)} M)$，取并即 (1)。

[数值] [核对程序](../../experiments/X48/exception.py)在有限多重集上检查 (4)、$\gcd$ 拆分及 Ramanujan 消元，保留有重复因子的误算例。它只检验有限恒等式。[灵感] 下一步在单个目标上抓 (7) 的异常 Fourier 系数。加入另一个也有平方根例外集的定理时，先要求两份例外不能重合的独立机制。

## 4　查新后的边界

* [Huang 定理 4.1](https://zenodo.org/api/records/24861575/files/goldbach-preprint-v1.0.pdf/content) 已有素数加固定重数层、平方根级例外和中心化配对。本文的筛限随目标 $N$ 移动，两个输入都可以带独立的固定正幂下限，并保留连续主项的次项。$1/2$ 本身按旧结果处理。
* [Yafu Wang 命题 5.3 及定理 6.1](https://hexagonmath.org/pdf/2612.00686v1#page=24) 已有带筛限的乘积盒与大谱估计，适合作为另一条推导。特别值得查的是把 $k$ 因子中最小的一枚作为长度 $M^{1/k}$ 的短轴。[后续核算](research-X48-short.md) 已逐项检查平滑化、主卷积、形状截断以及对另一端的假设，本文保留另一条直接证明。[Zhou 等定理 1.1](https://hexagonmath.org/pdf/2612.01454v1) 对素数权的全局二阶矩也比一般的 $5/2$ 指数强。
* [Lin 的 route-q 归档](https://zenodo.org/records/24950254) 中 `paper/MidscaleSharpBox_LocalizedRoughParity_GRH.tex` 第 218–234 行给出固定幂粗筛、单素数源、全 $\Omega$ 交替的短输出窗结果。它对短输出窗很强，此处需要给定乘法层、两端中窗与幂节省例外。上述定位来自独立查新分路，比较的是各稿写明的范围。
