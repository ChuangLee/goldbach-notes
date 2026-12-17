# X48 独立复核稿 · 有一端恰含 k 枚大素因子时的例外集

2026-12-15　[推过 · 待复核]　前例复核者已读 X48 的例外集稿与下引 Wang 原文。这里的量词和证明是此次组合推论。

## 1　结论和出处

假设 Dirichlet GRH。取 $0<\eta<1/2$ 和 $0<c<1$，固定整数 $k\ge2,\ell\ge1$。设 $X$ 充分大，$L=\log X$，筛限 $T,U\in[X^\eta,X^{1-\eta}]$。两窗 $J,K$ 各为 $[cX,2X]$ 内的区间，开闭端点任选。令
$$
 B_{j,T}(n)=1_{\Omega(n)=j,\ P^-(n)>T},\qquad
 b_{j,T}(y)=\frac{A_j(\log y/\log T)}{\log y}.
$$
$\Omega$ 计重。取 $A_1(v)=1_{v>1}$，对 $j\ge2$ 在 $v\le j$ 时令 $A_j(v)=0$，其后以 $A'_j(v)=A_{j-1}(v-1)/(v-1)$ 续接。记 $e(t)=\exp(2\pi it)$，
$$
 c_q(n)=\sum_{a\bmod q}^{*} e(an/q),\qquad
 \mathfrak S(n)=\sum_{q\ge1}\frac{\mu(q)^2c_q(n)}{\varphi(q)^2}.
$$
星号表示只取单位类。给定 $A>0$，存在 $D=D(A,\eta,c,k,\ell)$，在 $X<N\le2X$ 中去掉 $O(X^{1/k}L^D)$ 个偶数后，**同时对上述全部 $T,U,J,K$** 有
$$
 \sum_{\substack{m+n=N\\m\in J,\ n\in K}}
 B_{k,U}(m)B_{\ell,T}(n)
 =
 \mathfrak S(N)\int_{J\cap(N-K)}
 b_{k,U}(x)b_{\ell,T}(N-x)\,dx
 + O(X L^{-A}). \tag{1}
$$
参数可以依实际 $N$ 选取。若两端都至少有两个素因子，让 $k$ 是较大的那个层号。有限层求和时，取各项所需例外集的并。两端都有二因子层的粗合数总和仍可能需要 $1/2$ 指数。这里不含两端都为单素数的情形。

大谱论证来自 [Yafu Wang, Theorem 6.1, pp.26–28, (6.1)–(6.4)](https://hexagonmath.org/pdf/2612.00686v1#page=26)。同文 [§2, (2.1)](https://hexagonmath.org/pdf/2612.00686v1#page=9) 给出截断 Ramanujan 模型，[Proposition 5.3, pp.24–25](https://hexagonmath.org/pdf/2612.00686v1#page=24) 给出 $1/15<t<1/6$ 的方自由素数盒正则性，[§7 Step 4](https://hexagonmath.org/pdf/2612.00686v1#page=34) 给出由大谱转到少表示目标的步骤。这里取可缩小的截断，用计重层的 Mellin 估计复证所需正则性，并给出适合 (1) 的大谱证明。这样无需把 Wang 的固定盒参数外推。解析输入为 [Lagarias–Soundararajan, Lemma 5.3, (5.4)–(5.5)](https://arxiv.org/pdf/1102.4911#page=21)，另用基本的 Fourier 反演、Plancherel、特征正交与除数估计。

下面固定两窗和两筛限。$L^{O(1)}$ 的常数可依固定参数，下文最后才同时取遍区间。加性变换取 $\widehat\mu(\alpha)=\int e(\alpha y)\,d\mu(y)$，离散变换以计数测度解释。BV 范数为上确界加总变差。

## 2　一个乘积层的局部均方

取 $V(n)=1_K(n)B_{\ell,T}(n)$。给定 $1\le d\le X$ 及 $\chi\bmod d$，使用正实数上的乘法卷积 $*_m$，在 $y\le4X$ 上有
$$
 \sum_n B_{\ell,T}(n)\chi(n)\delta_n
 =
 [z^\ell]\exp_{*_m}\left(\sum_{j=1}^{\ell}
 \frac{z^j}{j}\sum_{T<p\le4X}\chi(p)^j\delta_{p^j}\right).
$$
逐素数的等式为 $\exp(\sum_{j\ge1}u^j/j)=(1-u)^{-1}$，因此平方和更高重数的权均正确。主特征的单素数轴分成
$$
 \sum_{\substack{T<p\le4X\\p\nmid d}}\delta_p
 =\lambda+\nu_d,\qquad
 \lambda=1_{T<y\le4X}\frac{dy}{\log y}.
$$
所有含至少一枚 $\lambda$ 的项记为 $D_{\ell,d}(y)\,dy$。此处 $D$ 是对 $dy$ 的密度。令 $\rho(y)=1_K(y)D_{\ell,1}(y)$，离散使用时按该代表元取样。支撑 $[cX,2X]$ 上有
$$
 \|D_{\ell,d}\|_{\rm BV}\ll L^{O(1)},\qquad
 D_{\ell,d}(y)=b_{\ell,T}(y)+O(T^{-1/2}L^{O(1)}) \quad\text{几乎处处}. \tag{2}
$$
分出一枚 $\lambda$，其余因子积为 $v$，核是
$1_{T<y/v\le4X}/(v\log(y/v))$。除去 $1/v$ 后，无论变动 $y$ 还是 $v$，上确界及总变差都有界。每轴绝对测度的 $1/x$ 矩至多为对数幂，$j\ge2$ 的幂轴为 $O(1/T)$。含 $\nu_d$ 时最后积分该轴，利用 RH 素数定理和部分求和给出的任意区间 $\int d\nu_d(x)/x\ll T^{-1/2}L^{O(1)}$，删 $p\mid d$ 只花 $O(L/T)$。全连续项 $\lambda^{*_m\ell}/\ell!$ 的密度为 $b_{\ell,T}$，可令 $z_i=\log p_i/\log y$，在 $\sum z_i=1,\ z_i>\log T/\log y$ 上积分 $dz_1\cdots dz_{\ell-1}/(\ell!\log y\prod z_i)$，对边界求导即得第 1 节递推。

记 $\epsilon_\chi=1_{\chi=\chi_0}$，对任意子区间 $I\subset[cX,2X]$ 设
$$
 E_{\chi,I}=1_I\left(\sum_n B_{\ell,T}(n)\chi(n)\delta_n-\epsilon_\chi D_{\ell,d}(y)\,dy\right).
$$
有一致的 Mellin 估计
$$
 \left|\int y^{-1/2-it}\,dE_{\chi,I}(y)\right|
 \ll \log^{O(1)}(X(2+|t|)). \tag{3}
$$
未截到 $I$ 时，每个剩余卷积都只有 $\nu_d$ 或非主单素数轴，以及高次幂轴。前两者用 Lagarias–Soundararajan 引理 5.3 的 $\Lambda(n)\chi(n)n^{-it}$ 估计，主项 $u^{1-it}/(1-it)$ 对应连续轴。删高次幂和缺失 Euler 因子，部分求和以 $u^{-1/2}/\log u$ 加权。各高次幂轴直接用 $\sum_{p\le4X}p^{-j/2}$。为截到 $I$，把区间指示与支撑绝对长度 1 的光滑核卷积。对 $\log y$ 的 Fourier 变换有界于
$O(\min(1,|\tau|^{-1},X|\tau|^{-2}))$，一次和二次导数的 $L^1$ 范数分别是 $O(1),O(X)$。故截断的 Mellin 卷积只增加对数幂。两端各长度 1 的差用原离散系数至多 1 及 (2) 支付。区间太短时可直接估计。由 (3) 及部分求和还得
$$
 |E_{\chi,I}(\mathbb R)|\ll X^{1/2} L^{O(1)}. \tag{4}
$$

关键是对 $X^{-1}\le h\le1/2$，
$$
 \int_{-h}^h|\widehat E_{\chi,K}(\beta)|^2\,d\beta
 \ll Xh L^{O(1)}. \tag{5}
$$
取单位 $L^2$ 函数 $g$ 支撑在 $[-h,h]$，令 $G(y)=\int g(\beta)e(\beta y)\,d\beta$。固定光滑紧支撑函数 $\psi$，在 $[c,2]$ 恒为 1 且支撑在正实轴。取 $u=\log y$，$H(u)=y^{1/2}\psi(y/X)G(y)$。由 Plancherel，
$\|H\|_2\ll1$，$\|H'\|_2\ll1+Xh$，因为 $\|G'\|_2\le2\pi h$。对 $H$ 作普通 Fourier 反演，用 (3)，再以权 $1+(t/(Xh))^2$ 作 Cauchy，得
$$
 \left|\int G(y)\,dE_{\chi,K}(y)\right|
 \ll \int |\widehat H(t)|\log^{O(1)}(X(2+|t|))\,dt
 \ll \sqrt{Xh}\,L^{O(1)}.
$$
这里可用 $e^{itu}$ 规范并把 $2\pi$ 收入常数。对偶即得 (5)。

## 3　模 d 的窄窗和共因子的代价

定义
$$
 u_d(n)=\frac d{\varphi(d)}1_{(n,d)=1},\qquad
 F_d=\widehat{V-\rho u_d}.
$$
若 $d/X\le w\le1/2$，则
$$
 \int_{\|d\alpha\|\le w}|F_d(\alpha)|^2\,d\alpha
 \ll X L^{O(1)}(w+1/T). \tag{6}
$$
先从 $V$ 删掉 $(n,d)>1$ 的项，其支撑至多
$\sum_{p\mid d,\ p>T}2X/p\ll_\eta X/T$。圆周 Parseval 给出的**平方积分**代价就是 $O_\eta(X/T)$，此处还没有数例外偶数。

对剩下的单位类取 $h=w/d$。将弧写成 $\alpha=a/d+\beta$，$a\bmod d$ 全取，$|\beta|\le h$。对每个 $(s,d)=1$，步长 $d$ 的几何和及部分求和给出
$$
 \sum_{n\equiv s\ (d)}\rho(n)e(\beta n)
 =d^{-1}\int \rho(y)e(\beta y)\,dy+O(L^{O(1)}).
$$
这是因为 $|d\beta|\le1/2$ 时，任意区间的整点指数和与同尺度积分之差为 $O(1)$。由乘法特征正交，该剩余类的实际和减模型和等于
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\overline{\chi(s)}
 \widehat E_{\chi,K}(\beta)
 +\frac{\widehat{\Delta_d}(\beta)}{\varphi(d)}
 +O\left(\frac d{\varphi(d)}L^{O(1)}\right),
 \qquad \Delta_d=1_K(D_{\ell,d}-D_{\ell,1})\,dy .
$$
先在 $a\bmod d$ 上用加性正交，代价为 $d$ 乘所有单位类的平方和。再在 $s$ 上用乘法正交。对 $\beta$ 积分后，三项的代价依次为
$$
 \frac d{\varphi(d)}\sum_{\chi\bmod d} Xh L^{O(1)},\qquad
 \frac d{\varphi(d)}\int_{\mathbb R}|\widehat{\Delta_d}|^2,\qquad
 h d\varphi(d)\left(\frac d{\varphi(d)}\right)^2 L^{O(1)} .
$$
用 (5)、(2) 与实轴 Plancherel，三者分别是 $O(Xw L^{O(1)})$、$O((X/T)L^{O(1)})$、$O(dw L^{O(1)})$。特别是第二项只出现一次主特征。由 $d\le X$ 得 (6)。不能把模型乘单位指示的非主特征在 $\beta\ne0$ 时直接当零。

## 4　截断主项、低弧和其余弧

取
$$
 \kappa=\min(\eta/2,1/30),\quad R=\lfloor X^\kappa\rfloor,\quad
 \xi=\kappa/2,\quad
 g_R(n)=\sum_{q\le R}\frac{\mu(q)c_q(n)}{\varphi(q)},\quad
 F=\widehat{V-\rho g_R}.
$$
实数 $\rho$ 在整数位取样，$F$ 是圆周上的 Fourier 和。由 Ramanujan 恒等式，
$$
 g_R(n)=\sum_{\substack{d\le R\\d\mid n}}w_d,\qquad
 w_d=\frac{d\mu(d)}{\varphi(d)}
 \sum_{\substack{j\le R/d\\(j,d)=1}}\frac{\mu(j)^2}{\varphi(j)}
 \ll L^{O(1)} . \tag{7}
$$
由 $\sum_{n\le2X}\tau(n)^2\ll XL^3$，$\|F\|_2^2\ll XL^{O(1)}$。

对每个 $\alpha$ 按 Dirichlet 逼近可测地选 $(a,q)=1,\ q\le\sqrt X$，
$|\beta|=|\alpha-a/q|\le2/(q\sqrt X)$，距离取模 1。令 $B=q(1+X|\beta|)\le3\sqrt X$。有
$$
 \int_{B<X^\xi}|F|^2\ll X^{1-1/3},\qquad
 |F-F_d|\ll_\epsilon X^{1+\epsilon}/B\quad(1\le d\le X). \tag{8}
$$

为证第二条，用
$u_d(n)=\sum_{s\mid d}\mu(s)c_s(n)/\varphi(s)$。
下式的 $\rho$ 取整数采样。BV 给出 $|\widehat\rho(\gamma)|\ll L^{O(1)}\min(X,\|\gamma\|^{-1})$。对固定 $s$，所有约分后的 $b/s$ 中除距 $\alpha$ 最近的一项外，按间距 $1/s$ 累加再除 $\varphi(s)$，得 $L^{O(1)}$。最近项若 $s\ge\sqrt X/4$，以 $X/\varphi(s)$ 估计即可。若 $s<\sqrt X/4$ 且 $b/s\ne a/q$，有 $\|\alpha-b/s\|\ge1/(2sq)$，贡献至多 $qL^{O(1)}$。同一分数则用 $\min(X,|\beta|^{-1})/\varphi(q)$。三种上界都 $\ll X L^{O(1)}/B$。对 $u_d$ 汇总至多 $\tau(d)$ 项。对 $g_R$ 则把所有约分分数一起看，它们互距至少 $R^{-2}$，除最近一项外即便去掉分母也只花 $R^2 L^{O(1)}\ll X/B$。这给出第二条。

当 $B<X^\xi$ 时，$q<R<T$，$V$ 全在单位类。用特征展开 $e(an/q)$，主系数 $\mu(q)/\varphi(q)$，所有系数绝对值之和至多 $\sqrt{\varphi(q)}$。没有被删的源素数，故 $D_{\ell,q}=D_{\ell,1}$。用 (4) 对 $e(\beta n)$ 部分求和，
$$
 \widehat V(\alpha)
 =\frac{\mu(q)}{\varphi(q)}\int\rho(y)e(\beta y)\,dy
 +O\!\left(\sqrt{qX}(1+X|\beta|)L^{O(1)}\right).
$$
此时 $a/q$ 是截断模型中唯一最近的分数。模型的该项换成同一积分只损 $L^{O(1)}$，其余项仍花 $R^2L^{O(1)}$。故低弧 $|F|\ll X^{1/2+\xi}L^{O(1)}$。这些弧的总长度 $\ll X^{2\xi-1}$，所以平方积分 $\ll X^{4\xi}L^{O(1)}$，足够推出 (8)。这里只用有理逼近挑出低弧，不依赖按分子求和的弧宽对称性。

## 5　主卷积逐目标还原

令 $W(m)=1_J(m)B_{k,U}(m)$。在 $K$ 一端用模型代入，由 (7) 得
$$
 \sum_m W(m)\rho(N-m)g_R(N-m)
 =
 \sum_{d\le R}w_d\sum_{m\equiv N\ (d)}W(m)\rho(N-m).
$$
$d\le R<\min(T,U)$，故 $(d,N)>1$ 时内和为零。否则对 $W$ 端用 (4) 的特征正交和 BV 部分求和，内和为
$$
 \frac1{\varphi(d)}\int_J D^{(U)}_{k,1}(y)\rho(N-y)\,dy
 +O(\sqrt X L^{O(1)}).
$$
上标标明 $W$ 端筛限。主积分与 $d$ 无关，余项汇总为 $O(R\sqrt X L^{O(1)})$。代回 (7)，有限求和给
$$
 \sum_{\substack{d\le R\\(d,N)=1}}\frac{w_d}{\varphi(d)}
 =\sum_{q\le R}\frac{\mu(q)^2 c_q(N)}{\varphi(q)^2}
 =\mathfrak S(N)+O(R^{-1}X^{o(1)}).
$$
第一步也可把 $g_R(N-m)$ 对 $m$ 的单位剩余类取平均，在每个 $q$ 上产生 $\mu(q)/\varphi(q)$。第二步用 $|c_q(N)|\le(q,N)$ 及按 $d\mid N$ 分组估计绝对尾。最后用 (2) 换两端密度。所得 (1) 的主项误差至多
$$
 X^{o(1)}(R\sqrt X+X/R+X/\sqrt T+X/\sqrt U).
$$
$\eta>0$ 固定时每项有固定幂节省。这里最重要的是先以精确密度进入进程，再在合并局部因子后换成连续近似。

## 6　用最小素因子做短轴

每个 $m$ 唯一写作 $m=up$，其中 $p=P^-(m)$。于是
$$
 B_{k-1,U}(u)=1,\quad U<p\le P^-(u),\quad up\in J,\qquad p\le Y=(2X)^{1/k}.
$$
允许 $p=P^-(u)$，故重因子没有额外系数。将 $u,p$ 分别放在 $[M,2M),[H,2H)$ 两个二进段，非空矩形有 $MH\le2X$，$U/2<H\le Y$。矩形总数 $O(L^2)$。

对每个 $u$，所有限制化为一条整数区间 $I_u\subset[H,2H)$，再筛 $p$ 为素数。令 $\mathcal P_H$ 为该段中的素数。对区间在模 $4H$ 上作有限 Fourier 展开，
$$
 1_{I_u}(p)=\sum_{-2H<j\le2H} c_j(u)e(jp/(4H)),\qquad
 |c_j(u)|\ll(1+|j|)^{-1}.
$$
几何和即证这个一致界。因而 $\widehat W$ 是有限个
$$
 T_a(\alpha)=\sum_{M\le u<2M}\sum_{p\in\mathcal P_H}
 a(u)b(p)e(up\alpha),\qquad |a|,|b|\le1 \tag{9}
$$
的线性组合，**所有矩形和模态合计的系数绝对值之和为 $O(L^3)$**。具体取各 $j$ 的公共系数 $C/(1+|j|)$，将归一化的 $c_j(u)$ 与 $B_{k-1,U}(u)$ 放在 $a(u)$ 中。模态数本身不须为对数幂。由 $p\ge H>X^\eta/2$，每个 $up\le8X$ 至多对应 $O_\eta(1)$ 个不同 $p$，故 $\|T_a\|_2^2\ll_\eta X$。另有 $\|\widehat W\|_2^2\le2X$。

## 7　按 Wang 定理 6.1 排除过多偏差目标

把 $F,F_d$ 同时乘 $L^A$，记为 $F^*,F_d^*$。由 (6)–(8)，存在固定 $C\ge10$ 使
$$
 \|F^*\|_2^2+\|\widehat W\|_2^2\ll XL^C,\qquad
 \int_{\|d\alpha\|\le w}|F_d^*|^2\ll XL^C(w+X^{-\eta}).
$$
式 (8) 第一条的幂节省仍足够，第二条的任意小正幂也能吸收 $L^A$。设
$$
 \nu=1/(2k),\quad e_0=\min(\xi,\nu)/8,\quad
 \sigma=L^{-C-3},\quad A_*=20C+20,\quad D_*=40C+40,\quad
 v=\sigma^2L^{-A_*}.
$$

若有至少 $m_0\ge4Y/v$ 个偶数，使
$$
 \int_{\mathbb T}F(\alpha)\widehat W(\alpha)e(-N\alpha)\,d\alpha
$$
同号且绝对值超过 $XL^{-A}$，令 $P$ 为该组目标的均匀概率。其实数性来自整数卷积。此时 $\|P\|_2^2=1/m_0\le X^{-\nu}$ 且跨度至多 $X$。记 $\mathcal S=\{|\widehat P|\ge\sigma\}$。Wang 定理 6.1 的参数 $\rho,\theta,\delta$ 可分别取 $\xi,\eta,1/4$。由于 $\eta$ 是固定正数，充分大时
$$
 Y\ge H\ge \sigma^{-2}L^{D_*},\qquad
 \sigma^{-2}X^{-\eta}\le L^{-D_*},\qquad
 \sigma^{-2}X^{2e_0}\le X^{\min(\xi,\nu)/2}.
$$
没有剩余项，$E=0$。故该定理给 $\int_{\mathcal S}|F^*\widehat W|\ll X/L$。在补集，乘上 $|\widehat P|$ 后 Cauchy 给 $O(\sigma XL^C)$。这与
$$
 \left|\int_{\mathbb T}F^*\widehat W\,\overline{\widehat P}\right|>X
$$
矛盾。两种符号合计 $O(YL^{O(1)})$ 个例外，结合第 5 节可得固定窗口及筛限的 (1)。

### 大谱估计的独立复算

以下给出上一段所用 Wang 估计在此特例的证明，以便核查 $X/T$ 是否造成额外的尺度限制。记
$r_P(h)=\sum_nP(n)P(n+h)$。它非负，和为 1，$r_P(0)=1/m_0$，支撑 $|h|\le X$。

**先删低弧和较小的 $F^*$。** 低弧由 (8) 和 Cauchy 处理。在 $B\ge X^\xi$ 且 $|F^*|\le 2C_0 X^{1+e_0}/B$ 的区域，用 $1_{\mathcal S}\le\sigma^{-2}|\widehat P|^2$。对每个 $q$，
$$
 \sum_{a\bmod q}|\widehat P(a/q+\beta)|^2
 \le q\left(m_0^{-1}+\sum_{h\ne0,\ q\mid h}r_P(h)\right).
$$
在 $q(1+X|\beta|)\ge X^\xi$ 上积分权 $(X/(q(1+X|\beta|)))^2$，得到 $O((X/q^2)\min(1,q/X^\xi))$。因此该区域在 $\mathcal S$ 内的 $|F^*|^2$ 积分
$$
 \ll \sigma^{-2}X^{1+2e_0}
 \left(\frac L{m_0}+X^{-\xi}\max_{1\le h\le X}\tau(h)\right)
 \ll X^{1-\epsilon_1}
$$
对某个固定 $\epsilon_1>0$ 成立。用 Cauchy 对 $\widehat W$ 得幂节省。令 $\mathcal U$ 为 $\mathcal S$ 中剩下的部分，$C_0$ 取自 (8) 对 $F^*$ 的上界。则在 $\mathcal U$ 同时有 $|F^*|\le2|F_d^*|$，对每个 $1\le d\le X$ 成立。

**逐矩形作 Fejér 与 Schur 估计。** 取 (9) 的一个矩形，$D_H(t)=\sum_{H\le n<2H}e(nt)$，
$$
 K_{2M}(t)=(2M)^{-1}\left|\sum_{j=0}^{2M-1}e(jt)\right|^2
 =\sum_j k(j)e(jt), \qquad k(j)=(1-|j|/(2M))_+.
$$
按 Wang (6.2) 定义非负行和
$$
 \mathcal R(\alpha)=\int_{\mathbb T}|\widehat P(\gamma)|^2
 \sum_{H\le n<2H}\sum_{p'\in\mathcal P_H}K_{2M}(n\alpha-p'\gamma)\,d\gamma .
$$
对任何可测 $\mathcal V\subset\mathcal S$ 有
$$
 \int_{\mathcal V}|T_a|^2\le4\sigma^{-2}\|a\|_2^2\sup_{\alpha\in\mathcal V}\mathcal R(\alpha). \tag{10}
$$
取单位 $L^2(\mathcal V)$ 测试函数 $z$。在长轴 $u$ 上 Cauchy，把剩下的平方和以 $1_{[M,2M)}(u)\le4k(u-\lfloor3M/2\rfloor)$ 扩大。展开后移位产生的相位绝对值为 1，核由 $K_{2M}$ 给出。先对两个素数指标 $p,p'\in\mathcal P_H$ 的对称非负核应用 $2|z(\alpha)z(\gamma)|\le |z(\alpha)|^2+|z(\gamma)|^2$，剩下行积分的上确界。再以 $\sigma^{-2}|\widehat P(\gamma)|^2$ 扩大 $\gamma$ 的积分范围，并仅把外指标 $p$ 扩大到全整数段。这样内指标仍为素数，得到 (10)。

在 $\mathcal U$ 内 $\mathcal R<vH$ 的部分，(10) 得平方积分 $\ll\sigma^{-2}MvH\ll X L^{-A_*}$。与 $F^*$ 相乘积分后即使合计 $O(L^3)$ 的系数也 $\ll X/L$。

**高行的关键换算。** 令 $\mathcal G=\{\alpha\in\mathcal U:\mathcal R(\alpha)\ge vH\}$。展开核得
$$
 \mathcal R(\alpha)=H\#\mathcal P_H/m_0+
 \sum_{p'\in\mathcal P_H}\sum_{j\ne0}k(j)r_P(jp')D_H(j\alpha).
$$
对角项至多 $H^2/m_0\le vH/4$。所以在 $\mathcal U$ 上，
$$
 \tfrac34 vH\,1_{\mathcal G}(\alpha)
 \le\sum_{h\ne0} r_P(h)
 \sum_{\substack{p'\in\mathcal P_H\\p'\mid h}}
 |D_H((h/p')\alpha)|.
$$
这里 $d=|h|/p'\le X/H$，所以 $1/H\ge d/X$，正好可用 (6)。按 $\|d\alpha\|$ 从 $1/H$ 到 $1/2$ 作二进分层，用 $|D_H|\ll\min(H,1/\|d\alpha\|)$ 与 $\mathcal U$ 上的 $|F^*|\le2|F_d^*|$ 得
$$
 \int_{\mathcal U}|F^*|^2 |D_H(d\alpha)|\,d\alpha
 \ll XL^C\left(\log(2H)+H/T\right).
$$
每个非零 $|h|\le X$ 只有 $O_\eta(1)$ 个 $p'\ge H>X^\eta/2$ 的素因子。除去左侧的 $vH$，得
$$
 \int_{\mathcal G}|F^*|^2
 \ll_\eta \frac{XL^C}{v}\left(\frac{\log(2H)}H+\frac1T\right)
 \ll X^{1-\eta}L^{O(1)}. \tag{11}
$$
这就是 $X/T$ 的作用位置。即使 $H>T$，分母 $H$ 仍会消去 $H/T$ 中的 $H$。与 $T_a$ 用 Cauchy，单个模态至多 $X^{1-\eta/2}L^{O(1)}$，汇总仍是幂节省。结合低行和删弧估计，得 $\int_{\mathcal S}|F^*\widehat W|\ll X/L$，完成复算。

## 8　所有窗口、所有筛限和局限

取 $B_0=A+20$，对四个区间端点用步长 $X/L^{B_0}$，对 $T,U$ 用公比 $1+L^{-B_0}$，并保留两侧域端点。网格大小为 $L^{O_A(1)}$，每个网格元素先用固定参数结论，再并例外集。对每个 $N$，移动窗口损失 $O(1+X/L^{B_0})$，移动筛限 $T$ 的损失不超过
$$
 \sum_{T<p\le T(1+L^{-B_0})}\frac{2X}{p}
 \ll X/L^{B_0}+X/T.
$$
在此处 $X/T$ 是逐 $N$ 的计数误差，由 $T\ge X^\eta$ 得任意固定对数阶节省，和 (11) 的平方积分用途相互独立。连续主项由 $A_j$ 的分段导数有界、单素层在对应区间恒过筛、$\mathfrak S(N)\ll L^{O(1)}$ 控制，具体用 $O(L^2)$ 已足够。于是得到 (1)。

**适用域。** $X^{1/k}$ 来自最小素因子短轴和高行对角项 $H^2/m_0$。固定 $\eta$ 可以任意小，无需 $\eta>1/15$，也无需 $T\ge X^{1-1/k}$。若只有 $T=X^{o(1)}$，则 (6) 中的 $1/T$ 未必能作为固定正幂输入。同样，当 $U$ 不足较大对数幂时短轴下限可能失效。本证明不外推到这些情形。$k=3$ 的例外指数为 $1/3$，与需要控制两素数配对的逐目标问题仍有区别。
