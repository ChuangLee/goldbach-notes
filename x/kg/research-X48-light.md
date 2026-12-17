# X48 独立复核稿 · 直接切弧和最小素因子带

2026-12-15　[推过 · 待复核]　由[短轴稿](research-X48-short.md)重新推导。高弧使用 [Yafu Wang 定理 6.1 证明，(6.2)–(6.5)](https://hexagonmath.org/pdf/2612.00686v1#page=26) 的 Fejér 核与 Schur 行和。这里改用整个低弧上的真实乘积层展开，高弧上对每个周期模型直接消去它的低频质量。这样省去截断 Ramanujan 模型和 Wang 对目标概率平方和的固定幂前提。单轴解析输入是 [Lagarias–Soundararajan 引理 5.3，式 (5.4)–(5.5)](https://arxiv.org/pdf/1102.4911#page=21)。原项目的乘法展开和逐最大公因数公式见[例外稿第 2–3 节](research-X48-exceptions.md)。

## 1　结论

假设 Dirichlet GRH。固定 $0<c<1$、$0<\eta<1/2$、整数 $\ell\ge1$、$k\ge2$ 和 $A>0$，记 $L=\log X$。写
$$
 B_{j,T}(n)=1_{\Omega(n)=j,\ P^-(n)>T},\qquad B_{*,T}(n)=1_{P^-(n)>T}\quad(n>1).
$$
$\Omega$ 计重。定义
$$
 b_{j,T}(y)=\frac{A_j(\log y/\log T)}{\log y},\qquad b_{*,T}(y)=\sum_{j\ge1}b_{j,T}(y).
$$
$A_1(u)=1_{u>1}$，$j\ge2$ 时 $A_j(u)=0$ 于 $u\le j$，其后 $A_j'(u)=A_{j-1}(u-1)/(u-1)$。每个 $y$ 的和有限。令 $e(x)=\exp(2\pi i x)$，
$$
 c_q(N)=\sum_{a\bmod q}^{*}e(aN/q),\qquad
 \mathfrak S(N)=\sum_{q\ge1}\frac{\mu(q)^2 c_q(N)}{\varphi(q)^2}.
$$

存在固定 $B,D$。任取 $L^B\le V_*\le X^{1-\eta}$。在 $X<N\le2X$ 的偶数中删去 $O(V_*L^D)$ 个以后，同时对
$$
 L^B\le T\le X^{1-\eta},\quad L^B\le U\le V\le V_*,\quad
 J,K\subset[cX,2X]\ \text{任意区间},\quad j\in\{k,*\}
$$
有
$$
 \sum_{\substack{m+n=N\\m\in J,\ n\in K}}
 (B_{j,U}-B_{j,V})(m) B_{\ell,T}(n)
 =
 \mathfrak S(N)\int_{J\cap(N-K)}
 (b_{j,U}-b_{j,V})(y)b_{\ell,T}(N-y)\,dy+O(XL^{-A}).
 \tag{1}
$$
等价地，第一端取 $U<P^-(m)\le V$，可指定 $\Omega(m)=k$，也可完全放开。若 $V_*=L^{B'}$，$B'\ge B$ 固定，例外至多多对数个。两端给多对数下限而第一端没有小因子上限时，固定 $k$ 可取 $V_*=(2X)^{1/k}$，得 $O(X^{1/k}L^D)$ 个例外。例外多对数的条件要保留。全秩的另一种用法见第 7 节。

例如 $U=L^B,\ V=V_*=2L^B,\ k=2,\ \ell=1$，在 $|J\cap(N-K)|\gg X$ 时取 $A\ge3$，除多对数个例外外，计数为
$$
 (1+o(1))\mathfrak S(N)|J\cap(N-K)|\frac{\log 2}{B L^2\log L}.
$$
这是因为 $A_2(u)=\log(u-1)$ 于 $u>2$，两项之差为 $\log(1+\log 2/\log U)+O(1/L)$。此例先固定目标精度，再按证明选择足够大的常数 $B$。

以下取 $V_*\le(2X)^{1/2}$，因为第一端的素数大于 $X^{1-\eta}$，在两个筛限的差中消去，所有合数的最小素因子至多 $\sqrt{2X}$。固定秩时也可缩到 $(2X)^{1/k}$。若筛限双双超界，相应差恒为零。对 $j=*$ 的连续密度，上述断言由定义同样成立。记
$$
 W=1_J(B_{j,U}-B_{j,V}),\quad Z=1_K B_{\ell,T},\quad \rho=1_K b_{\ell,T}.
$$
$\widehat f(\alpha)=\sum_n f(n)e(n\alpha)$，测度按同一符号积分。下文 $L^C$ 表示固定次对数上界，$C$ 可增大，依固定参数和目标精度。明确取 $B$ 之前的这些指数均可独立于 $B$。所有结论先固定窗与筛限，再取网格并集。

## 2　乘积密度与截秩

用 $R$ 表示任一筛限，$R\ge L^B$。记 $\lambda=1_{R<y\le4X}\,dy/\log y$，$\nu_d=\sum_{R<p\le4X,\ p\nmid d}\delta_p-\lambda$。模 $d\le X$ 的特征 $\chi$ 对应的各轴为 $\Pi_i(\chi)=\sum_{R<p\le4X}\chi(p)^i\delta_{p^i}$。以 $*_m$ 表示正实数上的乘法卷积，在 $1<y\le4X$，
$$
 \sum_n B_{r,R}(n)\chi(n)\delta_n
 =[z^r]\exp_{*_m}\left(\sum_{i\ge1}z^i\Pi_i(\chi)/i\right).
 \tag{2}
$$
逐素数展开几何级数即可。主特征时拆 $\Pi_1=\lambda+\nu_d$，所有含 $\lambda$ 的项记作 $D_{r,d}(y)\,dy$，筛限 $R$ 从上下文读取。全连续项 $\lambda^{*_m r}/r!$ 的密度正是 $b_{r,R}$。在 $\sum z_i=1,\ z_i>\log R/\log y$ 上对 $1/(r!\log y\prod z_i)$ 关于前 $r-1$ 个坐标积分，再对 $\log y/\log R$ 求边界导数即得递推。

以下估计对所有 $d$ 一致，BV 范数为上界加总变差，可在 $[2,3X]$ 上取用。取密度核给出的代表元，有
$$
 \sum_{r\ge1}(\|D_{r,d}\|_{\rm BV}+\|b_{r,R}\|_{\rm BV})\ll L^C,\qquad
 \sum_{r\ge1}\|D_{r,d}-b_{r,R}\|_\infty\ll R^{-1/2}L^C .
 \tag{3}
$$
第二式用本质上确界已够。确切地，标出一枚 $\lambda$，其余乘积为 $v$，核为 $1_{R<y/v\le4X}/(v\log(y/v))$。去掉 $1/v$ 后，关于 $y$ 或任一余轴的上界及总变差皆为 $O(1)$。记 $m(\alpha)=\int |d\alpha(x)|/x$。由 Mertens，
$$
 m(\lambda)+m(\nu_d)\ll\log L,\qquad
 \sum_{i\ge2}m(\Pi_i)/i\ll1/R.
$$
逐项取绝对值后，余轴的总矩至多为 $\exp(m(\lambda)+m(\nu_d)+\sum_{i\ge2}m(\Pi_i)/i)\ll L^C$。这是把一枚 $\lambda$ 的选择数乘入指数级数后约去其阶乘。另标出一枚高幂轴，得到 $O(L^C/R)$。若没有高幂轴但含 $\nu_d$，再标出一枚 $\nu_d$，剩余矩仍如上界。对该有号轴最后积分，用 RH 素数定理及部分求和给出的任意区间质量 $|\int d\nu_d(x)/x|\ll R^{-1/2}L^C$，删 $p\mid d$ 另花 $O(L/R)$。选择轴只是乘上至多阶乘所允许的正整数，先对每个卷积估计后再求和，故 (3) 成立。

全秩端只在低弧需要截秩。给定任意固定精度 $C_0$，取 $J_0=\lceil C_1\log L\rceil$，$C_1$ 充分大，则
$$
 \#\{n\le 2X:P^-(n)>R,\ \Omega(n)>J_0\}
 \ll XL^2 2^{-J_0}\ll XL^{-2C_0},\qquad
 \sum_{r>J_0}\|b_{r,R}\|_\infty\ll L^2 2^{-J_0}.
 \tag{4}
$$
第一式用 $\sum_{n\le2X,\ P^-(n)>R}2^{\Omega(n)}/n\le\prod_{R<p\le2X}(1-2/p)^{-1}\ll L^2$。第二式标出一枚 $\lambda$ 后把其余连续矩在 $z=2$ 求和。故在任意弧集上对 $W$ 截秩的卷积误差由 Parseval 和 Cauchy 至多 $O(XL^{-C_0})$，连续尾也可按需压小。取 $C_0>A+10$ 且大于消除主密度和奇异级数对数损失所需的精度。截秩对固定层在充分大时没有作用。

### 扭和与局部均方

设 $Y\in[X^{4/5},2X]$，$I\subset[cY,2Y]$，只用 $2Y\le 3X$ 的情形。令
$$
 E_{\chi,I}=1_I\left(\sum_n B_{r,R}(n)\chi(n)\delta_n
 -1_{\chi=\chi_0}D_{r,d}(y)\,dy\right).
$$
对 $r\le J_0$，
$$
 \left|\int y^{-1/2-it}\,dE_{\chi,I}\right|
 \ll (C\log(X(2+|t|)))^{C(r+1)},\qquad
 |E_{\chi,I}(\mathbb R)|\ll \sqrt{Y} (CL)^{C(r+1)}.
 \tag{5}
$$
同 [短轴稿 §2](research-X48-short.md) 的证明，先把 (2) 右端与其连续轴拆分在整个正半轴上作卷积，限制到 $I$ 后与目标相同。未截区间的剩余卷积只含 $\nu_d$、非主单素数轴或高幂轴。前两种用 Lagarias–Soundararajan 引理 5.3，删高幂与非本原因子后作权 $y^{-1/2}/\log y$ 的部分求和，主极点就是连续轴。高幂用 $\sum_{p\le4X}p^{-i/2}\ll L$。每项因子数至多 $r$，(2) 的无权系数绝对和仅 $[z^r]\exp(\sum z^i/i)=1$。

把 $1_I$ 与固定绝对长度 1 的光滑核作加性卷积。对 $\log y$ 的 Fourier 变换为 $O(\min(1,|\tau|^{-1},Y|\tau|^{-2}))$。卷积只增固定个对数因子。具体地，置 $b=C(r+1)=O_{C_1}(\log L)$、$L_t=\log(X(2+|t|))$，在 $|\tau|\le X^2$ 估计 $\log(X(2+|t-\tau|))\ll L_t$，其外令 $|\tau|=X^2 e^u$，用 $(4L_t+u)^b\le(4L_t)^b e^{u/2}$。端点各长度 1 的差由原离散系数至多 1 和 (3) 直接控制。部分求和得到第二式。于是第二式（以及 $|t|\le X^{O(1)}$ 时的第一式）的损失至多 $\exp(O_{C_1}((\log L)^2))=X^{o(1)}$。这笔开销只在低弧带幂节省的误差中使用。

固定 $r=\ell$ 时，$I=K,\ Y=X$，对 $1/X\le h\le 1/2$ 还有
$$
 \int_{-h}^h|\widehat E_{\chi,K}(\beta)|^2\,d\beta\ll Xh L^C.
 \tag{6}
$$
取 $L^2$ 单位测试函数 $g$ 支撑于 $[-h,h]$，写 $G(y)=\int g(\beta)e(\beta y)\,d\beta$。取正半轴上紧支撑光滑函数 $\psi$ 在 $[c,2]$ 恒为 1。令 $H(\log y)=y^{1/2}\psi(y/X)G(y)$，则 $\|H\|_2\ll1$，$\|H'\|_2\ll1+Xh$。普通 Fourier 反演配合 (5)，以 $1+(t/(Xh))^2$ 为权用 Cauchy 和 Plancherel，得 $|\int G\,dE_{\chi,K}|\ll (Xh)^{1/2}L^C$。对偶即得 (6)。

## 3　低弧对每个目标成立

取 $Q=\lfloor X^{1/20}\rfloor$，低弧 $\mathfrak M$ 为所有约分分数 $a/q$、$q\le Q$ 周围 $|\beta|\le Q/(qX)$ 的并。这些弧互不相交，总长 $O(Q^2/X)$。余集为 $\mathfrak m$。将 $W$ 暂截至 $J_0$，两端均为有限层或层之差。对窗口 $I$ 和单层 $(r,R)$ 的低弧展开，写
$$
 V_q(\beta)=
 \sum_{\substack{d\mid q,\ P^-(d)>R\\ \Omega(d)<r}}
 \frac{\mu(q/d)}{\varphi(q/d)}
 \int_{I/d}D_{r-\Omega(d),q/d}(y)e(\beta d y)\,dy.
 \tag{7}
$$
约定 $P^-(1)=+\infty$。按 $d=(n,q)$ 写 $n=dm$，有 $(m,q/d)=1$ 和 $\Omega(n)=\Omega(d)+\Omega(m)$。当 $m=1$ 时 $n\le Q$，不在窗内。将 $e(am/(q/d))$ 在单位群展开，主系数 $\mu(q/d)/\varphi(q/d)$，系数绝对和至多 $\sqrt{q/d}$。由 (5) 及部分求和，
$$
 \widehat{1_I B_{r,R}}(a/q+\beta)=V_q(\beta)
 +O\!\left(X^{o(1)}\sqrt{Xq}(1+X|\beta|)\sum_{d\mid q}1/d\right).
$$
误差在低弧上一致 $\ll X^{1/2+o(1)}Q$，对 $r\le J_0$ 求和也如此。两端原和均 $\ll X$，故乘积误差逐 $N$ 积分仅 $O(X^{1/2+o(1)}Q^3)$。

对 $W,Z$ 分别用 $V_q^W,V_q^Z$ 表示相应线性组合。由 (3) 与 BV 积分，
$$
 |V_q^W(\beta)|+|V_q^Z(\beta)|
 \ll \frac{X L^C\tau(q)}{q(1+X|\beta|)}.
 \tag{8}
$$
这里每一项的尺度 $X/d$ 与 $1/\varphi(q/d)$ 合并，常数无须依赖 $J_0$。对 $a$ 求和得 $c_q(N)$。将 $\beta$ 积分延至实轴，代价
$$
 \ll \frac{XL^C}{Q}\sum_{q\le Q}\frac{(q,N)\tau(q)^2}{q}
 \ll X^{1+o(1)}/Q.
$$
最后一步按 $d\mid N$ 分组即可。

令 $R_0=L^B$。有非单位来源的模数必有一个 $p\mid q$ 满足 $p>R_0$。这些模数在主项和在准备代入的奇异级数中均可丢掉，总代价 $O(XL^C/R_0)$。具体地，令 $a_N(q)=(q,N)\tau(q)^2/q^2$，由乘法性和 $p^b\mid q$ 的局部因子，
$$
 \sum_{q\ge1}a_N(q)
 \le\prod_{p\mid N}(1+O(1/p))\prod_{p\nmid N}(1+O(1/p^2))
 \ll L^C.
$$
强制某个 $p>R_0$ 出现再求和，只增加
$O(\sum_{p\mid N,\ p>R_0}1/p+\sum_{p>R_0}p^{-2})\ll L/R_0$
这一因子。这里按**大素因子**删模，不能直接把所有 $q>R_0$ 都用 $\tau(N)/R_0$ 丢掉。

余下的 $q$ 只有 $d=1$，且 $D_{r,q}=D_{r,1}$。实轴 Fourier 反演给出两端密度的加法卷积，按 (3) 换成 $b$ 的代价 $\ll XL^C/\sqrt{R_0}$。由于 $\sum_{q>Q}|c_q(N)|/\varphi(q)^2\ll X^{o(1)}/Q$，补齐奇异级数后，用 (4) 复原全秩。只要 $B$ 够大，低弧积分对每个 $N$ 都等于 (1) 的主项加 $O(XL^{-A})$。

## 4　高弧上各周期的窄窗

令 $u_d(n)=d\,1_{(n,d)=1}/\varphi(d)$，$\rho$ 离散使用时按整数采样。对 $1\le d\le X,\ d/X\le w\le1/2$，先有
$$
 \int_{\|d\alpha\|\le w}|\widehat{Z-\rho u_d}(\alpha)|^2\,d\alpha
 \ll XL^C(w+1/T).
 \tag{9}
$$
从 $Z$ 删去 $(n,d)>1$ 的项，Parseval 平方代价至多 $\sum_{p\mid d,\ p>T}2X/p\ll XL/T$。写 $\alpha=a/d+\beta$，$a\bmod d$ 全取，$|\beta|\le h=w/d$。在单位剩余类 $s$ 中由步长 $d$ 的几何和与 BV 部分求和，
$$
 \sum_{n\equiv s\ (d)}\rho(n)e(\beta n)
 =d^{-1}\int\rho(y)e(\beta y)\,dy+O(L^C).
$$
实质是 $|d\beta|\le1/2$ 时任意区间上的几何和与对应积分差 $O(1)$。该单位类的真实和减模型和等于
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\overline{\chi(s)}\widehat E_{\chi,K}(\beta)
 +\frac{\widehat{\Delta_d}(\beta)}{\varphi(d)}
 +O\!\left(\frac d{\varphi(d)}L^C\right),\qquad
 \Delta_d=1_K(D_{\ell,d}-b_{\ell,T})\,dy .
$$
在 $a$ 上作加性正交，在 $s$ 上作乘法正交，积分后由 (6)、实轴 Plancherel 与 (3)，三项的平方代价分别是
$$
 \ll \frac d{\varphi(d)}\sum_{\chi\bmod d}XhL^C,\quad
 \ll\frac d{\varphi(d)}XL^C/T,\quad
 \ll hd\varphi(d)(d/\varphi(d))^2 L^C.
$$
合计给 (9)。主特征密度误差仅出现一次。

**周期模型的高弧质量。** 一致于 $d\le X$，
$$
 \int_{\mathfrak m}|\widehat{\rho u_d}(\alpha)|^2\,d\alpha
 \ll X^{1+o(1)} Q^{-1/2}.
 \tag{10}
$$
用 $u_d(n)=\sum_{s\mid d}\mu(s)c_s(n)/\varphi(s)$。把 $s>\sqrt Q$ 的项一起看作周期 $d$ 的函数。完整周期平方平均恰为 $\sum_{s\mid d,\ s>\sqrt Q}\mu(s)^2/\varphi(s)$，因为所有约分频率不同。窗口用 $O(X/d)$ 个周期覆盖，乘 $\|\rho\|_\infty^2$ 再作圆周 Parseval，得 $O(X^{1+o(1)}/\sqrt Q)$。

对 $s\le\sqrt Q$，高弧中 $\|\alpha+b/s\|\ge Q/(sX)$ 对每个约分的 $b/s$ 均成立。BV 给
$|\widehat\rho(\gamma)|\ll L^C\min(X,\|\gamma\|^{-1})$，故
$$
 \int_{\mathfrak m}
 \left|\varphi(s)^{-1}\sum_{b\bmod s}^{*}\widehat\rho(\alpha+b/s)\right|^2d\alpha
 \le\varphi(s)^{-1}\sum_b^*\int_{\mathfrak m}|\widehat\rho(\alpha+b/s)|^2\,d\alpha
 \ll XL^C s/Q.
$$
至多 $\tau(d)=X^{o(1)}$ 个 $s$，得到 (10)。令 $F=1_{\mathfrak m}\widehat Z$，合并两式即
$$
 \|F\|_2^2\le 2X,\qquad
 \int_{\|d\alpha\|\le w}|F(\alpha)|^2\,d\alpha
 \ll XL^C\big(w+1/T+X^{-1/50}\big).
 \tag{11}
$$
这里 $1/50<1/40$。这一步把 $d$ 的除数损失只放在有固定幂节省的量中。

## 5　直接把 Fejér 行和积分

对 $W$ 中的每个 $m$，写 $m=up$，$p=P^-(m)$。于是 $u>1$，$U<p\le V,\ p\le P^-(u)$，$up\in J$，定秩时再加 $\Omega(u)=k-1$。允许 $p=P^-(u)$，计重仍唯一。取整数二进段 $[M,2M),[H,2H)$ 分别容纳 $u,p$，非空段满足
$$
 MH\le 2X,\qquad U/2<H\le V_* .
$$
固定 $u$ 后，先把 $p$ 当整数，其余限制给出一条整数区间，再只取其中的素数。对这条区间在模 $4H$ 上展开，系数在 $-2H<j\le 2H$ 时一致 $\ll(1+|j|)^{-1}$。将此上界提作公共系数，余下归一化系数并入长轴。因此 $\widehat W$ 是
$$
 T_a(\alpha)=\sum_{M\le u<2M}\sum_{p\in\mathcal P_H}a(u)b(p)e(up\alpha),\qquad
 |a|,|b|\le1,\qquad\mathcal P_H=\mathbb P\cap[H,2H)
$$
的有限线性组合，所有矩形与模态的系数绝对和为 $O(L^3)$。

取任意复权 $P_N$ 支撑于 $(X,2X]$ 内整数，$\sum |P_N|=1$，$\widehat P(\alpha)=\sum P_Ne(N\alpha)$。令
$$
 K_{2M}(t)=\frac1{2M}\left|\sum_{j=0}^{2M-1}e(jt)\right|^2
 =\sum_{j\in\mathbb Z}k(j)e(jt),\quad k(j)=(1-|j|/(2M))_+,
$$
$$
 \mathcal R(\alpha)=\int_{\mathbb T}|\widehat P(\gamma)|^2
 \sum_{H\le n<2H}\sum_{p'\in\mathcal P_H}K_{2M}(n\alpha-p'\gamma)\,d\gamma .
$$
直接有
$$
 \left|\int_{\mathbb T} F(\alpha)T_a(\alpha)\overline{\widehat P(\alpha)}\,d\alpha\right|^2
 \le 4 M\int_{\mathbb T}|F(\alpha)|^2\mathcal R(\alpha)\,d\alpha .
 \tag{12}
$$
在 $u$ 上用 Cauchy，代价 $\|a\|_2^2\le M$。把余下平方和的 $u$ 段指示放大成 $4k(u-\lfloor3M/2\rfloor)$，再展开积分。移位相位模为 1，取绝对值后留下对称的非负核 $\sum_{p,p'\in\mathcal P_H}K_{2M}(p\alpha-p'\gamma)$。用
$$
 2|F(\alpha)F(\gamma)\widehat P(\alpha)\widehat P(\gamma)|
 \le |F(\alpha)|^2|\widehat P(\gamma)|^2+|F(\gamma)|^2|\widehat P(\alpha)|^2 .
$$
两项积分相同。此时才把外指标 $p$ 扩大到全部整数，保留内指标 $p'$ 为素数，得 (12)。这个顺序允许直接使用 (11)，无须设置大谱阈值。

令 $r_P(h)=\sum_N |P_N P_{N+h}|$，故 $\sum_h r_P(h)=1,\ r_P(0)=\|P\|_2^2$，支撑于 $|h|\le X$。记 $D_H(t)=\sum_{H\le n<2H}e(nt)$。展开核并把 $|\widehat P|^2$ 的第 $h$ 个系数以 $r_P(h)$ 控制，有
$$
 \mathcal R(\alpha)\le H^2\|P\|_2^2+
 \sum_{0<|h|\le X} r_P(h)\sum_{\substack{p'\in\mathcal P_H\\p'\mid h}}
 |D_H((h/p')\alpha)|.
$$
对内和令 $d=|h|/p'\le X/H$。从 $\|d\alpha\|\le1/H$ 到 $1/2$ 二进分层，$1/H\ge d/X$，用 (11) 和 $|D_H(t)|\ll \min(H,\|t\|^{-1})$ 得
$$
 \int|F|^2 |D_H(d\alpha)|\ll
 XL^C\big(\log(2H)+H/T+H X^{-1/50}\big).
$$
每个 $h\ne0$ 至多有 $O(L)$ 个可能的 $p'$。用 (12)、$MH\le2X$ 并在所有模态上以系数绝对值求和，再平方，即得
$$
 \left|\int_{\mathfrak m}\widehat Z\,\widehat W\,\overline{\widehat P}\right|^2
 \ll X^2 L^C
 \left(V_*\|P\|_2^2+\frac1U+\frac1T+X^{-1/50}\right).
 \tag{13}
$$
尤其 $H>T$ 的情形也成立。

取所有高弧 Fourier 系数模大于 $XL^{-A}$ 的偶数为集合 $E$。若有 $m_0=|E|>0$，在其上令 $P_N$ 的模为 $1/m_0$，相位取对应系数的相位。则 (13) 左侧大于 $X^2L^{-2A}$，$\|P\|_2^2=1/m_0$。取 $B>C+2A+2$，右侧后三项被吸收。于是 $m_0\ll V_* L^{C+2A}$，合并第 3 节得固定参数的 (1)。

## 6　同时取遍所有窗口与筛限

取 $\Delta=L^{-A-20}$。在窗口端点上取步长 $X\Delta$，在 $T,U,V$ 上取公比 $1+\Delta$，加入各自允许域的端点。$U,V$ 共用同一网格，向同一方向取整以保持次序。网格总大小为 $L^{O_A(1)}$。把网格的例外集取并。

逐 $N$ 移动端点损失 $O(1+X\Delta)$。任一筛限从 $R$ 增到 $R'\le(1+\Delta)R$，改变的离散配对数至多
$$
 2X\sum_{R<p\le R'}\frac1p\le 2X(\Delta+1/R).
 \tag{14}
$$
这里保留 $X/R$，因 $R\ge L^B$，选 $B>A+20$ 足够。

连续主项可直接控制变化率。令 $a(u)=\sum_{r\ge1}A_r(u)$，则 $a(u)=1$ 于 $1<u\le2$，而在 $u>2$ 有 $a'(u)=a(u-1)/(u-1)$。由逐单位区间归纳，$0\le a(u)\le u$ 且 $0\le a'(u)\le1$ 在分段意义成立。每个 $A_r$ 的非负导数也不超过 1。在 $y\in[cX,2X]$ 上 $R\le X^{1-\eta}$ 保证 $u>1$，不碰单素数层的跳跃。于是对每个 $r$ 以及 $*$，
$$
 0\le b_{r,R}(y)\le 1/\log R,\qquad
 |b_{r,R'}(y)-b_{r,R}(y)|
 \le \frac{\log(R'/R)}{\log R\,\log R'} \le \Delta.
 \tag{15}
$$
又 $\mathfrak S(N)\ll L^2$，例如由素数 Euler 因子和 Mertens 即得。故移动网格主项的损失为 $O(XL^2\Delta)$。选 $B$ 大于以上以及 (3)、(7)–(9)、(13) 的全部误差要求，即可固定 $D$。这同时允许各参数依 $N$ 选择。

## 7　全秩端还可只设下限

在 $j=*$ 情形可把 (1) 的第一端改成单独的 $B_{*,V}$ 和 $b_{*,V}$，例外仍为 $O(V_*L^D)$，其中 $L^B\le V\le V_*$。这里不强制精确秩。若 $V_*>\sqrt{2X}$，第一端 $V>\sqrt{2X}$ 时等于单素数层，按下述基准式减去至 $\sqrt{2X}$ 的带即可。

只需证 $R_0=L^B$ 时的基准式对每个偶数成立，再减去 $R_0<P^-\le V$。取 $I=K\cap(N-J)$。窗内端点大于 $R_0$，可忽略 $1$。$n\in I$ 先满足 $B_{\ell,T}(n)=1$，其中 $T\ge R_0$，所以对 $p\le R_0$，$p\mid N$ 时自动有 $p\nmid N-n$。对其余小素数作 Bonferroni 截断，取相邻的奇偶两阶 $m,m+1$，$m=\lceil C_2\log L\rceil$。涉及的所有平方自由 $d$ 满足 $d\le R_0^{m+1}=X^{o(1)}$ 且 $(d,N)=1$。由 (5) 与特征正交，
$$
 \sum_{\substack{n\in I\\ n\equiv N\ (d)}} B_{\ell,T}(n)
 =\frac{1}{\varphi(d)}\int_I D_{\ell,1}(y)\,dy+O(\sqrt X L^C).
$$
因为 $p\mid d$ 时 $p\le R_0\le T$，此处 $D_{\ell,d}=D_{\ell,1}$。余项按 $d$ 求和只有 $X^{1/2+o(1)}$。截断的主因子和完整乘积的差至多
$\sum_{j\ge m}(\sum_{p\le R_0,\ p\nmid N}1/(p-1))^j/j!$。
因括号内为 $O(\log\log R_0)=o(\log L)$，该尾和小于任意固定负次对数。于是 (3) 允许用 $b_{\ell,T}$ 替换密度，所得主项为
$$
 \int_I b_{\ell,T}(y)\,dy
 \prod_{\substack{p\le R_0\\p\nmid N}}\left(1-\frac1{p-1}\right)
 +O(XL^{-A}).
$$
有限积等于
$\prod_{p\le R_0}(1-1/p)\prod_{p\le R_0}(1+c_p(N)/(p-1)^2)$。
第二乘积与 $\mathfrak S(N)$ 的差由第 3 节的大素因子界控制。

对第一乘积还需要任意对数阶精度。可完全用上面的工具。任意区间 $I'\subset[cX,2X]$ 中粗数 $B_{*,R_0}$ 的计数，一面用同样的 Bonferroni 截断作普通整点计数，得
$$
 |I'|\prod_{p\le R_0}(1-1/p)+O(XL^{-C_3}).
$$
另一面由 (3)–(5) 在模 1 上逐层求和，得 $\int_{I'} b_{*,R_0}(y)\,dy+O(XL^{-C_3})$。这里 $C_3>A+10$，事先加大 $C_0,B$ 即可，$O(J_0\sqrt X X^{o(1)})$ 有固定幂节省。两式相减，对 $I'=N-I$ 的任意子区间都成立。以 $b_{\ell,T}(N-y)$ 作 BV 部分求和，因为 (15) 给出有界密度且 $\int_{cX}^{2X}|b'_{\ell,T}(y)|dy\ll1$，可将第一乘积换为积分中的 $b_{*,R_0}(N-y)$。这证明基准式，也证明单独全秩端的结论。

**范围。** 另一端 $Z$ 在 (6) 要求固定秩，有限个固定秩可线性相加。若 $T\ge X^\delta$ 且 $\delta>0$ 固定，则该端本就至多固定多层。两端同时放开到多对数筛限且均不限秩，(6) 的对数指数不再由此证明控制。[附录](research-X48-light-all.md)用特征平均替换 (6)，将控制推广到两端所有层的绝对误差和。
