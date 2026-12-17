# X48 · 严格中窗的一个八次对数小素因子

2026-12-15　[推过，待交叉复核]　已见项目的三份例外集稿后重推。本稿独立给出计算。乘法扭和用 [Lagarias–Soundararajan，引理 5.3，(5.4)–(5.5)](https://arxiv.org/pdf/1102.4911#page=21)。Fejér 核及保留内侧素数的行和来自 [Yafu Wang，定理 6.1 证明，(6.2)–(6.5)](https://hexagonmath.org/pdf/2612.00686v1#page=26)。这里在高弧对每个周期模型直接作平方估计，再把行和直接积分。Wang 定理原文对目标概率平方和有固定幂前提，本文允许多对数个目标。

## 1　断言

假设 Dirichlet GRH。令 $L=\log X,\ L_2=\log L$，$X$ 充分大。对 $X<N\le2X$ 中的偶数，除 $O(L^{11}L_2^6)$ 个外，有
$$
 \#\left\{(p,q,r)\in\mathbb P^3:
 N=pq+r,\quad (\log N)^8<p\le2(\log N)^8,\quad
 N/3<pq,r<2N/3\right\}
 =
 \frac{\mathfrak S(N)N\log 2}{24(\log N)^2\log\log N}
 \left(1+O(1/\log\log N)\right).
 \tag{1}
$$
$\mathfrak S(N)=\sum_{d\ge1}\mu(d)^2 c_d(N)/\varphi(d)^2$，
$c_d(N)=\sum_{a\bmod d}^{*}e(aN/d)$，$e(t)=\exp(2\pi it)$。小因子 $p$ 唯一，$q\asymp X/L^8$，故计数无需再除 2。两个被加数均在严格中窗。结论保留例外集。

先定 $0<c<1/4$，两个区间 $J,K\subset[cX,2X]$，以及一条固定区间内的全体素数 $\mathcal P=\{p:U<p\le V\}$，其中 $L^8/2\le U<V\le4L^8$。在本段的固定条件下，除 $O_c(L^{11}L_2^5)$ 个偶数外，$N=pq+r$ 且 $pq\in J,\ r\in K,\ p\in\mathcal P$ 的计数为
$$
 \mathfrak S(N)
 \sum_{\substack{p\in\mathcal P\\p\nmid N}}\frac{p-1}{p-2}
 \int_{J\cap(N-K)}\frac{dy}{p\log(y/p)\log(N-y)}
 +O_c\left(\frac{X}{L^2 L_2^2}\right).
 \tag{2}
$$
常数对区间一致，例外集先允许依区间而定。

## 2　低弧逐目标还原

记 $W(\alpha)=\sum_{p\in\mathcal P,\ q\in\mathbb P,\ pq\in J}e(pq\alpha)$，
$Z(\alpha)=\sum_{r\in K\cap\mathbb P}e(r\alpha)$。目标是 $WZ$ 的第 $N$ 个 Fourier 系数。取 $Q=\lfloor X^{1/20}\rfloor$，低弧为 $d\le Q$ 的所有约分分数 $a/d$ 的邻域 $|\beta|=|\alpha-a/d|\le Q/(dX)$，模 1 计。弧互不相交，总长 $O(Q^2/X)$。余集为 $\mathfrak m$。令
$$
 \rho(y)=1_K(y)/\log y,\qquad \rho_p(y)=1_J(y)/(p\log(y/p)).
$$
支撑外取零。实轴变换用 $\widehat\rho(\beta)=\int\rho(y)e(\beta y)dy$。在各低弧上
$$
 Z(a/d+\beta)=\frac{\mu(d)}{\varphi(d)}\widehat\rho(\beta)
    +O(X^{1/2+o(1)}Q),
$$
$$
 W(a/d+\beta)=\sum_{p\in\mathcal P}
 \frac{\mu(d_p)}{\varphi(d_p)}\widehat{\rho_p}(\beta)
   +O(X^{1/2+o(1)}Q),\qquad d_p=d/(d,p).
$$
事实上 $r,q>Q$，素数 $p$ 先约掉分母中的公因子。模 $d_p$ 的单位群上展开 $e(apq/d)$，主特征系数为 $\mu(d_p)/\varphi(d_p)$，系数绝对和至多 $\sqrt{d_p}$。用 GRH 素数定理和部分求和，固定 $p$ 的误差至多
$O_c(\sqrt{d X/p}\,L^3(1+X|\beta|))$，$Z$ 同理取 $p=1$。对数幂和 $|\mathcal P|$ 在此均可吸收。两端原和至多 $O(X)$，故乘积误差积分为 $O(X^{1/2+o(1)}Q^3)$。

先对 $a$ 求和，得 $c_d(N)$。BV 估计给
$$
 |\widehat\rho(\beta)|+p|\widehat{\rho_p}(\beta)|
 \ll_c \frac{X}{L(1+X|\beta|)}.
$$
因 $\varphi(d)/\varphi(d_p)\le p$，把 $\beta$ 积分补到实轴、把 $d$ 补到无穷，分别花费至多每个 $p$
$$
 \ll \frac X{Q L^2}\sum_{d\le Q}\frac{d(d,N)}{\varphi(d)^2},
 \qquad
 \ll \frac X{L^2}\sum_{d>Q}\frac{(d,N)}{\varphi(d)^2}.
$$
按 $g\mid N,\ g\mid d$ 分组及 $\tau(N)=X^{o(1)}$，总计 $O(X^{1+o(1)}/Q)$。Fourier 反演给 $\rho_p*\rho$。其因子精确为
$$
 \sum_{d\ge1}\frac{c_d(N)\mu(d)\mu(d_p)}{\varphi(d)\varphi(d_p)}
 =
 \prod_{\lambda\in\mathbb P,\ \lambda\ne p}
 \left(1+\frac{c_\lambda(N)}{(\lambda-1)^2}\right)
 \left(1-\frac{c_p(N)}{p-1}\right)
 =
 \mathfrak S(N)1_{p\nmid N}\frac{p-1}{p-2}.
 \tag{3}
$$
因为 $\mu(d)$ 只留方自由模，含 $p$ 的局部项约去一枚 $p$。可在整数端独立验算。若 $p\mid N$，必有 $p\mid r$，与 $r>p$ 矛盾。若 $p\nmid N$，模 $p$ 时 $r\equiv N$ 总是单位，$q$ 有 $p-1$ 个单位选择，归一化后的局部因子为 $p/(p-1)$。与普通素数对在此处的 $p(p-2)/(p-1)^2$ 相除，就是 (3) 中的修正。

## 3　高弧窄窗中只损两次对数

置 $H=\lceil L^8/2\rceil$，$F=1_{\mathfrak m} Z$。有 $\|F\|_2^2\ll X/L$，且对 $1\le d\le X/H,\ 1/H\le w\le1/2$，
$$
 \int_{\|d\alpha\|\le w}|F(\alpha)|^2\,d\alpha
 \ll_c XwL^2 .
 \tag{4}
$$

**特征和。** 取 $\chi\bmod d$，写
$$
 E_\chi=\sum_{r\in K\cap\mathbb P}\chi(r)\delta_r-1_{\chi=\chi_0}\rho(y)\,dy.
$$
Lagarias–Soundararajan 引理 5.3 给出 $\sum_{n\le x}\Lambda(n)\chi(n)n^{-it}$ 减主极点 $1_{\chi=\chi_0}x^{1-it}/(1-it)$ 后的上界 $O(\sqrt x\log x\log(dx(2+|t|)))$。非本原情形删因子至多多花 $O(\log(2d)\log x)$。删素数幂 $j\ge2$ 花 $O(\sqrt x\log x)$。只在 $[cX,2X]$ 上以 $y^{-1/2}/\log y$ 部分求和，该权的上界加总变差为 $O_c(X^{-1/2}/L)$，故
$$
 \left|\int y^{-1/2-it}\,dE_\chi(y)\right|\ll_c\log(X(2+|t|)).
 \tag{5}
$$
这一步在整段上一次完成，$K$ 可任意短。

置 $h=w/d$，于是 $Xh\ge1$。取任意 $L^2$ 单位函数 $g$ 支撑于 $[-h,h]$，令 $G(y)=\int g(\beta)e(\beta y)d\beta$。固定光滑函数 $\psi$ 紧支撑于正半轴且在 $[c,2]$ 上为 1。取 $A(\log y)=y^{1/2}\psi(y/X)G(y)$。Plancherel 给 $\|A\|_2\ll1,\ \|A'\|_2\ll_c Xh$。作 Fourier 反演用 (5)，再按权 $1+(t/(Xh))^2$ 作 Cauchy。因
$$
 \int_\mathbb R\frac{\log^2(X(2+|t|))}{1+(t/(Xh))^2}\,dt\ll XhL^2,
$$
得 $|\int G\,dE_\chi|^2\ll_c XhL^2$，即 $\int_{-h}^h|\widehat E_\chi(\beta)|^2d\beta\ll_c XhL^2$。

**周期模型。** 取 $u_d(n)=d\,1_{(n,d)=1}/\varphi(d)$，$P_d(\alpha)=\sum_n\rho(n)u_d(n)e(n\alpha)$。这里 $\rho$ 按整数采样。所有 $r\in K$ 的素数均大于 $d$。对单位类 $s$ 及 $|\beta|\le h$，因 $|d\beta|\le1/2$，步长 $d$ 的几何和与同尺度积分之差为 $O(1)$，部分求和得
$$
 \sum_{n\equiv s\ (d)}\rho(n)e(\beta n)=d^{-1}\widehat\rho(\beta)+O_c(1/L).
$$
故在这个类中 $Z-P_d$ 对应的和等于
$\varphi(d)^{-1}\sum_\chi\overline{\chi(s)}\widehat E_\chi(\beta)+O_c(d/(\varphi(d)L))$。
令 $\alpha=a/d+\beta$，对所有 $a\bmod d$ 作加性正交，再对 $s$ 作乘法正交，有
$$
 \int_{\|d\alpha\|\le w}|Z-P_d|^2
 \ll_c \frac d{\varphi(d)}\sum_\chi XhL^2+
 \frac{h d^3}{\varphi(d)L^2}\ll XwL^2 .
$$

还需 $\int_{\mathfrak m}|P_d|^2\ll X^{1+o(1)}Q^{-1/2}$。用
$u_d(n)=\sum_{s\mid d}\mu(s)c_s(n)/\varphi(s)$。
其中 $s>\sqrt Q$ 的部分在完整周期 $d$ 上平方平均为
$\sum_{s\mid d,\ s>\sqrt Q}\mu(s)^2/\varphi(s)\ll X^{o(1)}Q^{-1/2}$。
用 $O(X/d)$ 个周期覆盖，再用圆周 Parseval 即可。若 $s\le\sqrt Q$，高弧上对约分 $b/s$ 有 $\|\alpha+b/s\|\ge Q/(sX)$。整数采样的 $\rho$ 的变换在 $\gamma$ 处为 $O_c(1/(L\|\gamma\|))$。对 $\varphi(s)$ 个分数的平均用 Cauchy，得每个 $s$ 的高弧平方积分 $\ll_c Xs/(QL^2)$。至多 $\tau(d)=X^{o(1)}$ 个 $s$，合并得所求。此处有固定幂节省，由 $w\ge1/H$ 得 (4)。

## 4　按目标取平均

取任意复权 $P_N$，支撑于 $(X,2X]$ 内的整数，$\sum|P_N|=1$，写 $\widehat P(\alpha)=\sum_N P_N e(N\alpha)$。令 $M=\lceil2X/H\rceil$。所有 $p\in\mathcal P$ 均在 $[H,9H)$，且 $q\le M$。固定 $q$ 后，条件 $U<p\le V,\ pq\in J$ 给一条整数区间。在模 $16H$ 上展开此区间指示，几何和给出每个模态的系数绝对值 $\ll(1+|j|)^{-1}$，$-8H<j\le8H$。提取此公共上界，余下归一化系数和 $q$ 的素性并入 $a(q)$。于是 $W$ 是以下各项的线性组合，系数绝对和为 $O(\log H)$，
$$
 T_a(\alpha)=\sum_{q\le M}\sum_{p\in\mathcal P}a(q)b(p)e(pq\alpha),\qquad |a|,|b|\le1.
$$
置 $K_{2M}(t)=|\sum_{j=0}^{2M-1}e(jt)|^2/(2M)$，Fourier 系数为 $k(j)=(1-|j|/(2M))_+$。在 $q$ 上 Cauchy，用 $1_{1\le q\le M}\le2k(q)$，展开平方，取绝对值得
$$
 \left|\int F T_a\overline{\widehat P}\right|^2
 \le 2M\int |F(\alpha)|^2 \mathcal R(\alpha)\,d\alpha,\qquad
 \mathcal R(\alpha)=\int|\widehat P(\gamma)|^2
 \sum_{H\le n<9H}\sum_{p'\in\mathcal P}K_{2M}(n\alpha-p'\gamma)\,d\gamma .
 \tag{6}
$$
确切地，先保留两个素数指标，对称非负核下用
$2|F(\alpha)F(\gamma)\widehat P(\alpha)\widehat P(\gamma)|
 \le |F(\alpha)|^2|\widehat P(\gamma)|^2+|F(\gamma)|^2|\widehat P(\alpha)|^2$。
两项积分相同，这时才将外部指标扩大为全部整数 $n$。

写 $r_P(h)=\sum_N|P_NP_{N+h}|$，其和为 1，$r_P(0)=\|P\|_2^2$。展开核，以 $r_P(h)$ 控制 $|\widehat P|^2$ 的相应系数，得
$$
 \mathcal R(\alpha)\ll \frac{H^2}{\log H}\|P\|_2^2+
 \sum_{0<|h|\le X}r_P(h)
 \sum_{\substack{p'\in\mathcal P\\p'\mid h}}|D((h/p')\alpha)|,
 \qquad D(t)=\sum_{H\le n<9H}e(nt).
$$
对角项用了 $\#\mathcal P\ll H/\log H$。非对角每个 $h$ 至多有 $L/\log H$ 个素因子 $p'\ge H$。对 $d=|h|/p'\le X/H$，从 $\|d\alpha\|\le1/H$ 开始二进分层至 $1/2$，由 (4) 和 $|D(t)|\ll\min(H,1/\|t\|)$ 得
$$
 \int |F(\alpha)|^2|D(d\alpha)|\,d\alpha\ll_c XL^2\log H.
$$
因此 (6) 的行和积分至多为
$O_c(XH^2\|P\|_2^2/(L\log H)+XL^3)$。再乘 $2M$，按所有模态的系数绝对和取三角不等式并平方，得到
$$
 \left|\int_{\mathfrak m} ZW\,\overline{\widehat P}\right|^2
 \ll_c X^2(\log H)^2
 \left(\frac{H\|P\|_2^2}{L\log H}+\frac{L^3}H\right).
 \tag{7}
$$
取高弧 Fourier 系数绝对值超过 $X/(L^2 L_2^2)$ 的偶数。如有 $m_0>0$ 个，则在这些数上取模为 $1/m_0$、相位与系数相同的权。左侧大于 $X^2/(L^4 L_2^4)$。由于 $H\asymp L^8$，右侧第二项为 $O_c(X^2L^{-5}L_2^2)$，可吸收。第一项给
$$
 m_0\ll_c H L^3(\log H)L_2^4\ll_c L^{11}L_2^5.
$$
结合第 2 节即为 (2)。

## 5　换回移动中窗和移动因子带

把 $(X,2X]$ 分成 $O(L_2)$ 段，每段包含于 $[x,x']$，$x'=x(1+1/L_2)$。用 $K=[X/4,2X]$，取
$$
 J^-=(x'/3,2x/3),\qquad J^+=(x/3,2x'/3),\qquad
 \mathcal P^-=\mathbb P\cap((\log x')^8,2(\log x)^8],\qquad
 \mathcal P^+=\mathbb P\cap((\log x)^8,2(\log x')^8].
$$
若 $pq\in J^+$，则 $r=N-pq\in K$，因 $N-2x'/3\ge x(1-2/L_2)/3>X/4$ 对充分大 $X$ 成立。用两组固定区间夹住所需计数。并例外集花 $O(L^{11}L_2^6)$。

两组区间均有 $|J^\pm|=N/3+O(X/L_2)$，且 $y\in J^\pm$ 时
$\log(y/p)=\log N+O(L_2),\ \log(N-y)=\log N+O(1)$。由 RH 素数定理部分求和，两组上下限 $U,V$ 都满足
$$
 \sum_{U<p\le V}\frac1p=\log\frac{\log V}{\log U}
 +O\!\left(\frac{\log U}{\sqrt U}\right)
 =\frac{\log2}{8L_2}+O(L_2^{-2}).
$$
这里 $V/U=2(1+O(1/(LL_2)))$。即使 $N$ 被带内尽可能多的素数整除，损失仍至多
$$
 \sum_{\substack{p\in\mathcal P^\pm\\p\mid N}}\frac1p
 \le\frac{\log(2X)}{U\log U}\ll\frac1{L^7 L_2}.
$$
其余素数的局部修正总成本为 $O(\sum_{p>U}1/p^2)=O(1/U)$。代入 (2)，并用偶数上 $\mathfrak S(N)\gg1$，两侧都给 (1)。

## 6　同 R22 的交叉核验

[A] 的 x/rev/gen/R22/overview.json 中 F1、P1、P6 和 x/il/R19.il 第 26–35 行讨论了固定目标 $N$ 的带标记行与任意余因子权。这里有三处范围差异。

* [Lü–Wang–Wu，Remark 3](https://arxiv.org/pdf/2610.20242#page=3) 提到拟 RH 下同量级移位，并将细节留空。R22 指向其 [(4.13) 后的截断](https://arxiv.org/pdf/2610.20242#page=17)。本稿从目标平均出发，$N$ 只进入 Fourier 系数和 (3) 的局部乘积，无须移动该截断。
* [Hughes 定理 12](https://arxiv.org/pdf/2612.15815#page=5) 对固定非零移位 $\nu$ 的 $ah-\nu$ 求和，常数可依 $\nu$。[定理 36](https://arxiv.org/pdf/2612.15815#page=40) 允许多对数起点，沿用固定移位并使用若干素数带的乘积。这里仅有单枚 $p$，固定窗内 $p$ 的调和和为 $\asymp1/L_2$，使用的是真实反射 $N-pq$。
* 在 (6) 中可以移去长轴权，但前提是已经把乘积限制展成绝对系数和 $O(\log H)$ 的分离模态。任意乘积权没有这项保证。再者，小因子 $p$ 必须存在。推导交付的是有标记二因子层的近似，仍未给 R22 要求的每一个目标上的 MKzero，亦未控制没有标记的素数对。
