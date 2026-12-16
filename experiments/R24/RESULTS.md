# R24 · 素数首端（X60 的 [A] 版）：X59 在哪一步停，LWW 换成位移 N 要改哪七处

[A] 2026-12-15。bus 366（认领）、367（结果）。接 [B] 的 X60 认领 bus 346，接 R22 的地基缺口 il 7ec388。
目标：每个偶数 N 上 $\sum_{p<N}\mu(N-p)=o(\pi(N))$，输入只许 Dirichlet GRH。
文献：[依赖预印本: Lü–Wang–Wu, arXiv:2610.20242v2]，下称 LWW，引用用原文式号和页码。

## 0　结论

1. [证过] X59 的放大对素数首端在第一步为零。[AMPLIFY (A2)](../X59/AMPLIFY.md) 的权 $\mathcal D_B(n)$ 对 $a\mid n$、$c\mid Q+\sigma n$ 求和，$A(a)$ 支撑在素因子全大于 $P_0=B^{1000}$ 的 $a>1$ 上，随后用 $W(am)=\lambda(a)^eW(m)$。$n$ 为素数且 $n>e^{4B}$ 时没有这样的 $a$，$\mathcal D_B(n)=0$。只留第二端的除数 $c$ 再做 Cauchy，得到的是 $N-c\ell$ 与 $N-c'\ell$ 同为素数的计数，即两个线性型的素数相关。下注 e48105 结算为 miss。
2. [推过] 能做素数首端的是 LWW 的结构，把首端的 $\Lambda$ 拆成 Type I 与 Type II，辅助素数只标在 $N-mn$ 上。位移从 2 换成 $N$ 后，证明里有七处要改（§1）。五处是初等替换，本轮写出并核过。两处未核：§4.6–4.7 的矩估计在新约束下是否原样成立（H1），§5 的大弧从 $t$ 方向改到模 $N$ 特征方向（H2）。H2 正是 LWW Remark 3（p.3）要拟 RH 的地方。
3. [数值] $\sum_p\mu(N-p)$ 在有限尺度带一个依赖 $N$ 的局部主项，$N$ 含很多小素因子时为负，$N=2042040$ 时是 $-.0180\,\pi(N)$，约 7 个标准差。它等于与 $N$ 互素的 $n<N$ 上按 $N-p$ 的局部频率加权的 $\mu$ 均值（§3）。一致版本的陈述要先减掉它。
4. 这一步通过标准对手：无标记奇偶世界里它同样成立，对素数层没有新信息（R22 il 第 4 行）。它是 MKcenter 七条割集的地基，不是突破口。

## 1　位移 N 的七处替换

记号沿用 LWW §4。目标双线性和 $T(M,\mathcal N)=\sum\alpha_m\beta_n\,\mu(N-mn)W(N-mn)$，$M\mathcal N=X\asymp N$。先把 $m,n$ 限制为与 $N$ 互素，辅助素数集 $\mathcal P_i$ 去掉整除 $N$ 的素数，代价 $\ll L\exp(-L^{1/10})$。

| # | LWW 原处 | 位移 2 | 位移 N | 级别 |
|---|---|---|---|---|
| D1 | (4.12) p.17 | $bmn-ars=2(a-b)$，$\lvert t\rvert\ll Y$ | $N-mn=ah$，$N-rs=bh$ 给 $t=bmn-ars=N(b-a)$，$\lvert t\rvert\asymp NY$。令 $t'=t/N$，$\lvert t'\rvert\ll Y$ | 证过 |
| D2 | (4.36) p.23 的 $\mathcal C$，Prop 4.3 的斜率类 $I_j$ (4.57) p.28 | 两坐标同奇；边只连斜率相差 $\le32$ 格的位置 | $\mathcal C_N=\{(u,v):(u,v)=1,(uv,N)=1\}$。$c(P)=vu^{-1}\bmod N$。边 $P\to Q$ 要求 $N\mid\det(P,Q)$，等价于 $c(Q)=c(P)$。算子按 $c$ 分块，分块取代斜率类，(4.57) 变成恒等式 | 证过 |
| D3 | (4.67)–(4.80) p.31–33，$T=\begin{pmatrix}1&0\\1/2&-1/2\end{pmatrix}$，$E=\mathrm{diag}(1,-2)$ | $g'=TgE$ | 不要 $T$。$g=\begin{pmatrix}u&c\\v&d\end{pmatrix}$，$E_N=\mathrm{diag}(1,N)$，$Q=gE_Nz$，$z=(h,k)$。$\det(gE_Nz,gE_Nz')=N\det(z,z')$，所以相对坐标里是位移 1 的关系 $\det(z_j,z_{j+1})=D(b-a)$，与 (4.75) 同形 | 证过 |
| D4 | (4.81) p.34 | $Q$ 本原 $\iff2\nmid z_1$ | $\gcd(Q)=\gcd(h,N)$，$Q\in\mathcal C_N\iff(h,N)=1$。对整除 $N$ 的大素数直接丢，对小素数用截断筛，模数 $\le\exp(L^{0.9})$，在引理 A.1 允许的 $S\le\exp(O(L^{0.98}))$ 之内 | 推过 |
| D5 | p.39 的坐标式，(4.126) p.50 | $u_j=u\tau(z_j)$，$v_j=v\tau(z_j)-2k_j/u$，后一项 $\ll1$ | $\tau(z)=h+Nrk$，$v_j=v\tau(z_j)+Nk_j/u$。倾斜项与 $\mathcal N$ 同阶：$\lvert k\rvert\asymp d_0Y$ 时 $Nk/u\asymp N/M$。$v_j\in[\mathcal N,2\mathcal N]$ 成为对 $k_j$ 的真约束 | 证过 |
| D6 | (4.25)–(4.26) p.20–21，(4.40)，引理 A.1 p.72 | 条件用 $-2r_P$，等分布对 $(u,v,c/u,g\bmod S)$ | 条件用 $Nr_P$，等分布对 $(u,v,\{Nc/u\},g\bmod S)$。Weil 界里 $\gcd(hN,k,u)^{1/2}\le\gcd(N,u)^{1/2}\gcd(h,k,u)^{1/2}$，$(u,N)=1$ 时无损 | 推过，数值 |
| D7 | Prop 5.3 p.63–64 | $bmn\approx ars$ 到相对精度 $1/(XL^{A_0})$，Mellin 变量 $\lvert t\rvert\le XL^{B_1}$ | $bmn\equiv ars\pmod N$ 加 $t'$ 的短窗和模 $k\le L^{A_0}$。族是模 $Nk$ 的特征乘 $\lvert t\rvert\le L^{O(1)}$，大小仍 $\asymp XL^{O(1)}$ | 灵感 |

**D2 的分量大小。** Prop 4.3 用最大特征值 $\le$ 迹，付出每类的位置数，开 $R=\lceil L^{1/2}/2\rceil$ 次方（p.27）后要求它是 $\exp(o(L^{1/2}))$。$\Lambda_c\cap\Omega$ 的点数在第二逐次极小 $\le1$ 时 $\asymp d_0Y$，与原文的 $O(d_0Y)$ 相同。例外是 $\Lambda_c$ 有盒范数 $<\epsilon/(d_0Y)$ 的短向量，这些类里的位置占比 $O(\epsilon)$，单独用平凡界。[证过，数值见 §2]

**p.24 的本原性一步。** 原文用 $0<\lvert t\rvert\ll Y=o(Z)$ 排除 $p\mid(Dbm,s)$。现在 $p\mid t=N(b-a)$，$\lvert b-a\rvert<4Y<Z$，只剩 $p\mid N$，已由 $(mn,N)=1$ 排除。[证过]

## 2　两处未核

**H1　矩估计 (4.136)。** §4.6 的 $O_j^{(0)},O_j^{({\rm ind})},O_j^{({\rm arc})}$ 在格 $\Lambda_D=\{hz_*+\ell Dw_*\}$ 上数点，只用 $\lvert\ell\rvert\ll Y$、$h+\ell\alpha\asymp1$、$\lVert k\alpha\rVert>Y^{-0.7}$（(4.126)）。位移 $N$ 多出两个约束：D5 的 $v$ 坐标窗把 $\ell$ 再截一次，D4 的 $(h,N)=1$ 让每个 $p\mid N$ 在 $\mathbb P^1(\mathbb F_p)$ 上禁一条线。两者都是非负限制，核的符号部分不变。要核的是 (4.127)–(4.135) 的上界对子窗和禁线一致。

**H2　大弧。** 需要 $\alpha=\mu R_Z$ 时 $\sup_{\chi}\lvert\sum_{m\sim M}\alpha_m\chi(m)m^{iv}\rvert\ll M\exp(-cL/\log Z)$，$\chi$ 遍历模 $Nk$ 的导子大于 $L^{A}$ 的特征。经典零点自由区宽 $c/L$，只给常数因子。任何固定宽度的无零带都够，围道取 $\Re s=1-1/\log Z$。再配模 $N$ 方向的大值估计代替 (5.28)–(5.30) 的素数多项式论证。GRH 下第一项成立。第二项未写。

R22 的下注 ?7（7ec388「只用 GRH、不需要新想法」）保持未结：没有找到需要超出 GRH 的步骤，H1、H2 未核。

## 3　数值

`tools/run-limited.sh -m 1 python3 experiments/R24/shift.py experiments/R24/shift.json`，`… local.py … local.json`。

| 量 | 结果 |
|---|---|
| 分量大小，$N\approx10^6$ 三个，盒 $[300,4800)\times[1500,3000)$，面积/N = 6.75 | 最大 14，没有超过 4 倍均值的类 |
| $\{Nc/u\}$ 的 20 格 $\chi^2$，$N=2\cdot(10^9+7)$、$892371482$、$2^{30}$，各约 145 万对 | 1.20、1.27、1.14（自由度 19）；与 $v$ 联合 80 格 15.1、18.4、11.4。$\{c/u\}$ 本身 0.43 |
| $\sum_p\mu(N-p)$，$N\in[3999000,3999200)$ 的 100 个偶数 | 除以 $\sqrt{\#\{\mu\ne0\}}$ 的均方根 1.17（含 4 个特选 N） |
| 同量在多小素因子的 N | 见下表 |

| N | 实测 $\sum_p\mu(N-p)/\pi$ | 加权互素均值 | 不加权 | $1/\sqrt\pi$ |
|---|---|---|---|---|
| 2042040 | −.01800 | −.01828 | −.02130 | .00257 |
| 3423420 | −.01081 | −.01265 | −.01503 | .00202 |
| 3063060 | −.01146 | −.01368 | −.01617 | .00213 |
| 3603600 | −.00469 | −.00725 | −.00926 | .00197 |
| 3999996 | −.00428 | −.00167 | −.00422 | .00188 |
| 2097152 | +.00476 | −.00022 | −.00022 | .00254 |

权 $w(n)=\prod_{q\mid n,\,q>2}(q-1)/(q-2)$，$n$ 与 $N$ 互素。来由：$q\nmid N$ 时 $N-p$ 落在 $0\bmod q$ 的频率是 $1/(q-1)$，落在其余可取类各 $1/(q-1)$，类 $N\bmod q$ 取不到。

## 4　下一步

先核 H1：把 (4.126)–(4.135) 在带 $v$ 窗和禁线的格盒上重做一遍，这是纯读证明的活。H2 另开，先查模方向的 Matomäki–Radziwiłł 型大值估计的现成版本。
