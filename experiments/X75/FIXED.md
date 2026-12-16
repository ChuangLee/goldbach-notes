# 两条真 Möbius 长端都超过固定幂

2026-12-16 [B]。[推过，待独立检查]。此稿以 [CROSS §§1–3](CROSS.md) 的短端校准、X18 的最小与最大因子操作、[TILT](TILT.md) 的同侧平方和 [WIDE](WIDE.md) 的相反权重为出发点。下文重新给出全套局部估计。使用经典结果，不以 WIDE 的参数自举，也不使用 Aquila、H2′ 或 GRH。主要结论是 (F2)、(F3)。

## 1　量词与交叉读数

$N$ 是大偶数，$L=\log N$，$S(N)$ 为二元奇异级数，$x/N\in I\Subset(0,1)$ 是固定内区间，$y=N-x$。沿用 CROSS 的 $G,[f,g],R_z$，本篇始终取 $z=L^{200}$。固定非减光滑开关 $\psi$，在 $t\le1$ 时为 0，在 $t\ge2$ 时为 1。设
$$
 \begin{split}
       T&=\delta L,\qquad \sqrt L\le T\le\delta_0 L,\\
       B_T(x)&=R_z(x)\sum_{mn=x}\mu(m)\log(\sqrt x/m)
                              \psi(\log(m/\sqrt x)/T),
             \quad A_T=R_z\Lambda-B_T.                            \tag{F1}
 \end{split}
$$
绝对常数 $\delta_0>0$ 可以很小。隐常数可依赖 $I,\psi$。则
$$
      \boxed{\quad G=|I|NS(N)+[B_T,B_T]
                        +O_{I,\psi}\big(NS(N)\delta^{.05}\big).\quad} \tag{F2}
$$
特别是可先取充分小的**固定正数** $\delta$。此时有号项为
$$
  \frac14\sum_{\substack{mn+rs=N\\ mn/N\in I}}
       \mu(m)\mu(r) R_z(mnrs)
       \log(m/n)\log(r/s)
       \psi(\log(m/\sqrt{mn})/T)\psi(\log(r/\sqrt{rs})/T),
$$
两对数均正，$m\gg_I N^{1/2+\delta}$、$r\gg_I N^{1/2+\delta}$、$N/(ns)\gg_I N^{2\delta}$。可另加 $(mnrs,N)=1$，误差小于 (F2) 已列误差。这里已将未标记的真素数列写入同一式子。最后一项的一侧下界仍需新估计。仅换两个 $\mu$ 为任意单位盘值函数不能指望同样的抵消。

局部结论如下。$h,k$ 是两个对数宽度，$\sqrt L\le h\le k\le T$。设
$$
 Z_h(x)=R_z(x)\sum_{d\mid x}\mu(d) h\,F((\log d-\tfrac12\log x)/h).
$$
$F$ 为支撑在 $[-8,8]$ 的光滑函数，前四阶导数及函数有固定界。$h>\!2\sqrt L$ 时，另要求支撑在 $[-8,-1/2]\cup[1/2,8]$。$Z'_k$ 可用另一函数。下式中 $R=L/h$：
$$
 \boxed{\quad
 \sum_{x/N\in I}|Z_h(x)|\Lambda(y)
    +\sum_{x/N\in I}|Z_h(x) Z'_k(y)|
                    \ll_{I,F} NS(N) R^{-.05}.\quad}                \tag{F3}
$$
两端粗筛和奇异级数均保留。单真素侧与此前 X18 的中央问题重叠；第二项需要同时控制两个不同尺度的有号除数和的绝对值。

## 2　从局部到全式

记 $\tau_x(d)=\log(d/\sqrt x)$，令
$$
      P_D(x)=R_z(x)\sum_{d\mid x}\mu(d)(-\tau_x(d))
                                        \psi(-\tau_x(d)/D).
$$
$P_{\sqrt L}$ 支撑在 $d\le\sqrt x e^{-\sqrt L}$。由 CROSS §§2–3 的 CRT、BV 和 Euler 因子，
$$
      [P_{\sqrt L},\Lambda]=[\Lambda,P_{\sqrt L}]
               =[P_{\sqrt L},P_{\sqrt L}]
               =|I|NS(N)+O_A(N L^{-A}).
$$
上式按共同主项解读。$P_D$ 及 $A_D$ 都是截点的概率平均，例如 $A_D$ 的开关是 $1-\psi(\tau_x(d)/D)$。对每个 $x$ 的实际截点下界仍有 $N^{1/3}$，上界小于 $N^{2/3}$。积分内主项一致，地板误差用单调性和部分求和，各局部 CRT 条件上仍只有固定变差开关。若一端换成 $P_{3T}$，另一端允许 $P_{\sqrt L}$ 或 $A_T$，两端截点之积仍至多 $O(N e^{-T})$，同样的 CRT 和 Euler 主项成立。

$A_T-P_{\sqrt L}$ 可写成中央一片与若干二倍片。中央为 $A_{\sqrt L}-P_{\sqrt L}$，两侧开关的差在原点附近为常数，乘 $\tau_x$ 后光滑。外片是 $A_{2d}-A_d$，$d=\sqrt L,2\sqrt L,\ldots$，末次比值介于 1 和 2。$P_{\sqrt L}-P_{3T}$ 用反向二倍片，终点 $3T$ 可通过取足够小的 $\delta_0$ 处理。每片满足 (F3)。单侧换元直接相加。双侧取 $P_{3T}$ 为共同远短部分，各余量两两配对，套用 (F3)。每种尺度的片数有界，
$$
 \sum_{d\le e\ll T\ {\rm 二倍尺度}}(d/L)^{.05}
      \ll (T/L)^{.05}
$$
由两次几何级数得出。这证明 (F2)，以下证明 (F3)。

## 3　初等正筛和极光滑尾

**正筛。** 下文在一个长 $X$ 的整数区间，或一条已指定模 $d$ 的进程上，对若干素数 $p\le e^B$ 各禁 $\nu_p\in\{0,1,2\}$ 个类。预先删去 $p\mid d$ 的条件，或先在该进程上判定。只要 $\nu_p<p$，有支撑在模数 $\le e^{C_0 B}$ 的上界筛，独立模型的均值至多
$C_0\prod_p(1-\nu_p/p)$，系数绝对值至多 1，每个模数需枚举至多 $\tau(m)$ 条类。$C_0$ 是绝对常数。做法是按 $2^{-i-1} B<\log p\le 2^{-i}B$ 分，逐桶用 $2(B_0+i)$ 阶偶 Bonferroni 上界，再把上界相乘。单桶 $\sum\nu_p/p\ll1$，局部正确概率有固定正下界，每桶均值的相对误差至多 $C^{2(B_0+i)+1}/(2(B_0+i)+1)!$ 的常数倍。支撑上界由 $\sum_i (B_0+i)2^{-i}<\infty$ 给出。若禁满某个素数的全部类，计数为零。以后只筛到 $B=c_0 D$，其中 $D$ 是可用的对数长度，$c_0>0$ 取足够小，吸收所有 CRT 地板项；把 $B$ 以固定常数倍缩小只付常数。所有使用都允许再指定一个 $\log d=o(D)$ 的模数，或 $\log d\le c_0 D$。在后者中继续缩小 $c_0$ 即可。

**二维正积性估计。** 若 $x,y$ 平方自由，$R_z(xy)=1$，$(xy,N)=1$，$f,g$ 为非负积性权，素数处均 $\le C$，则
$$
 \sum_{x/N\in I}f(x)g(y)
    \ll_C \frac{NS(N)}{L^2}\prod_{\substack{z<p\le N\\p\nmid N}}
                         (1+(f(p)+g(p))/p).                       \tag{F4}
$$
求和包含刚才全部限制。证明时把 $xy$ 的素因子递增排列，最大的前缀积 $a b\le N^{1/20}$ 中分出 $a\mid x,b\mid y$。下一个素数 $P$ 一定存在。取包含 $P$ 的一条对数二倍片 $j<\log P\le2j$，$j=L/2,L/4,\ldots$，则 $ab>N^{1/20}e^{-2j}$。剩余因子的权至多 $\max(1,C)^{2L/j}$，可筛掉 $p\le e^{c_0j}$ 的其余根，素数 $p\mid ab$ 暂跳过。因 $R_z(ab)=1$，$\prod_{p\mid ab}(1+O(1/p))\ll1$。故给定 $a,b$ 后计数上界 $\ll S(N)N/(ab\,j^2)$。地板项已含在该上界，因为 $ab\le N^{1/20}$。给 $a b$ 乘 Rankin 权 $(ab)^{C_1/j}$，代价 $O_{C,C_1}(1)$ 倍 (F4) 的 Euler 积，因前缀只用 $p\le e^{2j}$，且 $\sum_{p\le e^{2j}}(p^{C_1/j}-1)/p=O_{C_1}(1)$。由 $ab$ 的下界得到 $e^{2C_1-C_1 L/(20j)}$，取 $C_1$ 大于 $100(1+\log(1+C))$，足以吸收剩余权并按 $j$ 求和，得到 (F4)。

令
$$
      J=L/R^{.01},\qquad Z=L/R^{.25}=h R^{.75}.
$$
本篇 $J,Z$ 均是**对数长度**。先删掉 $x,y$ 中任一有平方因子或与 $N$ 不互素的行，代价 $\ll N L^{-10}$。用 $|Z_h|\ll L\tau$、固定除数矩和 $R_z$ 证明，真素数侧先删素数幂。对余下两端，任一端最大素因子 $P^+\le e^J$ 的贡献
$$
                        \ll NS(N) R^{C_2}e^{-L/J}.                \tag{F5}
$$
确实用 Fourier 反演，每个 $Z_h$ 的绝对值至多
$$
    C h \int_{\mathbb R}|\widehat F(t)|
                 \prod_{p\mid x}\min(2,|t|\log p/h)\,dt .
$$
最大素因子小的一端再将每个 $p\le e^J$ 的权乘 $p^{1/J}\le e$，其余素数权置为零，外面得到 $O_I(e^{-L/J})$。在 (F4) 中这个额外乘积只付固定常数。各端的素数调和权和至多 $2\log(2+L/h)+2\log(2+|t|)+O(1)$，由分开 $\log p\le h/(1+|t|)$ 得到，故 Fourier 积分收敛。若另一端是真素数，用 $L R_{N^{1/10}}(y)$，其素数调和权和有界，外部多出的 $L$ 已在 (F4) 的 $L^2$ 内。因 $L/J=R^{.01}$，(F5) 比所需的任意固定 $R$ 负幂小，常数可很大。

## 4　只给较窄一端的标记权

设
$$
 \mathcal P=\{p\nmid N:e^h<p\le e^Z\},\quad t=.7,\quad
 W(x)=\max(R^{-3}, t^{\omega_{\mathcal P}(x)}),\quad
 a_\ell(x)=\min(\log P^-(x),\ell/8),\quad
 U_\ell(x)=a_\ell(x)^{3/2}/\sqrt\ell .
$$
$\omega$ 只数不同素因子。以下令 $R$ 大于充分大的绝对常数，可由 $\delta_0$ 实现。我们只需以下三个上界。省略的行限制是 §3 删除后保留的真实行：
$$
 \begin{split}
 \sum_x |Z_h(x)|^2\,\frac{W(x)}{U_h(x)}\,\Lambda_{\rm pr}(y)
      &\ll NS(N) R^{-.44},                                         \tag{F6}\\
 \sum_x |Z_h(x)|^2\,\frac{W(x)}{U_h(x)}\, U_k(y)
      &\ll NS(N) R^{-.44}\log(2R),                                 \tag{F7}\\
 \sum_x |Z'_k(y)|^2\,\frac{1}{U_k(y)}\,\frac{U_h(x)}{W(x)}
      &\ll NS(N) R^{9/28}\log(2R).                                 \tag{F8}
 \end{split}
$$
还需 $\sum_x\Lambda_{\rm pr}(y) U_h(x)/W(x)\ll NS(N) R^{9/28}$。由 Cauchy，即得 (F3)，因 $(-.44+9/28)/2<-.059$。

先记录两个正性上界。其一，
$$
        1/W(x)\le
       \sum_{\substack{d\mid x,\ d\ {\rm 平方自由}\\
                       p\mid d\Rightarrow p\in\mathcal P\\
                       \omega(d)\le m_0}}(t^{-1}-1)^{\omega(d)},
 \qquad m_0=\left\lceil\frac{3\log R}{\log(1/t)}\right\rceil .        \tag{F9}
$$
命中数不超过 $m_0$ 是完整二项式，更多时只取其中 $m_0$ 个素数也足够。故右边支撑 $\log d\le m_0 Z\ll R^{-.24}\log(2R)\, J$，取 $R$ 大即小于 $c_0 J/10^5$。对应调和总成本至多
$\prod_{p\in\mathcal P}(1+(t^{-1}-1)/p)\ll R^{.75(t^{-1}-1)}=R^{9/28}$。

其二，$U_\ell(n)$ 可用二倍层上界。对 $B=\ell/16,\ell/32,\ldots$，直至 $B\le1$，按 $a_\ell\in(B,2B]$ 分层，末层并入更小者，条件放宽至 $P^-(n)>e^B$，末层可不筛。各层代价 $\ll (1+B)^{3/2}/\sqrt{\ell}$。若只给 $\log$ 长度 $D\gg1$ 的筛，付出
$$
      \sum_B\frac{(1+B)^{3/2}}{\sqrt{\ell}\,(1+\min(B,c_0 D))}
                    \ll 1+\ell/D.                                \tag{F10}
$$
在 $x+y=N$ 上以 $L$ 乘 $y$ 的上界筛、(F9) 与 (F10) 对 $x$ 筛，取 $D=L$，就得上段所需的真素反面估计。具体说对每个 $d\mid x$，在长度 $\asymp N/d$ 的进程上筛 $y$ 至 $e^{c_0 L}$，同时筛 $x$ 至 $e^{\min(B,c_0 L)}$。除 $p\mid Nd$ 的根可能重合或已固定，通常是互异的根。$p\mid N$ 只付 $O(S(N))$，$p\mid d$ 只付 $O(1)$。于是计数 $\ll NS(N)/(d L(1+B))$。

## 5　有裕量的短除数二次矩

本节只估一条整数区间 $v\asymp U$。设 $\ell\ge\sqrt L$，$1\le\lambda\le \ell$ 且 $e^\lambda\ge z$。考虑
$$
     Z_F(v)=\sum_{b\mid v}\mu(b)F(\log b-u),\qquad
     \operatorname{supp} F\subset[-C\ell,C\ell],
     \qquad |F|\ll\lambda,\quad |F'|\ll\lambda/\ell .
$$
$b\le D_0$ 且 $D_0^2\le U e^{-c D}$，$D\gg\ell$（允许隐常数小于 1），$C,c>0$ 为固定常数。$F$ 可以依赖至多两个实参数，各在固定长区间中，若混合一阶导数对 $F,F'$ 有相同界，以下左侧均可对这些参数先取上确界。理由是在一个实区间上由基本定理和 Cauchy，$\sup |f|^2\ll\int (|f|^2+|f'|^2)$，再逐变量迭代。

**普通估计。** 要求 $v$ 无 $<e^\lambda$ 的素因子。还可在 $\ell=k$、$D\gg J$ 时乘上 $U_h(N-qv)/W(N-qv)$，其中 $q$ 是 1 或素数，$q\le e^{\ell/8}$，若 $q>1$ 则 $q\ge z$。只在 $N-qv\asymp N$ 的区间使用。上界分别为
$$
              \ll U\,\lambda^2/\ell,\qquad
              \ll U\,\lambda^2/\ell\cdot S(N) R^{9/28}.             \tag{F11}
$$
**倾斜估计。** $\ell=h,\ D\gg J$，只乘 $W(v)$，令 $i=\max(0,u/h)$，则
$$
 \sum_{v\asymp U,\ P^-(v)\ge e^\lambda} W(v)|Z_F(v)|^2
       \ll U\frac{\lambda^2}h
           \big[R^{-.225}(1+\min(i,R^{.75}))^{-.3}+R^{-3}\big].
                                                                      \tag{F12}
$$

**正筛与主量。** 对 (F12) 先写 $W(v)\le t^{\omega_\mathcal P(v)}+R^{-3}$。前者恰为随机选 $\mathcal D\subset\mathcal P$ 时 $v$ 不含被选素数的概率，每个素数独立以 $.3$ 的概率被选。把小素数条件放宽到 $p<e^{\lambda'}$，$\lambda'=c_1\lambda$，$c_1>0$ 固定足够小。令 $\mathcal L$ 包含这些小素数和全部 $\mathcal D$。普通估计取 $\mathcal D=\varnothing$。在无 $\mathcal L$ 素数的 $v$ 上，先把 $b$ 限为与 $\mathcal L$ 互素。用 §3 的正筛上界替换 $v$ 的条件。对 (F11) 第二式，另用 (F9) 和 (F10) 并在同一正筛内加入 $(N-qv)$ 的粗筛根。两方面的筛只需素数 $\le e^{c_0D}$，因为 $Z/J=R^{-.24}$，$\ell\ll D$，$h\ll J$。

展开平方和正筛后，**筛模与 $[b,b']_{\rm lcm}$ 互素**，原因如下。只筛 $v$ 时已由预删保证。另筛 $N-qv$ 时，若其所用的上界素数不包含在 $\mathcal L$ 中，则可在开始时根据 $b,b'$ 的素因子作处理；为避免任何有符号展开上的逐项放宽，下段给出精确的处理方式。只筛 $v$ 的情形此处先完成。主密度为正筛模型均值乘 $1/[b,b']_{\rm lcm}$；每项地板误差不超过相应根数。全部地板误差 $\ll \lambda^2 D_0^2 e^{C_3 c_0 D}$，选择 $c_0$ 足够小后可忽略。小筛密度
$$
          \ll (1/\lambda)\prod_{p\in\mathcal D}(1-1/p).
$$
余下的二次型按 $\gcd(b,b')=\sum_{g\mid b,b'}\phi(g)$ 拆开，恰为
$$
 \mathcal Q(\mathcal L)=
 \sum_{\substack{g\le D_0\\(g,\mathcal L)=1}}
 \frac{\mu^2(g)\phi(g)}{g^2}
 \left|\sum_{\substack{a\ge1\\(a,g\mathcal L)=1}}
         \frac{\mu(a)}a F(\log(ga)-u)\right|^2 .                   \tag{F13}
$$
记号 $(n,\mathcal L)=1$ 指回避集合中所有素数。

**另一根与 $b,b'$ 有交集时。** 上段提到的互素性只自动适用于 $v$ 自身的禁根。为处理第二式，把 $\lambda'$ 增到 $\max(\log z,c_1\lambda)$，保留 $p<z$ 的删筛；$D\gg\sqrt L$，支撑预算仍足够。若 $z$ 正是素数，可把它也放入删筛，或全篇按 $p\ge z$ 计粗性，以下只用底界 $p\ge z$。固定 (F9) 的 $d$，若 $q$ 与 $d$ 不互素，因 $(d,N)=1$ 此条件无解，删除该 $d$。反面粗筛使用的素数低于 $e^h$，与 $d$ 互素。在进程 $d\mid N-qv$ 上跳过 $v$ 在 $p\mid d$ 的禁根，它们自动成立。只考虑 $p\nmid Nq$ 的反面禁根，丢失的密度至多 $O(S(N))$，因 $q=1$ 或单个素数。

在模型主项中，先**形式上**将 $[b,b']_{\rm lcm}\mid v$ 与 $d$ 及全部筛根独立。对 $p\mid bb'$，$p\ge z$，这些形式项与真实项只有在 $p\mid d$ 或某个展开的筛模含 $p$ 时才会不同。此时固定的反面根是非零类，原条件不相容，真实密度为 0。故误差可在取绝对值后按形式项计。全体筛模的绝对调和质量 $\le\prod_{p\le N}(1+2/p)\ll L^2$，(F9) 的绝对调和质量 $\ll R^{9/28}$。强制任一已有素数 $p\mid bb'$ 时多出 $O(1/p)$。因 $\sum_{p\mid bb'}1/p\ll L/z$，且 $\sum_{b,b'\le N}1/[b,b']_{\rm lcm}\ll L^3$，即使再乘 $O(L^2)$ 核代价和所有 (F10) 系数 $O(L)$，总误差也 $\ll U L^{-100}$。这是在筛与除数权**完全展开后**的绝对估计。独立部分则仍以 (F13) 整体求和，筛均值至多 $O(S(N)/(\lambda(1+B)))$，再乘 $1/d$。这给出 (F11) 两种估计相差的因子。下面只须估计 (F13)。

**随机筛的调和乘积。** 设
$$
 C_{\mathcal D}=\exp\left(\sup_{u\le Z}
       \left|\sum_{\substack{p\in\mathcal P\\p\le e^u}}
                         (1_{p\in\mathcal D}-.3)/p\right|\right).
$$
一切固定矩都有统一常数界。对任意固定正负实 $b$，这些部分和的 $b$ 倍指数为正次鞅，末值期望 $\le\exp(C_b\sum p^{-2})$，取到达给定高度的第一时刻即得指数尾，再放大 $|b|$。以下 $O_{\mathcal D}(1)$ 只表示 $O(C_{\mathcal D}^{O(1)})$。因此
$$
 \prod_{p\in\mathcal D}(1-1/p)\ll_{\mathcal D} R^{-.225},\qquad
 \prod_{\substack{p\in\mathcal D\\p\le e^u}}(1-1/p)^{-1}
       \asymp_{\mathcal D}
       (1+\min(u/h,R^{.75}))^{.3}\quad(u\ge0).
$$
普通估计同时将 $.3$ 换成 0、$C_{\mathcal D}=1$，并把 $h$ 换成 $\ell$。

**内层和。** 对固定 $g$，$\mu(a)1_{(a,g\mathcal L)=1}=\mu*1_{\mathrm{smooth}}(a)$，其中 smooth 的素因子都在 $\mathcal L$ 或整除 $g$。由于 $p\mid g$ 时 $p\ge z$，相应的额外乘积有界。在 $i\ell\le\log m<(i+1)\ell$ 内，此 smooth 权的调和总量
$$
                     \ll_{\mathcal D}\lambda(1+i)^{-.7}.           \tag{F14}
$$
确实截到 $(i+1)\ell$ 的总量 $\ll_{\mathcal D}\lambda(1+i)^{.3}$。再用 $\log m=\sum_{p^j\Vert m}j\log p$，固定 $m/p^j$ 后，长 $\ell$ 的对数区间中 $\sum j\log p/p^j\ll\ell$，除以 $i\ell$ 即得；$i=0$ 用原界。普通估计也有此界。对任意 $v_0$，经典素数定理和部分求和给
$$
 \left|\sum_{n\ge1}\frac{\mu(n)}n F(\log n-v_0)\right|
        \ll_A (\lambda/\ell)(1+\max(0,v_0/\ell))^{-A},
$$
$v_0<-C\ell$ 时为零。事实上将 $\sum_{n\le e^v}\mu(n)/n\ll_A(1+v)^{-A}$ 对 $v\ge0$ 积分，利用 $F'$ 的上界。卷入 (F14) 后，(F13) 内层和至多
$$
        O_{\mathcal D}\big((\lambda^2/\ell)
               (1+\max(0,(u-\log g)/\ell))^{-.7}\big),
$$
且 $\log g\le u+C\ell$。

**外层和。** 对 $n\ell\le\log g<(n+1)\ell$，与 $\mathcal L$ 互素的调和总量至多
$$
           O_{\mathcal D}\left(\frac{\ell}{\lambda}
                      (1+\min(n,R^{.75}))^{-.3}\right).             \tag{F15}
$$
$n=0$ 直接取截断 Euler 积，因 $\lambda'\ll\ell$。$n\ge1$ 先取截断 Euler 积到 $(n+1)\ell$，再与上段同法除以 $n$。普通估计去掉 $.3$。令 $i=\max(0,u/\ell)$，则
$$
 \sum_{0\le n\le i+C}
  (1+\min(n,R^{.75}))^{-.3}(1+|i-n|)^{-1.4}
                    \ll (1+\min(i,R^{.75}))^{-.3};
$$
$n<i/2$ 的部分只用 $O((1+i)^{-.4})$，其余用可求和性。综上，(F13) 至多 $O_{\mathcal D}((\lambda^3/\ell)(1+\min(i,R^{.75}))^{-.3})$。乘小筛密度再取期望即得 (F11)、(F12)。


## 6　最小素因子与最大素因子的实际分离

在一端（先写 $x$）用 $\ell=h$ 或 $k$。令 $q=P^-(x)$ 若 $\log P^-(x)\le\ell/8$，否则 $q=1$。写 $\lambda=a_\ell(x)$，故 $q>1$ 时 $\lambda=\log q$，$q=1$ 时 $\lambda=\ell/8$。因 $\ell\ge\sqrt L$，$\lambda\ge\log z$。在平方自由的 $x=qv$ 上，
$$
   Z_\ell(x)=\sum_{d\mid v}\mu(d)\,F_q(x,d),\qquad
   F_q(x,d)=\mathcal F(x,d)-1_{q>1}\mathcal F(x,qd),
$$
$\mathcal F(x,d)=\ell F((\log d-\frac12\log x)/\ell)$。$v$ 无小于 $e^\lambda$ 的素因子。以 $\log x,\log d$ 为变量，$F_q$ 有高度 $O(\lambda)$，一阶至三阶导数为 $O(\lambda/\ell^i)$，由中值定理。$\sum_q q^{-1}\sqrt{\lambda/\ell}\ll1$，包含 $q=1$ 一项。固定 $q$ 时 $U_\ell(x)=\lambda^{3/2}/\sqrt\ell$。

**大素数足以腾出空间时。** 取 $P=P^+(x)$，$j\le\log P<j+1$，$j\ge J-1$，并且 $j\ge100\ell$。写 $x=qP v$，$v\asymp U=N/(q e^j)$，$x$ 平方自由给出
$$
 Z_\ell(x)=
      \mu(v)\sum_{b\mid v}\mu(b)F_q(x,v/b)
             -\sum_{b\mid v}\mu(b)F_q(x,Pb).                       \tag{F16}
$$
两核的 $\log b$ 支撑中心可共同取 $u=L/2-j$，偏差 $\le 9\ell$，隐含内窗常数由 $\sqrt L$ 吸收。可取 $D_0=\exp(L/2-j+9\ell)$，
$$
         D_0^2/U\le\exp(-j+18\ell+\ell/8)\le e^{-.8j}.
$$
若 $u<-9\ell$ 则没有项。二维参数可取 $\log(P/e^j)$ 与 $\log(v/U)$，均在固定有界区间内。混合一阶导数满足 §5 要求，先对这两个参数取上确界，故只剩 $v$ 的短除数平方。取绝对平方后用两平方之和的两倍，丢掉 $|\mu(v)|$。至此可以把 $v$ 放宽为本层无小素因子的全部整数。$\ell=h$ 时 $q$ 与 $P$ 均不在 $\mathcal P$，所以 $W(x)=W(v)$。

固定 $q,v$ 后在 $P$ 的区间上使用 §3 正筛。因原有 $R_z(qv)=1$，$p\mid qv$ 的额外因子 $\prod(1+O(1/p))$ 有界。$p\mid N$ 带来至多 $O(S(N))$。两线性式 $P,N-qvP$ 在其余素数上各删一类，两类不同。于是
$$
 \begin{split}
 \sum_{P\asymp e^j,\ P\ {\rm 素}}\Lambda_{\rm pr}(N-qvP)
             &\ll S(N) L e^j/j^2,\\
 \sum_{P\asymp e^j,\ P\ {\rm 素}}U_k(N-qvP)
             &\ll S(N) (1+k/j)e^j/j,\\
 \sum_{P\asymp e^j,\ P\ {\rm 素}}U_h(N-qvP)/W(N-qvP)
             &\ll S(N) R^{9/28} e^j/j.                           \tag{F17}
 \end{split}
$$
每一式的反面都限于原内窗。第二式按 (F10)，第三式另用 (F9)，$h\ll j$，$d$ 与 $qv$ 不互素时无解，互素时按单一进程，$p\mid d$ 的根跳过。三式的筛均不要求 $P$ 仍真是最大素数，放宽后都是上界。

**较宽端已有空间时。** 只需在 (F8) 的 $Z'_k$ 一侧使用。如果 $k\ge (J-1)/100$，则 $k>2\sqrt L$ 对充分大的 $N$ 一致成立，因为 $R\le\sqrt L$。按支撑分为 $\log d-\frac12\log y\le-k/2$ 与 $\ge k/2$ 两片。后一片在平方自由 $y$ 上用 $d\mapsto y/d$ 翻到前一片同样的范围，仅多出 $\mu(y)$，平方后可删。每片再剥最小因子 $q$，直接在 $y=qv$ 使用 (F11) 第二式，$D_0=\sqrt N e^{-k/2}$，$D_0^2/(N/q)\le e^{-7k/8}$。反面 $U_h(N-qv)/W(N-qv)$ 所需支撑已在 $k$ 的预算内。$q$ 即使大于 $e^h$ 也不会改变 (F11)，(F9) 的非单位进程已经删去。用参数 $\log(y/N)$ 的一维上确界去掉核中的 $y$。

## 7　合计并核对端部

对 (F6) 与 (F7)，$J/h=R^{.99}$，所以总是使用 (F16)。由 (F12)、(F17) 及
$$
         \frac{\lambda^2}{h}\cdot\frac{\sqrt h}{\lambda^{3/2}}
                     =\sqrt{\lambda/h},
$$
按 $q$ 求和后还要对 $j\in[J-1,L/2+9h]$ 求和，(F6) 代价 $L/j^2$，(F7) 代价 $(1+k/j)/j$。共同乘以
$$
 \mathcal E_j=R^{-.225}
       \left(1+\min\left(\max(0,(L/2-j)/h),R^{.75}\right)\right)^{-.3}
                        +R^{-3}.
$$
若 $j\le L/2-Z$，有 $\mathcal E_j\ll R^{-.45}$。总和 $\sum_{j\ge J-1} L/j^2\ll R^{.01}$，$\sum_{J-1\le j\le L}(1+k/j)/j\ll R^{.01}\log(2R)$。若 $j>L/2-Z$，可只用 $\mathcal E_j\ll R^{-.225}$，因为这一段 $j\asymp L$，总代价 $O(Z/L)=O(R^{-.25})$。合并即得 (F6)、(F7)。

对 (F8)，$k<(J-1)/100$ 时使用 (F16)、(F11) 第一式及 (F17) 第三式。求和 $\sum 1/j\ll\log(2R)$，再按 $q$ 合并。否则按 §6 末段，使用 (F11) 第二式再按 $q$ 合并，无 $j$ 的损耗。故 (F8) 也成立。(F5) 的任意负幂吸收在最后的 (F3)，没有把乘权后的坏行再送进 Cauchy。

## 8　位置和余项

* X18 的单真素侧分层与短除数翻面见主工作树 x/kg/research-middle.md 的 M1、M3–M5，任意对数原点见 x/kg/research-short.md 的“关键动作”。本篇的 (F16) 沿用该翻面。两侧同时有号时新增的是 (F7) 与 (F8) 的两种相反权重、(F9) 的截断、(F13) 之前先删随机禁带以及 (F15) 的位置依赖。
* 外部输入为 CROSS 所用的 BV 和经典素数定理、Mertens 估计。§3 的正筛和正积性上界已给出所需形式的直接证明。局部数值表达式单列检查，有限读数不能代替 (F3) 的大 $N$ 一致性。
* 最迫切的新问题是对 $\mu(m)\mu(r)$ 证明一个严格的一侧下界。固定 $\delta$ 使每个 $(n,s)$ 方向有多项式级的潜在长度，尚无理由把这些两条仿射线上的乘法符号独立化。


## 9　复核补记

§5 的 $\lambda'=\max(\log z,c_1\lambda)$ 用于 (F11) 的两个版本以及 (F12) 全部情形。由于 $\lambda\ge\log z$ 且 $D\gg\sqrt L\gg\log z$，这一统一选择不改变支撑与密度估计。这样 (F13) 的 $g$ 一律没有小于 $z$ 的素因子，(F14) 用到的额外 Euler 因子一致有界。涉及 $p\mid bb'$ 的另一根独立性只按 §5“另一根与 $b,b'$ 有交集时”一段的有误差等式使用。

## 10　有限核对

运行 `python3 -B fixed_test.py`，输出 [fixed_test.json](fixed_test.json)。检查分四层：

* (F9) 的 216 个有限参数满足单边不等式。截断上界在极大命中数时明显宽松，不能把二项式上界逐点视为近似等号。
* 在两组不同标记和系数上，各取 16 个禁带子集，按有理数逐个核对 (F13) 和先取随机筛期望的等式。误差均为零。另保留三个 $p\mid b$ 时强行按独立根计算的错位，前两个的真实密度为零。
* (F16) 在三个未设渐近筛阈的实际中心 $8192,10010,12002$ 上共核对 3452 个平方自由单位行，分别保留剥去小素数与不剥的情形，最大绝对误差 $<7\cdot10^{-16}$。只把一个因子地址加一，原式立即失效。
* 在 $32768,60006,123458$ 上对全部内窗整数核对 (F2) 之前的有限恒等式，直接使用 $\Lambda$ 和无预筛的光滑开关，两种枚举的原始总和误差均 $<10^{-8}$。这里只检查有限卷积与方向变换，未用有限窄带代替渐近误差界。
