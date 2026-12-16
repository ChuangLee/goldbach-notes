# 固定反射的两个正数

[推过] 取充分大的偶数 $N$，$L=\log N$，$I=(N/4,N/3]$，$J=N-I$，$X=N/12$。$\mathfrak S(N)=S$ 为二元奇异级数。所有整数都入表，无须在任一端先选素数。对 $t>0$ 定义
$$
 F_t(n)=\prod_{\ell^a\parallel n}\frac{(t\log\ell/L)^a}{a!},\qquad
 Z_N(t)=\sum_{n\in I} F_t(n) F_t(N-n).
$$
$\ell$ 只取素数。这个非负积性函数的狄利克雷级数是
$$
 \sum_{n\ge1}\frac{F_t(n)}{n^s}=
 \exp\left(\frac tL\sum_{\ell}\frac{\log\ell}{\ell^s}\right)
 \quad(\Re s>1).
$$
在整除卷积上 $F_{t+s}=F_t*F_s$。定义每个物理地址的总素因子数 $k=\Omega(n)+\Omega(N-n)$，包含所有重数。两端都大于 1。

## 1　一个倍率，或一个平均数

[推过] 固定 $N$ 时写 $Z_N(t)=\sum_{k\ge2}C_k t^k$，全部 $C_k\ge0$。$C_2$ 恰为真对的 $\log n\log(N-n)/L^2$ 权总和，因子为 $1+O(1/L)$ 且小于 1。故
$$
 \begin{split}
 G_I(N)&\ge C_2\ge 8 Z_N(1/2)-Z_N(1),\\
 G_I(N)&\ge C_2\ge 3 Z_N(1)-Z_N'(1).
 \end{split}                                                       \tag{1}
$$
第一式每个 $k=3$ 的项恰消掉，所有 $k>3$ 的系数 $2^{3-k}-1$ 都负。第二式同理。因而预先指定同一个时间，以下任一条逐点成立即可：
$$
 \frac{Z_N(1)}{Z_N(1/2)}<8,\qquad
 \lambda_N(1):=\frac{Z'_N(1)}{Z_N(1)}<3 .                            \tag{2}
$$
第二个读数是按 $F_1(n)F_1(N-n)$ 加权的平均总素因子数。一般 $\lambda_N(t)=t Z'_N(t)/Z_N(t)$ 对 $\log t$ 的导数是同一分布的方差，所以第二条推出第一条，第一条推出 $\lambda_N(1/2)<3$。若只要求某个任意小的 $t$ 存在，条件与存在真对等价。固定 $t$ 是本问题的新要求。

[推过] 两个正数的量级已逐点确定。对任意固定 $t>0$，
$$
      c_t SX/L^2\le Z_N(t)\le C_t SX/L^2 .                            \tag{3}
$$
若第一条能以 $8-\varepsilon$ 成立，就有定量正下界 $G_I(N)\gg_{\varepsilon} SX/L^2$。下节给 (3) 的短证。第 4 节把新输入压成一条有号小弧不等式。

## 2　两个正数的量级与反向界

取小常数 $\delta>0$，$z=N^\delta$，$t\delta<1$。对每个 $\ell\le z$，$n(N-n)$ 有 $\rho_\ell$ 个零类，$\ell\mid N$ 时一个，否则两个。对每个素数子集 $\mathcal D\subset\{\ell\le z\}$，排除全部相应零类后的行数
$$
                 \asymp X\prod_{\ell\in\mathcal D}(1-\rho_\ell/\ell)       \tag{4}
$$
一致成立。给出直接证明。按 $(z^{2^{-i-1}},z^{2^{-i}}]$ 分段，第 $i$ 段令 $r_i$ 为命中数，$b_i=2(B+i)$，$W_i=\sum_{j=0}^{b_i}(-1)^j\binom{r_i}j$。$B$ 是充分大的绝对常数。逐项有
$$
 \prod W_i-\sum_i\binom{r_i}{b_i+1}\prod_{j\ne i}W_j
 \le\prod 1_{r_i=0}\le\prod W_i.
$$
在独立的局部模型中每段命中数均值有绝对上界 $C$，零次命中概率有绝对正下界。额外项的局部均值 $\le C^{b_i+1}/(b_i+1)!$，可使全部额外项之和小于 $\prod\mathbb EW_i$ 的一半。各 $\mathbb EW_i$ 也至多为无命中概率加这一误差，故上界只损常数。展开项的模数至多 $z^{4B+5}$。使用 CRT 换回原区间，每项误差至多 $2^{\omega(d)}\le\tau(d)$，所有外和只多付 $O(1+\log L)$。先选 $B$ 再令 $\delta(4B+5)<1/2$，误差便可忽略。

在 (4) 取全部素数，行数 $\asymp_\delta SX/L^2$。每个幸存行两端总次数 $\le2/\delta$，单个素因子的 $\log\ell/L\ge\delta$，所以权有固定正下界。上界中，大于 $z$ 的素因子总权至多一个常数。对 $\ell\le z$ 且 $\ell\mid n(N-n)$，无论重数，代价均 $\le t\log\ell/L$。每个 $\ell$ 独立以 $1-t\log\ell/L$ 的概率放入 $\mathcal D$，对 (4) 的上界取期望，上界乘积成为
$$
 \prod_{\ell\le z}\left(1-(1-t\log\ell/L)\rho_\ell/\ell\right)
 \ll_t S/L^2 .
$$
这是因为 $\sum_{\ell\le z}\log\ell/\ell\ll\log z$。得 (3)。

对任意整数 $m\ge1$，用正时间节点 $t=j/m$，令
$$
 B_m=\sum_{j=1}^m(-1)^{j-1}\binom mj (m/j)^2 Z_N(j/m).
$$
对 $k>2$，其系数等于 $(-1)^{m-1}$ 乘以将 $k-2$ 枚球独立均匀投进 $m$ 个箱后全部箱均非空的概率。因而偶 $m$ 是下界，奇 $m$ 是上界，$m=2$ 正是 (1)。误差对任何固定 $R>1$ 满足
$$
 |B_m-C_2|\le\sum_{k\ge m+2}C_k\le R^{-m-2}Z_N(R)
               \ll_R R^{-m-2}SX/L^2.                                \tag{5}
$$
同理 $[8Z_N(t/2)-Z_N(t)]/t^2$ 对 $0<t\le1$ 与 $C_2$ 的差至多 $t^2 Z_N(1)$。所以 $\liminf G_I(N)L^2/(SX)>0$ 当且仅当存在某个**固定正数** $t$ 和固定 $\varepsilon>0$ 使 $Z_N(t)/Z_N(t/2)\le8-\varepsilon$ 对所有充分大偶数成立。若只需逐点有一对，则固定 $t=1$ 的 (2) 是严格的充分条件。

## 3　普通主项与哪个对手消失

写
$$
 A(t)=\sum_{k\ge1}\frac{t^k}{k!(k-1)!}.
$$
[推过] 对任意固定 $t>0$，除 $o(X_0)$ 个偶数 $N\in[X_0,2X_0]$ 外，
$$
 Z_N(t)=(A(t)^2+o(1))\, S X/L^2 .                                    \tag{6}
$$
证明见下节。普通参考下 $Z_N(1)/Z_N(1/2)$ 约 $6.25772839$，平均总次数约 $2.86625485$。在普通参考层中去掉偶总次数、奇总次数加倍，所得参考函数 $A(t)^2-A(-t)^2$ 的倍率约 $8.58067797$，因此 (2) 确实会排除此种奇偶赋权。两种参考的 $t$ 权都为非负。这个比较只校验总次数层，不声称保持其它输入。

## 4　固定中心的一条有号积分

令 $\widehat F_{t,H}(\alpha)=\sum_{n\in H}F_t(n)e(n\alpha)$，$H=I,J$。固定 $B\ge1000$，$Q=L^B$。取模 1 上以既约 $h/q,\ q\le Q$ 为中心、半宽 $Q/N$ 的弧，余下为 $\mathfrak m$。记
$$
 E_N(t)=\frac{L^2}{S X}\int_{\mathfrak m}\widehat F_{t,I}(\alpha)
        \widehat F_{t,J}(\alpha)e(-N\alpha)\,d\alpha.
$$
[推过] 逐个偶数有
$$
 \frac{L^2Z_N(t)}{SX}=A(t)^2\,S_Q(N)/S+E_N(t)+o_{t,B}(1),\qquad
  |1-S_Q(N)/S|\le(e^{3/2}+o(1))/B,                                   \tag{7}
$$
$S_Q=\sum_{q\le Q}\mu^2(q)c_q(N)/\varphi(q)^2$。由于
$$
 8A(1/2)^2-A(1)^2=0.70443549\ldots ,
$$
只需新的逐点观测
$$
 \boxed{\quad\limsup_{N\to\infty,\ 2\mid N}
       \{E_N(1)-8E_N(1/2)\}\le .700\quad}                            \tag{8}
$$
就有 $\liminf G_I(N)L^2/(SX)>.0012$。实际下界可取 $(1-e^{3/2}/1000)\cdot.70443549-.700>.00127$。同一个频率上先作两个乘积的差，只有一条有号读数。式 (8) 是开放项。该差仍含原来两端均为素数时的非零项。

**主弧。** 取 $Y=e^{\sqrt L}$。所有素因子 $\le Y$ 的行 $\Omega(n)\gg\sqrt L$，权至多 $(t/\Omega(n))^{\Omega(n)}$。最大素因子大于 $Y$ 却重复的行有 $O(N/Y)$ 个。其余写 $n=v\ell$，$\ell>\max(Y,P^+(v))$ 是素数，$F_t(n)=F_t(v)t\log\ell/L$。在 $\alpha=h/q+\beta$ 上，按 $\ell$ 用 [Harper §7 第 11 页的 Siegel–Walfisz 公式](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)。任意固定 $D$ 均有
$$
 \widehat F_{t,H}(\alpha)=\frac{t}{L\varphi(q)}
  \sum_v\frac{F_t(v)c_q(v)}v\!
  \int_{H\cap(v\max(Y,P^+(v)),\infty)}e(y\beta)\,dy+O_{D,B,t}(N/L^D).
$$
这一步 $q\le L^B\le(\log Y)^{2B}$，分部求和损失至多 $O(1+Q)$。$v$ 只需到 $N/Y$。$\sum_{v\le N} F_t(v)/v\le\exp(\sum_{\ell\le N} t\log\ell/(L\ell))\ll_t1$。用
$$
 |c_q(v)-\mu(q)|\le\sum_{1<d\mid(q,v)}d,\quad
 F_t(dm)\le F_t(d)F_t(m),\quad
 \max_{1<d\le Q}F_t(d)\ll_{t,B}(\log L)/L
$$
可把 $c_q(v)$ 换成 $\mu(q)$，总代价
$$
 \ll_{t,B}\frac{N\tau(q)\log L}{L^2\varphi(q)(1+N|\beta|)}.
$$
剩余密度为 $D_t(y)=t\sum_{v\max(Y,P^+(v))<y}F_t(v)/v$，在 $y\asymp N$ 一致等于 $A(t)+O_t(1/L)$。具体地，令 $d\nu(s)=\sum_{\ell\le N}(\log\ell)/(L\ell)\,\delta_{\log\ell/L}$，由 Mertens 其与 $[0,1]$ 上均匀测度的区间差异 $\ll1/L$。展开 $F_t(v)/v$，第 $k$ 项为 $t^{k+1}/k!$ 乘
$$
  \int 1_{\sum s_i+\max(1/\sqrt L,s_i)<\log y/L}\,d\nu^{\otimes k}.
$$
逐个变量替换，每次截面为一个区间，总误差 $O(k(1+C/L)^k/L)$。若去掉 $1/\sqrt L$ 改变了截面，则全部变量小于 $1/\sqrt L$ 且 $k\ge\sqrt L-O(1)$，其总费用可忽略。均匀体积在 $\log y/L=1$ 时为 $1/(k+1)!$，因为余下坐标在 $k+1$ 个坐标中最大。实际 $\log y/L=1+O(1/L)$ 的变化同样可和。$k=0$ 单列时为 1。$D_t(y)$ 单调，故替换后的振荡误差还有 $(1+N|\beta|)^{-1}$。

将两端相乘，$\sum_{q\le Q}\tau(q)^2/\varphi(q)\ll(\log(2Q))^5$ 足以使误差 $o(N/L^2)$。补齐连续积分得到区间交长 $X$。奇异级数的绝对欧拉积除以 $S$ 至多
$$
 \prod_{\ell\ge3,\ {\rm prime}}\left(1+\frac{2}{(\ell-1)^2-1}\right)
 \le\exp\left(\sum_{n\ge3}\frac{2}{n(n-2)}\right)=e^{3/2}.
$$
按此绝对积的归一化权，$\mathbb E\log q\le\sum_{\ell\mid N}\log\ell/\ell+O(1)\le\log L+O(1)$，后一步按 $L$ 分段。Markov 给 (7) 的逐点尾界。按 $N$ 平均时，$\mathbb E_N\sum_{q>Q}\mu^2(q)|c_q(N)|/\varphi(q)^2\ll Q^{-1/2}$，用 $|c_q(N)|\le\sum_{d\mid(q,N)}d$ 即得。

**小弧的几乎处处版本。** 固定二倍段内改用 $L_0=\log X_0$ 的统一权。替换回 $L$ 的双端费用由 (3) 与 $k2^{-k}\ll1$ 控制为 $O_t(S X/L^3)$。对任意固定大 $D$，充分放大弧参数后有
$$
 \sup_{\mathfrak m}|\widehat F_{t,H}|\ll_{t,D} X_0/L_0^D.
$$
将最大素因子 $\ell$ 与其余 $v$ 分开。若全部素因子 $\le L_0^C$，则 $\Omega(n)\gg L_0/(C\log L_0)$，可舍。最大素因子重复且 $>L_0^C$ 的也可舍。若 $v\le L_0^C$，用 [Vaughan 素数指数和界，Bell 定理 7](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/) 于 $v\alpha$。取分母上界 $X_0/(vL_0^{C'})$，若分母 $\le L_0^{C'}$ 则 $\alpha$ 在大弧，取 $B>C+C'+5$ 即可。其余项两端都超过 $L_0^C$。对 $\ell$ 用 Cauchy、放大到整数，按 $v,v'$ 展开时对 $\ell$ 的限制仍为区间，按 QUERY §5 的分块获 $\ll X_0 L_0^{O(1)-C/2}$。先取 $C,C'$ 足够大，再取 $B$。标准 $B=1000$ 已足以给下述 $o(X_0)$。

在固定二倍段取统一弧宽 $Q_0/X_0$，$Q_0=L_0^B$，主弧证明原样成立。端点移至间距 $X_0/L_0^5$ 的共同网格，先在网格窗上做主弧和小弧，最后在原始计数中移回。固定网格对按中心用 Parseval，小弧系数平方和 $\ll X_0^3/L_0^{2D}$，取 $D>20$ 再对网格窗求并。$F_t(n)$ 在 $n\asymp X_0$ 上一致有界，原始计数的端点误差 $O_t(X_0/L_0^5)$。取任意固定有限组 $t$ 均可同时应用，得到 (6)。导数可由两侧实数差分夹逼，或直接给展开多乘 $k$。

## 5　实测与保持地址标签的对手

[数值] 运行 python3 -B pulse.py，复核 python3 -B pulse.py --verify。固定十个偶中心 $80080$ 至 $5000050$。程序先在全体整数上递推 $F_1$，再按各行总次数累加。分别测原配对、模 210 内右端轮换、模 210 内尽量拆去真对、模 30 内拆去全部真对。后三者保持每端所有地址、所有单边权及同模的整行余数组合，改变了精确的和。

| 配对 | 真表示 | $Z(1)/Z(1/2)$ | $\lambda_N(1)$ |
|---|---:|---:|---:|
| 真实 | 十个中心均有 | 5.05953–5.64827 | 2.46102–2.66641 |
| 模 210 内轮换 | 十个中心均有 | 5.04759–5.64385 | 2.45457–2.65707 |
| 模 210 内尽量拆去 | 九个中心为零 | 8.28248–8.95881 | 3.10232–3.22943 |
| 模 30 内拆去 | 十个中心全零 | 8.53501–9.00964 | 3.13079–3.23992 |

$N=80080$ 的模 210 反例剩 4 对。每个同类内交换一个双素与一个双合，最少剩 $\max(0,\#\text{双素}-\#\text{双合})$，所以这 4 对不能再由同类重配删去。两时刻下界仍为 $-4.321$。这把固定时刻充分性与等价性分开。所有实例的 $m=1,\ldots,6$ 个节点估计还从投球占满概率独立复算。

[灵感] 下一次优先比较同一频率上的乘积差
$\widehat F_{1,I}\widehat F_{1,J}-8\widehat F_{1/2,I}\widehat F_{1/2,J}$。
两端自己的均方无法读出符号。只在一端改变 $\Omega$ 的权也不能模拟另一端的相位。优先寻找能传递相位的真实共同地址，或构造在所有这些同频读数上仍然一致的错位。
