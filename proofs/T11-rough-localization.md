# T11 · 把三角命中和限到没有小素因子的补数

**[猜想]（本工程证明草稿，待独立验收）**。只对实际命中项使用此推导。输入是章程所取的 Dirichlet GRH（含 RH）、经典上界筛和 Mertens 公式。新的定位利用 $\mu$ 的整除恒等式与普通素数进展和。中心项、端区和正性推论在总报告中处理。[Huang–Li §3](https://arxiv.org/abs/2005.03811) · [项目有关三角端点的审查](../notes/08-mixed-level.md) · [H. E. Richert, *Lectures on Sieve Methods*](https://www.math.utoledo.edu/~codenth/Spring_13/3200/NT-books/Lectures_on_Sieve_Methods-Richert.pdf)

## 1　结论

令 $N$ 为大偶数，$L=\log N,\ \ell_2=\log L,\ D=\lfloor N^{12/25}\rfloor$，$J_0=[N/L,N-N/L]$。采用正的对数权，

$$
H=\sum_{\substack{n+q\kappa=N,\ n\in J_0,\ \kappa>D\\
                  (q,N)=(q,\kappa)=1}}
      \Lambda(n)\mu^2(q)\mu(\kappa)\log\kappa .
$$

对每个固定 $A>0$，存在 $c_A>0$，使令 $z=\exp(c_A L/\ell_2)$ 时

$$
 H=H_z+O_A(NL^{-A}),\qquad
 H_z^{\rm abs}\ll_A \mathfrak S(N)N\,\ell_2^2 .
\tag{1}
$$

其中 $H_z$ 附加 $P^-(q\kappa)>z$，$P^-(1)=\infty$，$H_z^{\rm abs}$ 在每个三元组处先取绝对值。第一式同样适用于 $z=\exp(L^\alpha)$，任意固定 $0<\alpha<1$。这时第二式右侧可取 $O_\alpha(\mathfrak S(N) N L^{2-2\alpha})$。以下 $\mathfrak S(N)=2C_2\prod_{p\mid N,p>2}(p-1)/(p-2)$，$C_2=\prod_{p>2}(1-(p-1)^{-2})$。

## 2　把非粗数上的长除数换回短除数

先限于 $(n,N)=1$。被删的 $n$ 只能为 $\Lambda(n)\ne0$ 的 $p^j,\ p\mid N$，其总 $\Lambda$ 质量 $\ll L\omega(N)$。每个 $n$ 的有序除数对至多 $\tau(N-n)$，故代价 $N^{o(1)}$。令 $v=N-n$，此时 $(v,N)=1$。若 $v$ 非平方自由，所有命中项为零。若平方自由，则每个拆分的权为 $\mu(\kappa)\log\kappa$。置

$$
 A_D(v)=-\sum_{\substack{d\mid v\\d\le D}}\mu(d)\log d .
$$

由 $\sum_{d\mid v}\mu(d)\log d=-\Lambda(v)$，固定 $v$ 的长核等于 $\mu^2(v)(A_D(v)-\Lambda(v))$。对 $P^-(v)\le z$，因 $v\ge N/L>z$，必为合数，其 $\mu^2(v)\Lambda(v)$ 为零。因此需估的差为

$$
 H-H_z=\sum_{\substack{n\in J_0\\(n,N)=1}}
   \Lambda(n)\mu^2(v)A_D(v)1_{P^-(v)\le z}+O(N^{o(1)}).
\tag{2}
$$

令 $T=L^{B}$。先把 $\mu^2(v)=\sum_{h^2\mid v}\mu(h)$ 截到 $h\le T$，此时非粗指示仍限于 $[0,1]$。大平方除数所及 $v\le N$ 共 $\ll N/T$ 个，余项逐项不超过 $\tau(v)$；$|A_D(v)|\le L\tau(v)$。用 Cauchy–Schwarz 和 $\sum_{v\le N}\tau(v)^4\ll N L^{15}$，误差 $\ll N L^{2+15/2}T^{-1/2}$。按 $A$ 选够大的固定 $B$。

再令 $r=\lceil C_A\ell_2\rceil$，由 Bonferroni 恒等式，把 $1_{P^-(v)\le z}$ 换成 $\sum_{w\mid v}(-1)^{\omega(w)+1}$，和中 $w$ 平方自由、素因子均 $\le z$，且 $1\le\omega(w)<r$。点态误差绝对值至多满足相同素因子限制并有 $\omega(w)=r$ 的除数个数。已截的平方除数权绝对值 $\le\tau(v)$，故此次误差至多

$$
 L^2\sum_{\omega(w)=r}\ \sum_{u\le N/w}\tau(wu)^2
 \ll NL^5\sum_{\omega(w)=r}\frac{4^r}{w}
 \le NL^5\frac{(4\sum_{p\le z}1/p)^r}{r!}.
\tag{3}
$$

此处的 $w$ 均按上述条件选取。由于 $\sum_{p\le z}1/p\le\ell_2+O(1)$，先取 $C_A$ 使 $C_A\log(C_A/(8e))>A+7$，再取 $c_A=1/(400C_A)$。则 (3) 为 $O_A(NL^{-A})$，并且 $W=z^r\le N^{1/200}$ 对充分大的 $N$ 成立。若用固定的 $\exp(L^\alpha)$，则 $W=N^{o(1)}$。工程可以按任意预先指定的精度做这次定位，$c_A$ 随精度改变。

## 3　普通侧各主系数在 $s=0$ 的零点

固定一个保留的 $h,w$，设 $R=[h^2,w]$。有 $R>1$，因为非粗指示的展开中 $w>1$。要求 $(R,N)=(d,N)=1$，其余条件在 $(v,N)=1$ 上均为空。普通 GRH 进展和给

$$
 \sum_{\substack{n\in J_0,\ (n,N)=1\\ n\equiv N\pmod{[R,d]}}}\Lambda(n)
   =\frac{|J_0|}{\varphi([R,d])}+O(\sqrt N L^2).
$$

区间端点分别套用 GRH 显式公式即可，剔除 $p^j,\ p\mid N$ 花 $O(L\omega(N))$；$|J_0|$ 取区间长度或整数个数只差 $O(1)$。只有 $TWD$ 组，含 $\log d$ 后的总误差 $\ll_A N^{1/2+12/25+1/200}L^{B+3}=N^{0.985+o(1)}$。

还须控制乘 $|J_0|$ 的主系数。固定 $R>1$，定义

$$
 G_{R,N}(s)=\sum_{(d,N)=1}\frac{\mu(d)}{\varphi([R,d])d^s}
 =\frac1{\varphi(R)}
   \prod_{p\mid R}(1-p^{-s})
   \prod_{p\nmid RN}\left(1-\frac{p^{-s}}{p-1}\right)
 \qquad(\Re s>0).
\tag{4}
$$

只要求 $d$ 平方自由，允许 $R$ 含平方。$p\mid R$ 时再令 $p\mid d$ 不改变 $\varphi([R,d])$。第二乘积抽出 $1/\zeta(1+s)$，其余为

$$
 \prod_{p\mid RN}(1-p^{-1-s})^{-1}
 \prod_{p\nmid RN}
   \frac{1-p^{-s}/(p-1)}{1-p^{-1-s}} .
$$

在 $\Re s\ge-1/3$，末乘积的因子为 $1+O(p^{-5/3})$，其模一致有界。第一乘积的模至多 $\exp(O(\sum_{p\mid RN}p^{-2/3}))=\exp(O(L^{1/3}))$，按 $p\le L,p>L$ 分开，应用 $RN\le N^2$ 即得。前方 $\varphi(R)^{-1}\prod_{p\mid R}(1+p^{1/3})\ll1$，因为每个 $p\ge5$ 的因子 $1+p^{1/3}\le p-1$。在 $|\Im s|\le 2N^4$ 内，由 RH 的逆 $\zeta$ 界，$G_{R,N}\ll_\xi N^\xi$，对所有这样的 $R$ 一致。$1/\zeta(1+s)$ 在零处有一阶零，且至少一个 $p\mid R$ 的 $1-p^{-s}$ 同时为零，因此 $G'_{R,N}(0)=0$。导数用稍小半平面内固定半径圆盘的 Cauchy 估计，亦为 $O_\xi(N^\xi)$。[逆 $L$ 函数估计的写法，Lin 引理 2.1](https://doi.org/10.5281/zenodo.24635814)

在 $G'_{R,N}$ 上取 $x=D+1/2,\ T_1=N^4,\ \Re s=1/L$ 的截断 Perron 积分 $G'_{R,N}(s)x^s/s$。截断误差 $O(L^C/T_1)$ 对 $R$ 一致：系数 $|\mu(d)\log d|/\varphi([R,d])\le\log(2d)/\varphi(d)\ll\log^2(2d)/d$，在 $d\asymp x$ 以半整数端点估 $\sum|d-x|^{-1}$，其余用绝对收敛级数。移至 $\Re s=-1/4$，穿过零点处的留数为 $G'_{R,N}(0)=0$。水平边 $O_\xi(N^\xi/T_1)$，竖边 $O_\xi(D^{-1/4}N^\xi \log T_1)$。故

$$
 \sum_{\substack{d\le D\\(d,N)=1}}
    \frac{-\mu(d)\log d}{\varphi([R,d])}
 \ll_\xi D^{-1/4}N^{2\xi}\qquad(R>1).
\tag{5}
$$

取 $\xi=1/100$，对 $TW\le L^B N^{1/200}$ 组 (5) 取绝对值、再乘 $|J_0|$，仍有固定幂次余量。若 $R=1$，倒 $\zeta$ 的导数通常留下主项，故 (5) 仅用于非粗数的每一项。至此 (2) 得到第一式 (1)。这一部分依赖反射点 $N$ 相对于每个模数是单位类、普通素数进展的定量误差和短边 $D<N^{1/2-1/100}$；从单列混合 CK 得不到 (5)。

## 4　保留部分的绝对预算

若首端是高次素数幂，其全体三元组合计 $N^{1/2+o(1)}$。以下先定 $q<N/D,\ (q,N)=1,\ \mu^2(q)=1,\ P^-(q)>z$。令 $X=N/q,\ u=X^{1/30}$，则 $X\gg N^{12/25}$ 且 $z<u<N/L$。在 $1\le\kappa\le X$ 对每个 $p\le u$ 排除 $p\mid N-q\kappa$，另对 $p\le z$ 排除 $p\mid\kappa$，这包含所有需要的真素数解。$p\le z,\ p\nmid N$ 时是两个不同的禁类；$p\le z,\ p\mid N$ 时两类重合；$z<p\le u,\ p\mid q$ 时无禁类。其余是一个禁类。记禁类数为 $\rho(p)$，$N$ 偶给出 $\rho(2)=1$。平方自由 $d$ 的 CRT 余项为 $O(\rho(d))$，$\rho(d)\le2^{\omega(d)}$。至多二维的标准上界筛在水平 $X^{1/3}$ 的参数为 $10$，因此计数

$$
 \ll X\prod_{p\le u}(1-\rho(p)/p)+O(X^{1/2}).
$$

这里的常数可取绝对常数：Mertens 公式与 $\rho(p)\le2,\rho(2)=1$ 给统一的至多二维筛维条件，水平内的 CRT 误差和为 $O(X^{1/3}\log(2X))$。也可用相同剩余类的一维素性筛叠加粗数条件的 Selberg 上界。[K2 §3.5 的双上筛](https://doi.org/10.5281/zenodo.24866937)

所需的局部乘积精确分为

$$
 \prod_{\substack{p\le u\\p\nmid q}}(1-1/p)
 \prod_{\substack{p\le z\\p\nmid N}}(1-1/(p-1))
 \ll \frac{q}{\varphi(q)L}\frac{\mathfrak S(N)}{\log z}.
$$

第一因子用 $\log u\asymp L$。第二因子用
$(1-1/(p-1))/(1-1/p)=1-(p-1)^{-2}$ 对 $p>2$ 分解，补回所有奇素数中整除 $N$ 的因子代价至多 $\prod_{p\mid N,p>2}(p-1)/(p-2)$。真素数权与商的对数权各至多 $L$。借

$$
 \sum_{\substack{q<N/D\\P^-(q)>z}}\frac{\mu^2(q)}{\varphi(q)}
 \le\prod_{z<p\le N/D}\left(1+\frac1{p-1}\right)\ll \frac{L}{\log z},
$$

并用 $\sum_{q<N/D}(N/q)^{1/2}\ll N/\sqrt D$ 吸收误差，得

$$
 H_z^{\rm abs}\ll \mathfrak S(N)N\left(\frac{L}{\log z}\right)^2 .
$$

这给出 (1)。保留条件使 $q,\kappa$ 两者都避开小素数。真素数补数落在 $q=1$ 的这部分中。绝对包络和自然的 $\mathfrak S(N)N$ 尺度之间仍相差 $O_A((\log\log N)^2)$，所需一侧符号界尚缺。

## 5　固定幂筛限与不同的误差要求

若取 $z=N^\gamma$ 和固定 $\gamma>0$，本证明对普通进展误差逐个取绝对值，需 $TW D\sqrt N$ 有幂次余量。代入 $W=z^r$ 给出 $\gamma r<1/2-12/25=1/50$（需留严格余量）。此时 $r$ 有界，而 (3) 为节省 $L^A$ 使用 $r\asymp_A\log L$。每个 $w>1$ 的零留数只消去了其主项，不估计未展开的有符号边界。用基本引理把截断改按乘积水平 $W$ 时，$s_{\rm sieve}=\log W/\log z$ 在固定 $\gamma$ 下仍有界。通常的上下筛函数给一个依赖该固定参数的相对误差，(2) 的权 $\mu^2 A_D$ 还有符号，当前的正上界没有足够精度将这种误差吸收为 $O_A(NL^{-A})$。这定位了本推导的限制；没有据此得到固定幂筛限的否定结论。

**[猜想]（同一草稿的固定常数精度推论）** 对每个 $\eta>0$，存在固定 $\gamma=\gamma(\eta)>0$，使对所有充分大的偶数有

$$
 |H-H_{N^\gamma}|\le\eta\,\mathfrak S(N)N,\qquad
 H_{N^\gamma}^{\rm abs}\ll \gamma^{-2}\mathfrak S(N)N .
\tag{6}
$$

此时 $q,\kappa$ 各自最多有 $1/\gamma$ 个素因子。量词顺序是先选 $\eta$，再选 $\gamma$，最后放大 $N$。下面给出分档截断，利用其误差出现时 $v$ 已是合数。

### 5.1　带指定除数的正上筛

在 §4 的非负命中总质量中，附加 $(n,N)=1,\ P^-(q\kappa)>y,\ w\mid q\kappa$，记为 $M(y;w)$。取 $2\le y\le N^{1/1000}$，$w\le N^{1/200}$ 平方自由、$(w,N)=1$，且 $w$ 的素因子均 $>y$。从 $q\kappa$ 平方自由可知，每个 $p\mid w$ 只落在一边，因而至多 $2^{\omega(w)}$ 种拆分 $w=w_1w_2,\ q=w_1q',\ \kappa=w_2k$。各拆分有 $(w_2,q)=1,\ (w_1,q')=1$。固定 $q$，令 $X'=N/(w_2q)\gg N^{12/25-1/200}$，在 $k\le X'$ 对 $N-w_2qk,\ k$ 用 §4 的同一筛。素性筛限 $u=(X')^{1/30}>y$，系数 $w_2q$ 的素因子都 $>y$。因此主项在乘上 $\log n,\log\kappa\le L$ 后为

$$
 \ll \frac{\mathfrak S(N) N L}{\varphi(w_2q)\log y}.
$$

这里的局部乘积界对 $y\ge2$ 统一，包括有界的 $y$。$\varphi(w_2q)=\varphi(w)\varphi(q')$，$P^-(q')>y$ 的平方自由 $q'$ 倒 $\varphi$ 和为 $O(L/\log y)$。对 $q\le 2N^{13/25}$ 累加筛余项 $O(L^2(X')^{1/2})$，至多 $N^{0.76+o(1)}$。首端真素数幂对每个 $w$ 至多 $N^{1/2+o(1)}$。于是可用统一界

$$
 M(y;w)\ll \mathfrak S(N)N
        \left(\frac L{\log y}\right)^2\frac{2^{\omega(w)}}{\varphi(w)}
             +N^{0.78}.
\tag{7}
$$

这里已用 $2^{\omega(w)}=N^{o(1)}$ 吸收误差的拆分数。$(w,N)>1$ 的项在单位条件下为空。

### 5.2　每个素因子区间给不同的截断阶数

取大正整数 $m\ge3$，令 $\gamma=1/(1000(m+1))$。置 $y_j=N^{\gamma 2^{-j}}$，直至第一次遇到 $y_{J_*+1}\le2$，将这一末端改为 $y_{J_*+1}=2$。对 $0\le j\le J_*$，第 $j$ 档包含 $y_{j+1}<p\le y_j,\ p\nmid N$ 的素数。在单位条件下 $v$ 为奇数，故这些档覆盖了 $v$ 的所有可能的 $\le N^\gamma$ 素因子。档数 $O(\log L)$，且 $L/\log y_{j+1}\le 2^{j+1}/\gamma$。由 Mertens 或部分求和存在绝对 $K\ge1$，使每档 $\sum_p 2/(p-1)\le K$，包括最短的末档。

对 $v$ 令 $b_j(v)$ 为第 $j$ 档的不同素因子数，$e_j=1_{b_j=0}$，$r_j=m+j$，

$$
 t_j(v)=\sum_{b=0}^{r_j-1}(-1)^b\binom{b_j(v)}{b},\qquad
 |t_j-e_j|\le\binom{b_j(v)}{r_j}.
$$

这些 $t_j$ 的乘积为整除指标的线性组合，每个平方自由除数 $w$ 在各档的分配唯一，系数为 $\pm1$。连同任意一个用第 $r_j$ 阶边界替换的项，其模数支撑均满足

$$
 w\le\prod_{j\ge0}y_j^{r_j}
       \le N^{\gamma\sum_{j\ge0} 2^{-j}(m+j)}
       =N^{1/500}< N^{1/200}.
\tag{8}
$$

乘积的常数项为 1，故 $1-\prod_jt_j$ 的每项均有 $w>1$。以这个多项式替换 (2) 的非粗指示后，§3 给 $O_A(NL^{-A})$，可固定取 $A=2$。具体说，先截 $\mu^2$ 时 $|1-\prod_jt_j|\le1+\tau(v)$ 多花一个除数函数，由固定阶除数矩、增大 $B$ 吸收。随后按 (8) 展开，上界 $TWD$ 和 (5) 均可直接使用。

剩下的是两个指示之差。用

$$
 \prod_i e_i-\prod_i t_i=
     \sum_{j=0}^{J_*}(e_j-t_j)\!
       \prod_{i<j}t_i\prod_{i>j}e_i .
\tag{9}
$$

每个非零误差项都有 $b_j\ge r_j\ge3$，因而 $v$ 已是合数。带 $\mu^2(v)$ 的 $A_D(v)$ 在这个支撑上恰为原长核，取绝对值可用正命中和上界。乘积 $\prod_{i>j}e_i$ 精确要求 $P^-(v)>y_{j+1}$（单位条件已在）。较大素数的档 $i<j$ 展开 $|t_i|$ 的上界，各自从中选至多 $r_i-1$ 个素因子，再从第 $j$ 档边界恰选 $r_j$ 个，得到一个符合 (7)、(8) 的 $w$。这是先前直接把全部边界用 $L^2\tau(v)^2$ 控制所没有用到的粗糙条件。

对给定 $j$，(7) 主项的倒 $\varphi$ 权在每个较大档的总成本至多 $\prod_{p}(1+2/(p-1))\le e^K$，在第 $j$ 档的成本至多 $K^{m+j}/(m+j)!$。每种 $w$ 在该 $j$ 出现至多一次，故所有 (7) 的加性误差共 $O(N^{0.78+1/200}\log L)$。于是 (9) 的总成本除以 $\mathfrak S(N)N$ 至多

$$
 C\gamma^{-2}
   \sum_{j\ge0}(4e^K)^j\frac{K^{m+j}}{(m+j)!}+o(1)
 \le C_K\gamma^{-2}\frac{K^m}{m!}+o(1).
\tag{10}
$$

最后用 $(m+j)!\ge m!\,j!$，且 $C_K$ 为绝对常数。当 $m\to\infty$，$\gamma^{-2}=10^6(m+1)^2$ 仅为二次多项式，故先选固定 $m=m(\eta)$ 可令 (10) 小于 $\eta/2+o(1)$。大 $N$ 的剩余误差吸收入 $\eta$。这证明 (6) 第一式；第二式由 (7) 取 $y=N^\gamma,w=1$ 给出。

这个推论把自然尺度上的常数损失控制到任意预先给定的大小。对于固定的 $\gamma$，(8) 允许的第一档截断 $m$ 有上限，(10) 只提供固定常数的误差。尤其 (6) 没有给出 (8) 型逐模分布，也没有决定留下的 $H_{N^\gamma}$ 与正性门槛之间的符号。
