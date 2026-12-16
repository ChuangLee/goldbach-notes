# 两个短和与逐偶数的缺口估计

[B] 独立推导。设 $N$ 为大偶数，$L=\log N$，$x_d=\log d/L$，$p$ 始终指素数，$n=N-p$，限 $p\le N/2$。用
$$
 S=\prod_{\ell\mid N}(1-1/\ell)^{-1}
 \prod_{\ell\nmid N}\left(1-\frac1{(\ell-1)^2}\right),\quad
 W_b(m)=\sum_{d\mid m}\mu(d)b(x_d),\quad
 \langle U\rangle=\frac{2L}{SN}\sum_{p\le N/2}(\log p)U(N-p).
$$
乘积指标 $\ell$ 取素数。$b$ 是实光滑函数，负半轴可任作光滑紧支撑延拓。本文只使用上筛和整数等差计数。特别地，常数对 $N$ 的根基一致。

## 1　可直接用的读数

**无条件，逐偶数。** 固定 $b$ 在非负轴支撑于 $[0,B]$，$B<1/2$。允许 $b(0)\ne0$。则
$$
 \langle |W_b|\rangle\ll_b 1,\qquad
 \langle 1_{\mu^2(n)=0}|W_b(n)|\rangle\ll_b L^{-1/2}.
 \tag{1}
$$
因此 $\langle\lambda W_b\rangle$ 和 $\langle\mu W_b\rangle$ 相差 $O_b(L^{-1/2})$。更精确地，对固定充分小 $z>0$，
$$
 \limsup_{N\to\infty}\langle 1_{P^-(n)<N^z}|W_b(n)|\rangle\ll_b z^{1/2}.
 \tag{2}
$$

令 $D\in(0,1/2)$ 固定，$\kappa=3/2-\sqrt2$。对 $\psi$ 属于给定光滑紧支撑有界族，$g_h(x)=h\psi((x-D)/h)$，所有足够小的固定 $h>0$ 均有
$$
 \limsup_{N\to\infty}\langle |W_{g_h}|\rangle\ll_{D,\psi} h^\kappa .
 \tag{3}
$$
先固定 $h$ 再令 $N$ 增大。右端隐常数与 $h$ 无关。

**两项归约。** 取 $D=1/3$，$\gamma=1-D$，$\theta=D-h$。选固定 $C^\infty$ 非降函数 $\chi$，在 $t\le1$ 为零，$t\ge2$ 为一。取
$$
 A_h(x)=(x-D)\chi((x-D)/h),\qquad
 B_h(x)=(x-D)\chi((D-x)/h),\qquad
 g_h(x)=x-D-A_h(x)-B_h(x).
$$
只在 $[0,1]$ 上使用前两者。最后一项是 (3) 的函数。定义两个**有向**标量
$$
 U_h=\left\langle\mu^2(n)\sum_{d\mid n}\mu(d)A_h(x_{n/d})\right\rangle,\quad
 V_h=\langle\mu(n) W_{B_h}(n)\rangle.
$$
$U_h$ 只用到 $d<N^{\gamma-h}$ 的普通标记，附平方自由投影。$V_h$ 只用到 $e<N^\theta$ 的带符号标记，允许换 Liouville。前者可用原始普通标记计算至 $o(1)$，见 §5。对每个大偶数，
$$
 \boxed{\quad
 \frac2{SN}\sum_{p\le N/2,\ N-p\ {\rm prime}}(\log p)\log(N-p)
 = U_h+V_h+O(h^\kappa)+o_h(1).\quad}                       \tag{4}
$$
直接证明用 $n>1$ 时
$$
 \frac{\Lambda(n)}{L}=\sum_{e\mid n}\mu(n/e)(x_e-D).
$$
乘 $\mu^2(n)$。在普通段置 $d=n/e$。在另两段恒有 $\mu^2(n)\mu(n/e)=\mu(n)\mu(e)$。缺口项用 (3)。半区间给每对取一次，对角不影响等式。依赖 $x_n$ 的普通权保留到最后，避免冻结 $n$ 时引入移动端点。

**判定。** 若某趋零序列 $h_j$ 使 $\liminf_j\liminf_N(U_{h_j}+V_{h_j})>0$，则充分大的逐偶数均有表示。若普通标记给出 $U_h=1+o_h(1)$，只需 $\liminf_j\liminf_N V_{h_j}>-1$。若两者分别趋向 1 与 0，则得归一渐近。对给定小固定 $h$，保留 (4) 中的缺口费用。这里未估出强制正性的最大固定 $h$。

(1) 无条件把完整的有向带符号和压到常数规模，包括换成模内先求和再乘 $\mu(e)B_h(x_e)$ 的写法。其隐常数可随 $h$ 增长。下面的差分变体还给出一致性。对 $A_h,B_h$ 两族，$V_h$ 单独及 $U_h$ 单独在 $h\downarrow0$ 都是 $\limsup_N$ 意义下的 Cauchy 族，距各自的极限族为 $O(h^\kappa)$。确实，$B_h-B_{h'}$ 在 $h/2\le h'\le h$ 时满足 (3)，逐级相加，再用 (4) 即可。这仍缺逐偶数的单向常数。没有把 (1) 的绝对值上界当作抵消。

## 2　随机选色平方上筛

写 $t=1$ 或 $t$ 为素数幂，$t\le N^\eta$，$(t,N)=1$。$P=N-tm$。以下 $c,d,\eta>0$ 固定得足够小，使
$$
                2B+2c+2d+\eta<1 .
$$
只保留 $P$ 为素数、$N^d<P\le N/2$ 的 $m$，权为 $\log P$，记作 $a_t(m)$。$t=1$ 时丢掉 $P\le N^d$ 对本文全部读数代价 $O(N^{-1+d+o(1)})$，由 $\tau(n)\ll N^{o(1)}$ 即得。

取 $1/2<r\le1$，$\rho=1-r$。每个素数独立以概率 $\rho$ 染色。固定光滑 $F,J$ 满足 $F(0)=J(0)=1$，在非负轴支撑分别不超过 $c,d$。设
$$
 C(m)=\sum_{\substack{u\mid m\\u\text{ 的所有素因子均染色}}}\mu(u)F(x_u).
$$
$m$ 的素因子全未染色的概率为 $r^{\omega(m)}$，此时 $C=1$。又 $W_J(P)=1$。于是
$$
 \sum_m a_t(m)r^{\omega(m)} |W_b(m)|^2
 \le L\!\!\sum_{N/(2t)\le m<(N-N^d)/t}
  W_b(m)^2\,\mathbb E C(m)^2\, W_J(N-tm)^2.                         \tag{5}
$$
这个正上筛保留了两份平滑差分的相消。直接把 $r^{\omega}$ 截到短除数通常不再是上界。

**主项。** 令 $z=(\xi,\zeta,\alpha,\beta,\sigma,\tau)$ 各在 $\Re z_j=1$ 积分，$\widehat b(z)=\int_{\mathbb R} b(x)e^{zx}dx$。置
$$
 G(s)=s\frac{(s+\alpha+\beta)^\rho}{(s+\alpha)^\rho(s+\beta)^\rho},\qquad
 K=\frac{\sigma\tau}{\sigma+\tau}
 \frac{\alpha^\rho\beta^\rho}{(\alpha+\beta)^\rho}
 \frac{G(\xi)G(\zeta)}{G(\xi+\zeta)} .
$$
每个右半平面的单独因子取主支。定义
$$
 I_r(b)=\int K\widehat b(\xi)\widehat b(\zeta)
 \widehat F(\alpha)\widehat F(\beta)\widehat J(\sigma)\widehat J(\tau)
 \prod_{j=1}^6\frac{dz_j}{2\pi i}.
$$
则 (5) 右端等于
$$
 \frac{SN}{2tL}\left(\frac t{\phi(t)} I_r(b)+o(1)\right).               \tag{6}
$$
这里 $o(1)$ 对指定的光滑紧支撑有界族和所有所列 $t$ 一致。$r=1$ 时可省去 $F$ 及其两重积分。

逐项核对如下。先按六个除数展开，针对同余计数，每个六元组相容时主项为区间长除以最小公倍数，误差 $O(1)$。不相容时主项为零。总计数误差 $\ll_b L N^{2B+2c+2d}$，由严格余量吸收。把主项作六次反演。对每个素数 $\ell$ 设 $Z_j=\ell^{-z_j/L}$，
$$
 M=(1-Z_1)(1-Z_2)\{r+\rho(1-Z_3)(1-Z_4)\},\quad
 T=(1-Z_5)(1-Z_6).
$$
当 $\ell\nmid Nt$ 时局部因子为 $1+(M+T-2)/\ell$。$\ell\mid N$ 时为 $1+(MT-1)/\ell$，$\ell\mid t$ 时为 $1+(M-1)/\ell$。这三式来自两个互异根、同根、第二个线性式无根。尤其在选色平方中，两个染色指示的并集每个素数只付一次概率。

记
$$
 R_I=\prod_{\emptyset\ne U\subseteq I}
 \zeta_{\rm Riem}\!\left(1+\sum_{j\in U}z_j/L\right)^{(-1)^{|U|}} .
$$
把欧拉积除以 $R_{12}^rR_{1234}^{\rho}R_{56}$，幂在绝对收敛半平面按欧拉对数定义。一般素数余项为 $1+O(\ell^{-2})$。在 $z_j/L\to0$ 时局部余项分别趋向
$$
 \frac{1-2/\ell}{(1-1/\ell)^2},\qquad (1-1/\ell)^{-1},\qquad
 (1-1/\ell)^{-1}.
$$
$\ell=2$ 总在第二类。对 $|\Im z_j|\le L^{1/4}$，一般素数可按 $\ell^{-2}$ 支配收敛，异常素数相对总误差 $\ll L^{-3/4}\sum_{\ell\mid Nt}(\log\ell)/\ell=o(1)$，故余积为 $(1+o(1))S\,t/\phi(t)$。其余的 $\zeta$ 因子按极点展开，给出 $L^{-2}K$。尤其四变量部分为
$$
 \frac{\alpha\beta}{\alpha+\beta}
 \frac{P(\xi)P(\zeta)}{P(\xi+\zeta)},\qquad
 P(s)=\frac{s(s+\alpha+\beta)}{(s+\alpha)(s+\beta)}.
$$
此行仅是有理函数恒等式，分数幂仍按原线性因子逐个取。全部频率上，展开后的绝对欧拉积由 $\prod_\ell(1+C\ell^{-1-1/L})\ll L^{C'}$ 控制，截去高频可用光滑性任意省对数。这里也保证交换求和与反演合法。最后乘实际区间长 $N/(2t)+O(N^d/t)$ 和 $L$，即得 (6)。

## 3　窄缺口的代价

由 (6)，固定 $b$ 时主项泛函有界。需要额外证明
$$
                 |I_r(g_h)|\ll h^{3-2r}.                            \tag{7}
$$
在 $\Re s=1,2$ 上，$G$ 与 $1/G$ 分别有界于 $C(1+|\alpha|+|\beta|)^C |s|^{r}$ 和同式的 $|s|^{-r}$ 版。求一次 $s$ 导数可再乘 $|s|^{-1}$，多项式次数允许增大。由 $|s+a|\asymp |s|(1+|a|)^{O(1)}$ 及对数求导即得。

$\widehat g_h(s)=h^2e^{Ds}\widehat\psi(hs)$。对 $\xi,\zeta$ 的积分提出 $h^4 e^{D(\xi+\zeta)}$。沿虚方向对相位分部积分一次。具体做法是用光滑齐次截断把区域分为 $|\xi|\ge |\zeta|/2$ 与 $|\zeta|\ge|\xi|/2$ 两片，分别对较大变量积分，截断的导数 $\ll1/(|\xi|+|\zeta|)$。作用于 $1/G(\xi+\zeta)$ 的导数给 $|\xi+\zeta|^{-1}$。作用于截断、$G$ 或 $\widehat\psi$ 时同样可取这一因子。最后一种情况用 $h(1+h|\xi|)^{-M-1}\le |\xi|^{-1}(1+h|\xi|)^{-M}$。其余四变量贡献至多多项式乘快速衰减。因此二重积分绝对值至多常数乘
$$
 h^4\iint\frac{|\xi|^r|\zeta|^r(1+h|\xi|)^{-M}(1+h|\zeta|)^{-M}}
 {|\xi+\zeta|^{1+r}}\,|d\xi\,d\zeta|
 \ll h^4 h^{-2r} h^{-1}.
$$
固定和变量时余下一个变量的有效长度 $O(1/h)$，和变量核可积。这就给出 (7)。对 $0<u\le h$，
$$
 b_{h,u}(x)=g_h(x)-g_h(x+u)
$$
在剥离 $u/h$ 后仍是同一有界族，故 (7) 右端再乘 $(u/h)^2$。支撑上限统一小于 $1/2$。

## 4　另一侧正矩与最小素因子

设 $q=1/r\in[1,2)$，$2\le R\le N^\eta$，$v=\log R/L$，$\eta$ 也取小于 $d$ 和 $1/50$。有
$$
 \sum_{P^-(m)\ge R} a_t(m) q^{\omega(m)}
 \ll_q \frac{SN}{tL}\,v^{-q}.                                       \tag{8}
$$
为看清 $q$ 的代价，取 $\sigma=3/5$。以概率 $1-1/q$ 独立选取 $m$ 的各个不同素因子，令乘积为 $u$。$\mathbb E\log u\le(1-1/q)L<L/2$，故 $u\le N^{\sigma}$ 的概率至少 $1/6$。于是
$$
 q^{\omega(m)}
 \le6\sum_{\substack{u\mid m,\ u\le N^{\sigma}}}\mu^2(u)(q-1)^{\omega(u)}.
$$
$q=1$ 只取 $u=1$。每个 $u$ 皆 $R$-粗，且 $(u,N)=1$。若 $\ell\mid (u,N)$ 则 $P=\ell\mid N$，可以先删掉全部 $P\mid N$ 的项，其总费用 $N^{o(1)}$。写 $m=uw$，对 $w$ 施用二维上界筛。以固定 $\eta<d$ 为筛限指数，在 $\ell<N^\eta$ 去掉 $N-tuw\equiv0$ 的根，在 $\ell<R$ 也去掉 $w\equiv0$。可取筛余项所用模数上限 $N^{1/5}$，因 $N/(tu)\ge N^{2/5-\eta}$，标准上界筛的余项 $\ll N^{1/5} L^{O(1)}$ 可吸收。局部最多两个根，在 2 仅一个根。根数给出的筛积至多
$$
 \ll \frac{S}{L\log R}\frac{tu}{\phi(tu)}.
$$
这是把两个独立的一维筛积相乘，再给 $\ell\mid N$ 的重根或 $\ell\mid tu$ 的失根补一次 $(1-1/\ell)^{-1}$。乘素数权 $L$，用 $t/\phi(t)\le2$ 和
$$
 \sum_{\substack{u\le N^\sigma\\P^-(u)\ge R}}
 \frac{\mu^2(u)(q-1)^{\omega(u)}}{\phi(u)}
 \le\prod_{R\le\ell\le N^\sigma}\left(1+\frac{q-1}{\ell-1}\right)
 \ll_q v^{1-q},
$$
得 (8)。

现在先证 (3)。对 $P^-(n)\ge N^h$，在 (5) 和 (8) 间作 Cauchy，$t=1$，得到
$$
 \limsup_N\langle 1_{P^-(n)\ge N^h}|W_{g_h}(n)|\rangle
 \ll h^{3/2-r-q/2}.
$$
否则令 $\ell=P^-(n)$，$t=\ell^a\Vert n$，$m=n/t$。若 $t>N^\eta$ 且 $h<\eta$，则 $a\ge2$，由 $\sum_{\ell^a>N^\eta,\ a\ge2}\ell^{-a}\ll N^{-\eta/2}$ 和平凡除数界可丢。这里及下文 $\ell\mid N$ 的项都只涉及 $p\mid N$。其余项 $u=x_\ell\le h$，因 $(m,\ell)=1$，
$$
 W_{g_h}(n)=W_{b_{h,u}}(m).
$$
用 (5)、(7)、(8)，取 $R=\ell$，单个 $t$ 的归一贡献上界为
$$
 \frac1{\ell^a} \left(C h^{3/2-r}+o_h(1)\right)
 \frac{u}{h}u^{-q/2}.
$$
这里 $o_h(1)$ 对 $\ell$ 一致，源自 $b_{h,u}/(u/h)$ 的有界光滑族。对 $a,\ell$ 求和，用 $\sum_{\ell\le N^h}x_\ell^{1-q/2}/\ell\ll_q h^{1-q/2}$，即得同一幂。取 $r=1/\sqrt2$ 完成 (3)。

固定 $b$ 时取 $r=q=1$。用 $b(x)-b(x+u)$ 的光滑范数 $O_b(u)$ 代替上一行的差分界，得到 (2)。在固定 $z$ 的粗端仍用一次 Cauchy，便得 (1) 第一式。对第二式，对任意 $\ell^a\Vert n$ 且 $a\ge2$ 用同一差分，不再要求 $\ell$ 为最小因子。$t\le N^\eta$ 时 (5) 右端 $\ll u^2 SN/(tL)$，而 $\sum a_t(m)\ll N/t$ 由 Brun–Titchmarsh 和 $t/\phi(t)\le2$ 得出。归一后每项至多 $O_b(u\sqrt{L}/t)$，因 $\sum_{\ell,a\ge2}\log\ell/\ell^a<\infty$ 得到所求。大 $t$ 如前丢掉。

## 5　普通项与标准分布的关系

普通项 $U_h$ 可由 $[d,s^2]\le N^{\gamma-h}L^{2C}$ 的普通除数标记计算至 $o(1)$。展开 $\mu^2(n)=\sum_{s^2\mid n}\mu(s)$，留 $s\le L^C$，例如 $C=20$。因
$$
 \sum_{n\le N}\tau(n)\sum_{s^2\mid n,\ s>L^C}1
 \ll NL\sum_{s>L^C}\frac{\tau(s^2)}{s^2}\ll N L^{1-C/2},
$$
乘 $\log p$ 和归一因子后仍可丢。短 $s$ 部分同一最小公倍数的重复次数 $\le\sum_{s\le L^C}\tau(s^2)\le L^{3C+1}$。对 $N$ 不互素的模数只会涉及 $p\mid N$。这样确定的 $U_h$ 使用普通模数，允许有平方。条件若只供平方自由模数，应单列投影输入。

若普通分布对任一 $\beta<\gamma$、每个 $A$ 满足
$$
 \sum_{\substack{m\le N^\beta\\(m,N)=1}}\
 \max_{y\le N/2}
 \left|\sum_{p\le y,\ p\equiv N\bmod m}\log p-\frac{y}{\phi(m)}\right|
 \ll_{\beta,A} N L^{-A},                                            \tag{9}
$$
对普通项用分部求和即可取主项。把 $s$ 补满的主项尾部同样可丢。确实 $1/\phi([d,s^2])\ll(L+\log(2s))(d,s^2)/(ds^2)$，对 $d\le N$ 求和只多付 $\ll L\tau(s^2)$。所得 $d$ 权按 $d^{-w}$ 的 Dirichlet 级数是
$$
 \mathcal D_N(w)=\prod_{\ell\nmid N}
 \left(1-\frac1{\ell(\ell-1)}-\frac1{\ell^{1+w}}\right).
$$
这是因为 $\ell\mid d$ 时的局部系数是 $-1/\phi(\ell)+1/\phi(\ell^2)=-1/\ell$。$\mathcal D_N(w)\zeta_{\rm Riem}(1+w)$ 在 $w=0$ 等于 $S$。同 §2 的截频，令 $w=z/L$ 得 $\mathcal D_N(z/L)=(1+o(1))Sz/L$，对 $|\Im z|\le L^{1/4}$ 一致。取 $H(x)=A_h(\log(N-y)/L-x)$，$0\le y\le N/2$，负轴统一光滑延拓。反演的主项系数是 $-H'(0)=1$。积分 $dy$ 再归一即 $U_h=1+o_h(1)$。

由 (4)，若另有对每一 $\beta<1/3$ 的带符号原始和在 $p\le N/2$ 满足
$$
 \sum_{\substack{e\le N^\beta\\\mu^2(e)=1,\ (e,N)=1}}
 \left|\sum_{p\le N/2,\ e\mid N-p}\mu(N-p)\log p\right|
 =o(SN/L),
$$
就得逐偶数渐近。此充分条件可直接换为同式的 $\lambda$，也可仅保留 $V_h$ 一个有向标量。$h$ 取趋零序列即可。

## 6　范围

判据只读 $p\le N/2$ 的一个固定端点。普通标量内部依赖 $x_{n/d}$，所以仅从分布定理推出它时用了 (9) 的区间最大值。带符号标量内部只依赖 $x_e$。分数幂 $\kappa$ 已见 [Aquila 定理 6](https://hexagonmath.org/pdf/2611.01251v1#page=9)，其补充说明还有乘法表指数。这里的额外内容是对真素数补数的直接整数上筛与两个固定标量的归约。未使用 (9) 证明 (1)–(4)。关于前例、主项条件及反向见证，见 [PRIOR.md](PRIOR.md)。


## 7　撤去普通项的平方自由投影

有更直接的变体
$$
 U_h^{\rm raw}=\left\langle\sum_{d\mid n}\mu(d)A_h(x_{n/d})\right\rangle,\qquad
 U_h^{\rm raw}-U_h=o_h(1).                                        \tag{10}
$$
故 §1 的普通项只要平方自由 $d$，且无需任何平方自由条件施加于 $n$。令 $s(n)=n/\operatorname{rad}n$，$\delta_n=x_{s(n)}$。对任意函数 $b$，
$$
 \sum_{d\mid n}\mu(d)b(x_{n/d})
  =\mu(\operatorname{rad}n)\,W_{b(\cdot+\delta_n)}(n).                \tag{11}
$$
这是把 $d$ 换成 $\operatorname{rad}(n)/d$。在 (10) 左端差中只看非平方自由 $n$。仿射部分只余高次素数幂，总归一费用 $O(N^{-1/2+o(1)})$。短函数 $b=B_h+g_h$ 满足
$$
 |W_{b(\cdot+\delta_n)}|
 \le |W_b|+\int_0^1 |W_{b'(\cdot+u)}|\,du .
$$
对积分内外用 (1) 的第二式，这给 $O_h(L^{-1/2})$。同样可将 $V_h$ 换成 $\lambda$。若 (9) 只对平方自由模数成立，对 (10) 的主项直接使用
$$
 \prod_{\ell\nmid N}\left(1-\frac{\ell^{-w}}{\ell-1}\right)
$$
代替 $\mathcal D_N$。除以 $1/\zeta_{\rm Riem}(1+w)$ 后在零点仍等于 $S$，其余证明相同。

## 8　单个尖折点

记 $A_0(x)=\max(x-D,0)$，$B_0(x)=\min(x-D,0)$，完全取消过渡带。则有更明确的逐偶数结论
$$
 \begin{split}
 &\frac2{SN}\sum_{p\le N/2,\ N-p\ {\rm prime}}(\log p)\log(N-p)
 = U_0+V_0=U_0^{\rm raw}+\langle \lambda W_{B_0}\rangle+o(1),\\
 &\limsup_N\bigl(|U_0^{\rm raw}-U_h^{\rm raw}|+
   |V_0-V_h|+\langle|W_{B_0}-W_{B_h}|\rangle\bigr)\ll h^\kappa .
 \end{split}                                                       \tag{12}
$$
特别地 $U_0^{\rm raw}, V_0$ 逐个偶数一致有界，任取一列严格子指数逼近端点即可判定。第一行第一等号是恒等式。为证其余部分，要控制平滑宽度随 $N$ 缩小，单凭固定 $h$ 的 (3) 尚不够。

### 8.1　保留频率的上界

令 $h_*=(L(\log L)^2)^{-1}$。对 $h_*\le w\le h_0$ 和固定光滑紧支撑有界族中的 $\psi$，$g_w(x)=w\psi((x-D)/w)$ 满足
$$
 \langle |W_{g_w}|\rangle
 \ll w^\kappa
 \begin{cases}
  1, &w\ge L^{-1/2},\\
  (\log L)^C, & h_*\le w<L^{-1/2}.
 \end{cases}                                                       \tag{13}
$$
说明如何把 §2 的渐近主项换成足够的上界。把六重反演中实际欧拉积记作 $E_N(z)$，取
$$
 B_*(z)=\bigl(1+\sum_{j=1}^6|z_j|/L\bigr)
       (1+|\alpha|+|\beta|+|\sigma|+|\tau|),\qquad
 H(z)=\frac{|\xi|^r|\zeta|^r}{|\xi+\zeta|^r}.
$$
沿用各变量实部为一的直线。对 $j=\xi$ 或 $\zeta$，有
$$
 L^2 |E_N(z)| \ll S (\log L)^C B_*(z)^C H(z),\qquad
 L^2 |\partial_j E_N(z)|\ll S (\log L)^C B_*(z)^C H(z)
 \left(\frac1{|j|}+\frac1{|\xi+\zeta|}\right).
 \tag{14}
$$
在 $\max_i |z_i|\le L^{3/4}$ 的区域可同时去掉两式的 $(\log L)^C$。

逐项证明 (14)。把 $E_N$ 写作 §2 的 $R_{12}^rR_{1234}^{\rho}R_{56}$ 乘余积。对任一原始线性因子 $u=\sum_{i\in I}z_i$，经典无零线上的界和极点展开给
$$
 |\zeta_{\rm Riem}(1+u/L)^{\pm1}|
 \ll (L/|u|)^{\pm1}(1+|u|/L)^C,\qquad
 \left|\partial_u\log\zeta_{\rm Riem}(1+u/L)\right|
 \ll |u|^{-1}(1+|u|/L)^C.
$$
这里只要 $\Re s\ge1, |\Im s|\ge1$ 区域 $\zeta,1/\zeta,\zeta'/\zeta$ 的任意多项式界。各线性因子逐个使用后，保留 $L^{-2}|K|$，只额外付 $B_*^C$。含 $j$ 的 $u$ 全部是 $j$ 或 $\xi+\zeta$ 再加 $\alpha,\beta$ 的某个子和，故求导的损失正如 (14)。余积中一般素数因子 $1+O(\ell^{-2})$ 的导数 $O((\log\ell)/(\ell^2 L))$，异常素数因子 $1+O(1/\ell)$ 的导数 $O((\log\ell)/(\ell L))$。直接对乘积求导，不必除以可能为零的局部因子。由 $\sum_{\ell\mid Nt}1/\ell\ll 1+\log\log L$ 及 $\sum_{\ell\mid Nt}(\log\ell)/\ell\ll\log L$，余积和导数分别 $\ll(\log L)^C$、$\ll(\log L)^C/L$。$L^{-1}$ 可吸收到 $B_*(z)/|j|$。在截断区域 §2 的小频分析给余积 $O(S)$，导数 $O(S\log L/L)$ 已被 $S/|j|$ 吸收。这就证明 (14)。

现在对实际积分做 §3 的一次分部积分，使用 (14) 代替 $K$ 的估计。$wL\ge(\log L)^{-2}$ 时 $B_*^C$ 至多多付 $(\log L)^{2C}$ 和固定个快速衰减幂次。$w\ge L^{-1/2}$ 时，在截断区域没有对数损失，在余区至少一个变换的缩放频率大于常数倍 $L^{1/4}$，快速衰减吸收所有对数。这里直接在整个积分分部积分后再分区取绝对值，不出现边界项。六元组计数误差仍省固定次幂，因为只用了权的上确界。$g_w(x)-g_w(x+u)$ 在 $u\le w$ 时同样多出因子 $u/w$。于是 §4 的证明逐字给出 (13)，也适用于中心在 $D$ 的某个固定小邻域内的族。

### 8.2　尖折点的最后一段

当 $w/2\le w'\le w$，$B_w-B_{w'}$ 是 (13) 的一员。对 $w$ 逐次折半到 $[h_*,2h_*]$。区间 $w\ge L^{-1/2}$ 的费用总计 $O(h^\kappa)$，以下各项总计 $O(L^{-\kappa/2}(\log L)^C)=o(1)$。剩下高度 $O(h_*)$、支撑宽度 $O(h_*)$ 的尖角，直接按 $e\mid n$ 展开取绝对值。Brun–Titchmarsh 给出归一代价
$$
 \ll Lh_*\sum_{|x_e-D|\ll h_*}\frac1{\phi(e)}
 \ll Lh_* (1+Lh_*)=o(1).
$$
$e$ 与 $N$ 不互素时先删 $p\mid N$。由此证明 (12) 的 $W$ 与 $V$ 部分。结合 (1) 的第二式，先固定 $h$ 后趋零，即可在 $V_0$ 换用 $\lambda$。

对于 (11) 的平移问题，先丢 $s(n)>L^{20}$。有
$$
 \sum_{n\le N}\tau(n)s(n)^{1/2}\ll N L^2
$$
因为在 $1+1/L$ 的正 Dirichlet 级数中，一阶素数项为 $2/\ell^{1+1/L}$，其余项的素数和一致有界。故归一后的尾部代价 $O(L^{-6})$。余下 $0\le\delta_n\le\Delta=20\log L/L$。每一平滑差分 $b=B_w-B_{w'}$ 的平移上确界，由 §7 的导数积分法与 (13) 控制，只额外乘 $1+\Delta/w$。这在 $w\ge L^{-1/2}$ 时有界，在余区至多为 $(\log L)^{O(1)}$。最后尖角宽度放大至 $O(\Delta+h_*)$，高度仍 $O(h_*)$，费用 $\ll Lh_*(1+L\Delta)=o(1)$。再用 (11) 以及固定 $h$ 的 (10) 得 $U_0^{\rm raw}-U_0=o(1)$，从而完成 (12)。

**用途。** 从现在起，普通短和可用平方自由模数的单项 $\mu(d)(x_{n/d}-1/3)_+$，带符号短和可用 $\lambda(n)\mu(e)\min(x_e-1/3,0)$。两者都是有向的，任删离端点 $h$ 内的一段需用上述平滑过渡。尖折点把逐偶数的常数问题定在一个固定权上。
