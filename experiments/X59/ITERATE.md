# X59　乘积位移与固定和的反复放大

[B]　[推过]　依赖 [OpenAI，The joint Dickman law for consecutive integers，2026-09-24](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf) 中的辅助引理（下称 JD），以及 Dirichlet GRH 的素数特征和估计。各自使用的位置在 [放大](AMPLIFY.md) 和 [长进程](TERMINAL.md)。本稿给出连接两者的论证和结论。以 $N\to\infty$ 为唯一外部极限，$L=\log N$。

## 1　要得到的结论

在 $(0,1)$ 中任取固定非空开区间 $I$。$N$ 逐个取充分大的偶数，$n$ 在 $n/N\in I$ 的奇数中均匀分布，分拆为 $N=n+(N-n)$。把素因子按重数列出，记录其对数除以 $L$ 后的递减序列，记为 $\pi(n)$，并补零。目标推论为

$$
 (\pi(n),\pi(N-n))\ \Longrightarrow\
 \mathrm{PD}(1)\otimes\mathrm{PD}(1).                                  \tag{1}
$$

另有一条有符号结论。对任意有界连续的两端形状函数 $U$，

$$
 \mathbb E_n\,\lambda(n)\lambda(N-n)\,U(\pi(n),\pi(N-n))\to0,            \tag{2}
$$

$\lambda(m)=(-1)^{\Omega(m)}$，$\Omega$ 计重数。可在任一固定有限对数网格上指定两端各格的个数。这里网格指分点 $0<r_0<\cdots<r_J=1$ 固定的区间 $(r_{j-1},r_j]$，不包括 $(0,r_0]$。允许将奇数限制去掉，或改为任一固定剩余类。证明中的固定模处理见放大引理，亦见下文。

因此每个固定 $1/2<\alpha,\beta<1$ 都有
$$
 \Pr\{P^+(n)>N^\alpha,\ P^+(N-n)>N^\beta\}
     \to \log(1/\alpha)\log(1/\beta).                                 \tag{3}
$$
两个端点均满足事件时，写作 $n=ap,\ N-n=bq$，其中 $p,q$ 为大素因子。余因子分别小于 $N^{1-\alpha},N^{1-\beta}$，且其中 $\Omega(a)+\Omega(b)$ 为奇和为偶的比例各趋于一半。给定固定 $\epsilon>0$ 可使两端余因子都小于 $N^\epsilon$。取对角序列还可得两个余因子均为 $N^{o(1)}$，没有在此指定趋零速度。

同一证明给出 $n,\ n+N$ 的联合极限，允许 $n/N$ 在任意固定有界正区间。原始反射只做一次，后面每轮都是同方向的位移。

## 2　被放大的量

固定 $e\in\{0,1\}$，以及任意两组单位复数。将各组按格计重数相乘，得到完全乘法函数 $f_0,g_0$，其中 $p\le N^{r_0}$ 及 $p>N$ 处赋值 1。记
$$
 f=\lambda^e f_0,\quad g=\lambda^e g_0,\quad
 F=f-\mu,\qquad
 \mu=\begin{cases}\mathbb E_{\mathrm{PD}} f_0,&e=0,\\0,& e=1.\end{cases}
$$
$\mu$ 用极限的格计数取值。先证
$$
   \frac1N\sum_{n\equiv a\bmod m}\phi(n/N)\,g(n)F(N-n)=o(1)            \tag{4}
$$
对固定 $\phi\in C_c^\infty((0,1))$，$m,a$ 固定。初始权可取非负实函数。式 (4) 加上单端格计数极限、有限 Fourier 反演就得到所述联合格计数和有符号结论。单端阶乘矩由数倍数给出
$\mathbf 1_{\sum t_i<1}\prod_i dt_i/t_i$，重复的大素因子是零密度，边界带可用 $\sum 1/(p_1\cdots p_j)$ 估计。固定模不影响大素因子。细化网格后即得 (1)、(2)，可先用递减序列的乘积拓扑，在 $\ell^1$ 中由非负且总长趋于 1 也成立。开区间端点可由光滑逼近去掉。对 $\alpha>1/2$ 一侧超过阈值的点至多一个，其期望个数为 $\int_\alpha^1 dt/t$，得到 (3)。

我们使用下列一组辅助函数。$B=\lfloor L^\delta\rfloor$，$.084<\delta<.089$，$T=\lfloor B^{.32}\rfloor$，给定固定非负整数 $v$，
$$
  G_{B,v}(n)=\prod_{\substack{B^{1000}<p\le\exp(4B)\\p\mid n}}
                              (1+p^{-v/B})/2 .
$$
一个 $H$ 是有限个这样的 $G$ 的乘积，可为空积。输入时允许第一侧是 $g$ 或 $\overline F$，第二侧为 $F$，各可附上已有的 $H$。设基准长度 $X=N\prod_{\nu<i}T_\nu$，位移 $Q\asymp X$ 为正整数。反射符号 $\sigma=-1$，顺向符号 $\sigma=+1$。对第一侧记 $W$，第二侧记 $Z=FH$。

**放大引理的输出。** 设某个固定 $c>0$ 满足
$$
 \left|\frac1X\sum_{n\equiv a\bmod m}\phi(n/X)
           W(n)Z(Q+\sigma n)\right|\ge c.                            \tag{5}
$$
支撑使 $n,Q+\sigma n$ 均在固定的 $[c_0X,C_0X]$ 内。任选上述幂次范围内一个开子区间，严格低于已有 $H$ 中的全部幂次。则可事先选定有限组 $\delta,v$ 以及正整数 $D$，还有 $C,\kappa>0$。对满足 (5) 的每个充分大输入，总有组内选择使 $Y=XT$、$Z_*=FHG_{B,v}$ 和
$z(t)=Z_*(t)1_{0<t\le CY}$ 满足
$$
 \frac1Y\int_{\|D Q\theta\|\le C_{\rm freq}/T}
                 |\widehat z(\theta)|^2\,d\theta\ \ge\ \kappa ,
 \qquad \widehat z(\theta)=\sum_t z(t)e^{2\pi i t\theta}.             \tag{6}
$$
常数和有限组可对 $Q/X$ 在紧集内统一选定。输出只记录第二侧新增的权，其余参数不进入 $Z_*$。完整的推导见 [AMPLIFY](AMPLIFY.md)。下文实际还用其先于 (6) 的结论
$$
 \frac1Y\sum_{u\in\mathbb Z}\left|
       \frac1T\sum_{\substack{i\in J\\i\equiv a'\bmod D}}z(u+iQ)
                       \right|^2\ \ge\ \kappa,                       \tag{7}
$$
其中 $J$ 为长度 $\le CT$ 的一段整数。(6) 右侧的频率宽度常数可在固定时域截断后另取足够大，记作 $C_{\rm freq}$。两条的常数允许调整。(7) 到 (6) 由 Parseval 和等比求和界
$\ll\min(1,1/(T\|D Q\theta\|))$，因为 $\int|\widehat z|^2\le4CY$。这里只用同一个截断上端 $C$，窗口内标签任意。

## 3　放大一次可再次输入

展开 (7) 得到以 $h=k-i$ 为下标的相关
$$
 R(h)=\frac1Y\sum_{t\in\mathbb Z}\overline {z(t)}\,z(t+hQ).
$$
每个的系数非负且至多 $C'/T$，总系数至多 $C'$，$|R(h)|\le 4C$，$R(-h)=\overline{R(h)}$。故存在固定 $b_1,b_2>0$，至少 $b_1T$ 个整数 $b_2T\le h\le CT$ 满足 $|R(h)|\ge b_1$。于是 $Q'=hQ\asymp Y$。将 $0<t/Y\le C-Q'/Y$ 切成固定小格，两端不完整的格贡献有统一的小上界。用固定有限组非负光滑内逼近，某一格在 (5) 中仍有固定正下界。可一并删去 $t/Y$ 靠零的格。新的符号是 $+$，第一侧为 $\overline {Z_*}$，第二侧为 $Z_*$，$m=1$，$X'=Y$。这一步的下界独立于 $N$。

取 $k=360$。在 $(.084,.089)$ 内预留 $k$ 个严格分离的开区间，按**递减**次序使用。若 (4) 沿某列失败，先用 (7)，将上段操作做 $k-1$ 次，末轮取 (6)。每个结点的离散选择只有固定有限种，每次保留一个正比例的子集使选择相同。更明确地，在同一层的全部保留前缀中，用放大引理选出同一组参数的正比例，再为每个保留前缀产生 $\gg T_i$ 个后继，并同样对光滑格作有限分类。各层都对下一层可能的紧区间和固定正下界统一。总层数固定。末端的 $B_i,T_i,v_i,D,C,\kappa$ 可沿子列固定选择，包含 $B_i$ 时指固定其幂次。故存在一组
$$
 \mathcal A\subset\prod_{i<k}\{1,\ldots,\lceil C_iT_i\rceil\},
 \quad |\mathcal A|\gg\prod_{i<k}T_i ,
$$
其中每个有序元组都给出
$$
 \frac1Y\int_{\|DN\theta\prod_{i<k}h_i\|\le C/T_k}
                        |\widehat z(\theta)|^2\,d\theta\ge\kappa ,
 \qquad Y=N\prod_{i\le k}T_i .                                      \tag{8}
$$
关键是每个元组使用**同一** $z=FH1_{(0,CY]}$。重复乘积按有序元组计重。一次迭代后，早先变化的初始权和端点截断都已在 (7) 的全和中消失。

## 4　同一频率对许多乘积回返

**引理。** 固定 $s\ge1,\eta>0$。若 $K_i\to\infty$，$\epsilon\to0$，并有
$$
 \Pr_{1\le h_i\le K_i}\{\|\xi h_1\cdots h_s\|\le\epsilon\}\ge\eta,
$$
则存在 $1\le d\ll_{\eta,s}1$ 使
$$
             \|d\xi\|\ll_{\eta,s}\epsilon/(K_1\cdots K_s).            \tag{9}
$$

先取 $s=1$。相邻两个命中值间总有一步 $d\le 2/\eta$，令 $\Delta=\|d\xi\|\le2\epsilon$。若 $\Delta=0$ 即得。按 $h\bmod d$ 分组，每组沿实线以步长 $\Delta$ 走至多 $K/d+1$ 步，遇到的整数邻域数至多 $3+K\Delta/d$，每邻域包含至多 $1+2\epsilon/\Delta$ 步。总命中数
$\ll_\eta (1+K\Delta)\epsilon/\Delta\ll_\eta\epsilon/\Delta+K\epsilon$。
吸收 $K\epsilon$ 即可。一般 $s$ 时，对正比例的后 $s-1$ 元组在首坐标上用此结论，再选同一个 $d$ 的正比例子族，归纳应用到 $d\xi$。这一步只要求命中事件有正的箱内密度，允许每轮选择依赖全部早先的位移。

用非负测度 $|\widehat z|^2 d\theta/Y$ 对 (8) 平均，质量上界 $4C$，下界固定。故有固定正质量的频率对正比例的**全箱**元组命中。引理给出某个有界正整数 $d$ 满足
$$
 \frac1Y\int_{\|dDN\theta\|\le C' N/Y}
                         |\widehat z(\theta)|^2\,d\theta\gg1 .       \tag{10}
$$
对有限多个 $d$ 求和后取一个即可。因 $9.5<360\cdot .32\cdot .084$ 且 $360\cdot .32\cdot .089<10.5$，有
$$
                NL^{9.5}<Y<NL^{10.5}
$$
对充分大的 $N$ 成立。[TERMINAL](TERMINAL.md) 对每个固定 $dD$ 证明 (10) 左侧趋零。这给出 (4) 和相应的顺向结果。

## 5　量词与去条件

固定幂次的严格间隔可以很小。有限次下降保证后来的辅助乘子对旧标签的改变量趋零。若只放大一次，$T<L^{.029}$，末端估计的对数代价压不下去。若把乘积按无重集合处理，(9) 所需的密度依据消失。若每条历史都用不同的末端权，(8) 不能对同一测度平均。高频格数随 $N$ 变化时，有限分类、固定下界和误差次序都要重做。即使对角选择给出 $a,b=N^{o(1)}$，从这里到 $a=b=1$ 仍有筛去全部小因子和控制相对误差两个任务。
