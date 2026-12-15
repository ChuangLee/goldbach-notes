# 越过平方根的两个素因子

[推过] 对任意固定非空开区间 $I\subset(0,1)$，每个充分大的偶数 $N$ 均有
$$
 \#\{n\text{ 奇}:n/N\in I,\ P^+(n)>N^{19/25},\ P^+(N-n)>N^{19/25}\}
 \gg_I N.                                                            \tag{1}
$$
沿用 PROJECT 的极限分布、$b=1/2$、$\mathcal V$、$P_\phi$ 及 (2)–(9)。下面增加的是短侧两个素因子乘积超过平方根的读数。第二端可以是任意完整形状函数。

## 1　用一枚小素因子移出平方根

令
$$
 \mathcal R=\{(r,v):0<r<v<1/2,\quad r+2v<1,\quad 5r+2v<57/32\}.
$$
给定有界连续核 $j$ 紧支撑于 $\mathcal R$，令
$$
 C_j(\pi)=\sum_{r,v\in\pi} j(r,v).
$$
那么对另一端任意平方可积形状函数 $F$，
$$
 \mathbb E[C_j(\pi)F(\pi')]=\mathbb E C_j\,\mathbb E F.                \tag{2}
$$
同样允许核在远离零的闭区域上分段连续，支撑到不等式的边界。由单端阶乘矩，去掉薄边界的 $L^2$ 费用趋零。两端对称。区域总长 $r+v$ 的上确界是 $153/256$，可取 $r=.19,v=.39$ 达 $.58$。

只需证明 $j$ 为盒子指示，$F$ 有界且只依赖对数位置大于某个 $\delta_0>0$ 的点。取光滑权 $w$，如 PROJECT 第一节。右端整数记为 $m=N-n$。固定 $0<\eta<\delta<\delta_0$，$\delta$ 要远小于盒子到两条边界的正距离，且 $2\delta<1$。令
$$
  V=\sum_{N^\eta<\ell\le N^\delta}\ell^{-1},\qquad
  K(m)=\frac1V\sum_{N^\eta<\ell\le N^\delta}1_{\ell\mid m}
$$
求和只取素数。由一端的 (2) 阶乘矩或直接数奇倍数，
$$
 V\to\log(\delta/\eta),\quad
 \mathbb E(K-1)^2\to 1/\log(\delta/\eta).
$$
在有限中心的加权求和中先乘上 $K$，最后令 $\eta\downarrow0$。由于 $C_j$、$F$ 有界，费用可任意小。令 $m=\ell d$，右端形状 $F(\ell d)=F(d)$，均以 $\log N$ 为分母。$m$ 奇等价于 $d$ 奇。

用 [Lichtman，命题 5.2，第 20 页](https://arxiv.org/pdf/2309.08522#page=20) 和 [第 8–9 页的记号与定义 2.1](https://arxiv.org/pdf/2309.08522#page=8)。其参数取 $x=N$，$a=N$，$Q_1=1/2$（$Q_1<q_1\le2Q_1$ 只含 1），$q_2,q_3$ 分别为盒内两枚素数，皆要求不整除 $N$。$q_i\mid N$ 的情况在原始左端的单边际上合计 $o(1)$。命题中的短变量为 $\ell$，长变量为 $d$，用 $\alpha_\ell=1_{\ell\text{ 素}}$，$\beta_d=1_{d\text{ 奇}}F(d)$。有界系数先按上界缩放。对四个变量分别作二倍分段。端点截短的素数指示仍满足 (2.2)，用 Siegel–Walfisz 和长模平凡界即可，$\ell\ge N^\eta$ 也超过该命题的 $z_0$。

记短变量指数为 $t\in[\eta,\delta]$。参数条件去掉固定小量后正是
$$
 0<t,\quad 2t+r+2v<1,\quad
 \theta+t+5r+2v<2,\quad
 2\theta(t+v-r)+t+5r+2v<2 .
$$
取 $\theta=7/32$。因 $v-r<1/2$，$t=0$ 时最后一条由倒数第二条严格推出。先取 $\delta$ 足够小，再取 $\eta$，最后取命题中的 $\epsilon>0$ 远小于 $\eta$ 及其余余量，全部参数满足，尤其 $0<|a|<x^{1+\epsilon}$。光滑权 $w(1-\ell d/N)$ 在非零二倍盒 $\ell d\asymp N$ 上用常数个张量阶梯函数作一致逼近，精度任意预定。误差可由非负主项和原始表的 $\mathbb E K=O(1)$ 控制。命题误差为任意负对数幂乘 $N$，二倍盒只有 $O(\log^4 N)$ 个。

所以对 $q=q_2q_3$，可在加权和中把 $1_{\ell d\equiv N\bmod q}$ 换成 $1_{(\ell d,q)=1}/\varphi(q)$。因 $q_i$ 在固定正幂以上，$1/\varphi(q)$ 一致等于 $(1+o(1))/q$。给定 $m\le N$，与它有公共因子的 $q_i$ 只有 $O(1)$ 种，删掉它们对相应素数倒数和的影响一致为 $o(1)$。余下主项就是 $\prod_{i=2}^3\sum 1/q_i$ 乘右侧 $K F$ 平均。由 Mertens 它的第一因子趋于 $\mathbb E C_j$。按先 $N\to\infty$ 后 $\eta\downarrow0$，得到 (2)。

凡两组标记各自允许有多个素因子，且其组内总长为上述 $r,v$ 时，可以先在不同的对数小盒内指定各个点，再把每组乘成 $q_i$。系数至多固定常数，落入同一小盒的两个标记由边际阶乘矩按细分删去。故 (2) 也适用于可这样分组的任意固定阶。下面只需两枚。

## 2　整块都在光滑部分上的读数

固定
$$
 \alpha=19/25,\quad p=1-\alpha=6/25,\quad u=9/125,\quad K_0=57/32 .
$$
令 $C=C_j$，核为如下区域的指示
$$
 u<r<p,\qquad b-r<v<\min\big((1-r)/2,(K_0-5r)/2\big).                   \tag{3}
$$
其中 $v>b-p>p$。两枚点均在 $b$ 以下，而 $r+v>b$，故 $C$ 只在光滑部分 $S$ 上非零。记 $\mu=\mathbb E C$、$T=\mathbb E C^2$。定义
$$
 R(r)=\log\frac{\min(1-r,K_0-5r)}{1-2r},\quad
 V(v)=\log\frac{\min(p,1-2v,(K_0-2v)/5)}{\max(u,b-v)} .
$$
$R$ 的区间为 $(u,p)$，$V$ 的区间为 $(b-p,(1-u)/2)$。由阶乘矩有
$$
 \mu=\int_u^p R(r)\frac{dr}r,\quad
 T=\int_u^p R(r)(1+R(r))\frac{dr}r+
      \int_{b-p}^{(1-u)/2}V(v)^2\frac{dv}v .                          \tag{4}
$$
两对标记若互不相交则总长超过 1。共用 $r$ 时两个 $v<(1-r)/2$，共用 $v$ 时两个 $r<p$，所以只共一枚的两种积分都没有总长截断。两枚都共用给 $\mu$。

取 $\phi$ 支撑于 $(\alpha,1]$。关键的混合矩是
$$
 \mathbb E[P_\phi C]=-J,\qquad
 J=\int_u^p R(r)\left(\int_{1-r}^1\phi(x)dx\right)\frac{dr}r.              \tag{5}
$$
证明如下。先用 PROJECT (5) 的指数函数 $\phi(x)=e^{-z(1-x)}$。按阶乘矩给定 $(r,v)$，其余点的总长上界为 $w=1-r-v<b$。短集合与这两点的交集只能为空、只含 $r$ 或只含 $v$。交集为空时，在 PROJECT (6) 以 $w$ 代 $b$，还需补上 $(b-w)H_z(w)$，其中
$$
 H_z(w)=\sum_{k\ge0}\frac1{k!}\int_{\sum t_i\le w}
             \prod_i(e^{-zt_i}-1)\frac{dt_i}{t_i}=e^{-zw}.
$$
最后等式由 Laplace 变换 $1/(\lambda+z)$，也见 TRACE 第一节。单点交集时 $b-r,b-v\le w$，其余因子仍由 PROJECT (6) 积成 $1/z$。连同常数项，三份相加得到
$$
 \frac{e^{-zr}+e^{-zv}-1-e^{-zb}}z+(b-w)e^{-zw}
 =\int_b^{1-r}\phi+\int_b^{1-v}\phi-\int_b^1\phi+(b-w)\phi(r+v).
$$
对 (3) 积分后右端是 $L^2$ 连续泛函，因为 $r,v$ 都有固定正下界。用稠密性代回给定的 $\phi$。此时 $1-v<\alpha$，$r+v\le153/256<\alpha$，只剩 $-\int_{1-r}^1\phi$，得 (5)。

## 3　下界

按 PROJECT 的 $m=\log(2\alpha)$、$s=1-\log 2$，令 $h=\int_\alpha^1\phi$，$A,D$ 为原来的光滑均值与光滑二阶矩。取 $0\le\phi\le B_0$，新权 $U=P_\phi+\lambda C$。在有大点时完全不变，(2) 给 $\mathbb E[U F']=p(h+\lambda\mu)$。光滑部分的均值和二阶矩分别是 $A+\lambda\mu$ 与 $D-2\lambda J+\lambda^2 T$。故
$$
 4 B_0\,\Pr(H,H')\ge
 (4p-2m)h-A+(4p-1)\lambda\mu
          -\sqrt{s(D-2\lambda J+\lambda^2T)}.                          \tag{6}
$$
取 $y=(x-\alpha)/p$，
$$
 \phi(x)=1_{x>\alpha}(1+.15y+y^2+.1y^5),\quad B_0=9/4,\quad \lambda=7/50.
$$
式 (6) 右端大于 $.001162$，极限概率下界超过 $.000129$。单边际在界点无原子，故与 PROJECT 一样得到 (1)。

## 4　证书

运行 python3 -B beyond.py，再用 python3 -B beyond.py --verify。它复用 verify.py 的原投影有理上界，$D$ 的根号上界平方后除同一份 $s$ 的上界，仍是 $D$ 的上界。两个一维区间各分 1600 份。$R$ 中两项比分别递增、递减。$V$ 直接用分子左端和分母右端得上界，比值另有上界 2。$\int_{1-r}^1\phi$ 是递增的显式多项式。在 $1\le x\le2$ 上按 $y=(x-1)/(x+1)$ 取 $\log x=2\sum_{k\ge0}y^{2k+1}/(2k+1)$ 前 17 项，每项向下舍到 $10^{-15}$，尾项小于 $10^{-15}$。分数运算结果见 beyond.json。$\mu$ 用上界，因 $4p-1<0$。同一组 $\phi$ 取 $\lambda=0$ 得约 $-.009642$。
