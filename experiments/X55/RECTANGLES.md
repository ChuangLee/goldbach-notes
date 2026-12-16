# X55 独立分路　一个坏偶数迫出许多超出局部预期的素数矩形

[B]　2026-12-16　[推过，待复核]　输入沿用 experiments/X50/RESULTS.md 第 2–5 节的普通总量、可求和尾和 budget.json 的积分上界。这里不需要 X19 的四倍容量，也不取 GRH、ABC。文献定位见 SOURCES.md。

## 1　可单独反驳的结论

令 $N$ 是大偶数，$L=\log N,\ \ell=\log L,\ z=L/\ell,\ W=\prod_{p\le z}p,\ \Phi=\varphi(W),\ P=W/(\Phi L)$。令 $H=\sqrt{9/8}$。存在绝对常数 $\eta,c>0$，使得以下两件事至少成立一件。

* 有 $\gg S(N)N/L^2$ 组 $p+(N-p)$ 双素数，$p\in(N/4,N/3]$。$S=S(N)$ 是二元哥德巴赫奇异级数。
* 有至少 $cL$ 个两两不交的区间 $[A,HA]\subset[N^\eta,H\sqrt N]$。每个区间取 $V=2N/(3A), X=V/W$ 及
  $$
   r=\left\lfloor\frac{\log X}{\log(1/(1.1P))}\right\rfloor .
  $$
  在区间中存在互异素数 $q_1,\ldots,q_r$，模 $W$ 同余。另有至少 $\exp(.08r)$ 个互异整数 $b\in[V,HV]$，模 $W$ 同余，平方自由，最小素因子 $>HA$。每一个
  $$
     p_{ib}=N-q_i b
  $$
  都是素数，且所有矩形、行、列的这些素数互异。还可以要求
  $$
   J(\boldsymbol q)
    =\sum_{i<j}\ \sum_{\substack{\lambda>z\ {\rm prime}\\\lambda\mid q_i-q_j}}
       \frac1\lambda
     \ \le\ \frac r{\sqrt{\ell}} .\tag{1}
  $$

令 $t=\log A/L$，则 $r=(1-t+o(1))L/\ell$。任一 $2\times2$ 角满足
$$
 N=\frac{p_{11}p_{22}-p_{12}p_{21}}{p_{11}+p_{22}-p_{12}-p_{21}}.
$$
分母为 $-(q_1-q_2)(b_1-b_2)\ne0$。同一个偶数被许多素数四元组唯一确定。每个 $N-p_{ib}$ 的最小素因子恰是所在行的 $q_i$，故不同单元格的 $p$ 确实不同。

**新充分条件。** 固定上述 $W,r$ 和 (1)。对所有充分大的偶数，只须证明：有这种矩形的互不相交区间最多 $o(L)$ 个。更强但直接的目标是每组可行的 $q_i$ 与列剩余类，其所有公共列数均 $<\exp(.08r)$。第 6 节将这个数与局部乘积比较。不需要估计原素数对个数。这条矩形上界开放。

## 2　正权如何获利

令 $I=(N/4,N/3]$，采用三角形窗
$$
 f(u)=\int_0^{\log H} 1_{\{0\le \log(3u/2)-v\le\log H\}}\;dv ,
 \qquad C=\int f(u)du=\tfrac23(H-1)^2.
$$
它的支撑为 $[2/3,3/4]$，窗函数作用在 $u=(N-p)/N$。每个 $s\in[\eta,1/2]$ 取 $A=N^s,\ V=2N/(3A)$。行列分别为
$$
 {\cal Q}=\{q\in[A,HA]\colon q\text{ 素}\},\qquad
 {\cal B}=\{b\in[V,HV]\colon\mu^2(b)=1,\ P^-(b)>HA\}.
$$
$F(x)=(1-2x)_+^2$。给每列非负权
$$
 v_s(b)=\left[\sum_{d\mid b}\mu(d)
 \{F(\log d/L)-F(s+\log d/L)\}\right]_+ .
$$
写 $m=\#{\cal Q}$，$n=\sum_{{\cal B}}v_s(b)$，$e=\sum_{q,b}v_s(b)1_{\mathbb P}(N-qb)$，都随 $s$ 变化。令
$$
 B=\int_\eta^{1/2}\frac{L^2mn}{CN}\,ds,\quad
 E=\int_\eta^{1/2}\frac{L^3 e}{S CN}\,ds,\quad
 G=\frac{L^2}{S CN}\sum_{p\in I\ {\rm prime}} f((N-p)/N)1_{\mathbb P}(N-p).
$$
下面用到的两个界为
$$
 \limsup_N B \le B_*=4\log 2+\tfrac38+\tfrac{.512511}{4}
   <3.275717,\qquad
 \lim_{\eta\downarrow0}\liminf_N(E+G)\ge4 .\tag{2}
$$

先取 $s$ 积分。对一对 $q,b$，若忽略端点和 $P^-(b)$，同时入框的 $s$ 长度恰好为 $f(qb/N)/L$。若 $P^-(b)>HA$，则 $q=P^-(qb)$，每个补数只取一个分拆。在固定 $\eta$ 上，所有因子超过 $N^\eta$，个数有界。设 $a=qb$，把 $s$ 换成 $\log q/\log a$、$L$ 换成 $\log a$，逐行差 $O_\eta(1/L)$。合并 $d$ 和 $qd$ 两项，列权恰为
$$
 (b_2)_+,\qquad b_2=\sum_{d\mid a}\mu(d)
  (1-2\log d/\log a)_+^2 .
$$

给出误差细节。固定 $\eta$ 时，普通粗数行数 $O_\eta(N/L)$，反射素数的粗数行数 $O_\eta(SN/L^2)$。前者筛 $a$ 到 $N^\eta$，后者同时筛 $a,N-a$。若 $\eta$ 接近平方根，可先降低筛限。故对数冻结误差为 $o(1)$。丢掉 $q\le HN^\eta$ 外只会漏掉两个最小因子比值 $\le H$ 的行。固定层 $k\ge3$ 可固定最大素因子以外的乘积 $u$，将最大素因子 $Q$ 及 $N-uQ$ 一起上界筛。每个选择的归一化价 $\ll_k1/\varphi(u)$。其余素因子的倒数和 $O_\eta(1)$，近邻那一对的倒数双和 $O_\eta(1/L)$。对 $k=2$，近邻迫使两者均 $\asymp\sqrt N$，同样固定小者再筛大者，$O(1/L)$。普通行用素数定理作同样估计。下端漏项先按固定 $k$ 用 X19 research-even.md (G) 后的最小因子界，最后按 X50 (6) 的可求和尾让 $k$ 无限增大。上端 $q\le\sqrt a<\sqrt N$，没有截断损失。

X50 (3) 第一式给普通反射总量 $4+o(1)$，乘窗后不变。具体地，BV 有最大端点，窗有界变差，边界条带与高层直接按整个 $I$ 估，主项积分改为 $CN$。素数行权为 1，余行保留正部只增加。因此得到 (2) 右式。此处不需要 X50 针对真实高层的 .512511 上界。

普通行的形状测度按 X19 (G) 是 $d\nu_k=\prod_{i<k}dx_i/(k!\prod_{i\le k}x_i)$，$x_k=1-\sum_{i<k}x_i$，乘窗后按 $CN$ 归一。于是 $B\le\sum_{k\ge2}\int (b_2)_+\,d\nu_k+o_\eta(1)$。二因子为 $4xy$，贡献 2。三因子排成 $x\le y\le u$，权为 $8xy-2(1-2u)_+^2$。当最大者 $u\ge1/2$，积分是 $4\int_{1/2}^1(1-u)du/u=4\log2-2$。其余区域用
$$
 \frac{b_2}{xyu}\le \frac8u-\frac{8(1-2u)^2}{u(1-u)^2}
   =\frac{8(2-3u)}{(1-u)^2}\le18
$$
和面积 $1/8$，贡献 $\le3/8$。X50 (4) 前的符号判定给四、五、六层正部为零。其 budget.json 中 by_degree.2.capacity_4_positive 除以 4，给普通七层起的正部 $\le .12812775$。这就给出 (2) 左式。

只看固定四角也可得一条中间结论。按每框均匀行、列权 $v_s/n$ 独立有放回地各抽两个，定义 $C_4$ 为四角全素的概率。用测度 $d\mu=L^2mn\,ds/(CN)$。两次 Cauchy 和 Jensen 给
$$
 \frac1B\int (L/S)^4 C_4\,d\mu\ \ge (E/B)^4 .
$$
若 $G\to0$，先 $N\to\infty$ 再 $\eta\downarrow0$，右侧下极限至少 $2.22338$。在独立剩余类模型，单个 $\lambda\nmid N$ 的四角修正为 $1+(\lambda-2)^{-3}$，$\lambda\mid N$ 为 1。由避开配对矩阵 $J-I$ 的四次迹得到。模型中总因子至多 $2\exp(\sum_{j\ge3,\ j\ {\rm odd}}j^{-3})<2.107$。下一节直接让行数增长。

## 3　同一小素数条件和尺度数量

只需考虑 $G\le.005$ 的子列。固定充分小的 $\eta$，由 (2) 可使 $E\ge3.985$，$B\le3.276$。$W=N^{o(1)}$，故全部行和列都是模 $W$ 的单位。对单位剩余类 $a,d$，称 $(a,d)$ 允许，当 $(N-ad,W)=1$。每个 $d$ 有 $\Phi D$ 个允许的 $a$，反之相同，其中
$$
 D=\prod_{\lambda\le z,\ \lambda\nmid N}\left(1-\frac1{\lambda-1}\right),
 \qquad DP=(1+o(1))S/L .
$$
后式中对于大素因子，$\sum_{\lambda>z,\lambda\mid N}1/\lambda=o(1)$，在 $z<\lambda\le L$ 用 Mertens，$\lambda>L$ 用因子数。对于 $\lambda\nmid N$ 尾由平方倒数和控制。

令 $m_a,n_d,e_{ad}$ 为各格的行数、列权、边权。对固定 $d$ 作包含排除，模数是 $h\mid W,(h,N)=1$，每模仅一单位剩余类 $q\equiv N/d\bmod h$。对整段 $[A,HA]$，BV 覆盖全部 $h\le W\le A^{1/4}$。故任意固定 $K$，
$$
 \sum_{a:(a,d)\,\text{允许}}m_a
    = Dm+O_{\eta,K}(A/L^K).
$$
此处只按 $W$ 的因子合并，未要求每一个模 $W$ 的剩余类单独均匀。填入虚行、虚列
$$
 M_a=\max(m_a,.001m/\Phi),\qquad T_d=\max(n_d,V/(W L^2)).
$$
逐格展开并用上式得
$$
 \sum_{\text{允许}}M_aT_d
 \le(1.001+o(1))Dm\{n+\Phi V/(W L^2)\} .
$$
$m\asymp_\eta A/L$，故积分后额外列价为 $o(1)$。如果几乎所有尺度上都有 $e_{ad}\le1.21P M_aT_d$，则
$E\le1.21\cdot1.001\cdot3.276+o(1)<3.969$。

更精确地，定义好尺度为某格严格超过该上界。每个尺度 $e\ll_\eta SN/L^3$。这是因为对任一 $b$，筛 $q,N-bq$ 得 $\ll_\eta SA/L^2$，列数 $\ll_\eta V/L$，列权 $\ll_\eta1$。于是好尺度的 Lebesgue 测度至少是某个正数。每次选一点并删除距离不超过 $2\log H/L$ 的邻域，得到 $\gg_\eta L$ 个互不相交的行区间。下面每个好尺度独立选格。

## 4　从平均度到多行共用同一批列

固定一好格，$M=M_a,\ T=T_d$。给列 $b$ 记邻居行数 $d_b$。由 $e_{ad}>1.21P MT$ 和 $d_b\le M$，度至少 $1.2P M$ 的列总权大于 $.01P T$。在每个这种列的邻居中均匀无放回抽 $r$ 行。第 5 节将证明至少一半选择满足 (1)。

将这批好选择按行元组再计一次。总可选行组数至多 $M^r/r!$。因为 $PM=N^{s+o(1)}$ 或更大，$r^2/(PM)=o(1)$，有一个满足 (1) 的行组，其公共列总权至少
$$
  .005P T\,(1.2P)^r(1-o(1)).
$$
$v_s\ll_\eta1$，$T\ge X/L^2$，且 $X(1.1P)^r\ge1$，所以公共列个数至少
$$
 c_\eta\frac{P}{L^2}\left(\frac{1.2}{1.1}\right)^r
   >\exp(.08r).
$$
这步是二部图的公共邻居双计数。给所有列同一行组，以及只用足够分散的行组，是后两节的关键。

## 5　筛掉靠模数碰撞得到的异常元组

固定上节的高度列 $b$。若 $\lambda>z$ 素且 $\lambda\le A^{1/4}$，任意指定的模 $\lambda$ 剩余类内，邻居数
$$
 \ll_\eta \frac{A}{W\lambda L^2}\left(\frac W\Phi\right)^2
 \ll_\eta d_b/\lambda .\tag{3}
$$
第二步使用 $d_b\ge1.2P\cdot.001m/\Phi$ 与 $m\asymp_\eta A/L$。证明第一步时令 $q=q_0+W\lambda j$，长度 $Y\asymp A/(W\lambda)\ge A^{2/3}$。同时筛 $q,N-bq$。对于 $\ell'\nmid bNW\lambda$，有两根。若 $(b,N)>1$ 则无邻居。其余 $\ell'\mid bN$ 且 $\ell'\nmid W\lambda$ 至多损失一个根。$\ell'\mid W\lambda$ 可全部省掉。$b$ 的素因子数有界且因子 $>HA$，$N$ 的 $>z$ 素因子倒数和 $o(1)$。这给出 (3)。

所用初等上界筛的统一版本如下。长 $Y$ 的整数段每个素数省去 $\rho(p)\le2$ 类，取 $Z=Y^{1/100}$，则幸存数
$\ll Y\prod_{p\le Z}(1-\rho(p)/p)$。遇到全禁的模数直接为零。用 Tao 讲义定理 30，$R=Y^{1/5}$，余项 $\ll\sum_{d\le R^2}\tau_3(d)2^{\omega(d)}\ll R^2\log^5Y$。归一化 $\prod_{p\le Z}(1+\rho(p)/(p-\rho(p)))$ 的除数分布下，$\mathbb E\log d\le2\log Z+O(1)$，故 $d\le R$ 留正比例，得到所写版本。将同一方法用于未分格的 $q,N-bq$，小素数的损失为 $O(S)$。对单变量粗数，同样筛到 $\min(Y^{1/100},N^\eta/2)$ 即可。

由 (3)，两条独立不同的邻居行模 $\lambda$ 碰撞概率 $\ll_\eta1/\lambda$。对于 $\lambda>A^{1/4}$，固定非零差含这类素因子至多四个。于是
$$
 \mathbb E J\ll_\eta r^2\big(1/(z\log z)+A^{-1/4}\big)
 \ll_\eta r/\ell.
$$
Markov 给出 (1) 对 $1-o_\eta(1)$ 比例的行组成立。

## 6　同一行元组的局部价格和独立对照

给定 $q_i$，只要求 $b\in[V,HV]$ 且 $b\equiv d\bmod W$。放开 $b$ 的所有其他条件。换成 $b=d+Wj$，$j$ 段长 $(H-1)X+O(1)$。若 $\lambda>z$，令 $\nu_\lambda$ 为 $\prod_i(N-q_i(d+Wj))$ 在模 $\lambda$ 的根数。$\lambda\le z$ 时无根。对 $\lambda>z$ 有 $r<z$，并且
$$
 r-\nu_\lambda\le r1_{\lambda\mid N}
  +\sum_i1_{\lambda=q_i}
  +\sum_{i<j}1_{\lambda\mid q_i-q_j}.
$$
确有邻居时 $q_i\nmid N$。由 (1) 和 $-\log(1-y)=y+O(y^2)$ 在 $y=1/\lambda$ 处的展开，
$$
 \log\prod_{\lambda>z}
   \frac{1-\nu_\lambda/\lambda}{(1-1/\lambda)^r}
 \le o(r)+J+O(r/z)=o(r).
$$
所以同一行组全部整数列的 Hardy–Littlewood 局部乘积预测至多
$$
 ((H-1)X+O(1))P^r \exp(o(r))
    \le \exp(-.09r).
$$
把 $1/\log p$ 替换成 $1/L$ 的相对因子为 $\exp(O(r/L))$。这里仅计算局部乘积。实际矩形由第 4 节强迫，至少 $\exp(.08r)$ 列。

**独立对照。** 只给通过 $W$ 的每个整数独立标记，概率 $P$。为比较首个素数 $q_i$ 可以预先给定全部行。对于满足最小因子条件的一固定元组，各单元格落在不同真实地址。故其公共列数受均值 $O(XP^r)$ 的二项分布控制。取 $K=\lceil\exp(.08r)\rceil$，尾概率 $\le(eO(XP^r)/K)^K\le\exp(-.16rK)$。所有行组、列余类、区间端点的可能整数组合共 $\exp(O(rL))$ 个，连续参数只改变有限个整数边界和 $r$。并集仍趋零。若 $N$ 也在一段 $[Y,2Y]$ 内遍历，同一估计可再乘 $2Y$。这个对照直接使用 $p_{ib}$ 的地址，未给每个单元格另造独立标签。

**保留与删除。** 删掉 (1) 会容许 $q_i$ 在 $W$ 以外共享过多模数。删掉列的最小素因子限制，地址唯一性和独立对照需重算。固定 $r$ 的四角和任意给定常数个线性型的渐近均不提供第 1 节所需的增长元组上界。普通世界在同一张乘积图中也有大量常数边长的全素矩形。第 4 节的新条件把行数提高到公共列预测由大转小的临界点之外。
