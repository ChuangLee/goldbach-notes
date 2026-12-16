# 把两个真短核合在同一槽，奇偶相位就在互补线上

[B] X93 后续。本文处理一种真实的满长观察。§1 用 X80/TRACE (2) 的等距公式，§§2–3 给无额外标记的例外集估计，§4 在 X60 的反射平方输入下给带标记估计。逐中心结论见 §§9–12。固定核的实表边际不需附加前件。移动核在反射平方输入下允许去掉全部附加标记，还给出删带宽度阈值、低段素因子完整名单的乘积分布和整带计数的泊松极限。源头见同目录 endpoint_literature.jsonl。

## 1　正测度看对角，奇偶测度看互补线

在 $\sum t_i=1$ 上令 $\nu$ 为 X80 的各层参考测度之和，
$\varepsilon(t)=(-1)^{\#t}$，
$$
 D_f(t)=\sum_{I}(-1)^{|I|} f\big(\sum_{i\in I}t_i\big).
$$
在平方自由 $n>1$ 上，$t_i=\log p_i/\log n$，故这就是 $\sum_{d\mid n}\mu(d)f(\log d/\log n)$。若 $f,g$ 绝对连续且导数平方可积，
$$
 \int D_f D_g\,d\nu=\int_0^1 f'(u)g'(u)\,du,\qquad
 \int\varepsilon D_f D_g\,d\nu=-\int_0^1 f'(u)g'(1-u)\,du .         \tag{1}
$$
第一式就是 X80/TRACE (2)，第二式由 $D_{g(1-\cdot)}=\varepsilon D_g$ 得到。不论两短核的单独长度多长，当两许可长度之和不超过一时，第二个积分都为零。

固定 $0<a<b\le1/4$，取光滑 f 在 $[0,a]$ 恒一，$[b,1]$ 恒零。令 $g(u)=1-f(1-u)$。于是两核的长度分别是 b 和 $1-a$，可超长 $b-a$ 任意小。在每一非空形状上都有
$$
      W_f=D_fD_g=-\varepsilon D_f^2,\qquad
      \int W_f\,d\nu=0,\qquad\int\varepsilon W_f\,d\nu=-c_f,\qquad
      c_f=\int_0^1 |f'|^2>0.                                       \tag{2}
$$
f 取实值。对整数定义 $W_f(n)=-\mu(n)D_f(n)^2$，非平方自由值取零，$W_f(1)=0$。两个模数**都**落在各自真短区间，两个差分在同一真实槽上求积，得到的等价相位已到满长。取光滑阶梯从 $.20$ 降至 $.24$，许可总长为 $1.04$。$W_f(p)=1$。对共同核
$(1-\varepsilon(t)\varepsilon(w))\nu(dt)\nu(dw)$，一端真素数指示 P、另一端 $W_f$ 的读数为 $-c_f$，两端 $W_f$ 则为 $-c_f^2$。乘积参考在这两项上都给零。单槽支撑再限固定紧内时，可以先按下节的算术权校准、再用 DIRECT §2 的包络估计丢失的极小片。不能把截断后参考的精确值也写成零。

## 2　无附加标记的算术估计

取 $w\in C_c^\infty(0,\infty)$ 固定。设 $X\ge3,\ L=\log X,\ e(t)=e^{2\pi i t}$，令
$$
 S(\theta)=\sum_n w(n/X)W_f(n)e(n\theta).
$$
[推过] 一致于实 $\theta$，有
$$
  \sup_\theta |S(\theta)|\ll_{A,f,w} X L^{-A}
    \quad(A>0),\qquad
  \sup_\theta |S(\theta)|\ll_{\epsilon,f,w} X^{3/4+\epsilon}
    \quad(\text{Dirichlet GRH}).                                    \tag{3}
$$
第二个界的 $3/4$ 与 b 无关。仅先固定两个短除数再对剩余 Möbius 列用 $3/4$ 界，会多付 $X^{b/2}$。

**第一个界。** 展开 $D_f(n)^2$ 的两个短除数 $d,e_1$，置 $r=[d,e_1]$。均可限平方自由 $r\le (C X)^{2b}$。写 $n=r m$，则 $\mu(n)=\mu(r)\mu(m)1_{(m,r)=1}$。$m\asymp X/r=M\gg X^{1/2}$。每个 r 的有序除数对至多 $3^{\omega(r)}$。光滑权在此段的总变差有固定界。由
$$
  \mu(m)1_{(m,r)=1}=\sum_{\substack{h\mid m\\h\mid r^\infty}}\mu(m/h)
$$
和 [Davenport 界，见 Green–Tao 第 2 页](https://arxiv.org/pdf/0807.1725#page=2)，$h\le M^{1/2}$ 的贡献为
$\ll_B M L^{-B}\prod_{p\mid r}(1-1/p)^{-1}$。$h>M^{1/2}$ 时平凡上界为
$O(M^{3/4}\prod_{p\mid r}(1-p^{-1/2})^{-1})\ll_\epsilon M^{3/4}r^\epsilon$。第一乘积为 $O(L)$，且 $\sum_{r\le CX}3^{\omega(r)}/r\ll L^3$。取 B 足够大并求和即可。这里和后面光滑权都保留 $\log n$ 作分母。

**第二个界先处理非主特征。** 取 Dirichlet 逼近 $\theta=h/q+\beta$，$(h,q)=1$，$1\le q\le\sqrt X$，$q|\beta|\ll X^{-1/2}$。分 $k=(n,q)$，只须看平方自由 k，写 $n=k m,\ Q=q/k$。有 $(m,Q)=1$，另须 $(m,k)=1$。在模 Q 的单位群展开 $e(hm/Q)$，系数 $c_\chi$ 满足
$$
         \sum_{\chi\bmod Q}|c_\chi|\le\sqrt Q,\qquad
         |c_{\chi_0}|\le1 .
$$
这是 Parseval 和 Cauchy。令 $z=n/X,\ U=1+|\beta|X$。将 f 光滑延拓为实轴紧支撑函数，右端仍限 $u\le b$。写
$$
     f\!\left(\frac{\log d}{\log n}\right)
       =\int_\mathbb R a_z(\xi)d^{-i\xi/L}\,d\xi .
$$
这里 $a_z$ 是 $u\mapsto f(u L/(L+\log z))$ 的 Fourier 系数，$z$ 在 w 的支撑上时，所有固定阶 z 导数都对频率任意快衰减。对另一份引入 $\xi'$，记 $u=\xi/L,v=\xi'/L$。k 上的两个差分 Euler 因子合计模至多 $4^{\omega(k)}$。m 上的 Dirichlet 级数为
$$
 \begin{split}
  &\sum_{(m,k)=1}\frac{\mu(m)\chi(m)}{m^s}
        \prod_{p\mid m}(1-p^{-iu})(1-p^{-iv})\\
  &\quad=H_{k,\chi}(s;u,v)\,
       \frac{L(s+iu,\chi)L(s+iv,\chi)}
            {L(s,\chi)L(s+i(u+v),\chi)}.                            \tag{4}
 \end{split}
$$
$\Re s\ge1/2+\gamma$ 时 $|H|\ll_{\gamma,\epsilon} k^\epsilon$，$\gamma>0$ 任意固定。因为 $p\nmid k$ 时两边去掉 H 的局部一次系数相同，余比 $1+O(p^{-1-2\gamma})$；$p\mid k$ 时将所示四个局部 L 因子整体除去，代价 $\prod_{p\mid k}(1+O_\gamma(p^{-1/2-\gamma}))$。没有除以可能为零的左端局部多项式。

GRH 下在该半平面非主特征的 L 及其倒数为 $O_{\gamma,\epsilon}((Q(2+|\Im s|))^\epsilon)$。主特征只要避开 $\zeta$ 的极点固定距离也适用。简证如下。在 $2+iT$ 为圆心、半径 $3/2-\gamma/4$ 的圆内选取 $\log L$ 的分支，中心值有界，实部由初等多项式增长界为 $O_\gamma(\log(Q(2+|T|)))$。Borel–Carathéodory 在半径 $3/2-\gamma/2$ 上给相同量级的模界。在半径 $1/2$ 上用绝对收敛界，三圆定理在半径 $3/2-\gamma$ 上给该对数的固定小于一次的幂。$\zeta$ 的有界高度另看与极点隔开的紧集，删去的有限 Euler 因子按 H 同理。这里 $0<\gamma<1/4$。参见 [Simonič 第 1–2 页](https://link.springer.com/content/pdf/10.1007/s00009-023-02289-2.pdf#page=1) 的三圆论证。

对 $w(z)e(\beta X z)a_z(\xi)a_z(\xi')$ 作 Mellin 反演。在线 $\Re s=\sigma\in[1/2+\gamma,2]$，Mellin 变换的绝对值按纵向积分至多
$$
       O_A\left(\sqrt U(1+|\xi|+|\xi'|)^{-A}\right).
$$
确实 $|\Im s|\ll_w U$ 内由 Mellin Plancherel 和 Cauchy 给出该界，外部对 $\log z$ 分部积分，因总相位导数有对应的纵向下界，得到任意幂衰减。非主特征无极点，故由 (4) 移线至 $1/2+\gamma$ 后，合计
$$
   \ll X^{O(\epsilon)+\gamma}\sum_{k\mid q}\sqrt{X/k}\,\sqrt Q\,\sqrt U
     \ll X^{3/4+O(\epsilon)+\gamma}
$$
因为 $qU\ll\sqrt X$。$4^{\omega(k)}$ 和除数个数皆吸入任意小幂。

**主特征的两段。** 若 $U\le X^\gamma$，固定 k 展开 $D_f^2$ 的两个短除数，保留条件 $k\mid n,\ (n/k,Q)=1$。按 $l=[r,k]$ 写 $n=l j$；若 $(l/k,Q)>1$ 则无项，否则只需 $(j,lQ)=1$。对 j 的 $\mu(j)$ 用 $1/\zeta(s)$、上述局部因子界、Mellin 移线及相同的 $\sqrt U$ 损失。$l>C X$ 的项无贡献。单个除数对及 k 的代价
$\ll X^{O(\epsilon)+\gamma}(X/l)^{1/2}\sqrt U$。求和用
$$
          \sum_{r\le (C X)^{2b}}\frac{3^{\omega(r)}}{\sqrt{[r,k]}}
                 \ll X^{b+\epsilon}.
$$
因此主特征小 U 时总计 $\ll X^{1/2+b+O(\epsilon+\gamma)}$。

若 $U>X^\gamma$，使用 (4)。把 $|\xi|+|\xi'|>X^{\gamma/2}$ 的部分先在原有限和里按 Fourier 尾删去，任意省幂。余下无论两极点是否重合，都在 $|\Im s|\le X^{\gamma/2}$。移线围出的留数总和可在矩形
$$
        3/4\le\Re s\le5/4,\qquad |\Im s|\le2 X^{\gamma/2}
$$
的边界一次估计。该边界离每个极点至少 $1/4$，Mellin 变换因 $|\beta|X\gg_w|\Im s|+1$ 非驻相而任意省 U 幂。故留数合计任意省 X 幂，包括 $u=v$。新直线同非主情形。最后先缩小 $\gamma,\epsilon$ 即得 (3)。

## 3　可见的无标记中心有多少

取任意固定于这一批中心的整数列 B，支撑 $[1,C X]$，且 $\sum |B|^2\le X^{1+o(1)}$。在 $X\le N\le2X$ 写
$$
       C_B(N)=\sum_n w(n/X) W_f(n) B(N-n).
$$
例如 B 是另一份带固定窗的 $W_f$，或真素数指示。前者的平方和由 $\tau^4$ 的固定次矩给出。按 (3) 和 Parseval，在 Dirichlet GRH 下
$$
       \#\{N:|C_B(N)|> X L^{-A}\}\ll_{\epsilon,A} X^{1/2+\epsilon}.   \tag{5}
$$
无 GRH 且 $\sum |B|^2\ll X L^C$ 时，同样得 $O_{A,D}(XL^{-D})$，D 任意。这里固定 X 批次中的 B 可依赖 X，不得逐 N 更换。对固定光滑内窗可把对 N 的伸缩量 $X/N$ 作为有界参数，用一维 Sobolev 同时作用于该参数及其一次导数，两列平方和界完全相同。因而这些窗也可逐中心伸缩。

选择 $A>2$，上述无标记双端读数即在 $N/\log^2 N$ 的尺度趋零。与共同核给出的固定非零数相矛盾的量词，是除 (5) 所给例外外。对共同核的原目标逐中心，仍需处理例外本身。

## 4　逐中心且有微标记时，可以精确分开两种奇偶

[推过，条件] 输入为 [X60 的 (F)](../X60/FULL-QUOTIENT.md) 及该文明确列出的反射平方前件。固定其一批可用的 K 条不交微带，每带素数 $p\nmid N$ 的倒数和为 $\log 2+o(1)$，各取一枚，乘积记 A。令 $\mathcal A$ 为全部这些 A，$L=\log N$。假定
$$
 P_0=\min_{A\in\mathcal A}P^-(A)\ge\exp(L^{c_0}),\qquad
 \max\mathcal A\le\exp(O_K(L^{c_1})),\qquad 0<c_0<c_1<1/2 .
$$
$w\ge0$ 光滑紧支撑在 $(0,1)$。对每个充分大偶数 N，有
$$
 \begin{split}
 &\sum_{A\in\mathcal A}\sum_{\substack{p+Av=N\\p\ {\rm prime}}}
   \log p\,w(p/N)\,1_{\mu(v)=\pm1}D_f(v)^2\\
 &\qquad =\left(\frac{c_f}2+o(1)\right)
      \frac{\mathfrak S(N)N}{L}(\log 2)^K\int_0^1w(z)\,dz .           \tag{6}
 \end{split}
$$
两种符号用同一批标记。v 中所有对数片都按 $\log v$ 归一。式 (6) 的有号差就是 §1 由两个短核共同取出的满长相位。若固定 $\eta>0$ 只留 $P^-(v)>v^\eta$，右端的 $c_f/2$ 应改成相应符号和支撑的单端参考积分，两项之差在 $\eta\downarrow0$ 时趋零。尤其可固定一个小的正 $\eta$ 使两种符号都有正比例。此时 $Av$ 亦平方自由，微标记与 v 的素因子分开，$\mu(Av)=(-1)^K\mu(v)$。在每一条实际行上，微标记可由完整 $Av$ 的因子读出。

**将 (F) 用于这两个权。** 目标权由 $\tau(v)^2$ 控制。把它在 $L^D$ 处截顶后，每个二倍档应用 (F)，取比 D 大足够多的固定精度，最后合计 $O(L)$ 档。未截尾部在 $v\ll N/A$ 上由 $\sum_{v\le V}\tau(v)^4\ll V(1+\log V)^{15}$ 得到 $\ll (N/A)L^{15-D}$。源素数的对数、$\sigma_N(Av)$ 都至多损失 $O(L^2)$。而 $\sum_A1/A=(\log 2)^K+o(1)$。按先取 D 再取 (F) 精度及相应 K 的顺序，截顶损失可忽略。于是左边的源权 $\log p\cdot1_{p\ {\rm prime}}$ 可换成
$$
       \sigma_N(Av)=\mathfrak S(N)1_{(v,N)=1}h(Av),\qquad
       h(n)=\prod_{\substack{p\mid n\\p>2}}(1+1/(p-2)).
$$
$h(Av)=(1+O_K(1/P_0))h(v)$ 一致。对 $P^-(v)>v^\eta$，$h(v)=1+o(1)$，且 $p\mid N$ 的大素数删行花费 $O_\eta((N/A)^{1-\eta+o(1)})$。按确定的有序素因子区间用素数定理，得所述单端积分。固定 $\eta$ 有限多层，按 $\prod dt_i/t_i$ 计各坐标并除以排列数，剩余一枚素数提供内窗积分和 $N/(A\log(N/A))$，恰是 $\nu$ 的归一。

**放开 v 的小片。** 为统一于所有 A，置 $V=N/A$，$L_V=\log V$。对光滑 $\phi$，支撑限制 $0\le u\le.30$，这里允许在零有非零值，负轴作光滑紧支撑延拓。记 $D_{\phi,V}(m)=\sum_{d\mid m}\mu(d)\phi(\log d/L_V)$。存在固定阶紧支撑光滑范数 $\|\cdot\|_*$ 使 $1\le M\le C V$ 时
$$
   \sum_{m\le M}h(m)|D_{\phi,V}(m)|^2
       \ll \|\phi\|_*^2 (M/L_V+V^{.60}L_V^C).                        \tag{7}
$$
先写 $h(n)=\sum_{s\mid n}h_*(s)$，$h_*$ 支持奇平方自由数，$h_*(p)=1/(p-2)$。有 $h_*(s)\ll \tau_3(s)/s$，故
$$
 \sum_{m\le M,\ r\mid m}h(m)
   =\frac{M}{r}\,C_h\!\prod_{p\mid r}\frac{1+h_*(p)}{1+h_*(p)/p}
        +O(L_V^C),\qquad C_h=\prod_p(1+h_*(p)/p).
$$
$p=2$ 取 $h_*(2)=0$。取整误差按 $s\le M$ 直接求和，$s>M$ 的主项尾用 $[r,s]\ge s$。展开两个短除数，$r=[d,e]$，上述误差合计给 (7) 第二项。主项对 d、e 作 Mellin 分离，$s=(1+i\xi)/L_V,\ t=(1+i\xi')/L_V$，得到
$$
          C_h H(s,t)\frac{\zeta(1+s+t)}{\zeta(1+s)\zeta(1+t)} .
$$
每个素数的系数修正为 $1+O(1/p)$，所以 H 由 $1+O(1/p^2)$ 的局部因子绝对有界。该比值至多 $O((1+|\xi|+|\xi'|)^4/L_V)$。频率和小于 $\epsilon L_V$ 时用极点展开，其余用绝对收敛的 $O(L_V^3)$ 即足够。两份平滑系数任意快衰减，这证明 (7)。

若 v 平方自由，$p\mid v$ 很小，写 $v=p m$，则 $D_f(v)=D_{\phi,V}(m)$，其中
$$
 \phi(u)=f(\lambda u)-f(\lambda(u+\log p/L_V)),\qquad
 \lambda=L_V/\log v .
$$
在 $v\asymp V$ 下 $\lambda\in[.9,1.1]$，$\phi$ 和其 $\lambda$ 导数的固定阶范数都 $\ll_f\log p/L_V$，支撑上端小于 .30。把 $\lambda$ 的上确界用一维 Sobolev 付给 (7) 的两项即可，无需冻结每个 v。由 $h(pm)\le2h(m)$，对 $p\le(C V)^\eta$ 求和，$0<\eta<.1$，得到
$$
 \sum_{\substack{v\asymp V,\ \mu^2(v)=1\\P^-(v)\le v^\eta}}
                 h(v)D_f(v)^2
    \ll_f \eta^2 V/L_V+o(V/L_V).
$$
用了 $\sum_{p\le Z}(\log p)^2/p\ll\log^2 Z$。故可放开小片。由 (2) 的两条积分，$\mu(v)$ 各符号的参考 $D_f^2$ 权均为 $c_f/2$，完成 (6)。

若只要求 (6) 的有号差，在 Dirichlet GRH 下模型端还可直接任意省对数。对 $1_{(v,N)=1} h(v) W_f(v)$ 展开两短除数，余下 Dirichlet 级数为 $1/\zeta(s)$ 乘去掉 $Nr$ 处的局部因子和 $\prod_{p\nmid Nr}(1-h(p)p^{-s})/(1-p^{-s})$，后者在 $\Re s>1/2$ 绝对收敛。与 §2 主特征小 U 相同，$v\asymp V$ 上得到 $O_\epsilon(V^{1/2+b}N^\epsilon)$。若应用 (F) 时另要求任意精度，应随精度重选允许的 K。

## 5　为什么不能只从全部带标记定理删除 A

[证过] 取一批偶中心 $T\asymp X$，指定其中任一偶数 $N_*$。只改源素数表，给 $p$ 乘一个 $u(p)\in\{0,1,2\}$。可以令所有 $p+q=N_*$ 的乘积 $u(p)u(q)$ 为零，同时对所有这些 T、所有固定 K 条微带组成的 $\mathcal A$ 和所有 $Y\le X$，有
$$
 \sum_{v\le C X/Y}
  \left|\sum_{\substack{a\asymp Y,\ a\in\mathcal A\\T-av=p\ {\rm prime}}}
           (u(p)-1)\log p\,\eta(a/Y)w(1-av/T)\right|
     \ll_{K,C,\eta,w}\frac{X(\log X)^{3/2}}{\sqrt Y}.              \tag{8}
$$
$\eta,w$ 固定光滑权。$Y\ge(\log X)^{\omega(1)}$ 时，(8) 对每个固定负对数幂都可忽略，包括允许读 v 的任意有界标签。在所有带标记的一阶估计上，这一对表因此很难区分。

证明是 Droll 稀释思路的一个推广。每对不同的真表示素数独立随机取 $(0,2)$ 或 $(2,0)$，若 $N_*/2$ 为素数则取零，其他素数取一。固定 $T,v$，$v\ge1$，a 不同则 p 不同，故一对素数在任何部分和中至多出现两次。对 $a\in\mathcal A$ 在一个整数区间内的和先不带 $\eta,w$。独立符号平方系数和 $\ll Y(\log X)^2$，定点至多损一个 $\log X$。Hoeffding 界以阈值 $C_K\sqrt Y(\log X)^{3/2}$，足以对所有区间端点、带端点、$T,v$ 取并，因为这些选择总共 $X^{O_K(1)}$ 种。条件 $p_i\nmid T$ 也随 T 固定。于是存在一次赋值给所有部分和该界。按 a 分部积分加回光滑权，变差固定，最后求和 v 得 (8)。该证明只比较将素数列视作任意加权源之后的一阶输入。真实素数与其除数恒等式的联动，以及同表同时在两端出现的二次式，仍可区分这组权。

**留出的端点。** (6) 给 $p+Av=N$ 的固定偶中心真实满长读数，(5) 给 $A=1$ 时许多中心的读数。逐中心的 $A=1$ 不能由上述置换或把 (8) 反向使用得到。若要从 (6) 转去无微标记端点，必须额外控制去标记改变的联合算术量。Droll 稀释前例和有关限制见 [项目读本 §3](../../notes/06-corradi-katai-transfer.md)。

## 6　用一个相关频率把满长双列写到真短的算术地址

[证过] 以下恒等式给出全长相位的另一种实现。选 $0<c<1/2$，$cN\le n,m\le(1-c)N$。固定 $\delta>0$，取整数 $R\ge N^{2+\delta}$ 和 $\psi\in C_c^\infty((1/2,1))$，$\int\psi=1$。对 $0\le j<N$，$H=RN+j$，令
$$
 \mathcal K_j(n,m)=\frac mR
    \sum_{\substack{a,b\ge1\\an+bm=H}}
      \psi(a/R)\ e((a-b)/N).
$$
则对任何固定 D，一致有
$$
 \mathcal K_j(n,m)=
   1_{n+m=N,\ (n,m)=1}\ e(j\overline n/N)
            +O_{\psi,c,\delta,D}(N^{-D}).                            \tag{9}
$$
逆元以 N 为模，只在指示为一时使用。特别 $j=0$ 给原二元读数。若只许偶数 H，取偶 j 即可保留相应频率。真素数对只漏 $n=m=N/2$；具有固定最小片的原表须删掉共同整除 N 的大素数行，与 DIRECT 相同。

**证明。** 若 $d=(n,m)\nmid H$ 则无解，右端主项亦零。否则沿某个解 $(a_0,b_0)$ 作平移，步长 $(m/d,-n/d)$。在光滑支撑上 $b>0$ 自动成立。沿这条直线的相位步长为 $(n+m)/(dN)$。Poisson 求和后，若步长非整数，每个频率距该步长至少 $1/(dN)$，均匀上界
$$
            \ll_{K,\psi} d\left(1+\frac{R}{mN}\right)^{-K}
$$
来自 $\widehat\psi$ 的衰减及频率间距 $dR/m$。若步长是整数，则 $n+m<2N$ 强迫 $d=1,\ n+m=N$。此时 $n(a-b)\equiv j\bmod N$，零频为所示主项，其余频率同样处理。选 K 足够大即得 (9)。

在 H 的尺度，n 和 m 都不超过 $H^{1/(3+\delta)}$。但自由变量 $a,b\asymp R$ 上的扭曲周期是 N，沿解线重合的频率恰是原来的整条反射线。若把这个非零频率也当成光滑零频外的普通误差，那么对任意单个真实的互素反射地址就会误差一。取 n,m 两列任意有界权，(9) 表明有效的估计对象是整条共振线的带权和。不能从两个标记在放大后的 H 上都很短就推得所要的估计。

## 7　逐个 N 的两个方向及剩余例外

[推过] 在固定 N 上，另把两实列 A、B 限于 §6 的窗和模 N 的单位。令 $A(n)=w(n/N)W_f(n)$，B 为真素数指示带固定窗或 $w_1(m/N)W_{f_1}(m)$。对单位 u 和任意 $j\bmod N$，
$$
     C_N(u,j)=\sum_{m\equiv-u n\bmod N} A(n)B(m)e(j\overline n/N).
$$
于 $u=1$ 时这正是 (9) 的两列加权和，原目标为 $(1,0)$。每个 N 上有
$$
 \begin{split}
  \sup_u\#\{j:\ |C_N(u,j)|>N(\log N)^{-D}\}&\ll_D(\log N)^{O_D(1)},\\
  \#\{u:\ |C_N(u,0)|>N(\log N)^{-D}\}&\ll_{\epsilon,D}N^\epsilon
                    \quad(\text{Dirichlet GRH}).                    \tag{10}
 \end{split}
$$
若 B 本身也是 $W_{f_1}$ 型，第二行甚至对每个 j 一致。第一行直接对 j 用 Parseval，平方总和为 $N\sum_n|A(n)B(-u n)|^2\ll N^2(\log N)^C$，由 $\tau^8$ 矩即可。

第二行，在有限群 $(\mathbb Z/N)^\times$ 上取乘法 Fourier。§2 的 (4) 对模 N 非主特征取 $k=1,\ \beta=0$，无须求和所有特征，得
$$
 \max_{\chi\ne\chi_0}\left|\sum_n A(n)\chi(n)\right|
          \ll_\epsilon N^{1/2+\epsilon}.
$$
主特征按 §2 小 U 处理，至多 $O_\epsilon(N^{1/2+b+\epsilon})$。令 $\bar C$ 为 $C_N(u,0)$ 对 u 的均值，则
$$
 |\bar C|\ll_\epsilon N^{1/2+b+\epsilon},\qquad
 \sum_{u}|C_N(u,0)-\bar C|^2
   \le\max_{\chi\ne\chi_0}|\widehat A(\chi)|^2\sum_m|B(m)|^2
      \ll_\epsilon N^{2+3\epsilon}.
$$
若 B 也是相同类型，则用 B 端的特征界，A 端乘任意模一相位不变平方范数，故对每个 j 同样成立。最后缩小 $\epsilon$。这给固定 N 上可解析控制的斜率和频率范围，尚未排除 $(1,0)$ 在两列例外中同时出现。特别第一列的非零 j 在普通形状世界中没有先验固定参考，不能将这条平均结论冒充对原奇偶世界的排除。

## 8　不取极限的精确放大公式

[证过] (9) 有一个短得多的整数版本，不用光滑误差。$1\le n,m<N,\ 0\le j<N$，固定 $H=N^3+j$，对 a 取正好 $mN$ 个连续整数 $1,\ldots,mN$，则
$$
 \boxed{\frac1N\sum_{\substack{1\le a\le mN,\ b\ge1\\an+bm=H}}
               e((a-b)/N)
     =1_{n+m=N,\ (n,m)=1}\,e(j\overline n/N).}                       \tag{11}
$$
$n m N<N^3$ 保证 b 正。若 $d=(n,m)\mid H$，给定 a 的同余类模 $m/d$ 有且只有一类，恰取到 $dN$ 项，公比为 $e((n+m)/(dN))$。由等比和即得。无解时两边都为零。另一种写法是只求 $a,b\bmod N$，约束 $an+bm\equiv j\bmod N$，同样除以 N，直接在该同余中插入加法特征正交即得。后者把一个固定大中心换成一族小中心；(11) 保留单个指定大中心。

[数值] 运行 `python3 -B endpoint_check.py`。程序按整数余数把 (11) 每个实际解的相位分桶，再对第 N 个分圆多项式做整系数余式，未用近似复数。另核对镜像核逐个子集、实际整数的满长读数和逆元频率二次矩。将相位换成一的错位对照会保留非反射地址。

## 9　无标记情形每个偶中心的实测奇偶表

[推过] 这里不使用 GRH 和 X60。现在取严格 $b<1/4$。令
$$
 U_f(n)=\mu^2(n)D_f(n)^2,\quad W_f(n)=-\mu(n)D_f(n)^2,\quad
 M=S_N\frac N{L^2}\int_0^1 w(z)\,dz ,
$$
$S_N=\mathfrak S(N)$，$L=\log N$，$w\ge0$ 在 $(0,1)$ 内光滑紧支撑，积分非零。下文括号统一为
$\langle A,B\rangle=\sum_{n+m=N}w(n/N)A(n)B(m)$。有
$$
 \begin{split}
 \langle U_f,U_f\rangle &= (c_f^2+o(1))M,\\
 \langle U_f,W_f\rangle,\quad \langle W_f,U_f\rangle &=o(M).          \tag{12}
 \end{split}
$$
因此把 $\mu(n),\mu(m)$ 的两种非零符号排成真实 $2\times2$ 表，以 $\langle U_f,U_f\rangle$ 的逐行权计，给定 $s,t\in\{\pm1\}$ 时该格为
$$
       \frac14\left(c_f^2+s t\,C_N+o(1)\right)M,\qquad
                   C_N=\langle W_f,W_f\rangle/M .                    \tag{13}
$$
二端各自已经平衡。SHADOW 的共同核取 $C_N=-c_f^2$，全部质量进入两个异号格。乘积参考取 $C_N=0$。§3 在任意负对数比例的例外外给后者，在 Dirichlet GRH 下例外数为 $O_\epsilon(X^{1/2+\epsilon})$。若只需排除共同核，每个偶中心证明 $\liminf C_N>-c_f^2$ 已经足够；这仍不能直接推出双素表示。

### 9.1　四个短模的无号项

先证明
$$
 \langle D_f^2,D_f^2\rangle,\qquad \langle U_f,U_f\rangle
                  =(c_f^2+o(1))M                                    \tag{14}
$$
即两者都有此渐近。所有 $D_f$ 用自身整数的对数作分母，在非平方自由上仍求全部除数和。用 $\mu^2(n)=\sum_{h^2\mid n}\mu(h)$，对两侧的 h 截在 $N^\sigma$，$4b+2\sigma<1$。平方尾按每行 $N^{o(1)}$ 及 $\sum_{h>N^\sigma}N/h^2$ 支付。四个短模各限于 $N^b$，所有按 $n/N$ 的光滑权有一致的有界变差，所以逐项 CRT 地板误差总计 $O(N^{4b+2\sigma})$。下文用平方标记两侧均取一即得不加平方自由的版本。

将平方标记主项放开到无穷。对两个平方标记 h、j 和四个短模 $d_1,\ldots,d_4$，局部同余概率至多 $1/[d_1,\ldots,d_4,h^2,j^2]$。尾部额外乘 $N^{-\sigma/4}(hj)^{1/4}$ 后求和，$p\le N$ 的局部绝对值至多 $1+O(1/p+1/p^{3/2})$，$p>N$ 只需后项，故总损失为 $N^{-\sigma/4}L^{O(1)}$ 乘主长度 N。这也说明尾部不同的整除相容性无需另作假设。

给定 $z=n/N$ 的连续位置，对四个短模分别作 Mellin 分离，如 (7)，支撑函数为 $u\mapsto f(u L/\log(zN))$ 或将 z 换成 $1-z$。取 $s_i=(1+i\xi_i)/L$，对应模数的权 $d_i^{-s_i}$。原函数在正半轴上超过 b 已经为零，故可先延长 d 的求和再按 Mellin 绝对收敛交换。写
$$
    B_p=(1-p^{-s_1})(1-p^{-s_2}),\qquad
    B'_p=(1-p^{-s_3})(1-p^{-s_4}).
$$
两侧均加平方自由时，所有短模及平方标记之和的局部因子恰为
$$
    E_p=
    \begin{cases}
      1-2/p+(p-1)(B_p+B'_p)/p^2,&p\nmid N,\\
      1-1/p+(p-2+1_{p^2\mid N})B_pB'_p/p^2,&p\mid N .
    \end{cases}
$$
例如 $p\mid N$ 时，两端同时被 p 整除但不被 $p^2$ 整除的概率为 $(p-2+1_{p^2\mid N})/p^2$。不加平方自由时将 $(p-1)/p^2$ 及 $(p-2+1_{p^2\mid N})/p^2$ 均换成 $1/p$。

令 $Z(s,t)=\zeta(1+s+t)/(\zeta(1+s)\zeta(1+t))$，局部因子为 $Z_p(s,t)$。将 $\prod E_p$ 除以 $Z(s_1,s_2)Z(s_3,s_4)$ 后，$p\nmid N$ 的各因子为 $1+O(1/p^2)$，$p\mid N$ 为 $1+O(1/p)$，在所有 $s_i=0$ 的值合计恰为 $S_N$。这些界对 $\Re s_i\ge0$ 一致。各因子的偏导分别为 $O(\log p/p^2)$ 和 $O(\log p/p)$，由局部式展开一次项即得。因 N 偶，各因子在零处有一致正下界。对 $\sum|\xi_i|\le L^{1/4}$，用 $\sum_{p\mid N}\log p/p\ll\log L$，得到比值为 $(1+o(1))S_N$。在其余部分局部积至多固定对数幂，两份 Z 亦然，由平滑 Fourier 尾吸收。

最后 $Z(s,t)=(1+o(1))st/(s+t)$。用
$1/(s+t)=L\int_0^\infty e^{-(s+t)Lu}\,du$
逆变换，每份 Z 得
$$
       L^{-1}\int_0^\infty
          \left(\frac{d}{du} f\big(u L/\log(zN)\big)\right)^2 du
           =(c_f+o(1))/L .
$$
另一端将 z 换成 $1-z$。所有误差均在紧内 z 上一致，故得到 (14)。因 $U_f\le D_f^2$，(14) 也证明在双端平方权下，任一侧非平方自由行的总代价 $o(M)$。

### 9.2　一个满长相位与另一端两短模

下面给出逐中心估计
$$
            \langle W_f,D_f^2\rangle\ll_A N L^{-A}\qquad (A>0).     \tag{15}
$$
它与 (14) 一起推出 (12)，换向只需交换平滑窗。所用分布估计写出以明确模数总长如何计。

取小的固定 $\delta>0$，$4b+6\delta<1$。在 m 端展开两个短除数，合并为平方自由 t，总长 $t\le N^{2b}$，给定 t 的重数 $\le3^{\omega(t)}$。$k=(N,t)$，$t=kq$，$n=kx$，则 $x\equiv N/k\bmod q$ 且 $(N/k,q)=1$。$k>N^\delta$ 部分按 $O(N/t+1)$ 计行，求和 $k\mid N$ 及 q 后，代价 $\ll N^{1-\delta+o(1)}+N^{2b+o(1)}$。以后 $X=N/k,\ Q=N^{2b}/k$。

对 n 端的两个短除数 $d,e_1$ 作 §2 的平滑 Fourier 分离。它们分别有 k 内部分和 x 内部分；只须考虑 $(x,k)=1$。记 x 内两部分的最小公倍数为 r，故 $r\le N^{2b}$，$(r,k)=1$，每个 r 的重数至多 $\tau(k)^2\tau(r)^2$。写 $x=r y$。平滑 Fourier 分离后，除一个依赖 $x/X$ 的光滑权外，留下的系数形如
$$
       \mu(kr)\,\mu(y)\,1_{(y,kr)=1}\ \gamma_{k,r},
      \qquad |\gamma_{k,r}|\le\tau(k)^2\tau(r)^2 .
$$
这里用的是 $(x,k)=1$ 在非互素时原 $\mu(kx)=0$；将它精确写成 $(y,kr)=1$ 和 $(r,k)=1$ 后才放开 x。光滑权可随对侧给定的短除数对改变，固定阶导数有一致上界，两 Fourier 频率的任意快衰减最后可积分。

同 §2 将 $\mu(y)1_{(y,kr)=1}$ 展为 $y=h j,\ h\mid(kr)^\infty$ 上的 $\mu(j)$。这样的 $h\le C X$ 一致只有 $N^{o(1)}$ 个，因为对任意固定 $\epsilon>0$，个数至多
$(C X)^\epsilon\prod_{p\mid kr}(1-p^{-\epsilon})^{-1}=O_\epsilon(N^{2\epsilon})$。
若 $h>N^\delta$，逐 q 只需计 $O(X/(rhq)+1)$，因为剩余类为单位。将 q、r、h 及重数求和，损失
$$
       N^{o(1)}(X N^{-\delta}+N^{2b}Q)\ll X N^{-\delta/2}.
$$
小 h 并入 $l=rh\le N^{2b+\delta}$，于是只需估计
$$
             F(x)=\sum_{l j=x,\ l\le N^{2b+\delta}} c_l\mu(j),
       \qquad |c_l|\le\tau(k)^2\tau(l)^3.                           \tag{16}
$$
系数与 q 无关。后面按 q 求绝对值，保留每个 q 的平滑权 $W_q(x/X)$，在一个共同紧内窗上导数一致。平滑权不限于同一 q 函数，故可以取对侧每一 t 的最坏一对短除数后，乘 $3^{\omega(t)}\le\tau(k)^2\tau(q)^2$。

**去掉过重的 q。** 若 $\tau(q)>L^B$，先给 $L^{-B}\tau(q)$。在 $x<X$ 的紧内窗，原剩余类要求 $q\mid X-x$，故按 x 求和所有这些 q 的绝对贡献 $\ll L^{-B}\tau(k)^C\sum_{x<X}\tau(x)^C\tau(X-x)^C$，后者的和由固定除数矩及 Cauchy 至多 $X L^{C'}$。取 B 充分大。其余 q 的 $\tau(q)^2$ 因子只付固定对数幂，以后所需精度可任意提高。

**主特征。** 对 (16) 直接逐 l 用 $\mu(j)1_{(j,q)=1}$ 的区间和界。因 $X/l\gg N^{1-2b-2\delta}$，§2 的 Davenport 及 $h\mid q^\infty$ 展开给任意负对数幂，其平滑版同样成立。含 $1/\varphi(q)$ 后求和，主特征贡献 $\ll_{A'}\tau(k)^C X L^{-A'}$。

**非主特征。** 记 $U=N^\delta$，以 $*$ 表 Dirichlet 卷积。由 $\mu*1$ 是单位元，有
$$
      \mu=2\mu_{\le U}-\mu_{\le U}*\mu_{\le U}*1
                    +\mu_{>U}*\mu_{>U}*1 .
$$
在本支撑 $j>U$，首项消失。第二项固定 $l,d_1,d_2$，$d_i\le U$，剩余自由变量的进程和与互素均值差为 $O(\tau(q))$，由有界变差及互素容斥即可。若乘子与 q 不互素则两者均为零。总价至多
$$
             \tau(k)^C N^{2b+3\delta}Q L^C\ll\tau(k)^C X N^{-\delta}.
$$
第三项用 $r_1>U$ 的 $\mu(r_1)$ 作第一列，另一列为 $r_2=l d s$ 上的 $c_l\mu(d),\ d>U$ 合并。二倍档 $r_1\asymp R,\ r_2\asymp V$ 满足 $R V\asymp X,\ R,V\gg U$。两列平方和分别为 $O(R)$ 和 $O(\tau(k)^C V L^C)$。$W_q$ 的 Mellin 反演可逐 q 同时用任意固定次幂衰减的大包络，先取包络后，留下分别乘 $r_i^{i\xi}$ 的两列。

按非主特征的本原导子 $d_0\asymp D$、$q=d_0 h$ 求和。给定 h 加上两列各自与 h 互素的限制。与 TRANSFER (4) 一样，$1/\varphi(q)\le1/(\varphi(h)\varphi(d_0))$，用本原大筛和 Cauchy，给定 h、D 的上界为
$$
 \ll \frac{\tau(k)^C L^C}{\varphi(h) D}
          \sqrt{(R+D^2)(V+D^2)R V}
 \ll\frac{\tau(k)^C L^C}{\varphi(h)}
     (X/D+\sqrt{XR}+\sqrt{XV}+\sqrt X D).
$$
$D>L^{B'}$ 取足够大 $B'$，因 $D\le Q\le\sqrt X\,N^{-\delta}$，总价足够。$D\le L^{B'}$ 时，在第一列把本原特征按模 $d_0$ 的加法相位展开，代价至多 $O(L^{B'})$。互素条件 $1_{(r_1,h)=1}$ 用 §2 的除数展开，Davenport 给第一列 $O_J((1+|\xi|)R L^{-J})$，J 任意，另一列平凡上界。所有小导子及诱导倍数仅额外损失固定对数幂。故任意 $A'$ 的同一上界也适用于非主特征。

最后 $\sum_{k\mid N}\tau(k)^C/k\ll L^{O_C(1)}$，将 (16) 的界乘回所有统一衰减的 Fourier 权，得 (15)。这一推导只给一个满长相位。若两个端都带 $\mu$，第二端就没有短模后自由计数的那一列，(15) 不可直接再用一次。

## 10　移动短核可以在原式中去掉全部附加标记

[推过，条件] 仍以 X60 的 (F) 为输入，其反射平方前件与 §4 相同。这里只需对每个固定 K 元指数向量使用它，K 由一次足够的固定对数精度预先决定。采用 [SPARSE §1](../X60/SPARSE.md) (I) 的指数 $1/10<s_1<\cdots<s_K<1/5$。固定 $0<c<1/5$，选带时要求所有 $s_i>c$。取
$$
   H=L^c,\quad h=H/L,\qquad
   D_H(m)=\sqrt h\sum_{d\mid m}\mu(d)f(\log d/H),\quad
   U_H=\mu^2 D_H^2,\quad W_H=-\mu D_H^2.
$$
这里统一用 $\log N$ 归一，所以实际余数槽长 $T=\log m/L$，在内窗 $T=1+O(1/L)$。核 $f_h(t)=\sqrt h f(t/h)$，再取 $g_{h,T}(t)=\sqrt h-f_h(T-t)$，两个短模分别允许长度 $bh,\ T-ah$。总许可超过真实槽长 $(b-a)h$。仍有 $W_H=D_{f_h}D_{g_{h,T}}$ 于平方自由，且正、有号两积分仍为 $0,-c_f$，由 (1) 在 $[0,T]$ 上的版本可见。

记 $M_1=S_N(N/L)\int_0^1 w$。对每个充分大偶数，
$$
 \boxed{\ \sum_{p+m=N,\ p\ {\rm prime}}\log p\ w(p/N)
          1_{\mu(m)=\pm1}D_H(m)^2
             =\left(\frac{c_f}{2}+o(1)\right)M_1 .\ }              \tag{17}
$$
这里是 $p+m=N$，测量中没有附加微标记。相应满长相位 $W_H$ 的逐中心读数为 $o(M_1)$。

还可保留很多标签。记 $J$ 为任意固定真子区间 $[c_1,c_2]\subset(\max\{1/10,c\},1/5)$。定义 $m^\circ$ 是从 m 中除去 $\exp(L^{c_1})<r\le\exp(L^{c_2})$ 内的全部素因子及其重数所得整数。对任意 $|G|\le1$，可随 N 及整表改变，给 (17) 左侧另乘 $G(m^\circ)$ 后，同一表达式与
$$
       \sum_{m<N}w(1-m/N)\sigma_N(m)
                  1_{\mu(m)=\pm1}D_H(m)^2G(m^\circ)                \tag{18}
$$
之差一致为 $o(M_1)$，其中 $\sigma_N(m)=S_N1_{(m,N)=1}h(m)$，$h(m)$ 是 §4 的乘积函数。于是任何固定正幂以上的大素因子**真实整数**都可读。这是相对于整数模型的比较，未将 (18) 对任意 G 都写成等分。

### 10.1　先给正的二次矩定价

在整数 $m$ 上记两种正测度
$$
 dP(m)=w(1-m/N)\log(N-m)1_{N-m\ {\rm prime}}D_H(m)^2,\qquad
 dQ(m)=w(1-m/N)\sigma_N(m)D_H(m)^2 .
$$
二者的总质量和乘 $\mu^2(m)$ 后的总质量均为
$$
                         (c_f+o(1)) M_1.                           \tag{19}
$$
取任意固定数目的互不相交的带，每带为 $\exp(\ell^s)<r\le \exp(2\ell^s)$ 中不整除 N 的素数，$\ell=\log(\kappa N)$ 为源固定二倍段的对数，$c_1<s<c_2$，各 s 不同。记 $X_i(m)=\sum_{r\in\mathcal P_i}1_{r\mid m}$。对任何固定多重指标 $\alpha_i$，在 dP 或 dQ 下有
$$
            \int\prod_i(X_i)_{\alpha_i}
               =\left(c_f\prod_i(\log 2)^{\alpha_i}+o(1)\right) M_1, \tag{20}
$$
$(x)_r$ 为下降阶乘。窗函数 w 可先分成固定有限个源二倍段，下文每段分别选带。标签 $m^\circ$ 对全部这些带都不敏感。

给出细节。dP 中展开两个短除数 $d,e$，$r=[d,e]\le e^{2b H}$，若有平方自由条件，再展开 $\mu^2(m)$ 的平方除数 l，$l\le N^{.05}$。截断误差按每行 $N^{o(1)}$ 和平方倍数计数。由带的下端，(20) 选定的不同素数乘积 A 与 r 互素，且 $A=N^{o(1)}$。无平方项用模数 $rA$，有平方项只需证明 (19)，用模数 $[r,l^2]$。这两种模数均 $\le N^{.11}$。若模数与 N 不互素，源为真素数强制它是该公因子的素因子，不可能在内窗。其余进程用经典 Bombieri–Vinogradov 定理，主项为 $N\int w$ 除以该模数的 $\varphi$。给定模数的项数至多固定次除数幂，先将其截至 $L^B$，较大部分用 $N L^{O(1)}/q$ 的进程平凡界和更高固定次除数矩，取 B 足够大后再选分布精度。平方标记主项可放到无穷，如 §9.1 用 $N^{-.05/4}l^{1/4}$ 及绝对 Euler 乘积计尾，改成倒 $\varphi$ 后局部误差仍可和。每一带选定的素数贡献 $1/(p-1)$，其和趋于 $\log2$，固定次阶乘矩里禁止重复的改动为 $o(1)$。

在 dQ 中令
$H_N(m)=1_{(m,N)=1}h(m)$，写 $H_N(m)=\sum_{d\mid m}\beta_N(d)$。
$\beta_N$ 支持平方自由，$p\mid N$ 时为 $-1$，其余为 $1/(p-2)$。对 $t=N^{o(1)}$ 的短模及带标记之积，展开后逐项计数，
$$
   \sum_{\substack{m<N\\t\mid m}} w(1-m/N)\sigma_N(m)
       =1_{(t,N)=1}\,\frac{N\int w}{\varphi(\operatorname{rad}t)}
                  \frac{\operatorname{rad}t}{t}+O(N^{1/2+o(1)}).   \tag{21}
$$
同样允许 $t\le N^{.11}$。事实上
$\sum_{d\le N}|\beta_N(d)|\le N^{o(1)}$，
$\sum_{d>N}|\beta_N(d)|/d\ll N^{-1/2+o(1)}$，
后一式用 $\prod_p(1+|\beta_N(p)|/\sqrt p)=N^{o(1)}$。主项用
$S_N\prod_p(1+\beta_N(p)/p)=1$；
对 $p\mid t,\ p\nmid N$，局部比值 $(1+\beta_N(p))/(1+\beta_N(p)/p)=p/(p-1)$。这证明 (21)，也说明两侧主项相同。在平方标记支撑合计时误差仍省幂。

两侧剩下的 r 求和同 §9.1。用 $s,t=(1+i\xi)/H,(1+i\xi')/H$ 作 Mellin 分离，局部因子对 $p\nmid N$ 为
$$
      1+\frac{-p^{-s}-p^{-t}+p^{-s-t}}{p-1}
       -\mathbf1_{\rm 加平方自由}
             \frac{(1-p^{-s})(1-p^{-t})}{p(p-1)} .
$$
$p\mid N$ 时为一。提出 $Z(s,t)$ 后的零点值仍为 $S_N$。频率 $\le H^{1/4}$ 的误差 $O(H^{-3/4}(1+\log L))=o(1)$，其余用光滑尾。逆变换给 $S_N(c_f+o(1))/H$，乘回 h 即得 (19)–(20)。

### 10.2　每个固定分组只需要第一矩的转移

固定正整数 B，取 B 组、每组 K 个带，所有指数两两不同并在 J 内。置
$$
      b_0=\log2,\qquad Z_i=\prod_{j=1}^K X_{ij},\qquad
                   Z=\frac1{B b_0^K}\sum_{i=1}^B Z_i .
$$
由 (19)–(20)，在 $R=P,Q$ 下都有
$$
 \frac{\int (Z-1)^2\,dR}{M_1}
       =\frac{c_f}{B}\big((1+1/b_0)^K-1\big)+o(1).                 \tag{22}
$$
只用 $X^2=(X)_2+X$，以及不同组无交。先固定 B，故这里只用有限阶矩。

现在对函数
$\Phi_\pm(m)=1_{\mu(m)=\pm1}G(m^\circ)$
计算 $\int Z_i\Phi_\pm\,d(P-Q)$。逐个选择这 K 枚素数，记其积 A，写 $m=Av$。带内素数若平方整除 m，按 $\sum_{p\ge P_0}1/p^2$ 及固定次除数矩作 Cauchy，总代价任意省 L 幂。其余有
$$
 D_H(Av)=D_H(v),\qquad (Av)^\circ=v^\circ,\qquad
                \mu(Av)=(-1)^K\mu(v).
$$
第一式因为所有标记都比 $e^{bH}$ 大，且分母统一为 H。故删去 A 后，送给 (F) 的整个函数恰为
$$
             D_H(v)^2\,1_{\mu(v)=\pm(-1)^K}G(v^\circ),
$$
与 A 无关。像 §4 那样截在 $L^D$，截尾损失只取决于 $\tau(v)^4$ 的固定次矩，先取 D 再取 (F) 精度和相应 K。删去的重复项若在使用 (F) 前需补回，照同一平方倍数估计。于是对每个固定 B 有
$\int Z\Phi_\pm\,d(P-Q)=o(M_1)$，对 G 一致。由 (22) 和 Cauchy，
$$
     \limsup_{N\to\infty}\ \sup_{|G|\le1}
        \frac{|\int \Phi_\pm\,d(P-Q)|}{M_1}
        \le 2c_f \sqrt{\frac{(1+1/b_0)^K-1}{B}} .
$$
令 B 任意大，得到 (18)。这不需要任何随 N 增长的 B 的统一估计。

### 10.3　常数与范围

取 $G=1$ 时，模型端 $\int\mu(m)\,dQ=o(M_1)$。可直接用 §4 末的 GRH 论证，两个短模的积现在只达 $N^{o(1)}$。也可不用 GRH。展开两个短模并令 $r=[d,e]$，$\mu(ru)$ 在 $(u,r)=1$ 下提取 $\mu(r)\mu(u)$，剩余 $\mu(u)1_{(u,rN)=1}h(u)$。将 $h(u)=\sum_{j\mid u}h_*(j)$ 展开，$j>N^{.1}$ 时绝对值按 $\sum_{j>N^{.1}}h_*(j)/j\ll N^{-.04}$ 处理，其余写 $u=jv$，只在 $(j,rN)=1$ 时保留 $\mu(j)$。再按 §2 对 $\mu(v)1_{(v,jrN)=1}$ 用 Davenport，可任意省 L 幂。$r\le N^{o(1)}$，所有倒除数和只损固定对数幂。故模型端有号小量，与 (19) 合并得到 (17)。

**两种极限不同。** (17) 在原来的同一个中心读到了满长奇偶相位，且总能量保持为 $c_f$。它不提供固定连续形状上 (13) 的未知数。事实上在所有片长 $\ge\eta>0$ 的任意固定形状上，充分大 N 时 $D_H=\sqrt h$，所以 $W_H=-h\mu$，一致趋零。该域参考质量有限，故其能量全部逃向趋零的小片。要把 (17) 推到 $h\asymp1$，上述每次删标记后保持 $D_H$ 的等式至少要求 $bH$ 小于所选素带的最小对数；这会要求 (F) 对固定正幂标记成立，现有输入没有这一条。

## 11　删去素因子的带要有多宽才能隐藏奇偶

[推过，条件] 这节在 (17) 的同一批真实整数上给一个充要条件。固定带的充分性只用 §10 的 (F)。对下面的任意移动带，充分性使用 [X60/MARKS](../X60/MARKS.md) 的 (M1) 及由它推出 (F) 的输入，包括那里的反射行列式前件和相应单特征估计。必要性与整数模型自身的结论不需要这些前件。

取实数序列
$$
 \log L=o(H),\qquad H\le W_1\le W_2\le L^{c_0},\qquad c_0<1/2
$$
其中 $c_0>0$ 固定。$D_H$ 按 §10，$h=H/L$。删除 m 中所有位于
$\mathcal J=\{r:\exp W_1<r\le\exp W_2,\ r\ {\rm prime}\}$
的素因子得到整数 $m^\circ$。将 $\mu^2(m)dP(m),\ \mu^2(m)dQ(m)$ 各除以自身总质量，分别记作 $\mathbb P,\mathbb Q$。固定 $d\ge2$，$\mathsf U_d$ 是模 d 的均匀分布。记 $\mathrm{Law}_P$ 是在 $\mathbb P$ 下的分布，$\mathrm{Law}_Q$ 类同。则
$$
 \begin{split}
 &\left\|\mathrm{Law}_P(m^\circ,\Omega(m)\bmod d)
              -\mathrm{Law}_Q(m^\circ)\otimes\mathsf U_d
             \right\|_{\rm TV}\ \longrightarrow\ 0\\
 &\hspace{90pt}\Longleftrightarrow\quad \log(W_2/W_1)\longrightarrow\infty .
                                                                    \tag{23}
 \end{split}
$$
只要求 $\mathrm{Law}_P(m^\circ)$ 与 $\mathrm{Law}_Q(m^\circ)$ 的全变差趋零，也恰是同一条件。只要求 $\Omega(m)\bmod d$ 与 $m^\circ$ 渐近独立且均匀，在 $\mathbb P$ 或 $\mathbb Q$ 中也分别是该条件。于是传递的是删带后**整个整数**与有号量的联合分布。对 $H=L^c$ 和固定非退化 J，结论也把 (18) 的两种符号真正等分。

### 11.1　足够多的带可以从任意慢的发散中选出

只须用 (19)–(20) 的有限阶矩。它们对本节 H 仍成立。§10.1 最后一步把频率截断从 $H^{1/4}$ 换成 $R_H=(H/\log L)^{1/2}$ 时，要另核对尾。说明如下。设 $\omega=|\xi|+|\xi'|$。分离出 $Z(s,t)$ 和 $S_N$ 后，有限处修正的模在 $\omega\le H$ 时至多 $C(1+\omega)^C$，故用光滑系数的任意快衰减就够了。确实 $p\nmid N$ 的修正绝对有界，$p\mid N$ 的归一修正乘积至多
$$
  C\exp\left(C\sum_{p\mid N}\frac1p
             \min(1,(1+\omega)\log p/H)\right).
$$
$p>L$ 的和有界。$p\le L$ 时对 $\log p\le H/(1+\omega)$ 用 $\sum_{p\le z}(\log p)/p\ll\log z$，其余用 Mertens 得 $O(1+\log(1+\omega))$。对 $\omega>H$，$p\mid N$ 的乘积至多 $(\log L)^{O(1)}$，同样够用。$H|Z(s,t)|\ll(1+\omega)^4$ 见 (7)。所以可以直接用支配收敛，点态误差 $O((1+\omega)\log L/H)$ 收敛到零。带内素数 $(\exp w_i,\exp(2w_i)]$ 只需 $w_i\ge W_1$ 且 $2w_i\le W_2$。若读平滑素数权 $\alpha(\log p/w_i)$，固定 $\alpha\in C_c^\infty(1,2)$，(20) 中相应的 $\log2$ 换成 $\int_1^2\alpha(x)\,dx/x$，对角平方改用 $\alpha^2$。这些变更都由 Mertens 和分部积分得到。

设 $W_2/W_1\to\infty$。要用 C 条带，C 任意预先固定，可取
$w_i=W_1(W_2/W_1)^{i/(C+1)}$，$1\le i\le C$。
则 $w_1/\log L\to\infty,\ w_i=o(w_{i+1})$，故适用 MARKS。现在将 §10.2 的 $\Phi_\pm$ 换成
$$
                  \mu^2(m)\zeta^{\Omega(m)}G(m^\circ),
       \qquad \zeta^d=1,\quad |G|\le1.
$$
删 A 后权中多出的只是固定乘子 $\zeta^K$，平方与标记重合仍按原法处理。$D_H(Av)=D_H(v)$ 因为 $bH<W_1$。即使 $P_0$ 只满足 $\log P_0/\log L\to\infty$，原来平方倍数的误差也任意省 L 幂。先固定 (F) 精度与 K，再取 B 组共 $C=BK$ 条带，最后送 B 趋无穷。得到
$$
   \sup_{|G|\le1}
   \left|\mathbb E_P\zeta^{\Omega(m)}G(m^\circ)
           -\mathbb E_Q\zeta^{\Omega(m)}G(m^\circ)\right|=o(1).       \tag{24}
$$
有限 Fourier 反演即给两测度下的联合分布一致。余下只需在 $\mathbb Q$ 中对 $\zeta\ne1$ 消去上式的第二个期望。

### 11.2　模型端用一枚高带素数吸收低带的乘积

以下只用整数模型。固定 B，另在 $\mathcal J$ 内取 B 条低带和 B 条高带，仍用上节的几何级数，最小高带尺度记 $T_+$，最大低带尺度记 $T_-$，于是 $T_-/T_+\to0$。去掉整除 N 的素数，不影响 $\mathbb Q$。令 $\mathcal D$ 为低带并集，$P_\mathcal D=\prod_{r\in\mathcal D}r$，取非负非零的 $\alpha\in C_c^\infty(1,2)$。
$$
  R(m)=\sum_{i\ {\rm 高带}}\sum_{\substack{r\mid m\\r\ {\rm prime}}}
                    \alpha(\log r/w_i),\quad
  \lambda_\alpha=\int_1^2\alpha(x)\frac{dx}{x},\qquad
  \mathbb E_Q\left|\frac{R}{B\lambda_\alpha}-1\right|^2
        =\frac{\lambda_{\alpha^2}}{B\lambda_\alpha^2}+o(1).          \tag{25}
$$
由 (20) 及带的一致变参，插入 $R/(B\lambda_\alpha)$ 只付 $O_\alpha(B^{-1/2})+o(1)$。

在指定高带 i 选中 r 后写 $m=r a v$，a 是 m 中所有低带素数之积，故 $a\mid P_\mathcal D,\ (v,P_\mathcal D)=1$。平方自由还要求 $(r,v)=1$。该限制可放开，因 $r^2\mid m$ 的损失任意省 L 幂，方法同 §10.2。$D_H(m)=D_H(v)$，
$G(m^\circ)=G(v^\circ)$，$\zeta^{\Omega(m)}=\zeta^{1+\Omega(a)+\Omega(v)}$。为避免和 $h=H/L$ 混淆，将 §4 的奇数乘积记 $h_0(x)=\prod_{p\mid x,p>2}(1+1/(p-2))$；$h_0(r)=1+O(1/P_0)$。取 $D_0=\sqrt{T_-T_+}$，只保留 $\log a\le D_0$。被去掉的项要求低带总命中数至少 $D_0/(2T_-)$，由 (20) 中低带计数与 R 的二阶混合矩为 $O_B(1)$，故其质量 $o_B(1)$。

在保留的部分有一致替换
$$
 \sum_{r\nmid N,\ r\ {\rm prime}}\alpha(\log r/w_i)\,
              w(1-rav/N)
       =\frac{J_i(v)}{a}+\text{误差},\quad
 J_i(v)=\int_1^\infty \alpha(\log y/w_i)w(1-yv/N)\frac{dy}{\log y}.   \tag{26}
$$
这里误差的**绝对值**乘外部正权后总计 $o_B(1)$。证明时先用素数定理和分部积分，再换 $y=ar$。由于 $\log a/w_i\le D_0/T_+\to0$，$\alpha((\log y-\log a)/w_i)$ 可换为 $\alpha(\log y/w_i)$，$1/(\log y-\log a)$ 可换为 $1/\log y$。若任一旧新权非零，$Y=N/(av)$ 满足 $\log Y/w_i$ 在 $(1,2)$ 的一个固定紧内段。误差至多 $o_B(1)Y/w_i$，包括删去 $r\mid N$ 的 $O(L)$。在此紧内段上，$Y/w_i$ 可由常数倍的同一个素数和上包，只需把 $\alpha,w$ 换成固定非负的稍宽光滑权，按素数定理对 $r\asymp Y$ 取一个内段。对应的外部正权总和由 (20) 对宽权的估计有界。此论证不对 G 作任何光滑假设。

使用 (26) 后，低带所有依赖只剩
$$
          \sum_{a\mid P_\mathcal D,\ \log a\le D_0}
                  \frac{h_0(a)\zeta^{\Omega(a)}}{a} .
$$
与其无号版相除，模趋于
$$
   \lim_N\left|\prod_{r\in\mathcal D}
            \frac{1+\zeta h_0(r)/r}{1+h_0(r)/r}\right|
           =\exp(-B(1-\Re\zeta)\log2).                             \tag{27}
$$
去掉截断的误差在无号和中也为 $o_B(1)$ 相对量，因为对应归一权下 $\mathbb E\log a\ll_B T_-$。无号版的其余外部正权由 (25) 和 (26) 归一后为 $1+o_B(1)$。故对每个固定 $\zeta\ne1$，
$$
 \limsup_N\sup_{|G|\le1}
        |\mathbb E_Q\zeta^{\Omega(m)}G(m^\circ)|
      \le\frac{\sqrt{\lambda_{\alpha^2}}}{\sqrt B\lambda_\alpha}
                    +\exp(-B(1-\Re\zeta)\log2).
$$
令 B 趋无穷。特别 $\zeta=-1$ 时第二项恰为 $4^{-B}$。这证明全部充分性。

### 11.3　带宽有界时，完整整数自己泄露答案

若宽度不发散，取子列 $\log(W_2/W_1)\to\lambda<\infty$。整个 $\mathcal J$ 的倒素数和趋于 $\lambda$，用 (20) 同一证明，对任意固定 j，其因子数的 j 阶阶乘矩在两种分布下都趋于 $\lambda^j$。标记总积仍为 $N^{o(1)}$，重复素数仍可忽略。由奇偶阶 Bonferroni 截断，取极限后再放开阶数，两种分布下没有删除任何因子的概率都趋于 $e^{-\lambda}$。

取固定 $\gamma>0$ 使支撑上 $m>2\gamma N$。当 $m^\circ>\gamma N$ 时必有 $m^\circ=m$，反向也成立。因而在这一事件上 $\Omega(m)\bmod d$ 可以直接由 $m^\circ$ 确定。与相同余数整数边际乘均匀分布的全变差距离下极限至少 $(1-1/d)e^{-\lambda}$。再取事件 $\{m^\circ>\gamma N,\ N-m^\circ\ {\rm prime}\}$。真实表的概率趋于 $e^{-\lambda}$，模型中概率趋零。确实对这些整数 $\sigma_N(m)=O((\log\log N)^{O(1)})$，而真实源的 $\log(N-m)\asymp L$，总归一相同。由此也排除只传整数的版本，(23) 全部证毕。

**对下一步的约束。** (23) 对原式去掉了额外乘子，删带只用于给额外标签指定可读范围。若只检验原有号总量，(17) 的 m 没有删掉任何素因子。带宽阈值用的是 $\log(W_2/W_1)$，即素数的调和质量。固定连续形状的共同核依然可以把全部失配放在最小片有统一正下界的区域，不能从这条移动核结论推出固定正幂上的排除。

## 12　删去的低段素因子全名单、个数与变模的临界分布

[推过] 沿用 §11 的范围和条件。整数模型 $\mathbb Q$ 的下列结论全部无条件。涉及 $\mathbb P$ 的转移仍用 §11.1 的反射输入。写
$$
 \lambda=\log(W_2/W_1)\to\infty,\qquad
 \Delta\to\infty,\quad 0<\Delta\le\lambda,\qquad
 W_*=W_2\exp(-\Delta).
$$
令 $\mathcal D$ 为 $e^{W_1}<r\le e^{W_*}$ 内不整除 N 的素数集。定义
$$
 a=\prod_{r\in\mathcal D,\ r\mid m}r,\qquad
 J=\Omega(m)-\Omega(m^\circ a),\qquad
 C=\Omega(m)-\Omega(m^\circ)=J+\Omega(a).
$$
a 保留了低段素因子的真实整数名单。J 是上段所删个数，C 是全带所删个数。$r\in\mathcal J$ 若整除 N 就不可能在任一测度下出现。$\pi_\mathcal D$ 是各素数独立入选后乘积的分布，入选概率
$$
               b_r=\frac{h_0(r)}{r+h_0(r)}
                   =\frac1r+O(r^{-2}).
$$
对于 $R=P,Q$ 都有
$$
 \left\|\mathrm{Law}_R(a,m^\circ,J)-
            \pi_\mathcal D\otimes\mathrm{Law}_Q(m^\circ,J)\right\|_{\rm TV}
           \longrightarrow 0.                                      \tag{28}
$$
允许 $\Delta$ 以任意慢速度趋无穷。$\mathrm{Law}_P$ 到 $\mathrm{Law}_Q$ 的这一转移要求 $\Delta$ 发散。若有有界子列，$a m^\circ$ 是只删上段的整数，照 §11.3 在没有上段因子时可直接区分两个来源。

另有
$$
 \left\|\mathrm{Law}_R(m^\circ,C)-
       \mathrm{Law}_Q(m^\circ)\otimes\operatorname{Pois}(\lambda)\right\|_{\rm TV}
            \longrightarrow 0.                                     \tag{29}
$$
因此 $d=d_N\ge2$ 随 N 变时，(23) 的精确条件改为
$d=o(\sqrt\lambda)$。在临界尺度 $d/\sqrt\lambda\to t\in(0,\infty)$ 时，(23) 左边的全变差有显式极限
$$
 \frac12\int_0^1\left|
       \sum_{k\in\mathbb Z\setminus\{0\}}
           e^{-2\pi^2k^2/t^2}e(kx)\right|\,dx.                    \tag{30}
$$
若 $d/\sqrt\lambda\to\infty$，该距离趋于一。这里的三个结论也适用于 $\mathbb Q$ 与自身整数边际的比较，以及 $\mathbb P$ 与自身整数边际的比较。

### 12.1　第一矩转移可以保留任意精度的计数

由于 $\Delta\to\infty$，§11.1 的全部标记组都可从上段 $(e^{W_*},e^{W_2}]$ 中选取。对任意 $|F|\le1$，用 $\mu^2(m)F(a,m^\circ,J)$ 代替 (24) 中的检验。选出 K 枚标记组成 A，$m=Av$，去掉重复素数情形后有
$$
        a(m)=a(v),\quad m^\circ=v^\circ,\quad J(m)=K+J(v).
$$
送给 (F) 的权是 $\mu^2(v)D_H(v)^2 F(a(v),v^\circ,K+J(v))$，仍不依赖 A。故 (22) 的同一证明直接给出
$\|\mathrm{Law}_P(a,m^\circ,J)-\mathrm{Law}_Q(a,m^\circ,J)\|_{\rm TV}=o(1)$。
这一步没有按 J 的取值逐项累加误差。固定指数带 J 见 §10 的情形，若只需 (29)，可把所有标记置于全带中，直接用 $F(m^\circ,C)$ 作转移。于是 (29) 对固定指数带只用 §10 的固定指数 (F)，模型端照下节选 $\Delta=\lambda^{1/4}$ 即可。

### 12.2　模型中一枚上段锚点可以吸收几乎整带

先说明 (20) 的一个直接用法。若 $0\le u_p\le1$ 支撑于 $\mathcal J$ 且 $\sum u_p/p=O(1)$，则
$\mathbb E_Q\sum_{p\mid m}u_p=O(1)$，与任意固定个互不相交的固定宽带的一次计数相乘，期望仍有界。正上界中可直接丢弃 $\mu^2$，再重复 (20) 对一枚或若干枚素数的证明。主项仅用加权调和和有界，标记模数仍为 $N^{o(1)}$。若有重叠，按重合的指标分拆即可。取 $u_p=1_{p\in\mathcal D}\log p/W_*$，调和和由 Mertens 估计为 $O(1)$，得到
$$
  \mathbb E_Q\log a\ll W_*,\qquad
  \mathbb E_Q J\ll 1+\Delta,                                      \tag{31}
$$
后式取 $u_p=1_{p\in\mathcal J\setminus\mathcal D}/(1+\Delta)$。

固定 B。对 (25) 中的高带，现取 $w_i=W_2/3^i$，$1\le i\le B$，全部在上段内。设 $T_+=W_2/3^B$，$D_0=\sqrt{W_*T_+}$，于是 $W_*/T_+\to0$。在 $R(m)d\mathbb Q(m)/\mathbb E_Q R$ 中，$\log a>D_0$ 的质量由 (31) 的混合矩版本至多
$O_B(W_*/D_0)=o_B(1)$。这里 $R(m)$ 是 (25) 的高带权。这个估计对低段的调和宽度没有上界要求。

在 $\log a\le D_0$ 上重作 (26) 的替换，写 $m=r a v$。平方重复项总代价仍任意省 L 幂，且
$$
       m^\circ=v^\circ,\qquad J=1+\Omega(v)-\Omega(v^\circ).
$$
r 所在带的编号、余下的 v 和完整的 a 可以任意联合检验。误差在绝对值求和后为 $o_B(1)$，因为 (26) 的宽权上包仍只用上段的一阶计数。换完以后 a 在所有权中的依赖只剩 $1_{\log a\le D_0}h_0(a)/a$，余下的测度与 a 无关。归一后，a 就是 $\pi_\mathcal D$ 条件于 $\log a\le D_0$。在 $\pi_\mathcal D$ 下 $\mathbb E\log a=\sum b_r\log r\ll W_*$，故去掉截断只损 $o_B(1)$。这一步只比较归一概率，无需把误差乘以 $\prod(1+h_0(r)/r)$。

于是插入高带权后的联合分布与 $\pi_\mathcal D$ 乘某个 $(m^\circ,J)$ 的概率分布在全变差下相距 $o_B(1)$。取边际是全变差压缩，故另一因子可换为插权后的真实边际，代价仍为 $o_B(1)$。由 (25) 去掉插权，误差上极限为 $O_\alpha(B^{-1/2})$。令 B 趋无穷即得 (28)。

### 12.3　从整名单到泊松与变模

现在只取 $\Delta=\lambda^{1/4}$。在 $\pi_\mathcal D$ 下，$\Omega(a)$ 是独立 Bernoulli 之和。概率 b 的 Bernoulli 与均值 b 的泊松在 $0,1,\ge2$ 三处的概率差都为 $O(b^2)$，逐个耦合给出整体全变差误差 $O(\sum b_r^2)=o(1)$。均值
$$
       \sum b_r=\log(W_*/W_1)+o(1)=\lambda-\Delta+o(1),
$$
因为 $\sum_{r\mid N,\ r>e^{W_1}}1/r\ll Le^{-W_1}=o(1)$。均值差 $o(1)$ 可以独立添加一个均值 $o(1)$ 的泊松变量来补。

均值 $u=\lambda-\Delta$ 的泊松列单峰，平移一格的全变差等于最大点概率 $O(u^{-1/2})$。逐格平移并添加独立均值 $\Delta$ 的泊松变量，有
$$
   \|\operatorname{Pois}(u)+j-\operatorname{Pois}(\lambda)\|_{\rm TV}
                  \ll (j+\Delta)/\sqrt u \qquad (j\ge0),
$$
左式第一项表示平移 j 格的分布。按 (28) 保留 $(m^\circ,J)$ 后，令 $j=J$，由 (31) 取平均得 $o(1)$，即为 (29)。

给定 $m^\circ$，$\Omega(m)$ 只需把 C 平移 $\Omega(m^\circ)$ 格。故与均匀分布的全变差等于 $\operatorname{Pois}(\lambda)\bmod d$ 到均匀的距离加 $o(1)$。其第 k 个 Fourier 系数是 $\exp(\lambda(e(k/d)-1))$。取 $-d/2<k\le d/2$ 时模至多 $\exp(-8\lambda k^2/d^2)$。$d=o(\sqrt\lambda)$ 时非零系数模和趋零。若 $d/\sqrt\lambda\to t\in(0,\infty)$，各固定 k 去掉位移相位 $e(k\lambda/d)$ 后趋于 $\exp(-2\pi^2k^2/t^2)$，尾由同一高斯和控制。对位移后的等距 d 点作 Riemann 求和即得 (30)，正性由首个 Fourier 系数非零。若 $d/\sqrt\lambda\to\infty$，在均值附近取长为 $o(d)$ 且远大于标准差的区间，Chebyshev 给其泊松质量趋一，对应剩余类在均匀分布下质量趋零。$\lambda$ 有界子列的排除由 §11.3 对所有 $d\ge2$ 一致成立。

**作用域。** (28) 可以把删掉的大部分素数名单再放回检验里，(29) 给的是整带所删个数在同一个余数整数条件下的平均全变差。两者都没有给每个极小概率的 $m^\circ$ 逐点相对误差。若把所有被删素数的精确整数也放回去，立刻可恢复 $m$，§11.3 的真素数检验就把两个来源分开。
