# 半长除数权消去二因子的最小代价与逐偶数双端公式

2026-12-16 [B] X80。状态 [推过]。依赖经典素数定理、Bombieri–Vinogradov、Bettin–Chandee 定理 1 和初等上界筛。后两项只用于双端或误差，单端最优价格由最大公约数分解直接得到。[TRACE](TRACE.md) 从置换和连续分片给出了独立的同一主项。

## 1　定理

固定内区间 $I=[\alpha,\beta]\subset(0,1)$，$\alpha<\beta$。令 N 趋于无穷经过所有偶数。置
\[
 L=\log N,\quad H=\log L,\quad h=C H/L,\quad
 a=1/2-h,\quad b=3/10,\quad D=N^a,\quad \delta=H^{-4}.
\]
C 取足够大的**固定**常数，使模数至 D 的 Bombieri–Vinogradov 最大误差在素数计数的归一中合计 $\ll N L^{-12}$。以下 N 足够大，$b<a-h$ 且 $\delta<1/10$。定义
\[
 S=\prod_{p\mid N}\frac p{p-1}\prod_{p\nmid N}
                 \left(1-\frac1{(p-1)^2}\right),\qquad
 [F,G]=\frac{L^2}{S |I|N}\sum_{\substack{x+y=N\\x/N\in I}}F(x)G(y).
\]
$S\gg1$。P 是素数指示，$\Omega$ 计重数，$g_N=[P,P]$。以下权都允许依赖 N。

**单端价格。** 在全部复除数权 $F(n)=\sum_{d\mid n,d\le D}f_d$ 中，要求 F 在内窗的素数上等于一，在内窗满足 $n=pq,\ p\le q,\ p\le N^{a-h}$ 的素数乘积上为零。系数无高度约束。则
\[
 \boxed{\quad \inf_F E_I(F)
   = 2\log(L/H)+O_I(1),\qquad
 E_I(F)=\frac L{|I|N}\sum_{n/N\in I}|F(n)|^2.\quad}                    \tag{1}
\]
同一主项在下列两个附加条件同时成立时仍可达到，一是 $|f_d|\ll 1$，二是
\[
                        m(F)=\sum_{\substack{d\le D\\(d,N)=1}}
                                     \frac{f_d}{\varphi(d)}=0 .       \tag{2}
\]
本文的 Z 同时适用于 I 及 $1-I$。

**逐中心公式。** 取任意固定 $0<\kappa<1/66$。取 $[0,\infty)$ 上光滑 $\psi$，在 $[0,1/2-\kappa]$ 上恒一，$[1/2+\kappa,\infty)$ 上恒零，$0\le\psi\le1$，在 $[0,1]$ 有 $\psi(t)+\psi(1-t)=1$。定义
\[
 J(n)=\sum_{d\mid n}\mu(d)\psi\left(\frac{\log d}{\log n}\right),
 \qquad T(n)=-1_{\Omega(n)\ge3}J(n),\qquad Y(n)=1_{\Omega(n)\ge3}Z(n).
\]
则
\[
          \boxed{\quad g_N=-[T,T]-[T,Y]-[Y,T]+O_{I,C,\psi}(H/L).\quad} \tag{3}
\]
右边三项每个地址的两端都至少有三枚素因子。平方自由时 T 只取奇层。所有读数按实际整数 $x+y=N$ 取，不要求形状极限、分布猜想或层数截断。式 (3) 将一个足够大的偶数有素数表示的问题转为证明这三项带符号组合有正裕量。它本身尚未给出这一正下界。

## 2　平方和的完全分解

写
\[
 {\cal Q}(f)=\sum_{d,e\le D}\frac{f_d\overline f_e}{[d,e]_{\rm lcm}}
       =\sum_{r\le D}\varphi(r)|B_r|^2,\qquad B_r=\sum_{\substack{d\le D\\r\mid d}}\frac{f_d}d.
\]
这是 $(d,e)=\sum_{r\mid d,e}\varphi(r)$。反演得
$f_d/d=\sum_{k\le D/d}\mu(k)B_{dk}$，所以
\[
  \left(\sum_{d\le D}|f_d|\right)^2
   \le\left(\sum_{r\le D}\sigma_1(r)|B_r|\right)^2
   \le {\cal Q}(f)\sum_{r\le D}\frac{\sigma_1(r)^2}{\varphi(r)}
   \ll D^2{\cal Q}(f).
\]
最后一步用 $\sigma_1(r)\le r^2/\varphi(r)$ 和 $(r/\varphi(r))^3$ 的有界均值，展开非负 Euler 因子即可。逐对取整，因此
\[
                 E_I(F)=L{\cal Q}(f)(1+O_I(D^2/N)).                 \tag{4}
\]
同一个相对误差适用于全部系数。

取 $p$ 在 $N^b<p\le N^{a-h}$ 的素数。素数定理在 $[N\alpha/p,N\beta/p]$ 给出某个 $q>D$，故 $f_1=1,\ f_p=-1$。任意两个这样的不同 p 的乘积大于 D。它们在 B 坐标上调用互不相交的行。由反演和 Cauchy，
\[
 {\cal Q}(f)\ge
 \sum_{N^b<p\le N^{a-h}}
  \frac{(p-1)|f_p|^2}{p^2\displaystyle\sum_{k\le D/p}\mu^2(k)/\varphi(k)}. \tag{5}
\]
这里 $k<p$。标准和
$\sum_{k\le U}\mu^2(k)/\varphi(k)=\log U+O(1)$
由其 Dirichlet 级数除以 $\zeta(1+s)$ 后在 $\Re s>-1/2$ 绝对收敛得到。令 $u=\log p/L$，$c=a-u$。对 (5) 乘 L，分母近似误差至多
$\ll\sum_p 1/(pLc^2)\ll 1/(Lh)$。用带任意对数节约的素数定理分部求和，主项为
\[
             \int_b^{a-h}\frac{du}{u(a-u)}
               =a^{-1}\log(1/h)+O(1)=2\log(L/H)+O(1).
\]
这证明 (1) 下界。若改成
$\sum_{N^b<p\le N^{a-h}} |1+f_p|^2/p\ll h$，
用 $|f_p|^2\ge1-2|1+f_p|$，把交叉项以 Cauchy 估成
$O(\sqrt h(\sum_p1/(pc^2))^{1/2})=O(1)$，主项仍然成立。

## 3　达到下界并消光主项

对 $s>0$，定义
\[
 L_s(n)=\sum_{d\mid n}\mu(d)(s-\log d/L)_+,\qquad
 q(u)=\frac{u-b}{a-b},\qquad u_p=\log p/L .
\]
两端都使用同一个 L。取
\[
 \begin{split}
 U&=(L_a-L_b)/(a-b),\\
 V(n)&=\sum_{\substack{p\mid n\\b<u_p\le a-h}}q(u_p)\frac{L_{a-u_p}(n)}{a-u_p},\\
 W(n)&=(2L_{\delta/2}(n)-L_\delta(n))\sum_{\substack{p\mid n\\.32<u_p<.34}}1,\\
 Z^0&=U-V,\qquad Z=Z^0-\frac{m(Z^0)}{m(W)}W .
 \end{split}                                                         \tag{6}
\]
V 中的每个 d 满足 $d\le N^{a-u_p}<N^b<p$。W 同样有 $d<p$、$pd\le D$。把 p 乘入 d 后每个生成的模数只有一枚大于 $N^b$ 的素因子，故 V、W 分别是系数 $O(1),O(\delta)$ 的普通除数和。U 系数也有界。

在素数上 $U=1,V=W=0$。在题定二因子行上，大因子 $q'>D$。U 等于 $(u_p-b)_+/(a-b)$，由 V 抵消。W 总为零，因若有标记则两枚因子都大于 $N^\delta$。其余二因子行的小因子大于 $N^{a-h}$，大因子至少 $\sqrt{\min(\alpha,1-\beta)N}>D$。U 有界，另两项仍为零。这包括素数平方。

**归一常数。** 置
\[
 M_N(X)=\sum_{\substack{d\le X\\(d,N)=1}}\frac{\mu(d)}{\varphi(d)}\log(X/d).
\]
一致有 $M_N(X)\ll S$，且在 $\log X\ge L/(3H^4)$ 时 $M_N(X)=S+O_A(S L^{-A})$。为此将 Dirichlet 级数分解为 $\zeta(1+s)^{-1}H_N(s)$，其中局部因子为
\[
 H_{N,p}=\begin{cases}
       (1-p^{-1-s})^{-1},&p\mid N,\\
       (1-p^{-s}/(p-1))/(1-p^{-1-s}),&p\nmid N .
 \end{cases}
\]
$H_N(0)=S$。令 $\eta=1/(10H)$，其绝对系数在 $s=-\eta$ 的和 $\ll S$。对于 $p\nmid N$ 用 $1+O(p^{-2+\eta})$。对于 $p\mid N,\ p\le L^2$，从 0 移至 $-\eta$ 的对数增量之和 $\ll\eta\sum_{p\le L^2}\log p/p\ll1$。较大的 $p\mid N$ 至多 $L$ 枚，共 $O(L^{-1+2\eta})$。再用经典素数定理的 Möbius 形式及分部求和
\[
 V_*(t)=\sum_{d\ge1}\frac{\mu(d)}d(t-\log d)_+
       =1+O_A((1+t)^{-A})\quad(t\ge0),\qquad V_*(t)=0\quad(t<0).
\]
常数一来自 $1/\zeta(1+s)$ 在零点的导数。卷积时把 $H_N$ 的变量分在 $\sqrt X$ 两边，得上述估计。

对标记 p，余下 d 自动与 p 互素，故 $m(1_{p\mid n}L_s)=1_{p\nmid N}M_N(N^s)/(L(p-1))$，此处 $s<u_p$。于是
\[
 m(W)\sim\frac SL\log(.34/.32),\qquad
 |m(Z^0)|\ll\frac SL\left(1+\sum_{b<u_p\le a-h}\frac1{p(a-u_p)}\right)
             \ll SH/L .
\]
用到 $p>N^b$ 且 $p\mid N$ 至多三枚。故比例 $O(H)$，(2) 精确实现，系数仍有界。

## 4　上界的斜率

用 $\mathbf E$ 记按整除同余取平均，精确含义为 $\mathbf E1_{d\mid n}1_{e\mid n}=1/[d,e]_{\rm lcm}$，对有限权也可在所有模数的最小公倍数上取均匀余类。下面先证一致公式
\[
                 L\mathbf E L_s L_t=\min(s,t)+O(1/L)                   \tag{7}
\]
对任意 $s,t\ge0$ 均可。取 $X=N^s,Y=N^t$，$M=\min(X,Y)$。对核 $\mu(d)\log(X/d)_+$ 用第 2 节的 B 变换，得
\[
 B_r=\frac{\mu(r)}{\varphi(r)}\,
               {\mathbb E} V_*(\log(X/r)-T_r),\qquad
 T_r=\sum_{p\mid r}G_p\log p,\qquad \Pr(G_p\ge j)=p^{-j}.
\]
$G_p$ 独立。公式由除去 $p\mid r$ 的 Euler 因子、展开几何级数得到，平方不自由时两端为零。对 $v\ge0$，
\[
 |{\mathbb E}V_*(v-T_r)-1|\ll(1+v)^{-2}(1+{\mathbb E}T_r^2).
\]
按 $T_r\le v/2$ 和其余分开即得。每个 $R<r\le2R$ 上
$\sum \mu^2(r)(1+{\mathbb E}T_r^2)/\varphi(r)\ll1$，
因 $(r/\varphi(r)){\mathbb E}\exp(T_r/4)=\prod_{p\mid r}(1-p^{-3/4})^{-1}$ 的均值有界。代入双线性分解，按 $\log(M/r)$ 的整数部分求和，两个期望的乘积换成 1 总误差 $O(1)$。剩余 $\sum_{r\le M}\mu^2(r)/\varphi(r)=\log M+O(1)$。两核各除 L 得 (7)。

先算 $L\mathbf E(Z^0)^2$。显然 $L\mathbf E U^2=O(1)$。在 $p\mid n$ 条件下写 $n=pm$，余数 m 仍均匀。$c=a-u_p$，则
$L_a(pm)=L_a(m)-1_{p\nmid m}L_c(m)$，$L_b(pm)=L_b(m)$，$L_c(pm)=L_c(m)$。这是因 $2u_p>a$，且 $p\mid m$ 时增加一次幂不改变 Möbius 除数。由于 $L_c$ 只涉及小于 p 的除数，$\mathbf E 1_{p\nmid m}L_c(m)^2=(1-1/p)\mathbf E L_c^2$。由 (7)，$|L\mathbf E UV|\ll1$，其中每个标记只花 $O((1+1/(Lc))/p)$。在 $V^2$ 中同一标记给
\[
 \sum_{b<u_p\le a-h}\frac{q(u_p)^2}p
       \left(\frac1{a-u_p}+O\left(\frac1{L(a-u_p)^2}\right)\right)
                =2\log(L/H)+O(1).
\]
$q(u)^2-1=O(a-u)$，故与下界同主项。两枚不同标记的总贡献绝对值至多常数倍
\[
 \sum_{p,p'}\frac1{pp'}\left(
       \frac1{\max(a-u_p,a-u_{p'})}
       +\frac1{L(a-u_p)(a-u_{p'})}\right)\ll1+H^2/L .
\]
由两截点均小于任一标记，可同时去掉 $p,p'$。末估计可按 $a-u_p$ 作二进分块，$[s,2s]$ 内倒素数和 $\ll s$，$s\ge h$。同理 (7) 及固定标记区给 $L\mathbf E W^2\ll\delta+1/L$。由 Cauchy，$O(H)W$ 的修正使归一平方和只变 $O(1)$。结合 (4)，(1) 上界成立。

## 5　两个不同长度的校准

首先
\[
                 [P,Z],[Z,P]\ll L^{-5}                               \tag{8}
\]
均按绝对值。因 (2) 使 $\mathrm{li}$ 主项精确为零，系数一致有界，余项由 Bombieri–Vinogradov 给出。若 $(d,N)>1$，另一端素数必整除 N，至多 $O(L)$ 行，每行总权 $O(\tau(n))=N^{o(1)}$。

其次，对任意固定 A，
\[
             [J,J],[J,Z],[Z,J]\ll_A L^{-A}.                         \tag{9}
\]
这里使用**任意**两列有界系数、各长 $N^\theta$、$\theta<17/33$ 的双端同余平均。可取 $1/2+\kappa<\theta<17/33$。对任意内子区间 K，
\[
 \frac1N\sum_{x/N\in K}\sum_{d\mid x}\alpha_d\sum_{e\mid N-x}\beta_e
     =|K|\sum_{\substack{d,e\\(d,e)\mid N}}\alpha_d\beta_e
                         \frac{(d,e)}{de}+O_{\theta,A}(L^{-A}).     \tag{10}
\]
简述证明。以边宽 $L^{-B}$ 光滑，利用 Cauchy、四次除数矩和 $\sum_{d,e\le N}1/[d,e]_{\rm lcm}\ll L^3$ 恢复端点，B 按所需精度取得足够大。令 $r=(d,e)\mid N,\ d=rm,\ e=rn,\ R=N/r$。对 $x=rmj$ 的 j 作 Poisson。若权为 $w(x/N)$，则每对模数给
\[
 (rmn)^{-1}\sum_{k\in\mathbb Z}
          \widehat w(kR/(mn))\exp(2\pi i kR\bar m/n).
\]
零频是主项。在 $m\asymp M,n\asymp Q,|k|\asymp K_0$ 分块，任意小固定 $\epsilon>0$，只需 $K_0\ll(MQ/R)R^\epsilon$。光滑因子的 Mellin 分离绝对代价 $L^{O(1)}$，因对缩放后的每个变量求固定次数对数导数也只有固定对数幂，给每个变量两次分部积分即可。非零频由 [Bettin–Chandee，定理 1](https://arxiv.org/pdf/1502.00769#page=2) 以参数 $\pm R$ 界为
\[
 \ll\frac{L^{O(1)}}r\frac{(K_0MQ)^{1/2}}{MQ}
       \left(1+\frac{RK_0}{MQ}\right)^{1/2}
 \left((K_0MQ)^{7/20+\epsilon}(M+Q)^{1/4}
       +(K_0MQ)^{3/8+\epsilon}(K_0(M+Q))^{1/8}\right).
\]
因 $M,Q\ll N^\theta/r\le R^\theta$，两项的 R 指数至多
$(33\theta-17)/20+O(\epsilon)$ 和 $(15\theta-8)/8+O(\epsilon)$，均为负。$R\ge N^{1-\theta}$，按 $1/r$ 求和即可。此证与 X75 GATE §2 相同。

把 I 切成固定对数幂个子区间，将 $\log x,\log y$ 在 J 中冻结为 $\log X,\log Y$。冻结误差由 $\psi$ 有界导数及固定除数矩按需省去任意对数幂。对各段用 (10)，只需在另一侧 $|\beta_e|\ll1$ 时证明
\[
 \sum_{e\le N^\theta}\frac1e
 \left|\sum_{(d,e)\mid N}\frac{\mu(d)(d,e)}d
                   \psi(\log d/\log X)\right|\ll_A L^{-A}.          \tag{11}
\]
内和权的级数分解为 $\zeta(1+s)^{-1}H_e(s)$，此处新因子只含 $p\mid e$，
\[
                 H_e(s)=\prod_{p\mid e}
            \frac{1-1_{p\mid N}p^{-s}}{1-p^{-1-s}} .
\]
在 $-\eta=-1/(10H)$ 处令 $B_p=(1+1_{p\mid N}p^\eta)/(1-p^{-1+\eta})$。绝对系数和至多 $\prod_{p\mid e}B_p$。非负展开给出
\[
 \sum_{e\le N}\frac1e\prod_{p\mid e}B_p
    \ll L\prod_{p\le N}(1+(B_p-1)/p)\ll L^{O(1)} .
\]
末步对 $p\mid N$ 按 $L^2$ 分开，其余因子绝对收敛。于是卷积中来自 $H_e$ 的变量大于 $N^{1/10}$ 时可省 $N^{-\eta/10}$，另付 $O(L)$。小于此阈值时，余下 Möbius 和的光滑权恒一到至少 $N^{1/4}$，有界变差。以 $\sum_{k\le z}\mu(k)/k\ll_B(\log z)^{-B}$ 分部求和，(11) 成立。交换两端也适用。

## 6　平衡带的实际误差

记 $B=1_{\Omega=2}Z$。我们证
\[
        [|J|,|B|]+[|B|,|J|]\ll h .                                  \tag{12}
\]
由 §3，B 有界，且只在 $y=pq,\ N^{1/2-2h}<p\le q$ 的二因子上取值。若 $p\mid N$，用 $|J|\ll\tau$，贡献可忽略。对每个其余的 p，令 $R=N/p$。只需证
\[
      \sum_{\substack{q\ {\rm prime}\\(N-pq)/N\in I}} |J(N-pq)|
                     \ll_{I,\psi} S R/L^2 .                           \tag{13}
\]
因候选 $p\le\sqrt N$ 的倒数和 $\ll h$。将 I 换成 $1-I$ 同理。

把 $\psi$ 在左边光滑延拓为紧支撑核，作 Fourier 反演并用
$|1-e^{iv}|\le\min(2,|v|)$。对任意固定 A，
\[
 |J(x)|\ll_{\psi,A}\int_{\mathbb R}
        (1+|\xi|)^{-A}\prod_{\ell\mid x}^{\ell\ \rm prime}
            w_\xi(\ell)\,d\xi,\qquad
 w_\xi(\ell)=2\min(1,U\log\ell/L),\quad U=C_I(1+|\xi|).
\]
每个素因子只出现一次，允许重复素因子。下证对被积乘积的 q 和的上界为
$\ll S R(1+U)^2/L^2$。取 $\rho=1/100$。

先记一个上界筛估计。给定平方自由 $d\le N^{2\rho}$，由不等于 p 的小素数组成，要求 $d\mid x=N-pq$，并要求所有 $\ell\le N^v,\ \ell\nmid d$ 的素数均不整除 $q x$，$0<v\le\rho$。这样的 q 在上述区间中至多
\[
                 \ll_I\frac{SR}{d(vL)^2}
                               \prod_{\ell\mid d}(1+C_1/\ell).      \tag{14}
\]
确实，q 在模 d 一个余类上。对每个 $\ell\nmid d$，若 $\ell\nmid N$ 则排除两类，若 $\ell\mid N$ 则一类，因 p 大于筛限。[Ford 上界筛定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18) 和 Mertens 乘积给 (14)，跳过 $\ell\mid d$ 只付上式的乘积。筛余项 $O(N^v\log(2N^v))$ 可逐 d 吸收到主界，因 $R/d\gg N^{.48}$。当筛限有界时用平凡计数。真正的 q 均远大于筛限。

将整除 x 的 $\ell\le N^\rho$ 按从小到大排列。若它们的乘积 $d\le N^\rho$，则大因子只花常数 $2^{1/\rho}$。对 d 用 (14) 中 $v=\rho$ 并以 $\prod_{\ell\mid d}w_\xi(\ell)$ 加权。放开 d 乘积限制，所需和至多
\[
 \prod_{\ell\le N^\rho}\left(1+\frac{w_\xi(\ell)(1+C_1/\ell)}\ell\right)
                       \ll (1+U)^2 .                                \tag{15}
\]
对 $\ell\le N^{1/U}$ 用 $\sum_{\ell\le Z}\log\ell/\ell\ll\log Z$，其余用 Mertens 即可。若 $N^{1/U}<2$ 则 $U\gg L$。

若乘积超过 $N^\rho$，取第一次越界的前缀 d，则 $N^\rho<d\le N^{2\rho}$。令末枚 $\ell_0$ 位于 $(N^{z/2},N^z]$，$z=2^{-j}\rho,\ j\ge0$。剩余各因子大于 $\ell_0$，代价至多 $2^{2/z}$。用 (14) 中 $v=z/2$。在 d 上再乘大于一的
$d^{C_0/(zL)}e^{-C_0\rho/z}$。
此时 (15) 的上限换成 $N^z$，因
\[
 \sum_{\ell\le N^z}\frac{\ell^{C_0/(zL)}-1}{\ell}
       \ll_{C_0} 1 ,
\]
Euler 乘积仍为 $O_{C_0}((1+U)^2)$。取固定 $C_0\rho>2\log2$，则
$\sum_z z^{-2}2^{2/z}e^{-C_0\rho/z}<\infty$。这证明 (13) 及 (12)。

## 7　双端消元

对两枚不同素数的乘积，互补约数相消，故 $J(pq)=0$。素数平方有 $J(p^2)=1/2$。在平方自由且 $\Omega$ 为正偶数时所有互补约数对的贡献相加为零。精确地
\[
 J=P-T+\tfrac12 1_{n=p^2},\qquad Z=P+Y+B .
\]
任一端的素数平方行与本文任何权相乘只花 $N^{-1/2+o(1)}$。展开 (9) 的 $[J,J]$ 给
$g_N=[T,P]+[P,T]-[T,T]+O(L^{-5})$。由 (8)、(9)，
$[T,Z],[Z,T]\ll L^{-5}$。因此
\[
 g_N=-[T,T]-[T,Y]-[Y,T]-[T,B]-[B,T]+O(L^{-5}).
\]
(12) 即给 (3)。

**判据。** 若能对所有充分大偶数证明右边前三项之和大于一固定 $\epsilon>0$，或者大于 $h$ 乘一个趋向正无穷的函数，则这些偶数均有落在指定 I 内的素数表示。这里所需的是实际配对的有号下界。单端平方和只刻画读出二因子边界的代价。
