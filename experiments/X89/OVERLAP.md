# 两枚相交除数与短卷积的任意余列恒等式

2026-12-16 [B]。[推过]。输入 [LONGPAIR](LONGPAIR.md)。本篇把两枚允许交叠的约数作为一个标记，对侧仍可取任意除数系数。另一推论允许单边 Möbius 和 Heath–Brown 展开。

## 1　相交除数

任取固定 $A<3/11$，$p,d\le N^A,e\le N^{2A}$，三列权为任意 $N^{o(1)}$。则
$$
 \frac1N\sum_{\substack{x+y=N\\x/N\in I}}
            \sum_{p\mid x,\ d\mid x,\ e\mid y}a_p b_d c_e
 = |I|\sum_{([p,d],e)\mid N}\frac{a_p b_d c_e}{[p,d,e]}+O(N^{-\delta}).
$$
方括号表示最小公倍数。取 $g=(p,d)$，写 $p=g p_0,d=g d_0$。以 $\sum_{s\mid(p_0,d_0)}\mu(s)$ 去互素，令 $p_0=sp_1,d_0=sd_1$，左模数为 $G p_1d_1,\ G=g s^2$。真实互素时这恰是最小公倍数，新增项按形式上的这个模数计算后抵消。令
$$
   r_0=(G,e),\quad r_1=(p_1,e/r_0),\quad
   r_2=(d_1,e/(r_0r_1)),\quad r=r_0 r_1 r_2\mid N .
$$
去公因数后 $p_1=r_1 p',d_1=r_2 d',e=r n$。额外互素条件 $(G/r_0,r_1r_2 n)=1$ 只在固定数和 n 上。Poisson 相位多出 $(G/r_0)^{-1}\bmod n$，在 LONGPAIR §3 的加法正交中是固定 n 时的可逆重排。二倍盒长度的上限为
$$
 P\ll N^A/(gsr_1),\qquad D\ll N^A/(gsr_2),\qquad E\ll N^{2A}/r,\quad
 H\ll N^{3\epsilon} \frac{G r_1 r_2 P D E}{N}
                 \ll \frac{N^{4A-1+3\epsilon}}{g r}.
$$
截断推导与原文相同，但外因子为 $1/(G r_1 r_2)$。LONGPAIR (L2) 的四次能量上界在代满后，括号四次方的四项依次至多
$$
  N^{O(\epsilon)+o(1)}
  \left(N^{11A-3}\frac{s r_1}{g^2r^3},\
        N^{11A-3}\frac{s^3r_1r_2^2}{r^4},\
        N^{14A-4}\frac1{g^4 r^3},\
        N^{14A-4}\frac{s^2r_2^2}{g^2 r^4}\right).
$$
指数全负。开四次根后的 $s^{3/4}$ 可由 $1/(g s^2)$ 吸收。所有公因数的选择总共 $N^{o(1)}$。小量 $\epsilon$ 依 A 的余量选择即可。

## 2　再降正权扣除量

[SQUARE §7](../X78/SQUARE.md) 的每个联合平方展开后，x 端恰为本篇的 $p,d$，y 端合成为 e。小因子筛可以先按原文截断，细模并入 p，粗细互素，选略大的 A 即可。于是该篇的 (S14) 在方形支撑 $[0,3/11]^2$ 的下确界为
$$
             8-(4-11/3)^2=71/9.
$$
两个轴的有效截点仍小于 $1/4$，真素数仍用普通 BV。进一步应用 [EXTEND](EXTEND.md) 的同一方法，两侧同时加入
$$
  -.066\big(A(x)T_\ell(y)T_\rho(x)+A(y)T_\ell(x)T_\rho(y)\big)
$$
到平方前的极限核。此处 $A(n)$ 仍表示该文的标记计数，避免混用记方形边长 $b=3/11$。取 $\ell=.161$，其余 $z=.271,\rho=.112,v=.227,a_0=.116,a=.25$ 如原。所有逼近继续保留固定正间隔。

交叉第一行的 E1 指数改为 $(z,b+\rho,b+\ell)$，各平方取 y 侧 $2\ell$。新增的两种修正方向彼此的交叉项为
$$
    [A T_\rho T_\ell,A T_\rho T_\ell]\doteq (m/\ell)^2.
$$
这里用 LONGPAIR (L2) 的 $(u,\alpha,\beta)=(.271,.273,.544),k=2$。$A$ 内的素数均大于两小截点。方形极限核在内方形上值为 $8/b-1/b^2$，外翼为 $4/b-1/b^2$。由 EXTEND §4 把 $B_1$ 换为
$$
    71/9+4-(4/b-1/b^2)(b-a)/\rho>11.64 ,
$$
$B_2$ 换为 $((1+m)/\ell-1)/\rho +m/\ell^2<54.12$，$E<8.074$。每方向改进至少 $m(2\cdot .066(11.64-8.074)-.066^2\cdot54.12)$。于是可选固定有限光滑核，使逐偶中心的 (X1) 在改权后扣除量小于 **7.852**。本节不参与 CAPACITY。

## 3　Möbius 分拆

任意固定 $1/2<\theta<7/13$，一端系数为 $\mu(n)$ 或 $\Lambda(n)$ 乘以分段光滑对数截断，$n\le N^\theta$。另一端任意 $N^{o(1)}$ 除数系数，长度同样至 $N^\theta$。则 LONGPAIR (L1) 的结论（合并 $pd=n$）成立。

设 $q=2\theta-1$。有固定余量使
$$
        q<2q<4-7\theta,\qquad 3q<4-7\theta,\qquad
        3q<\theta/2 .
$$
分拆长度为 $\alpha$ 与 $u=\theta-\alpha$ 时，若 $q<\alpha<4-7\theta$，则 (L3) 可用。若 $3q<\alpha\le\theta/2$，则 (L2) 的 $k=2$ 可用。故留出一个充分小的固定 $\epsilon>0$，只需求一组变量的对数长度 $\alpha$ 在 $[q+\epsilon,\theta-q-\epsilon]$。两块可交换，实际长度总和略小于 $\theta$ 时亦可向上补足。更准确地，下面按每个乘积盒实际长度 $\theta'\le\theta+o(1)$ 检查，若其比 $\theta$ 短很多，可用 $q'=\theta'+\theta-1$ 代 q；长端长度以不超过 $\theta-q-\epsilon$ 为准即可，若总长度低于 $2(q+\epsilon)$ 则直接 CRT。

固定很小 $\eta>0$。取 $Z(s)=\sum_{j\le N^\eta}\mu(j)j^{-s}$，用有限展开 $Z(s)\sum_{i=0}^{k-1}(1-\zeta(s)Z(s))^i$，其中 $k\eta>\theta$，在本段内精确给出 $1/\zeta$ 的系数。$\Lambda=\mu*\log$ 同样适用。各因子划入二倍盒，短系数长 $\le N^\eta$，余因子不带权或带一个对数。若存在长度指数落在 $[q+\epsilon,\theta-q-\epsilon]$ 的组块，必须同时保证其补组也至少为 $q+\epsilon$，否则可在实际较短的总长上重算 (L2)、(L3)。下段给不用重算的统一处理。

对实际总长度 $x\le\theta+o(1)$，若 $x+\theta<1-\epsilon$ 则 CRT。其余取 $h=\max(\epsilon,x+\theta-1+\epsilon)$。有 $2h<4-5x-2\theta$，$3h<4-5x-2\theta$，$3h<x/2$。取任一块较短指数 d 满足 $h\le d\le x/2$。若 $d<4-5x-2\theta$ 且有固定余量就用 (L3)。若 d 靠近或超过该端点，则 $d>3h$ 且 $x/2>3h+\theta-x$（由 $1.5x+4\theta<3$ 并取足够小的余量），以较短块作 u 用 (L2)。若无此块，把每个长度小于 h 的变量依次加入，首个越界前缀的长度 $<2h$，且 $x>4h$ 保证余下足够大。因而必有一个单独因子长度 $>x-h$，它是自由整数变量。取定其余变量，按 LONGPAIR 展开，用一次不完全 Weil 界（固定 $T h'$ 与模数的最大公因数可按模数求和），因为自由长度至少 $N^{1-\theta-O(\epsilon)}$，频数至多 $N^{2\theta-1+O(\epsilon)}$，单项完备化损失 $N^{\theta/2+o(1)}$，有 $2\theta-1+\theta/2<1-\theta$。模数的共同因子处理与下段相同。

处理乘积截点可先在 $N^\theta$ 的相对 $N^{-\delta'}$ 宽度上平滑，窗口误差由 $\sum_{e\le N^\theta}1/[n,e]\ll N^{o(1)}/n$ 和 $\#\{x\le N:n\mid x\}\le N/n$ 控制，实际权用每行除数界。光滑截点在对数轴作 Fourier 分离，小的 $\delta'$ 只付 $N^{O(\delta')}$ 的代价。对自由变量也可以直接保留其子区间截断。若固定共同因子 $r_2$ 从该自由变量中除出，r 的代价按 LONGPAIR §2 分摊。自由变量剩余长度为 $D\asymp N^{x-h}/r_2$ 或更长，$H\ll N^{2\theta-1+O(\epsilon)}/(r_1 r_2)$。模数 $E\ll N^\theta/(r_1r_2)$。自由变量上不完全和的归一化平均由
$$
       H\left(\frac{\sqrt E}D+\frac{N^{o(1)}}E\right)
$$
乘 $N^{o(1)}$ 控制。此处第二项从 $\sum_{n\asymp E}(T h',n)\ll EN^{o(1)}$ 来，$H/E\ll P D/T\cdot N^{O(\epsilon)}\ll N^{\theta-1+O(\epsilon)}$。第一项仍有上述固定余量。
