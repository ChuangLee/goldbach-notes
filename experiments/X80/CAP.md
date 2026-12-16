# 整数半长消元的高度分界

2026-12-16 [B] X80。[推过]。沿用 [SECOND](SECOND.md) §§1–2 的 $T=\log D=aL,\ \epsilon=h/a,\ P_*=D^{1-\epsilon}$、Gram 矩阵 G、乘子 $\lambda^*=G^{-1}c$、$m_p=d_p^{-1}$ 与 $x_p=\log p/T$。$a=1/2-h,\ h=C H/L,\ L=\log N,\ H=\log L$。所有权取 $F(n)=\sum_{d\mid n,\ d\le D}f_d$。单端低层条件等价于
$$
                  f_1=1,\qquad f_p=-1\quad(p\le P_*) .
$$
对实数 $M\ge1$ 令 $E_M$ 为附加 $|f_d|\le M$ 时 [INTEGER](INTEGER.md) (1) 的下确界，$E_\infty$ 略去这个高度限制。

**结论。** 每个固定 M 都有
$$
         \liminf_{N\to\infty}(E_M-E_\infty)>0.                      \tag{1}
$$
对每个趋于无穷的 $M_N$，都有
$$
          E_{M_N}=\frac1a\big(\log(a/h)+\mathcal C\big)+o(1).
                                                                    \tag{2}
$$
即使 (2) 同时要求 INTEGER (2) 的 $m(F)=0$ 仍可做到，且所得权可用于该文的逐 N 公式。于是固定帽可以取得同一首项，取得同一常数项的必要充分条件是帽本身趋于无穷。若它在子列上有界，就在该子列应用 (1)。

## 1　精确最小元在几类模数上的系数

先用 $T{\cal Q}$ 作能量。第二节转回实表。令 $K(x,y)=\min(xy,(1-x)(1-y))$，$K_m$ 表示在素数离散测度 $\sum_{p\le P_*}m_p\delta_{x_p}$ 上的同核算子。取
$$
 w_p=-\lambda_p^*/m_p,\qquad z=(I-K_m)^{-1}x,\qquad x=(x_p)_p .
$$
由 SECOND (D) 及所用 Schur 估计，
$$
 \|K_m\|_{2\to2}\le1/2+O(1/H),\qquad
 \|w-z\|_{2,m}\ll H^{3/2}/T,\qquad
 \|w\|_{2,m}\ll\sqrt H.                                             \tag{3}
$$
具体地，$m_p=(1+O(1/H))/(p(1-x_p))$ 一致，$\sum m_p\ll H$。测度 $\sigma=\sum (x_p/p)\delta_{x_p}$ 与 $[0,1-\epsilon]$ 上 Lebesgue 的分布函数之差为 $O(1/T)$，由 $\sum_{p\le X}\log p/p=\log X+O(1)$。以 $v(x)=x(1-x)$ 作 Schur 权，$\int K(x,y)dy=v(x)/2$，关于 y 的总变差 $2v(x)$。因此首式成立。消去第零行后 $w$ 的算子与 $I-K_m$ 相差至多 $O(H/T)$，右端与 x 相差至多 $O(\sqrt H/T)$，给出后两式。

还用到
$$
              \sum_p(1-x_p)|\lambda_p^*|\ll1,\qquad
                 \sum_p|\lambda_p^*|\ll H,\qquad |\lambda_0^*|\ll1 .
                                                                    \tag{4}
$$
第二式直接由 (3)。对第一式，(3) 允许用非负 z 代替 w，误差 $O(H^2/T)$。设 $b=1-x$，则
$$
 \langle z,b\rangle_m
   =\langle x,b\rangle_m+\langle K_m x,b\rangle_m
            +\langle (I-K_m)^{-1}K_m x,K_m b\rangle_m .
$$
对 $0<u<1$，用 $\sigma$ 的分布函数界于单调函数 $K(u,y)/(1-y)$ 和 $K(u,y)/y$，得
$$
  (K_m x)(u)\ll -u\log u+(1-u)/T,\qquad
  (K_m b)(u)\ll -(1-u)\log(1-u)+u/T .
$$
两函数的离散平方范数均有界。事实上两条对数主项的平方除以 $u(1-u)$ 后都是有界函数，可直接对 $\sigma$ 积分，其余项由 $\sum m_p\ll H$ 支付。$\langle K_m x,b\rangle_m$ 只多用 $\sum(-\log x_p)x_p/p\ll1$，因 $x_p\ge\log 2/T$ 和同一分布函数界。由此得第一式，再由 $G_{00}\asymp1,\ |G_{0p}|\ll(1-x_p)+1/T$ 和第零行得第三式。

给任意大而固定的正整数 k，限制 $x_p\in[1/(3k),1/(2k)]$。在此段上
$$
    z_p\ge x_p+(K_m x)(x_p)
                =x_p-x_p\log x_p+o_k(1).
$$
只需用上面 $K_m x$ 的积分比较，两端均远离零，省掉 $1-\epsilon$ 以外的尾为 $O(\epsilon)$。于是除了倒数和趋零的一批 p，其余 p 都有
$$
                    -p\lambda_p^*\ge c_1\frac{\log k}{k}
                                                                    \tag{5}
$$
其中 $c_1>0$ 为绝对常数。确由 (3) 及 $p m_p\ge1/2$ 逐个固定 k 得出。称通过 (5) 的 p 为可用素数。令 $\mathcal A_k$ 为 k 枚互异可用素数的乘积集合。有
$$
       D^{1/3}\le d\le D^{1/2},\qquad
       \sum_{d\in\mathcal A_k}\frac1d\to\frac{\log(3/2)^k}{k!}.       \tag{6}
$$

由 SECOND (B) 反演，写 $f_d^*$ 为 $T{\cal Q}$ 的最小元系数。对 $d\in\mathcal A_k$，以 $A_s$ 记 SECOND (C) 前的和，有精确式
$$
\begin{split}
 \mu(d) f_d^*={}&
   \lambda_0^*\frac{d}{T\varphi(d)} A_d(D/d)\\
 &-\sum_{p\nmid d,\ p\le P_*}\lambda_p^*
            \frac{dp}{T\varphi(dp)} A_{dp}(D/(dp))\\
 &-\sum_{p\mid d}p\lambda_p^*
       \frac dT\sum_{\substack{k'\le D/d\\(k',d/p)=1}}
                        \frac{\mu^2(k')}{\varphi(dk')}.
\end{split}                                                        \tag{7}
$$
最后一行包括 $p\mid k'$。其余两行的总绝对值由 (4)、$A_1(U)\ll1+(\log U)_+$ 及 $d/\varphi(d)\to1$ 控制，足够大 N 后上界不依赖 k。最后一行内和乘 $d/T$ 后，限制 $(k',d)=1$ 就已给出下界
$$
       \frac d{T\varphi(d)}A_d(D/d)=1-\frac{\log d}T+o_k(1)
                                             \ \ge\ \tfrac12+o_k(1).
$$
这里去掉 $p\mid d$ 的贡献至多 $O(T\sum_{p\mid d}1/(p-1))=o_k(1)$。故存在绝对 $c_2,C_2>0$，对每个固定大 k 及充分大 N 一致有
$$
                         \mu(d) f_d^*\ge c_2\log k-C_2
                                 \qquad(d\in\mathcal A_k).           \tag{8}
$$

## 2　固定帽的严格损失

给固定 M，先定 k 使 (8) 大于 $M+1$。令 $e_d=f_d^*-f_d$。由 (6)，对一切帽内系数，
$$
               \Re\sum_{d\in\mathcal A_k}\frac{\mu(d)e_d}d
                    \ge \sum_{d\in\mathcal A_k}1/d\gg_k1 .
$$
在 INTEGER §2 的 B 坐标中，此线性泛函的平方对偶范数至多
$$
 \frac1T\sum_{r\le D}\frac1{\varphi(r)}
       \left|\sum_{\substack{d\in\mathcal A_k\\ d\mid r}}
                             \mu(d)\mu(r/d)\right|^2\ll_k1 .
$$
因为 r 至多含 $3k$ 枚候选素数，且 $\sum_{r\le D}1/\varphi(r)\ll T$，由 $r/\varphi(r)$ 的有界均值分部求和即得。故 $T{\cal Q}(e)\gg_k1$。最小元在仿射约束上正交，得到 $T{\cal Q}(f)\ge T{\cal Q}(f^*)+c_k$。返回 INTEGER (4) 时基础最小值为 $O(H)$，共同相对误差 $O_I(L^{-2C})$，故严格损失保持。由此证得 (1)，包括允许复系数的情况。

给出可重算的损失量级。令 $C_3$ 为 $\sum_{r\le D}1/\varphi(r)\le C_3 T$ 的任一统一常数。上面固定的 k 给出的 $T{\cal Q}$ 损失至少
$$
         \frac{1}{C_3\binom{3k}k^2}
               \left(\frac{\log(3/2)^k}{2k!}\right)^2
$$
对所有充分大 N 成立。$k$ 只依赖 M 及 (8) 的绝对常数。在 (3)–(8) 中从未令 k 随 N 增长。

## 3　有界权近似最小元

先固定 $0<\delta<1/8$，最后才把它放小。$\delta$ 与 INTEGER 的修正宽度另分记号。用 [TRACE-AUDIT](TRACE-AUDIT.md) §4 的全区间积分算子 K，权为 $d\rho(x)=dx/[x(1-x)]$。令
$$
                g=x+(I-K)^{-1}Kx=x+Kg .
$$
这里 $Kx=-x\log x\in L^2(\rho)$，$g-x$ 可平方积。§4 的端点估计给 $g(x)\ll x\log(e/x)$ 于零附近，$g(x)=x+O(1-x)$ 于 1 附近。用 Green 核求导，
$$
       g''(x)=-\frac{g(1-x)}{x(1-x)} .
$$
所以 $g'(x)\ll\log(e/x)$，且 $g''$ 在 1 附近仅有可积对数奇点。取光滑函数 $\chi$ 在 $[0,1]$ 为 0，在 $[2,\infty)$ 为 1，取值在 $[0,1]$。置
$$
 g_\delta(x)=\chi(x/\delta)g(x),\quad
 R(x)=1-g_\delta(x)\quad(0\le x\le1),\qquad R(x)=0\quad(x>1).
$$
$g(1)=1$，因此 R 连续，$R'$ 的总变差 $O_\delta(1)$，包括 1 处的跳跃。特别 R 是 $(s-x)_+$ 在 $0<s\le1$ 上按总变差 $O_\delta(1)$ 的有号测度的积分。

取 $x_d=\log d/T$。新的系数为
$$
 \boxed{\quad f_d=\mu(d)\left[R(x_d)
         +(1-x_d)\sum_{\substack{p\mid d\\p\le P_*}}
                              \frac{g_\delta(x_p)}{1-x_p}\right]
                                      \qquad(d\le D).\quad}          \tag{9}
$$
显然 $f_1=1,\ f_p=-1$ 对所有约束素数成立。因 $1-x_d\le1-x_p$ 且 $\sum_{p\mid d}x_p\le1$，有
$$
                      |f_d|\ll1+\log(1/\delta).
$$

为计算其平方和，先在 [TRACE](TRACE.md) 的总长 1 形状上作同一动作。这里 $a=1/2-h$。记 $\ell_s=D(s-u/a)_+=L_{as}/a$，其中本段的 D 表示子集差分。置
$$
             w(x)=g_\delta(x)/(1-x),\qquad
  Z_\delta=D R(u/a)-
       \sum_{i:\ t_i/a\le1-\epsilon}
             w(t_i/a)\ell_{1-t_i/a}(t_{\ne i}).                       \tag{10}
$$
二片短端 $v\le a(1-\epsilon)$ 时，第一项在该层为 $g_\delta(v/a)$，第二项恰抵消。P 处为 1。TRACE-AUDIT (B)、(C) 在任意 $a\le1/2$ 成立，只需二片测试支撑在 $0<u<a$，证明中 $1-u\ge a$ 即足够。故 (10) 的同一低层迹有最小元
$$
 S=L_a/a+C_f,\qquad
            f(ax)=-g_\epsilon^*(x)/(a(1-x)),
         \qquad g_\epsilon^*=(I-K_\epsilon)^{-1}x,\quad x<1-\epsilon.
$$
此处 f 在截断范围以外取零，闭包按 (B) 理解。最小平方范数为
$$
          a\|S\|^2=\log(1/\epsilon)+\mathcal C+O(\epsilon).
$$

下面证明
$$
       a\|Z_\delta\|^2
          =\log(1/\epsilon)+\mathcal C
               +O\!\big(\delta\log^2(1/\delta)+\epsilon\big).          \tag{11}
$$
令 $s(x)=g_\delta(x)1_{x\le1-\epsilon}$。把 S 中的 $g_\epsilon^*$ 换成 s 得 $\widetilde S$。由 (B)，其与 S 的距离至多 $O(\|s-g_\epsilon^*\|_{L^2(I_\epsilon,\rho)})$。在零附近删去 g 的代价是 $O(\delta\log(1/\delta))$。在 1 附近，令 $A=K(g1_{x>1-\epsilon})$。当 $0<x<\epsilon$，由 Green 核分段导数有 $|A'(x)|\ll\epsilon+\log(\epsilon/x)$，其余位置 $|A'|\ll\epsilon$。故 $\|A'\|_{L^2(dx)}\ll\sqrt\epsilon$，且 $\|A\|_{L^2(\rho)}\le\|A'\|_{L^2(dx)}$，后一式由两端为零时 $|A(x)|^2\le x(1-x)\|A'\|_2^2$。在截断区间有
$$
    (I-K_\epsilon)(g-g_\epsilon^*)=A.
$$
用 $\|K_\epsilon\|\le1/2$，得 $\|\widetilde S-S\|\ll \delta\log(1/\delta)+\sqrt\epsilon$。

展开 $\widetilde S$，其带标记项恰与 (10) 相同。未标记项的核为
$$
     1-x-(Ks)(x)\qquad(0\le x\le1).
$$
这由 $(1-x-y)_+-(1-x)(1-y)=-K(x,y)$ 直接得到。它和 R 的差为 $g_\delta-g+K(g-s)$。第一项导数的 $L^2(dx)$ 范数为 $O(\sqrt\delta\log(1/\delta))$。第二项在 1 附近删去 g 的代价已由 A 估计，零附近删去 g 使用 $\|(Kb)'\|_{L^2(dx)}\le\|b\|_{L^2(\rho)}$。后式对内支撑测试由 $-(Kb)''=b(1-x)/(x(1-x))$ 分部积分，再由闭包得到。由 TRACE (2)，$\|Z_\delta-\widetilde S\|\ll\sqrt\delta\log(1/\delta)+\sqrt\epsilon$。最后 $Z_\delta$ 与 S 满足同一仿射迹约束，故两者平方范数之差是距离平方。这证明 (11)，不用把距离上界乘以发散的 $\|S\|$。

## 4　算术与连续平方核的一致性

证明对每个固定 $\delta$ 有
$$
                   T{\cal Q}(f)=a\|Z_\delta\|^2+o_\delta(1).         \tag{12}
$$
下文写 $L_s(n)=\sum_{d\mid n}\mu(d)(s-x_d)_+$，以 T 为对数刻度。上标 $(p)$ 表示只取与 p 互素的 d。将 (9) 按标记展开，
$$
             F(n)=\sum_{d\mid n}\mu(d)R(x_d)
                    -\sum_{p\mid n,\ p\le P_*}
                                    w(x_p)L_{1-x_p}^{(p)}(n).
$$
以下 $\mathbf E$ 是 INTEGER §4 的整除均匀平均。整数核用 $T\mathbf E L_s L_t=\min(s,t)+O(1/T)$，来自 INTEGER (7) 的尺度变换。R 的有号叠加总变差 $O_\delta(1)$，故也可代入。连续核用 TRACE (2) 乘 a，给出相同的主项。

固定标记 $p\ge D^\delta$ 后令 $n=pm$，可把余数 m 上的局部限制 $p\nmid d$ 去掉，另有两枚标记时一起去掉。事实上只在被去掉的素数整除 m 时才改变值。在这一期望中 $\tau_D(m)=\sum_{d\le D,d\mid m}1$ 的每个固定次矩 $\ll T^{O(1)}$，由逐素数展开及 Mertens 乘积。原权和去限后的余数权都由 $O_\delta(\tau_D(m))$ 控制，固定外部标记的系数 $|w|\ll 1/\epsilon$ 至多对数幂。由 Cauchy，按标记权 $1/p$ 或 $1/(pq)$ 求和后，代价仍任意省对数幂。因而固定一枚标记 u 后，任意未标记核 H 变为 $H(v)-H(v+u)$，与连续形状里插入一片一致。固定两枚的情形同理。

具体地，两边未标记平方项共同主项为 $\int_0^1 R'(s)^2\,ds$。令 $\mathcal I=[\delta,1-\epsilon]$，以下四个贡献列出其余主项。连续端用 $d\sigma(u)=du/u$，整数端用 $\sum_p p^{-1}\delta_{x_p}$，都限制在 $\mathcal I$。
$$
\begin{split}
 &-2\int w(u)\big(1-R(u)-R(1-u)\big)\,d\sigma(u),\\
 &\int w(u)^2(1-u)\,d\sigma(u),\\
 &\iint w(u)w(v)
      \big(\min(1-u,1-v)-(1-u-v)_+\big)d\sigma(u)d\sigma(v).
\end{split}                                                        \tag{13}
$$
第一行含两个交叉项。第二行来自同标记，第三行来自异标记，整数端多出的同素数对角用 $\sum_{p\ge D^\delta}p^{-2}$ 删除。第一行的括号为 $-\int_0^{1-u}(R'(s)-R'(s+u))\,ds$。最后一行用余数权 $L_{1-u}-L_{(1-u-v)_+}$ 与另一端交换 u、v 的权作内积。连续端余长也足够，因为 $1-au-av\ge\max(a-au,a-av)$。两枚都被选中且没有余片的层没有贡献，因 $u,v\le1-\epsilon$ 且 $a\le1/2$。

每个主项的两种 $\sigma$ 互换误差为 $o_\delta(1)$，可对每个变量单独分部求和。所有出现的一元函数的变差和上界均至多固定对数幂，从 $D^\delta$ 起的素数定理误差可取任意对数节省。整数平方核的 $O(1/T)$ 余项合计至多
$$
  O_\delta\left(\frac{1+\left(\sum_{\mathcal I}|w(x_p)|/p\right)^2
                           +\sum_{\mathcal I}|w(x_p)|^2/p}{T}\right)
        \ll_\delta \frac{1+H^2+1/\epsilon}{T}=o_\delta(1).
$$
这完成 (12)。

## 5　主项校准和任意发散帽

对 INTEGER 的 $m(F)$，R 项由其 $O_\delta(1)$ 有号叠加及 $M_N(X)\ll S$ 得 $O_\delta(S/T)$。标记 p 时，固定 $p\nmid N$，余下 d 与 p 互素，把 $M_N$ 换成额外排除 p 的同一个卷积即可，界仍为 $O(S)$，因 $p\ge D^\delta$。于是
$$
             |m(F)|\ll_\delta (S/T)
                       \left(1+\sum_{\mathcal I}|w(x_p)|/p\right)
                   \ll_\delta SH/T .
$$
用 INTEGER (6) 的 W，修正宽度另记为 $\delta_W=H^{-4}$。$m(W)\asymp S/L$，$\|W\|_{E_I}\ll H^{-2}$，这里范数表示平方和的平方根。取
$$
                      F^\dagger=F-m(F)W/m(W).
$$
低层条件保持，$m(F^\dagger)=0$。系数帽只增加 $O_\delta(H^{-3})$。平方和的改变量为 $O_\delta(H^{-1/2})$，由 $\|F\|_{E_I}\ll_\delta\sqrt H$ 及 Cauchy 得到。用 INTEGER (4)、(11) 与 (12)，得到
$$
     E_I(F^\dagger)
       =\frac{\log(a/h)+\mathcal C}a
                 +O(\delta\log^2(1/\delta))+o_\delta(1).
$$
对任意 $\delta$ 固定后，帽为 $O(1+\log(1/\delta))+o_\delta(1)$，最终小于任何给定的 $M_N\to\infty$。先取 N 的上极限再令 $\delta\downarrow0$ 即得 (2)。若同时要把权放回双端公式，先把 $M_N$ 换成 $\min(M_N,H)$，仍趋于无穷。也可逐 N 选这个帽下带主项约束的平方极小元，因有限维闭有界可行且目标连续。此时在放开的二片带上 $|F(pq)|\le1+H$，故直接使用 INTEGER (12) 会给 $O(Hh)$。若要原来的 $O(h)$，在极小化时对 $P_*<p\le D$ 再限制 $|f_p|\le C_4$，$C_4$ 取固定大常数。(9) 在这些 p 处恰为 $-\!R(x_p)$，一致有界，W 不在该段改变素数系数，所以加此限制仍达到 (2)。用这组权时原来的二片误差界保持。主项与双端短模校准的其他步骤只多付对数幂。

直接输入为 INTEGER、SECOND 和 TRACE-AUDIT。本文没有新增外部定理。
