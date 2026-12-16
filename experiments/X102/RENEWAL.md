# 首次越过指定长度，消去 133 阶非空扭曲标记

[B] [证过] 连续形状上的构造与有理数证书。接 [TWOSCALE](TWOSCALE.md) 的 (1)–(5)、§3 和 §5。本篇不需要 §4 的三角配平。

## 1　结论

用 TWOSCALE 的 $U_\theta,V_d,\nu,\lambda,P$。第一族看所选片，第二族附上全部未选余项的 Möbius 符号。固定
$$
 \theta=\tfrac23,\quad D=1-\theta=\tfrac13,\quad d=\tfrac1{15},
 \quad a=\tfrac1{2000},\quad u=\tfrac1{20},\quad w=\tfrac1{12},
 \quad M=d+6a=\tfrac{209}{3000}.
$$
有显式有界对称 H 满足
$$
 \begin{aligned}
 H(P)&=1,\qquad \sup_{t\ne P}|H(t)|<.99999,\\
 H&=0\quad(k>152\ \text{或}\ \min t_i\le a),\\
 \int H U_\theta f\,d\nu&=\int H V_d f\,d\nu=0\qquad
                                  (\text{任意有界 Borel }f).
 \end{aligned}                                                       \tag{1}
$$
从而 TWOSCALE (4) 的 $1-zH\otimes H$ 在同一份全层表上保留两族联合读数，相对密度在 $[0,2]$，$g=1-z$ 可取 $[0,2]$ 中每个值。另一端任意给定，逐端偏差的总变差有限。非空扭曲标记在 1 至 133 片上每一阶都有正测开片，读数由非零的正负贡献抵消。这里仍是形状测度模型。

## 2　小片的卷积

沿用 TWOSCALE 的 $w_e(x)=1_{x\ge e}\rho(x/e-1)/x$。这是概率密度，尾概率 $\int_x^\infty w_e=\rho(x/e)$。写
$$
 K^\dagger f(t)=\int_{[0,\infty)} f(t+v)\,K(dv),\qquad
 \Xi(dx)=1_{a<x<u}\,dx/x .
$$
将总长为 S 的小片逐片积分，含交替符号和 $1/r!$，对应的算子恰为 $\exp_*(-\Xi)^\dagger$。

从 $t\in[0,d]$ 出发，每步独立加上密度 $w_a$ 的正增量，首次严格超过 d 时停止。记 $h(t)$ 为停止值 $<M$ 的概率。对 $t>d$ 直接取 $h(t)=1_{t<M}$。增量至少 a，最多 134 步。由第一步分解，
$$
 \big((\delta_0-w_a)^\dagger h\big)(t)=0\qquad(0\le t\le d).
$$
若停止值 $\ge M$，至少一次增量 $\ge6a$，故 $h(t)\ge1-134\rho(6)$ 于 $[0,d]$。令
$$
 G=(\delta_0-w_u)^\dagger h.
$$
有 $|G|\le1$，$G=0$ 于 $[M,\infty)$。当 $0\le t\le d$ 时，$G(t)\ge1-134\rho(6)-\log(M/u)>.665$。当 $d<t<M$ 时 $G(t)=1$。由 TWOSCALE (5) 的全长恒等式，
$$
 \exp_*(-\Xi)*(\delta_0-w_u)=\delta_0-w_a,\qquad
 \exp_*(-\Xi)^\dagger G(t)=
 \begin{cases}
 0&0\le t\le d,\\
 \rho((M-t)/a)&d<t<M.
 \end{cases}                                                       \tag{2}
$$
后一行用 $t+v>d$ 后 h 的定义即得。所有卷积在 $[0,M]$ 上仅有有限项。这就把一个要在每个选中子列上成立的条件，改为首次越过 d 时能否仍低于 M。

## 3　中片和大片

写 $Q_{e,c}$、$L_{e,c}$ 如 TWOSCALE §§2–3，特别 $L_{e,c}(s)$ 是在总长 s 对所有片数积分 $Q_{e,c}$ 所得的密度。取
$$
 W(t)=\tfrac1{256}(1-2^{k-2})Q_{1/12,1/6}(t),\qquad
 F_0(t)=Q_{u,D}(t)+W(t)-C_1(t)-C_2(t).
$$
除 P 外的分界面均可赋零。以下按开片表述。$C_1$ 和 $C_2$ 未注明处取零。

* 若恰有一枚 $y\in(u,d)$，余片 T 都 $>d$，令
$$
 C_1(t)=\alpha(y)Q_{d,D-d}(T),\qquad
 \alpha(y)=\frac{L_{u,D}(1-y)}{L_{d,D-d}(1-y)}.
$$
* 将 $(d,w)$ 十六等分为 $(l_i,b_i)$。若有一枚 $y\in(l_i,b_i)$，余片 T 都 $>b_i$，令
$$
 C_2(t)=1.99 Q_{b_i,D-b_i}(T).
$$
各 i 的支撑不交，因为 y 必为最小片。C 的两部分也与 W 支撑不交。

由 TWOSCALE (5)，$\lambda F_0$ 消去普通标记。具体地，在 $C_1,C_2$ 上固定 y 及其是否入选，余片中未选总长至少 $D-d$ 或 $D-b_i$，所以仍能使用 (5)。W 用乘数 1 和 2。

扭曲标记等价于 F 对普通 $U_d$ 正交。一旦在 $F_0$ 中选了非空列，总长 $\le d$ 迫使只选一枚 $y\in(u,d)$，因为 $2u>d$。固定 y 后余片在 $Q_{u,D}$ 项的积分是 $L_{u,D}(1-y)$，这里 $q_{u,D}(y)=1$。$C_1$ 指定的 y 必恰是这枚，积分完全相同。W 和 $C_2$ 没有这样的片。因此 $F_0$ 已经消去所有非空扭曲标记。$C_2$ 的用处是降低空集留下的质量
$$
 \begin{split}
 m_0:=\int F_0 d\nu
  =L_{u,D}(1)+\int Wd\nu
   -\int_u^d L_{u,D}(1-y)\frac{dy}y
   -1.99\sum_i\int_{l_i}^{b_i}L_{b_i,D-b_i}(1-y)\frac{dy}y.            \tag{3}
 \end{split}
$$

## 4　把空集的余量分给小片

令 $c=D-M$。在以下与 $F_0$ 不交的支撑上取 $F_1$。所有片分成非空小片列 $Y\subset(a,u)$ 和余片列 $T\subset(d,1)$，不允许中间区的片。$r=|Y|$，$S=\sum_{y\in Y}y<M$。设
$$
 F_1(Y,T)=\frac{m_0}{G(0)}\,(-1)^r G(S)
                   \frac{Q_{d,c}(T)}{L_{d,c}(1-S)}.                 \tag{4}
$$
未注明处为零。取 $F=F_0+F_1,\ H=\lambda F/F(P)$。

固定 Y 后，在普通 $U_\theta$ 中指定哪些小片被选。T 中未被选的总长至少 $1-S-\theta>c$，故 (5) 再次消去 $\lambda F_1$。对扭曲测试，非空已选列只能全是 Y 内的小片。固定 j 枚，总长为 t，先将 T 积掉，(4) 最后的比值给一。再积其余小片，余量为
$$
 \frac{m_0}{G(0)}(-1)^j\exp_*(-\Xi)^\dagger G(t),
$$
恰由 (2) 消失。$G$ 在 $S\ge M$ 为零，故无须再装入 S 的条件。若已选列为空，上式在 $j=0$ 还要减去 Y 也为空的一项，所得为 $-m_0$，抵消 (3)。这证 (1) 的两族等式。由 $1\le r\le139$，总层数不超过 $\max_r(r+\lfloor(1-ra)/d\rfloor)=152$。

每个 $1\le j\le133$ 都可取 j 枚略大于 a、总长 $t<d$ 的小片。再加零枚或一枚略大于 a 的小片，两项余下总长都在 $(1-M,1]$ 内。(4) 的两项异号，因 $G>0$ 和下节的分母界都不为零。反之，读两枚落在 $(a,u)$ 且总长在 $(d,d+\epsilon)$ 内的小片，$0<\epsilon<M-d$，此开集非空，(2) 给出严格正的余量。计入 $\lambda(-1)^{k-j}$ 后，扭曲标记对 H 的配对严格负。与真 P 联读即可区分不同 z。和 TWOSCALE §6 一样可再乘支撑 $[0,a/2]$ 以内且零点为一的光滑差分，(4) 的偏差值不变。差分宽度可另取小于 $\epsilon$。


## 5　有理数上下界

仍用 $w_0=\omega(20)\ge1/2,\ \kappa=1/10!$。以下需要比 TWOSCALE (7) 更细的 $L_{e,c}$ 下界。在 $10e\le s_1\le s\le s_2\le1$ 且 $e<c\le s_1$ 时，记
$$
 x=s_1/e,\quad y=s_2/e,\quad h=c/e,\qquad
 B(e,c,s_1,s_2)=
 \frac{1-2\left(\kappa+\rho(x-1)/x+
                   \max(3.2,.36(y-h)+.60)\rho(h)\right)}e .
$$
则
$$
 B(e,c,s_1,s_2)\le\frac{L_{e,c}(s)}{w_0}\le\frac{1+2\kappa}e.         \tag{5}
$$
**证明。** 缩放到单位 e，截去的卷积项中指定一枚长至少 h 的片，其前后两串都放开。在 $v=s/e$ 处得到
$$
 \omega(v)-eL_{e,c}(s)\le w_1(v)+
   \int_h^v w_1(t)\{2\omega(v-t)+(\omega*\omega)(v-t)\}\,dt.
$$
花括号在自变量 $r\le4$ 时至多 $3.2$。若 $r<2$ 只用第一项，$2\le r\le4$ 用 $\omega(r)\le.6$，卷积截面长度至多 2。若 $r\ge4$，在一枚 $\le2$ 的两段上用 $.6\int_1^2 dt/t$ 各一次，中间用 $.36(r-4)$，加 $1.2$ 合计小于 $.36r+.60$。最后用 $\int_h^\infty w_1=\rho(h)$ 和 $|\omega(v)-w_0|\le\kappa$ 即得。

[TWOSCALE](TWOSCALE.md) §5 已证 $E_u=E(u,D)<.00022,\ 1-q_{u,D}(1)<.000031,\ W(P)>.000082$，非素层 $-511/256\le W\le0$，$-24/256\le\int Wd\nu\le0$。由 (5)，
$$
 \alpha(y)\le\frac{1+2\kappa}{uB(d,D-d,1-d,1-u)}<1.4.
$$
所以在任一非素层，$F_0\le1$，且支撑内
$$
 F_0\ge1-E_u-\max(511/256,1.4,1.99)>-1 .
$$
式 (3) 上界用
$$
 \frac{m_0}{w_0}\le \frac{1-(1-E_u)(1-2\kappa)\log(d/u)}u
       -1.99\sum_i B(b_i,D-b_i,1-b_i,1-l_i)\log(b_i/l_i)<9.25 .
$$
为给下界，(3) 最后一项全部按 $(1+2\kappa)/d$ 计费，前面一项按 $(1+2\kappa)/u$，得到
$$
 \frac{m_0}{w_0}\ge \frac{1-E_u}u-\frac{48}{256}
             -\frac{1+2\kappa}{u}\log(d/u)
             -1.99\frac{1+2\kappa}d\log(w/d)>7.
$$
而 $B(d,c,1-M,1)>14.24$，故 $|F_1|\le9.25/(.665\cdot14.24)<.977$。最后 $F(P)>1.000051$，足证 (1)。

[renewal.py](renewal.py) 用 [twoscale.py](twoscale.py) 中的 Dickman 函数整数上界，对数用 $2\operatorname{arctanh}((x-1)/(x+1))$ 前十二项和几何尾界，其余仅有理数。复演 `python3 -B twoscale.py --verify` 后运行 `python3 -B renewal.py --verify` 核对 [renewal.json](renewal.json)。十六段只用于 (3) 中明确定义的 $C_2$，分母和绝对值均在完整连续区间上得到控制。
