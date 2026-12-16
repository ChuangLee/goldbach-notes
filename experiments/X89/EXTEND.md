# 用同一个真素数标记扩展正权，穿过完整多边形的最优值

2026-12-16 [B]。[推过]。输入为 [POLYGON](POLYGON.md) 的最优核和整数校准、[ENERGY](ENERGY.md) 的初等加法能量、普通 BV。SQUARE 的小因子费用和统一尾沿用。额外的校准只需 Poisson、约数界和正交。真素数侧无需引用超过平方根的大余类定理。

## 1　结果

用 [POLYGON §1](POLYGON.md) 的偶中心、真实内窗和平方自由计数。下文写 $\langle U\rangle$ 为该归一化下对 $U(x,y)$ 在所有平方自由地址的和，$[F,G]=\langle F(x)G(y)\rangle$。固定
$$
 \begin{gathered}
  a=.25,\quad z=.271,\quad \rho=.112,\quad
  \ell=.228,\quad v=.227,\quad a_0=.116,\quad e_0=.11,\\
  A(x)=\sum_{\substack{p\mid x\\N^a<p\le N^z\\p\ {\rm prime}}}1,\qquad
  m=\log(z/a).
 \end{gathered}
$$
本篇 $A$ 表标记计数。令 $T_w$ 表示核 $(1-s/w)_+$ 的 $M$ 权，以光滑核逼近，截点严格小于 w，轴值始终为一。先固定所有光滑核，再令 N 增大。$F$ 是 [POLYGON §3](POLYGON.md) 中逼近 $F_*$ 的有限核，令
$$
     R(x)=A(x)T_\rho(x),\qquad
     U(x,y)=U_F(x,y)-e_0 R(x) T_\ell(y),\qquad
     D_K=\left\langle1_{2\le\Omega(x),\Omega(y)\le K} U^2\right\rangle .
$$
有固定选择使**每个充分大的偶数**和**全部** $K\ge2$ 满足
$$
      \boxed{\qquad g_N\ge D_K-7.943 .\qquad}                         \tag{X1}
$$
全表可取 $K=\infty$。截断掉的非负量同 SQUARE (S11)，至多 $O(H/L+(C\log^4(K+2)/K)^K)$。$F_*$ 的原最优值为 $7.976304949677\ldots$。严格降低的是扣除常数。$D_K$ 也随权改变，(X1) 仍需实际 $D_K$ 超过 7.943 才能推出逐中心正下界。

## 2　取极限的约定与真实校准

本文的 $\doteq$ 表示对差先取 $N\to\infty$ 沿所有偶数的绝对值上极限，再令一组固定的光滑核逼近目标，结果为零。$\dot\le$ 用差的正部。各处只用有限个同时成立的比较。单端 $T_w$ 的导数密度取 SQUARE §2 的光滑卷积逼近 $1_{[0,w]}/w$，联合 F 按 POLYGON §3 逼近。所有极限均按 $L^2$ 导数范数，平移的误差对每个标记一致有界。

两侧使用下列计数规则。若一项在 x 上标记一枚指定区间的真素数 p，在剩余 $j=x/p$ 上作两个短 $M$ 权，y 上同样作两个，先用 ENERGY (E2) 检查 x 的两个截点和 $\alpha$、y 的截点和 $\beta$。标记上限为 $u=z$。通过时，各端两权的贡献分别为两导数内积，外乘
$$
           \int_a^z \frac{dt}{t},\qquad t=\log p/L .
$$
带标记长度 t 的函数留在此积分内部。若 y 是真素数，只需 $z+\alpha<1/2$，以普通 BV 校准。若 x 上另有独立一枚标记 $p'\ne p$ 且仍大于 x 上两个 $M$ 核各自的截点，就把 $p'$ 并入 d，增加 $\alpha$ 为 $z+\alpha$，主项多乘一个 m。

具体理由如下。

* 先删去 $p\mid N$，再在非平方自由项上只须处理 $p^2\mid x$ 的误差，均用 $N^{-a+o(1)}$ 的行数比例。对 $p\nmid j$ 有
$$
     M_f(pj)=M_f(j)-M_{f(\,\cdot+t)}(j).
$$
  $M_{f(\cdot+t)}$ 的系数依赖 t 时，先把 t 切成 $L^{C_1}$ 个小段作冻结。固定光滑核的 Lipschitz 误差乘固定除数矩仍可任意小。每段应用 ENERGY，因仍有固定幂余量。极限积分用素数定理。第二枚标记在平方 $A^2=A+A(A-1)$ 中按有序计算。合并 $p'$ 后，$p'=p$ 的伪重复乘积为 $p^2d$，真实表和主项都按 $N^{-a+o(1)}$ 忽略。真实对角项另按 A 处理。
* 像 SQUARE §§3、6 那样，先保留两侧都无 $\le L^{B_0}$ 小素因子的行，局部容斥用 $\lceil H\rceil$ 阶；额外因子模长 $N^{o(1)}$。因 $A\le3$，原高阶尾与去小素因子的估计完全适用。即使在 j 上先用了换元，以上恒等式右边整体正是原有光滑权，中间出现的 $M$ 权在 j 上也满足同一小因子差分上界，标记 p 自身大于筛限。故 CRT 主项的 Mellin 提取与 SQUARE (S4) 相同。标记处 p 的局部要求为 $p\mid x$，因 $p\nmid N$ 自动 $p\nmid y$。以 $1/p$ 提出后，余下局部乘积在共同积分前相对改动 $O(1/p)$。第二枚不同标记同理。y 真素数时因 $1/(p-1)=1/p+O(p^{-2})$ 同样成立。
* 对任意两个固定有限核，平方和交叉的误差可由两端的极化得到。逼近到极限核时，形如 $\int_0^\rho\int_0^\ell F(s+t,r)\,dr\,ds$ 的平均对 F 的 $L^2$ 范数连续，常数与 t 无关。故可按上述 $\doteq$ 使用下表。真素数侧只作下界的 $R^2$ 不作双标记的 BV 展开。

| 数值 | $u$ | $\alpha$ | $\beta$ | 依据 |
|---|---:|---:|---:|---|
| $\langle U_F R(x)T_\ell(y)\rangle$ | .271 | $5/19+.112$ | $5/19+.228$ | E1 |
| $[A T_\rho^2,T_\ell^2]$ | .271 | .224 | .456 | E1 |
| $[A(A-1) T_\rho^2,T_\ell^2]$ | .271 | .495 | .456 | E1 |
| $[A (T_a-a_0 T_{a_0}/a)^2,T_v^2]$ | .271 | .500 | .454 | E1 |
| $[A T_\rho^2,T_v^2]$ 及以上二者的交叉 | .271 | $\le.500$ | .454 | E1 |
| $[A T_{a_0}T_\rho,P]$ | .271 | .228 | | BV |
| $[A T_\rho^2,P]$ | .271 | .224 | | BV |

上述 $a_0T_{a_0}/a$ 采用同一高度归一，即核为 $4(a_0-s)_+$。$U_F$ 在另一端为素数时合并所得轴权记作 $X_0(x)$。它是 $M$ 权，核的负导数为行边际 $r_F$，支撑严格短于 a，趋向 $T_a$。故第四行把 $T_a$ 换为 $X_0$ 也适用。

## 3　把未知的真素数项放到另一个平方下

令
$$
          Z=X_0-\frac{a_0}a T_{a_0},\qquad V=T_v^2,\qquad c_v=1/v .
$$
Z 的极限负导数为 $4\cdot 1_{[a_0,a]}$，与 $T_\rho$ 的负导数不相交。标记 p 的指数大于上述各核，故标记对这些核自身没有作用。上表给
$$
 \begin{split}
 [A Z T_\rho,V]&\doteq0,\qquad [A Z^2,V]\doteq 16m(a-a_0)c_v,\\
 [A T_\rho^2,V]&\doteq m c_v/\rho,\qquad
 [A T_\rho^2,P]\doteq m/\rho,\qquad
 [A (a_0/a)T_{a_0} T_\rho,P]\doteq 4m .
 \end{split}                                                         \tag{X2}
$$
在 y 为素数时 $V(y)=1$。把 $P-V/c_v$ 除以 $\sqrt V$，在零分母处取零。于是**逐地址**
$$
        \frac{(P-V/c_v)^2}{V}=(1-2/c_v)P+V/c_v^2 .
$$
用 Cauchy 及 (X2)，得到
$$
 \begin{aligned}
 |[X_0 R,P]-4m|
     &\ \dot\le\
       \Big([A Z^2,V]\,[A T_\rho^2,(1-2/c_v)P+V/c_v^2]\Big)^{1/2}\\
     &\ \doteq\ 4m\sqrt{(a-a_0)(c_v-1)/\rho}=m E,\qquad E<8.1 .
 \end{aligned}                                                       \tag{X3}
$$
这里同时用到两种正交。短端的一段斜率完全抽走了参考内积。另一端从真素数指示中减去同一平方的投影，第二矩中的 $c_v$ 换成 $c_v-1$。所控真素数项的展开模数可到 $N^{.633}$。

## 4　比较有利项和误差

写 $J=2C-1/(ab)<.777$，C、b 和 u 取自 POLYGON §2。令
$$
      G=\langle U_F R(x) T_\ell(y)\rangle.
$$
在 $x=pj$ 上除数权取无 p 的组合减去有 p 的组合。故
$$
  G \doteq \int_a^z\frac{dt}{t}\frac1{\rho\ell}
       \int_0^\rho\int_0^\ell
                   \big(F_*(s,r)-F_*(s+t,r)\big)\,dr\,ds .
$$
首项恒为 $2C$。次项在 $s+t>b$ 时为零，在 $a<s+t<b$ 时等于 $C+u(s+t)$，介于 0 与 J 之间，因 $\ell<a$。所以
$$
        G-4m\ \dot\ge\ m\big(2C-4-J(b-a)/\rho\big)=m B_1,\qquad B_1>11.87 .
$$
平方项由表中第二、三行给出，真素数侧只保留同一标记的对角项，得到
$$
  [R^2,T_\ell^2]-[R^2,P]\ \dot\le\
     \frac{m(1+m)}{\rho\ell}-\frac m\rho=m B_2,\qquad B_2<33.5 .
$$
这里用 $A^2\ge A$，没有拿 BV 去校准长模数。

在双素数上 $U=1$，在 x 为素数时 $R(x)=0$。因此容斥及 (X3) 给
$$
 \begin{split}
 g_N&=D_\infty-\langle U^2\rangle
                     +\langle(P(x)+P(y))U^2\rangle\\
 &\ \dot\ge\ D_\infty-\mathcal C(F_*)
       +m\left(2e_0(B_1-E)-e_0^2 B_2\right).
 \end{split}
$$
$m>.0805$ 且 $\mathcal C(F_*)<7.976305$。保守取 $B_1=11.87,E=8.10,B_2=33.5$ 得扣除量小于 7.94217。剩余固定余量允许先取一组光滑核，再取充分大的 N，得到 (X1)。最后直接用 $D_K\le D_\infty$。

本篇的有效不等式仍可由单端短标记、另一端完整形状及非负性推出，因为 (E1) 总有 $\beta<1/2$。因此 [COVARIANCE](../X78/COVARIANCE.md) 的合成测度可以保持这些输入并令 $g=0$。下一步要让同一真实地址两边都越过短标记。
