# 半长代价的审查和精确极小值

[B] 2026-12-16。以读到的 X80 [TRACE](TRACE.md) 为题面。本文前半不使用表示论。[证过] §§1–4。更长截点的积分方程另见 [RANK2](RANK2.md)。

## 1　审查

未见推翻 TRACE 主结论的错误。须分开两个端点。

* §2 的 $\phi_J$ 在右端向右作零延拓，域为非负轴。若向左也作零延拓且要求全轴绝对连续，则 $\phi_J(0)=0$，$L_a$ 将不属于生成项。标记的权和核取联合可测。$L_a$ 的参数为非负截点。
* §5 的固定光滑 J 及单个对数上界要求 $\theta>1/2$。若 $\theta=1/2$，J 不存在，最小平方代价为对数平方，见 §2。若只要求远离边界的二片零迹，还需明确保留一片零迹，否则 §5 推不出 $Z(P)=1$。

逐项核对如下。

1. 有限置换中，给定**指定**循环以后余点均匀。对每一个标记子集逐项应用，因此得到 $H_j\perp V_{j-1}$。$H_0$ 对应空集，约定 $V_{-1}=0$。若额外只准 $P\otimes V_s$，并入整条带后投影仍能由窄空间表示，因为整条带上的目标投影本身就是 $P\otimes\Pi_{V_s}P$，其与原来矩形的交叠投影已在原空间。
2. 指数核乘积非负，卷积给出的 Laplace 变换与 $\int_0^T f'g'$ 一致。固定 $T$ 时按 $x=e^{-u}$ 换元，正整数幂的张成稠密。等距延拓时取 $L^2$ 收敛子列的几乎处处极限即可与逐点有限子集和识别。标记 q 枚耗去长度 s 后余长 $1-s>0$。余核对 $0<v<a-s$ 的导数是 $-\sum_{B\subseteq J}(-1)^{|B|}$，q 正时消失。对两端矩形，导数坐标投影后各自支撑于该矩形，同一矩形的任意导数坐标函数反过来都在允许空间内。故面积公式不受额外方向影响。
3. 将 u 插入 Z 的未标记片时，补偿项抵消 $\phi(v)$，保留 $-\phi(v+u)$。这里 $1-u-s\ge a-s$ 也有 $1-u-s\ge a-u$，第一式用 $u\le1-a$，第二式用 $s\le1-a$。在 $a=1/2$ 同时成立。若 u 被标记，余长分析等于 §2 的计算。二片互补片 $1-u>a$ 不会入选。上述论证对 $0<u<a$ 的全部内支撑都成立。范数的简式另用了 $u,v>a/2$。闭包时二片分量有绝对连续的参考测度，故在紧内区间上的有界权泛函连续。软误差的交叉项在 $a-h$ 截断后由 Cauchy 一致有界。
4. 两枚不同高标记 $u,v>b$ 时 $a-u<v,\ a-v<u$，余长 $1-u-v\ge\max(a-u,a-v)$。同标记与异标记的阶乘计数各一次，不再乘 2。第一项与第二项交叉内积中固定 u 后的导数内积为 $-(a-u)$，负号正确。把 a 改为 $1/2-h$ 后 $v>a$ 的二片首项变为常量 1，仍在放开的带内。
5. 与 $P-L_\theta$ 作内积能恢复每侧的低层迹。将两端同时向正交补分解可得更强的精确式。

## 2　最小双端代价等于两个单端代价的函数

令 $a=1/2$，$E_h$ 包含 P 和二片中较小片 $v\le a-h$ 的部分，$0<h<1/4$。写
$$
  D_{\theta,h}=\min_{\substack{S\in\mathcal U_\theta\\S|_{E_h}=P}}
                   \|S-P\|^2,\qquad
           d=D_{\theta,h},\quad d_0=D_{a,h}.
$$
$1/2\le\theta<1$。通过 TRACE (7) 可见集合非空。迹约束对应闭仿射空间，故有唯一最小元 S。$S(P)=1$ 给 $d=\|S\|^2-1$。记 $V=\{u\in\mathcal U_\theta:u|_{E_h}=0\}$，则 $S,P\perp V$。

对 TRACE §5 的
$$
    F=P\otimes P-P\otimes Z-Z'\otimes P+W,\quad
    Z,Z'\in\mathcal U_a,\quad W\in \mathcal U_\theta\widehat\otimes\mathcal U_\theta
$$
要求任一端在 $E_h$ 时 F 为零。**精确极小值**是
$$
              \boxed{\ \min\|F\|^2=d(2d_0-d).\ }                 \tag{A}
$$
证明如下。TRACE §5 先给 $Z,Z'$ 的低层迹均为 P。置 $z=Z-S,\ z'=Z'-S$，都在 V 内。把 W 限到第一端 $E_h$ 上，恰为 $P\otimes Z$，反向恰为 $Z'\otimes P$。所以
$$
 W=S\otimes S+S\otimes z+z'\otimes S+R,
                   \qquad R\in V\widehat\otimes V .
$$
这里限制在 S 所在的闭空间上是有界算子，零迹张量空间等式可取另一端正交基逐系数证明。代入得到四项正交和
$$
 F=(P-S)\otimes(P-S)-(P-S)\otimes z-z'\otimes(P-S)+R.
$$
又 $\|z\|^2=\|Z\|^2-\|S\|^2\ge d_0-d$。取 $R=0$，两侧 Z 都取 $\mathcal U_a$ 的极小元即可达界。

在 $\theta=a$ 时精确值为 $d_0^2$，主项 $4\log^2(1/h)$。在 $\theta>a$ 固定时，$d$ 随 h 下降单调增，且 $\theta^{-1}-1\le d\le(2\theta-1)^{-1}-1$。下界由 $\langle S,L_\theta\rangle=1$ 和 Cauchy。上界用在 $[0,1-\theta]$ 恒为 1、到 $\theta$ 线性降为零的函数作 D 差分。任取极小元弱收敛子列，其极限满足全体二片零迹，所以 $d\to D_{\theta,0}$。因而 (A) 的主项是 $4D_{\theta,0}\log(1/h)$。本节只涉及 $\nu\otimes\nu$ 的平方代价，未另外施加真实整数校准要求。

## 3　半长单端的完整核

此节保留 $a=1/2$。对任意内支撑于 $(0,a)$ 的有界 f，仍以 TRACE 的公式定义 $B_f$。§1 的检查给
$$
 \langle B_f,Z\rangle=\int f(u)(Z_2(u)-Z(P))\frac{du}u .
$$
现在容许 $0<u,v<a$，计算二片值需要保留
$$
  (B_f)_2(v)-B_f(P)= f(v)(a-v)+\int f(u)(a-u-v)_+\frac{du}u,
       \qquad B_f(P)=-\int f(u)(a-u)\frac{du}u .
$$
定义
$$
 C_f=B_f-\frac{B_f(P)}a L_a .
$$
这是投到 $L_a^\perp$ 上的向量。由 $(L_a)_2(v)=v$ 可得
$$
 \begin{split}
 \langle C_f,Z\rangle&=\int f(u)\big(Z_2(u)-(u/a)Z(P)\big)\frac{du}u,\\
 \|C_f\|^2
    &=\int f(u)^2(a-u)\frac{du}u
         -\iint f(u)f(v)\frac{\min(uv,(a-u)(a-v))}a
                                  \frac{du}u\frac{dv}v .
 \end{split}                                                       \tag{B}
$$

置 $x=u/a,\ \epsilon=h/a,\ d\rho(x)=dx/[x(1-x)]$，$y(x)=(1-x)f(ax)$。在 $L^2(\rho)$ 上定义对称积分核
$$
   K(x,z)=\min(xz,(1-x)(1-z))
         =\min(x,1-z)-x(1-z).
$$
以 $K_\epsilon$ 表示截到 $I_\epsilon=(0,1-\epsilon)$ 的积分算子。用 $p(x)=x(1-x)$，直接积分有 $Kp=p/2$。Schur 判别给 $\|K_\epsilon\|\le1/2$。于是 (B) 右下式为 $a\langle y,(1-K_\epsilon)y\rangle_\rho$，对所有支撑在 $I_\epsilon$ 的 y 等距到等价范数下的闭子空间。令 $S=L_a/a+U$，$U\perp L_a$。S 满足二片迹约束恰当且仅当
$$
                   \langle C_f,U\rangle=-\langle y,x\rangle_\rho
$$
对 $I_\epsilon$ 的全部紧内测试成立。取 Riesz 极小元即得
$$
        \boxed{\ d_0+1=\frac1a\left(1+
                \langle x,(1-K_\epsilon)^{-1}x\rangle_{\rho,I_\epsilon}
                                       \right).\ }                   \tag{C}
$$
这里乘子 x 在截断空间可平方积。条件约束以有界紧内 f 给出，稠密性和 (B) 的下界保证了极小元的存在与闭包限制相容。

## 4　常数项

在全区间上令
$$
 C=\sum_{m\ge1}\frac{(2m+1)\lambda_m}{m(m+1)(1-\lambda_m)},
                  \qquad \lambda_m=\frac{(-1)^{m+1}}{m(m+1)} .
$$
有
$$
      d_0=2\log(1/(2h))+2C-1+O(h),\qquad
      \min_{\theta=1/2}\|F\|^2=\big(2\log(1/(2h))+2C-1\big)^2+o(1).
                                                                    \tag{D}
$$
第二式的最小化仅对固定 $\theta=1/2$ 的 F 取。

先解释积分的端点。展开 (C) 的 Neumann 级数。零次项为 $\log(1/\epsilon)-1+\epsilon$。正次项都是非负核积分，放开截断得到
$$
                      C_*=\sum_{j\ge1}\langle x,K^j x\rangle_\rho .
$$
虽然 x 本身在全区间上不可平方积，$Kx=-x\log x$ 可平方积，且一次项有限。令 $v=(1-K)^{-1}Kx$，则 $v=Kx+Kv$。Cauchy 与
$$
    \|K(x,\cdot)\|_{L^2(\rho)}
           \ll p(x)\sqrt{1+|\log p(x)|}
$$
给出 $v(x)\ll x(1+|\log x|)$ 于零附近。此核范数直接在 $z=1-x$ 处切开两段积分即可。于是 $\int_0^1 v(z)dz/z<\infty$。用 $K(x,z)\le(1-x)(1-z)$ 反代，得 $v(x)\ll1-x$ 于 1 附近。正次项中截断损失的路径至少有一个端点或一个内点落在 $[1-\epsilon,1)$。按该位置分开求和，损失总量至多
$$
              \int_{1-\epsilon}^1 (2xv(x)+v(x)^2)\,d\rho(x)
                    =O(\epsilon).
$$

最后把 $C_*$ 算成上述级数。令 $L_m$ 为移到 $[0,1]$ 的 Legendre 多项式，$L_m(1)=1$，$e_m=pL_m'$，$m\ge1$。由 $(pL_m')'=-m(m+1)L_m$ 和常规正交式，$e_m$ 在 $L^2(\rho)$ 正交，
$$
       \|e_m\|^2=\frac{m(m+1)}{2m+1},
       \qquad \langle x,e_m\rangle_\rho=\int_0^1 xL_m'(x)dx=1.
$$
它们完备，由 $L_m'$ 张成多项式及 $p\,dx$ 下多项式稠密即得。$K(x,z)$ 是零边界负二阶导的 Green 核在 z 端作反射。于是
$$
       -(Ke_m)''(x)=L_m'(1-x)=(-1)^{m+1}L_m'(x),
       \qquad Ke_m=\lambda_m e_m .
$$
为解释一次项的谱展开，可先令 $x_\epsilon=x1_{I_\epsilon}$，再令 $\epsilon\downarrow0$。由分部积分和 $|L_m|\le1$，有 $|\langle x_\epsilon,e_m\rangle_\rho|\le2$，故谱级数由 $O(m^{-3})$ 支配。核表达式由非负性单调收敛。因而
$$
       C_*=\sum_m\frac{\lambda_m}{1-\lambda_m}
                         \frac{|\langle x,e_m\rangle_\rho|^2}{\|e_m\|^2}
             =C.
$$
代入 (C) 得 (D)。常数的有理数区间及离散小例见 [trace_check.py](trace_check.py) 和 [trace_check.json](trace_check.json)。
