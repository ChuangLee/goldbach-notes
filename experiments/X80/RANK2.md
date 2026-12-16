# 超过半长的最小单端代价，二片迹的积分方程

[B] 2026-12-16。[推过]。以下给 [TRACE-AUDIT](TRACE-AUDIT.md) (A) 的 $D_{\theta,h}$ 一个完整的连续计算式，特别能单独算 $D_{\theta,0}$。空间定义同 [TRACE](TRACE.md)。这里用平衡二片在置换上的两个不同拆法得到一个图上的二次型，再逐项转到连续形状。

## 1　结论

置 $a=1/2,\ 1/2<\theta<1,\ b=1-\theta$。所有二片都以小片 $t\in(0,a)$ 参数化，$d\nu_2=dt/[t(1-t)]$。对 $g\in L^2((0,a),t\,dt)$ 写
$$
\begin{split}
   U_s(t)&=1_{s<t}-1_{s>1-t},\qquad m(t)=\min(t,b),\\
   W_b(t,u)&=\min(t,(u-b)_+)+\min(t,1-u-b)
                                      \qquad (0<t<u<a).
\end{split}
$$
对换 t、u 对称延拓 W。定义
$$
\begin{split}
 Q_\theta(g)
     =&\int_0^\theta\left(\int_0^a U_s(t)g(t)dt\right)^2ds
                    -\frac1\theta\left(\int_0^a m(t)g(t)dt\right)^2\\
       &+\int_{0<t<u<a}W_b(t,u)\big(g(t)-g(u)\big)^2dt\,du .
\end{split}                                                       \tag{1}
$$
则
$$
 \boxed{\ D_{\theta,h}+1=
     \frac1\theta+\frac1{\theta^2}
       \sup_{\substack{g\ne0\\g|_{(a-h,a)}=0}}
          \frac{\left(\int_0^a m(t)g(t)dt\right)^2}{Q_\theta(g)}.\ }    \tag{2}
$$
$0\le h<a$。对固定 $\theta>1/2$，$Q_\theta(g)\asymp_\theta\int_0^a t g(t)^2dt$，故 (2) 用有界可逆的一维算子。并有
$$
              D_{\theta,h}=D_{\theta,0}+O_\theta(h).
$$
代回 TRACE-AUDIT (A)、(D)，双端极小平方代价为
$$
 D_{\theta,0}
  \big(4\log(1/(2h))+4\mathcal C-2-D_{\theta,0}\big)+o_\theta(1).
                                                                    \tag{3}
$$
单端空间是所有允许的半长标记及其闭包，计算的仍是参考测度 $\nu$ 上的范数。

## 2　置换上的二点拆法

记 $p>q\ge0,\ c>d\ge0$ 为整数，$p+q+c+d+2=n$。对一组循环 I，记其总长为 $l_I$，$H_j(I)$ 用 TRACE §1 的钩形多项式系数，只在非空 I 上取。定义
$$
 E_{p,q;c,d}=
 \sum_{l_I=q+d+1} H_d(I)H_c(I^c)
       -\sum_{l_I=q+c+1} H_c(I)H_d(I^c).                              \tag{4}
$$
这正是 Frobenius 坐标 $(p,q\mid c,d)$ 的不可约特征标乘 $(-1)^{c+d}$。用 [Borodin–Olshanski，命题 2.15](https://storage.lpetrov.cc/courses/ART2022/Borodin-Olshanski-book.pdf#page=28) 的二阶 Giambelli 行列式和[定义 2.19、命题 2.20](https://storage.lpetrov.cc/courses/ART2022/Borodin-Olshanski-book.pdf#page=30) 的特征映射即可。的确，在对称函数中两项相乘对应将置换循环分给两组并对所有分法求和。这可直接从 (2.3) 看出，因 $z_\rho=\prod j^{a_j}a_j!$ 中每种长度的阶乘比恰是分配其循环的二项式系数。由有限群特征标正交性，各 E 在 $n$ 倍置换概率下范数平方为 n，彼此正交，也与全部钩形正交。

**所需的可见长度。** 直接有
$$
           E_{p,q;c,d}\in V_{n-p-1},\qquad
           E_{p,q;c,d}\perp V_{n-p-2}.                               \tag{5}
$$
第一式只需把 (4) 的余侧钩形展开，选中长度上界为 $q+d+1+c$ 或 $q+c+1+d$。为证第二式，固定若干指定循环，总长至多 $q+c+d$，其余循环随机。在第一项里，把已指定循环分为 A、B 两组，分别落在 $I,I^c$，总长 x、y。余下点分配给 I 的长度若为 $q+d+1-x$，可行时，枚举这组余点并要求它在随机置换下不变，合计权恰为 1。两组余点在各自集合上独立均匀。

记 $D_j(A)=[z^j]\prod_{i\in A}(1-z^{l_i})$，允许 A 为空。若第一项两组余点都非空，由 TRACE §1 的平均式，所得期望恰为 $D_d(A)D_c(B)$。若第一组余点为空或分配不可行于 $x\ge q+d+1$，则 $y<c$，第二组仍有余点且其平均为零。右式也为零。若 $y\ge p+c+1$，则 $x<d$，同理。因而在所有情形下都可用同一乘积。第二项交换 c、d，得到 $D_c(A)D_d(B)$。按所有分配求和，交换 A、B 恰好抵消。此证也涵盖 $d=0$。

## 3　把正交和长度一并转到连续形状

令
$$
 \mathcal R=\{p>q>0,\ c>d>0,\ p+q+c+d=1\},\qquad d\gamma=dq\,dc\,dd .
$$
此后连续变量 p 由其余三者决定。对 $\Phi\in C_c^\infty(\mathcal R)$，在域外取零。有限点上形成
$$
  \mathcal T_n\Phi=n^{-2}
      \sum_{\substack{p>q\ge0,\ c>d\ge0\\p+q+c+d+2=n}}
                  \Phi(q/n,c/n,d/n)\ E_{p,q;c,d}.                    \tag{6}
$$
其中求和变量是整数，$\Phi$ 的第一个隐含坐标按 $1-(q+c+d)/n$ 求取，与 $p/n$ 相差 $2/n$。由 §2，$\|\mathcal T_n\Phi\|^2\to\int|\Phi|^2d\gamma$。

在连续形状上，对非空 I 置
$$
 h_v(I)=\sum_{J\subseteq I}(-1)^{|J|}1_{t_J\le v},\qquad t_J=\sum_{j\in J}t_j.
$$
连续极限为
$$
 \mathcal T\Phi(t)
   =\sum_{\varnothing\ne I\subsetneq[k]}\iint
    \left[\Phi(s-d,c,d)h_d(I)h_c(I^c)
          -\Phi(s-c,c,d)h_c(I)h_d(I^c)\right]dc\,dd,\qquad s=t_I .      \tag{7}
$$
对有限格上 $s=l_I/n$，(6) 正是该积分换成 $1/n$ 网格求和，再把 $\Phi$ 的第一个显式参数各减 $1/n$。下面细证此处范数收敛，防止有质量逃向越来越多的小片。

将第一项两个 h 展开，内核在 $x=t_J,\ y=t_{J'}$ 上为
$$
             \Psi_s(x,y)=\int_{d\ge x,\,c\ge y}\Phi(s-d,c,d)dc\,dd .
$$
第二项同样处理。有限格的对应核在格点上恰为光滑函数
$$
       \frac1{n^2}\sum_{i,j\ge0}
        \Phi\big(s-x-(i+1)/n,\,y+j/n,\,x+i/n\big).
$$
两式都可在 $[-1,2]^2$ 上乘光滑截止，令其在 $[0,1]^2$ 上恒一。有限格核任意固定阶的导数一致有界，因为仅 $O(n^2)$ 项有贡献。固定阶的导数也一致收敛到连续核。对该二元函数作 Fourier 反演，J 和 $J'$ 的两次子集差分给出两组正弦因子。再对 I 求和，可将绝对值界为
$$
 C_A \int_{\mathbb R^2}(1+|\xi|+|\zeta|)^{-A}
      \prod_{i=1}^k\min(4,(1+|\xi|+|\zeta|)t_i)d\xi\,d\zeta          \tag{8}
$$
对任意固定大 A 成立。每枚片在两个变量中择一，故相加后的上界是两枚正弦上界之和。

令 $M_R(t)=\prod_i\min(4,Rt_i)$，$R\ge1$。对任意固定 $B>1$，连续测度和 $n$ 倍置换概率同时有
$$
                     \int B^k M_R(t)^2\ll_B R^{O_B(1)} .
$$
用 $1=\sum_i t_i$ 消去一个分母，再去掉其余片总长的限制。余下的乘积求和是指数级数，因每枚片只花 $\int_0^1\min(4,Ru)^2du/u\ll1+\log R$。有限格在第 k 层权为 $n/(k!\prod_i l_i)$，去一个分母后恰好用 $\sum_{j\le n}\min(4,Rj/n)^2/j$，同样有界。故 (8) 在平方均值下可统一去掉高频和高层。有限层和有限频率下，乘积有每枚 $t_i$ 的因子，除掉参考测度分母后仍有界，Riemann 和给逐层收敛。于是 $\mathcal T$ 是从 $L^2(\mathcal R,d\gamma)$ 到 $L^2(\nu)$ 的等距映射。

钩形的连续映射记为 $\mathcal H f=\int_0^1 f(v)h_v([k])\,dv$，即对 $\int_u^1 f(v)dv$ 作 D 差分。由 TRACE (2) 它是等距映射，且与 $\mathcal T$ 正交。后者只需对光滑紧内 f 用同样的一元格点证明，再用稠密性延拓。

**支撑转移。** (7) 中 $\Phi$ 支撑于 $p>b=1-\theta$ 时，第一项有 $s+c<\theta$，第二项有 $s+d<\theta$。先把 I 的片数及各枚最小长度截住，式 (7) 的每项都是 TRACE §2 的有标记测试。确实先对 I 内的 h 差分，再积分余下截点，余侧得到一个光滑有界导数核，向右支撑满足条件。被截掉的部分由 (8) 支配，因为那里在求和 I 时已取绝对值。故该部分的像属于 $\mathcal U_\theta$。

当 $\Phi$ 支撑于 $p<b$ 时，(5) 给出与 $\mathcal U_\theta$ 的正交。为精确说明极限，先取固定标记数及远离零的标记，令未标记核对剩余子和的导数为联合光滑函数，支撑严格在 $s+v<\theta$。核由从右端反向积分取得。它的一元有限置换测试属于 $V_{\lfloor n\theta\rfloor}$，与 (6) 在充分大 n 时正交。用与 (8) 相同的一元证明传递内积，对有标记的片用其远离零这一条补回相应因子，标记数固定只多乘 $(1+k)^{O(1)}$。这样的光滑测试在生成项内稠密。给定 q 和最小标记长度下界 $\eta>0$，每行可用标记数 $\le\eta^{-q}$，由 Cauchy、阶乘计数及 TRACE (2)，测试平方范数被
$$
            \eta^{-q}\int\prod_i\frac{dt_i}{t_i}
                    \int_0^{\theta-s}|\partial_v\phi_J(v)|^2dv
$$
控制，标记权已吸收入核中。右边的测度下可用光滑紧内函数逼近导数。由此给出全部闭包的正交。$p=b$ 的截面在 $d\gamma$ 下零测，故任意场可按这两部分划开。

## 4　二片对偶和投影

给二片向量 $Y_g$，在该层取 $t(1-t)g(t)$，其他层为零。先对连续紧内 g 计算。由钩形和 (7)，两个等距映射的伴随在此向量上的值为
$$
\begin{split}
         \mathcal H^*Y_g(s)&=\int_0^a U_s(t)g(t)\,dt,\\
         \mathcal T^*Y_g(p,q;c,d)&=g(q+d)-g(\min(q+c,p+d)).
\end{split}                                                        \tag{9}
$$
确实二片时 I 只能是任一单片。第一项有 $s=q+d<1/2$，$d<s,\ c<1-s$，故两枚 h 都为 1。第二项有 $s=q+c$，两枚 h 也都为 1，长度按 $s,1-s$ 中较小者配到 g。每个换元对 s 都有单位 Jacobian。

记 $t=q+d,\ u=t+\min(p-q,c-d)$，则 $0<t<u<1/2$ 除了零测边界。固定 t、u 时，$p-q$ 分别取 $u-t$ 与 $1-u-t$，每支 $0<d<t$ 且 $p=t-d+(p-q)$。取 $(t,u,d)$ 坐标，两支的绝对 Jacobian 均为 1。限制 $p>b$ 后剩余 d 的长度和正是 $W_b(t,u)$。

若取全部空间，即令 $b=0$，则 $W_0=2t$ 于 $t<u$。于是
$$
         \|\mathcal H^*Y_g\|^2+\|\mathcal T^*Y_g\|^2
                                  =\int_0^a t(1-t)g(t)^2dt .
$$
因为钩形的 Gram 核是 $2\min(t,u)$，恰消去图二次型的交叉核，余下对角 $\int_0^a2\min(t,u)du=t(1-t)$。右边就是 $\|Y_g\|^2$。所以二片向量全在这两个正交像中，无需假设这两类函数张成所有形状。由稠密性对 $g\in L^2(t\,dt)$ 均成立。

现在投到 $\mathcal U_\theta$，钩形只留 $s<\theta$，另一个像只留 $p>b$。在钩形中再投去 $L_\theta=\Pi_{\mathcal U_\theta} P$，内积 $\langle Y_g,L_\theta\rangle=\int m(t)g(t)dt$。由此得到
$$
 \Big\|\Pi_{\mathcal U_\theta}Y_g-
                   \frac{\langle Y_g,L_\theta\rangle}{\theta}
                                      L_\theta\Big\|^2= Q_\theta(g).
$$
要求 S 在 P 处等于 1，先写 $S=L_\theta/\theta+V,\ V\perp L_\theta$。再要求它在指定二片区域为零，恰等于 $\langle V,Y_g\rangle=-\int m g/\theta$ 对相应支撑的 g 成立。最小平方范数由对偶给出 (2)。

## 5　逆算子与 h 误差

写 $\tau=\theta-1/2>0$。由 $W_b(t,u)\ge\min(t,\tau)\ge2\tau t\ge4\tau tu$ 对 $t<u$，图二次型控制 $L^2(t\,dt)$ 中到常量的距离平方。钩形项是 $s\in[0,\theta]$ 上去掉常量后的平方积分，它是有界算子的平方范数，且不消灭非零常量 g，因为 $\int_0^a U_s(t)dt=a-s$。因此 (1) 一致控制整个范数。具体地，若存在一列单位范数 g 使 (1) 趋零，则其到常量的距离趋零，可取收敛子列趋于非零常量，与钩形项矛盾。上界由 §4 的正交投影立即成立。

写 $\mathcal A_\theta$ 为 $L^2(t\,dt)$ 中 (1) 的自伴算子。可直接解
$$
\begin{split}
 D_b(t)g(t)+\int_0^a J_b(t,u)g(u)du&=m(t),\\
 D_b(t)&=t(1-t)-b\,\min(t,b),\\
 J_b(t,u)&=v+(v-b)_+-\frac{m(t)m(u)}\theta-W_b(t,u),
                           \qquad v=\min(t,u).
\end{split}                                                        \tag{10}
$$
这里 $D_b(t)=\int_0^a W_b(t,u)du$。一个面积证明是固定二片长度 $t$ 和 $1-t$，将每枚长度分别拆为一行、一列，行长在 $[0,t]$、$[0,1-t]$ 变化。行长与列长分别排序后得到 $(p,q;c,d)$。除零测并列外，固定的 t 必是 (9) 的两个入参之一。逆向用对应的原配对唯一复原未排序的两行。两种配对的绝对 Jacobian 都是 1。条件 $p>b$ 删去行长均小于 b 的小矩形，面积为 $b\min(t,b)$。这给出对角；非对角由 $\int_0^\theta U_s(t)U_s(u)ds=v+(v-b)_+$。

方程 (10) 就是 $\mathcal A_\theta g=m(t)/t$。唯一解记 $g_0$。于是 $D_{\theta,0}+1=\theta^{-1}+\theta^{-2}\int m(t)g_0(t)dt$。$h>0$ 时，把解限制为在 $(a-h,a)$ 为零，并只在 $(0,a-h)$ 要求方程成立。相当于在 (1) 的能量范数下投影 $g_0$ 到该支撑子空间。由于 $|J_b(t,u)|\ll\min(t,u)$，积分项一致有界。$D_b(t)$ 在 a 附近有正下界，故 $g_0$ 在那里有界。直接截去一段长 h 的区间只损失 $O_\theta(h)$ 的平方距离，由正交投影的最优性，上确界也至多损失同阶。这证明 (3)。

当 $\theta=1/2$ 时，(10) 的 $D_b(t)=t(1/2-t)$ 在右端趋零，统一可逆性论证到此中断。此时恰回到 TRACE-AUDIT (B) 的反射 Green 核。

## 6　来源和复演

* 实读 [Borodin–Olshanski，Representations of the Infinite Symmetric Group](https://storage.lpetrov.cc/courses/ART2022/Borodin-Olshanski-book.pdf#page=28) 第 28 页命题 2.15，第 30 页定义 2.19、命题 2.20 和式 (2.3)，另核对第 16 页有限群特征标正交性。只用这些有限表示论公式。长度正交 (5)、极限转移及积分算子另证。
* [trace_check.py](trace_check.py) 将有限置换在低层的正交投影直接从短标记的计数矩阵求出，再与 (4) 截断到允许的第一行长度后的投影逐项比较，检验包括等长二片。另以数值积分展示 (10) 的离散化。运行 `python3 -B trace_check.py --verify` 读 [trace_check.json](trace_check.json)。有限核对只作检错，连续极限由 §3 独立证明。
