草稿，待独立审稿

# T21 · 全体整数的极限零点与 $u=2$

本页本工程的推导一律 [猜想]（按章程待独立审稿）；末尾单列 [数值证据]。整数从 1 起算。
下文的“最近”指到原点，和反射实验的点到线段距离分别计算。

## 一条可求值的极限曲线

设 $L=\log x,\ z=x^{1/u}$。记
$$
 G(y)=\prod_p(1+(y-1)/p)(1-1/p)^{y-1},\qquad
 I_y(t)=t_+^{y-1}/\Gamma(y),\quad f(t)=\mathbf1_{t\ge1}/t .
$$
$I_y$ 在 $\Re y>0$ 是通常的函数。任取整数 $k$ 使 $\Re(y+k)>0$，其余点按分布导数
$I_y=\partial_t^k I_{y+k}$ 定义。对紧支光滑试验函数分部积分即见与 $k$ 的选择无关，
并且关于 $y$ 整。令 $g_j=f^{*j}$（加法卷积），定义
$$
 B_y(u)=\frac{u^{y-1}}{\Gamma(y)}
   +\sum_{1\le j<u}\frac{(1-y)^j}{j!}(I_y*g_j)(u),\qquad
 {\cal M}_u(y)=G(y)B_y(u).                                      \tag{I}
$$
在整数 $u$ 取严格的 $j<u$，包括 $u=1$ 的空和。$g_j$ 在 $(j,\infty)$ 光滑，
在 $j$ 右侧为 $(t-j)^{j-1}/(j-1)!+O_j((t-j)^j)$，实际上有收敛的右侧幂级数。
这是将 $j$ 个变量写成 $1+v_i$，在单纯形 $\sum v_i=t-j$ 逐项积分 $1/(1+v_i)$ 的展开。
对 $u>j$，卷积在 $t=0$ 的分布与 $g_j(u-t)$ 的光滑部分配对，远离 0 用通常积分；
因而 (I) 是整函数。$G$ 的乘积去掉有限小因子后在紧集上一致绝对收敛，其零点正好是
$1-p$，各单重。

对每个固定 $u\ge1$，局部一致地有
$$
 \frac{\Phi_{x,z}(y)}{x(\log z)^{y-1}}\ \longrightarrow\ {\cal M}_u(y). \tag{II}
$$
在任一有界区域而其边界无极限根时，零点按重数收敛。这规定了轨迹的含义，有限 $x$ 时 $z$ 跨过素数才会变。
Alladi–Molnar 的固定 $u$ 主项在 $\Re y>0$ 与 (I) 同形；其该处余项不能直接拿到负半平面去数根。
下面从无条件工具推出所需的复紧集一致性。[Alladi–Molnar，特别是定理 4、5 和推论 1](https://arxiv.org/pdf/1803.08964)

### 证明 (II)

1. 令 $S_y(t)=\sum_{m\le t}y^{\omega(m)}$，$S_y(t)=0$ 若 $t<1$。[已知定理+出处]
   Selberg–Delange 给出任一固定 $|y|\le R$、$t\ge3$ 上一致的
   $$
   S_y(t)=t(\log t)^{y-1}G(y)/\Gamma(y)+O_R(t(\log t)^{\Re y-2}).
   \tag{1}
   $$
   Dirichlet 级数为 $D_y(s)=\zeta(s)^y G_s(y)$，其中 $G_s$ 把 $G$ 中的 $1/p$
   换成 $p^{-s}$。局部欧拉因子的二次余项在 $\Re s>1/2$ 可和。
   [Selberg，Note on a paper by L. G. Sathe](https://people.clas.ufl.edu/alladik/files/selberg-note-on-a-paper-by-sathe-1953.pdf) · [一致形式，Erdős–Nicolas 式 (1)](https://combinatorica.hu/~p_erdos/1981-34.pdf)

2. 对每个出现一次的大素因子 $p>z$，把其权由 $y$ 改为 $y+(1-y)=1$。
   展开给出 $j$ 个大素数的有序和，系数为 $(1-y)^j/j!$，被乘项为
   $S_y(x/(p_1\cdots p_j))$。允许重复和余数再被 $p_i$ 整除，仅在有 $p^2\mid n,\ p>z$
   的整数上产生差异。具体地，取整数 $k\ge\max(2,R)$。每个 $n$ 的展开绝对质量至多
   $\tau_k(n)(2+R)^u$：指定从 $n$ 的至多 $u$ 个带重数大因子中选哪些位置，可上界所有项。
   $\tau_k(p^2m)\le\tau_k(p^2)\tau_k(m)$（素数处把指数分成 $k$ 份）。
   又 $\sum_{m\le T}\tau_k(m)\le T(1+\log T)^{k-1}$，故总差
   $\ll_R x(2+R)^u(1+L)^k/z$。在固定 $u$ 下为幂次节省。
   $j=u$ 的乘积严格大于 $x$，所以整数门槛不能多算一项。

3. 在有序和的每个素数坐标上，将离散计数换成 $dt/\log t$。固定余数 $m$ 和其他坐标积 $P'$，
   积分区间是 $(z,x/(mP')]$。无条件素数定理的经典余项给单次替换误差
   $\ll (x/(mP'))e^{-c\sqrt{\log z}}$（空区间为零）。对余数用
   $\sum_{m\le x}\tau_k(m)/m\le(1+L)^k$，其余坐标的倒数和或积分均 $\le C+\log u$
   （Mertens）。每层至多 $j$ 次替换，加总 $j(1+R)^j(C+\log u)^{j-1}/j!$，
   损失至多 $O_R((2u)^{C_R})$。上一步和本步对固定 $u$ 的误差均为 $O_{u,R,A}(x/L^A)$，
   端点恰是素数时也适用。该用法也见 [Alladi–Molnar，素数和到积分的估计](https://arxiv.org/pdf/1803.08964)。

4. 设 $a=1/u,\ f_a(v)=\mathbf1_{v\ge a}/v$。在连续项中，用素数的对数除以 $L$ 作变量，
   把这些变量的和记为 $1-h$。第 $j\ge1$ 项除以 $x$ 后（未乘组合系数）正是
   $$
     \int_0^{1-ja} K_y(Lh)\, f_a^{*j}(1-h)\,dh,\qquad
     K_y(t)=e^{-t} S_y(e^t).
   $$
   $K_y$ 在 $t<0$ 为零。为处理 $\Re y\le0$，不能把 (1) 直接代至 $h=0$。
   对任一 $\psi\in C_c^\infty(\mathbb R)$，有一致界
   $$
   L^{1-y}\int K_y(Lh)\psi(h)\,dh
       =G(y)\langle I_y,\psi\rangle+O_{\psi,R}(L^{-1}).             \tag{2}
   $$
   证明如下。用 $e^h\psi(h)$ 的 Fourier 反演，记其变换为
   $\widehat\phi(\xi)=\int e^{-i\xi h}e^h\psi(h)\,dh$。左侧等于
   $$
   \frac{L^{-y}}{2\pi}\int_{\mathbb R}
      \widehat\phi(-\xi)\frac{D_y(1+(1+i\xi)/L)}{1+(1+i\xi)/L}\,d\xi .
   $$
   这是 $\int_0^\infty e^{-st}K_y(t)\,dt=D_y(1+s)/(1+s)$ 的直接积分。
   在 $|\xi|\le\sqrt L$ 上用
   $D_y(1+s)/(1+s)=s^{-y}(G(y)+O_R(|s|))$，取右半平面幂支。
   总误差 $\ll_R L^{-1}\int|\widehat\phi(-\xi)|(1+|\xi|)^{R+1}d\xi$。
   其余频率用 $|D_y|\le\zeta(1+1/L)^k\ll_R L^k$，以及 $\widehat\phi$
   由任意有限次分部积分得到的速降。剩余的主项正是 (2) 右侧，因为
   $I_y$ 的 Laplace 变换为 $s^{-y}$（先用 Gamma 积分，再对 $t$ 求分布导数）。
   这也说明了误差只用紧支上有限阶导数的上界。

5. 对 $j<u$，在 $h=0$ 附近取光滑截断，用 (2)；在其余部分 $h$ 离 0 有正距离，
   用 (1) 的一致误差 $O_{u,R}(1/L)$（已除以 $L^{\Re y-1}$）。$h=1-ja$ 的单侧边界可积。
   合并即把 $K_y(Lh)$ 换成 $L^{y-1}G(y)I_y(h)$。改变尺度
   $f_a^{*j}(v)=u g_j(uv)$，加上 $j=0$ 的 (1)，得到 (II)。
   归一化因子处处非零，${\cal M}_u(1)=1$。Rouché 在各小圆及区域边界给出按重数的零点结论。

### 当 $u$ 增大

在 $\Re y>0,\ s>0$，对 (I) 除去 $G$ 后作 Laplace 变换，绝对收敛的指数级数给
$$
 \widehat B_y(s)=s^{-y}\exp((1-y)E_1(s)),\qquad
 E_1(s)=\int_1^\infty e^{-st}\,dt/t .
$$
由 $-s\widehat B_y'(s)=(y+(1-y)e^{-s})\widehat B_y(s)$ 反演得
$uB_y'(u)=(y-1)(B_y(u)-B_y(u-1))$，撇号在此指对 $u$ 求导。
对给定 $|y|\le R$，在 $u>R+4$ 处 (I) 至少连续可微，跨过整数 $j$ 的新项为
$O_{j,R}((u-j)^{j-1+\Re y})$，一阶导数也从零起。由全纯恒等原理延拓上述微分式。
令 $D_n=\sup_{|y|\le R,\ n\le t\le n+1}|\partial_t B_y(t)|$。
对大 $n$，把差写成长度 1 的导数积分，得到
$D_n\le(R+1)\max(D_n,D_{n-1})/n$，故 $D_n\le(R+1)D_{n-1}/n$。
于是 $B_y(u)$ 在紧集上一致收敛。对 $\Re y>0$，极限等于
$\lim_{s\downarrow0}s\widehat B_y(s)=e^{\gamma(y-1)}$
（$E_1(s)=-\gamma-\log s+O(s)$；Abel 极限由有界尾和变量代换得到）。
再用恒等原理即得所有 $y$ 的同一公式。因此极限曲线在充分大的 $u$ 上，给定紧集里仅剩固定的 $1-p$；
其最近根就是 $-1$。[指数积分在零处的展开，DLMF §8.19](https://dlmf.nist.gov/8.19)

也可准许 $x,z,u$ 同时趋于无穷。以下给出所需一致性的细节，免去交换两重极限的假设。
若 $u\ge(\log L)^2$，用 Alladi–Molnar 推论 1 的一致**加性**乘积近似，再用 Mertens 即得
$\Phi/(x(\log z)^{y-1})\to G(y)e^{\gamma(y-1)}$。原文的 $p<z$ 可取
$\lfloor z\rfloor+1$ 作为上端，归一化对 $z\to\infty$ 等价。若 $u\to\infty,\ u\le(\log L)^2$，
步骤 2、3 的误差仍小于任意 $x/L^A$。在步骤 4、5 可对各层先求和，使 (2) 的误差只损失 $u^{C_R}$：

* 把 $f_a$ 在 $[2,3]$ 光滑截断，所用 $0\le v\le1$ 不受影响。其 $L^1,L^\infty$
  范数分别 $\le C+\log u,\ O(u)$，分布导数为有限测度，总变差 $O(u)$。
  对 (2) 所需的任意固定阶 $k'$，若 $j>k'+1$，把 $k'$ 次导数分配给不同因子，
  剩余一个取 $L^\infty$，其他取 $L^1$。得到卷积导数界
  $(Cu)^{k'+1}(C+\log u)^{j-k'-1}$，导数在测试区连续（尚有至少两个函数因子）。
  乘上 $(1+R)^j/j!$ 后可和，至多 $u^{C_{k',R}}$。
* 对有限个 $j\le k'+1$，在 $1-h\in[1/2,3/2]$ 没有门槛 $j/u$（取 $u>4(k'+2)$）。
  该区的任何固定阶导数为 $O_{k'}(u^{C_{k'}})$：由
  $v g_j(v)=j\int_{j-1}^{v-1}g_{j-1}(t)\,dt$（将卷积中的总变量均分给各坐标，$j\ge2$）
  和 $g_1(v)=1/v$ 逐次微分即得，再用 $f_a^{*j}(v)=u g_j(uv)$。
  现可在 $|h|<1/4$ 取固定光滑截断；对有固定有限阶导数的测试函数，(2) 的证明同样适用。
  对其余 $h\ge c>0$ 用 (1)，核的总 $L^1$ 范数由指数级数界为 $u^{C_R}$。
  合并得归一化误差 $O_R(u^{C_R}/L)$（从 $\log x$ 换到 $\log z$ 的幂也计入），此处趋零。

在 $z$ 有界、$x\to\infty$ 的另一种 $u\to\infty$ 下，(2) 式意义下的分布估计无需使用：
直接对有限个平方自由除数用 $\lfloor x/d\rfloor=x/d+O(1)$，有 $\Phi/x\to\prod_{q\le z}(1+(y-1)/q)$
（若 $z$ 变动则按同一个有限素集取子列）。

## 从 (I) 读出最近根

对 $u=1$，极限为 $G(y)/\Gamma(y)$。$0,-1,-2,\ldots$ 都是零点；
在 $1-p$ 处为二重，其余单重。有限 $x$ 时 $\Phi_{x,x}(0)=1$，设 $c_1$ 为素数幂数，
则 $c_1\sim x/\log x$（非一次幂为 $O(\sqrt x\log x)$）。在 $|y|\le 2/c_1$，高次项模
$\le 4x/c_1^2=o(1)$。在 $|y+1/c_1|=5x/c_1^3$ 与 $1+c_1y$ 比较，
Rouché 得唯一小根 $y=-1/c_1+O(x/c_1^3)$。在任意固定 $|y|=r<1,\ r>0$ 的计数也为一，故它是最近根。

对 $u>1$，$I_0=\delta_0$，故 $B_0(u)=\sum_{1\le j<u}g_j(u)/j!>0$；
在 $1<u\le2$ 恰为 $1/u$，在 $2<u\le3$ 为 $(1+\log(u-1))/u$，因为 $g_2(u)=2\log(u-1)/u$。最近根可取并列，
其模长有如下只含单变量积分及系数的公式（系数可由 (I) 在 0 展开）：
$$
 r(u)=\min\left(1,\ \bigg[\limsup_{k\to\infty}
 \left|[y^k]\,\frac{\partial_y B_y(u)}{B_y(u)}\right|^{1/k}\bigg]^{-1}\right).
$$
这是 Taylor 收敛半径公式，约定 $1/0=\infty$；每个 $B$ 的零点在其对数导数处都产生极点。
辐角由 (I) 的有限卷积在 $|y|=r(u)$ 上求零给出，$r=1$ 时还要加入固定根 $-1$。
数值上用 $g_j$ 的上述递推，因而无需枚举大整数。下述两个局部结论给出更直接的轨迹信息。

**$u\downarrow1$。** 记 $b=1-1/u$。在 $1<u\le2$，(I) 换为 $\log x$ 归一化，对 $\Re y>0$
只有一个积分 $\int_0^b h^{y-1}/(1-h)\,dh$。因此
$$
 u^{1-y}B_y(u)=\frac{1}{\Gamma(y)}
 \left\{1+(1-y)b^y\sum_{k\ge0}\frac{b^k}{y+k}\right\},                 \tag{3}
$$
极点按可去值取。在 $|y|<1$ 内等价的零点方程为
$y e^{\lambda y}+(1-y)(1+y\sum_{k\ge1} b^k/(y+k))=0,\ \lambda=-\log b$。
给定 $0<c<1$，在 $|y|\le c\log\lambda/\lambda$ 第一项为 $o(1)$，第二项为 $1+o(1)$。
另一方面，令 $\lambda y=\log\lambda-\log\log\lambda+i\pi+v$。
在任意固定 $|v|\le1/2$ 上左端一致为 $1-e^v+o(1)$；Rouché 给一根和它的共轭根。
这样 $r(u)\sim(\log\lambda)/\lambda$，虽在每个固定 $u>1$ 处 $B_0(u)>0$，最近距离仍趋零。

**$u=2$ 的最近根和右侧尖点。** 记 $c=\log2$。在 $|y|<1$ 内把 (3) 的等价方程乘 $1+y$，成为
$$
 H_2(y)=(y+y^2)e^{cy}+(1-y^2)+(y-y^2)/2+
              (y-y^3)\sum_{j\ge2}2^{-j}/(j+y)=0 .
$$
在 $|y|\le3/5$ 有 $\Re H_2'(y)>0$。下面给出可复算的界。
一次系数为 $1+c$，第 2 至 9 次系数的绝对值分别小于
$(112,779,362,38,26,6,5,2)/1000$。这些有理界可用
$[y^n]\sum_{j\ge2}2^{-j}/(j+y)=(-1)^n\sum_{j\ge2}2^{-j}/j^{n+1}$ 逐项代入上式，
把 $c=\sum_{j\ge1}2^{-j}/j$ 和各和都截在 64，误差各小于 $2^{-64}$。
$|y|=3/2$ 时 $|H_2|\le32$（每个分母模至少 $j-3/2$，其加权倒数和至多 1）。
所以二至九项对导数的总贡献 $<1.329$，其余
$\le(32/1.5)\sum_{k\ge10}k(0.4)^{k-1}<0.100$。在凸圆盘上沿弦积分导数即得单射。
同一公式给 $-.016<H_2(-.56)<-.015,\ .0048<H_2(-.55)<.0051$
（指数级数取至 15，余量 $<e^{0.4}0.4^{16}/16!$；有理核算见脚本的
[check_u2](../experiments/T21-factor-polynomial/integer_limit.py)）。
故唯一最近极限根 $y_*$ 是 $(-.56,-.55)$ 内的简单实根。

对 $u=2+h,\ h\downarrow0$，旧两项在 $u$ 上解析，新增项为
$$
 \frac{(1-y)^2}{2}\frac{h^{y+1}}{\Gamma(y+2)}(1+O(h)).
$$
这从 $g_2(2+h)=h+O(h^2)$ 的收敛幂级数逐项卷积得到，在 $y_*$ 的闭小邻域内一致。
在 $|y|\le3/5$ 新项一致趋零；外圆比较保证原最近根仍唯一且为实根。
写 $b_*=\partial_y B_{y_*}(2)>0$，其符号来自 $H_2'(y_*)>0$ 及 (3) 在这个实点乘的正因子。
在 $|y-y_*|\le A h^{1+y_*}$ 上 $h^{y-y_*}=1+o(1)$；
取充分大的固定 $A$，在圆周与 $b_*(y-y_*)$ 比较得到所求根在此圆内，再代回即得
$$
 y(2+h)=y_*-\frac{(1-y_*)^2}{2\Gamma(y_*+2)b_*}\,h^{1+y_*}
          +o(h^{1+y_*}).
$$
左侧由旧两项和简单根隐函数定理给有限导数。这是最近根曲线在 2 的单侧尖点。

[数值证据] $u=1.2$ 最近为共轭对 $0.233655\pm0.686296i$；$1.5,2$ 分别为
$-0.688225,-0.552403$；$2.01$ 为 $-0.630214\pm0.219678i$；在采样的
$2.5,3,4,8$ 均为固定根 $-1$。未将这些离散根的分支换位位置当作已证。
[复积分、计数方法和全表](../experiments/T21-factor-polynomial/RESULTS.md)

## I 型数据究竟到第几阶才看见截点

精确输入满足 $[w^j]\Phi(1+w)=\sum_{d\mid\prod_{q\le z}q,\ \omega(d)=j}\lfloor x/d\rfloor$，
包括 $d>x$ 的零倍数。完整数据给出有限多项式，而在极限中，(II) 的精确解析芽也唯一决定全部零点。
在这个特定的一参数族里，还能给出**第一个有区分力的归一化矩**。

令 $E(w)=G(1+w)e^{\gamma w}$，$k=\lfloor u\rfloor+1$，$1\le u<\infty$ 固定。则
$$
 [w^j]\{E(w)-{\cal M}_u(1+w)\}=0\quad(0\le j<k),
$$
$$
 [w^k]\{E(w)-{\cal M}_u(1+w)\}
 =\frac1{k!}\int_{\substack{0<t_1,\ldots,t_k<1\\t_1+\cdots+t_k>u}}
               \frac{dt_1\cdots dt_k}{t_1\cdots t_k}>0 .           \tag{4}
$$
随 $u$ 在 $[k-1,k)$ 增加，右端严格递减。这给出一个反演：从 1 起比较归一化 Taylor 系数，第一次
不同的阶数给出 $\lfloor u\rfloor$，该系数的值唯一给出 $u$，再以 (I) 恢复最近根。
任意预先固定 $m$ 时，所有 $u\ge m$ 的前 $m$ 阶却完全相同。这个反演使用已知族 (I)
及首个缺损系数的**完整极限值**。

**证明。** 记 $P_z(1+w)=\prod_{p\le z}(1+w/p)$，由 Mertens，
$(\log z)^{-w}P_z(1+w)\to E(w)$ 局部一致。考虑
$[w^j]\{P_z(1+w)-\Phi(1+w)/x\}$。对 $d\le x$，每项差至多 $1/x$。
对固定 $j$，总取整误差 $\ll_j L^{-1/2}$：有 $\omega(d)=j$ 的 $d\le x$ 的个数
至多 $2^j S_{1/2}(x)$，用式 (1)。对 $d>x$，剩下的项恰为 $1/d$。
若 $j<k$，则 $d\le z^j\le x$ 而没有剩项。乘上
$(\log z)^{-w}=\exp(-w\log\log z)$ 再取到 $k$ 阶，所有取整误差总共
$O_{u,k}((1+\log\log z)^k L^{-1/2})=o(1)$。于是 (II) 将第 $k$ 阶差精确识别为
$k$ 个不同素数的无序乘积 $>x$ 的倒数和的极限。

写 $t_i=\log p_i/\log z$。在 $t_i\ge\varepsilon>0$ 上，Mertens 给区间质量
$\sum_{z^a<p\le z^b}1/p\to\log(b/a)$。以矩形逼近，分界超平面测度零；重复坐标的离散质量
为 $o(1)$（一对相同素数时用 $\sum_{p>z^\varepsilon}p^{-2}=o(1)$）。有序转无序给 $1/k!$。
在 $u>k-1$ 时，各 $t_i$ 本来就 $>u-(k-1)$。在整数端点 $u=k-1$，若一个坐标为
$t\le\varepsilon<1/2$，则其余 $k-1$ 个全须 $>1-t$。这段的素数倒数和
$\ll t+1/\log z\ll t$，由 Mertens 的 $O(1/\log z)$ 区间余项及 $t\ge\log2/\log z$ 得到。
故小坐标的总质量
$$
 \ll_k\sum_{p\le z^\varepsilon}\frac1p
            \left(\frac{\log p}{\log z}\right)^{k-1}\ll_k\varepsilon^{k-1},
$$
最后一步用 $k\ge2,\ \sum_{p\le v}(\log p)/p\ll\log v$。
积分的小坐标部分同样 $\ll_k\int_0^\varepsilon t^{k-2}\,dt$。令 $\varepsilon\downarrow0$ 即证 (4)。
在任意两个不同阈值 $k-1\le u_1<u_2<k$ 之间有开盒落在
$u_1<\sum t_i<u_2$，故积分严格递减；同理在 $\sum t_i>u$ 有开盒，故为正。证毕。

若只保留未归一化阶乘矩的首项，对每个固定 $j$ 都是 $x(\log\log x)^j/j!$：
从 (II) 在 1 附近一致收敛，以 Cauchy 取系数，提出 $\exp(w\log\log z)$，解析因子在 1 等于 1，
且 $\log\log z=\log\log x+O_u(1)$。例如 $u=1,2$ 这些首项相同，最近根不同。
