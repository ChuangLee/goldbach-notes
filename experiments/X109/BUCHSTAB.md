# [B] X109 · 最小素因子分档，方向和原始系数各买到了什么

[推过] 筛界、平均恒等式和连续筛读数反例。建议保留相位方向。逐大半径找小模会迫使第一档后的每档完全校准。把所有相位任意转动仍不变的观测，甚至看不见下面一对有不同 g 的连续筛数据。

## 1　先算线性筛实际给出的信息

$S(u)$ 是中央素数 p 满足 $P^-(N-p)>N^{1/u}$ 的归一化质量的子列极限。取 $B(u)=u\omega(u)$，$e(u)=S(u)-B(u)$。$S(2)=g$，因为中央合数不可能有最小素因子超过 $\sqrt N$。置 $u_j=2+hj$，$d_j=a_j-b_j=e(u_{j+1})-e(u_j)$。阈值等号至多涉一枚素数 q，有 $O(N/q+1)$ 个位置，对固定 u 可删。

用项目 GRH 汇总到 $N^{1/2-\epsilon}$，固定 u 后令 $\epsilon\downarrow0$。按 [Tenenbaum I.4 定理 4.32](https://www.ams.org/bookstore/pspdf/gsm-163-prev.pdf#page=35) 及其前面的筛函数，得到
$$
 e^{-\gamma}u f(u/2)\le S(u)\le e^{-\gamma}u F(u/2),\qquad
 F(s),f(s)= e^\gamma\left(\omega(s)\pm\frac{\rho(s-1)}s\right),
$$
其中 $\rho$ 是 Dickman 函数。局部因子在 $\ell\nmid N$ 时删去素数进程一类，筛积为 $e^{-\gamma}u\mathfrak S_N/\log N$ 的渐近，归一化抵消 $\mathfrak S_N$。$u=2$ 上界取右极限。$f$ 单调不减，$F$ 单调不增，$B(u)$ 是级别 u 的两界均值，故严格在级别 $u/2$ 的两界之间。

因而 $|e(u)|\le4\rho(u/2-1)$。用 $v\rho(v)=\int_{v-1}^{v}\rho(t)dt\le\rho(v-1)$，就有 $|d_j|\le\exp(-(h/2-o(1))j\log j)$。$Q(z)=\sum d_jz^j$ 阶至多 $2/h$，$Q(1)=1-g$。这里先取每个固定档极限，再形成 Q。原始有限 N 的末端不能直接作同样推论。

## 2　能越过绝对值的两种平均

若 $h>4$，[Wiman 最小模定理](https://www.math.purdue.edu/~eremenko/dvi/official.pdf#page=15) 说明 $m(r)=\min_{|z|=r}|Q(z)|$ 在所有大 r 有界就迫使 Q 为常数。又将 Q 零点全移至负实模长得到系数非负的乘积 D，则 $D(1)\ge\sum |d_j|$，且 $m(r)\ge |D(-r)|$，[Bishop 附录 A.14](https://www.math.stonybrook.edu/~bishop/classes/math627.S13/itd.pdf#page=379)。因此用该乘积的割平面对数平均仍要支付绝对值。

改为任取一个固定 $R>1$，保留正实方向。写
$$
 d\nu_R=\frac{R^2-1}{|Re^{i\theta}-1|^2}\frac{d\theta}{2\pi}.
$$
由 [Poisson–Jensen 公式](https://www.math.ucdavis.edu/~hunter/m205b_18/projects/Nevanlinna_Theory.pdf#page=5)，
$$
 |1-g|\le A_R:=\exp\int\log|Q(Re^{i\theta})|\,d\nu_R
       \le \left(\int |Q(Re^{i\theta})|^2d\nu_R\right)^{1/2}.
$$
第一式在开盘无根时取等。任一上界小于 1 都够用。二次平均有一个直接揭示算术成本的恒等式，
$$
 \boxed{\displaystyle
 \int |Q(Re^{i\theta})|^2d\nu_R
   =(1-g)^2+(R^2-1)\sum_{k\ge1}R^{2k-2}|S(u_k)-B(u_k)|^2 .}
$$
因为 $j,l$ 交叉项乘子为 $R^{2\min(j,l)}$，展开几何和，尾和 $\sum_{j\ge k}d_j=-e(u_k)$。只有这条式子的左端使用合数读数。右端说明按相同原始信息重编后，额外收费只来自线性筛已经控制的粗数误差。若想得到独立突破，需要直接估计合数间保留符号的相关，单靠换表达没有降低算术要求。

## 3　同价硬对照

固定 $h>4$，选择充分小的 $\alpha>0$。在两个世界中取 $S_\pm=B+e_\pm$。下表给出连续分段线性的 e，

| u | $[2,3]$ | 4 到 $u_1$ | $u_2$ 及以后 |
|---|---:|---:|---:|
| $e_+$ | $-1$ | $-\alpha$ | 0 |
| $e_-$ | $-1+2\alpha$ | $+\alpha$ | 0 |

空隙线性插值。$[2,4]$ 的两条 S 都在 $[0,4]$ 内，恰是这段的筛界。$[4,u_2]$ 上 B 严格在两界内，紧性给正余量。$B'(u)=\omega(u-1)>0$ 对 $u>2$ 成立，减小 $\alpha$ 使两条 S 都单调。于是连续单层筛界、半素区 $[2,3]$ 的每个增量、第一档及第二档以后所有档的增量均相同或均合规。两条 Q 为
$$
 Q_\pm(z)=1-\alpha\ \pm\alpha z,\qquad g_+=0,\quad g_-=2\alpha .
$$
它们在每个圆上相差旋转 $\pi$，任意半径的最小模、均匀角分布、根模、系数绝对值都相同。两条 $\sum|d_j|$ 均为 1。取 $\alpha<1/(R+1)$，定向几何平均分别为 $1,1-2\alpha$，二次平均为 $1+(R^2-1)\alpha^2,(1-2\alpha)^2+(R^2-1)\alpha^2$。后者在负号世界严格小于 1。

若给原始系数，直接读 $d_0+d_1$ 同样能区分。若想只交一枚非实值，$z=1+i$ 读数的实部对前两档也恰为 $d_0+d_1$，其余档可用 §1 付尾费。这组例子检验连续线性筛和旋转不变量的信息量，未构造实际素数地址，也未要求全体带除数条件的联合筛数据。
