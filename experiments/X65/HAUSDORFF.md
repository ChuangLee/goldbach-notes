# X65　每个样本量上的双向抽样定理

2026-12-16　独立审查 [证过]。记号可与 CUT、VECTOR 互换。把读数扩充为所有矩形积分的闭凸包，得到每个样本量上的双向估计。它同时控制向量割范数，但下面的下界专指闭凸包的 Hausdorff 距离。

## 1　对象与结论

$E\ne0$ 是实 Banach 空间。$W:[0,1]^2\to E$ 强可测，或 $E=Z^*$ 且 $Z$ 可分、$W$ 弱星可测。写 $\|W\|_q=\|\|W(x,y)\|_E\|_{L^q}$，允许 $1\le q\le\infty$。弱星情形用弱星积分和弱星闭凸包，其余用 Bochner 积分和范数闭凸包。取独立均匀点 $X_1,\ldots,X_n$，$n\ge2$。定义
$$
 K(W)=\overline{\operatorname{co}}\left\{\int_{S\times T}W : S,T\subset[0,1]\text{ 可测}\right\},\qquad
 K_n(W)=\operatorname{co}\left\{ n^{-2}\sum_{i\in I,j\in J,i\ne j} W(X_i,X_j): I,J\subset[n]\right\}.
$$
距离 $D_n=d_H(K_n,K)$ 一律用 $E$ 范数。对实标量 $\rho(t)=t_+$，支持函数 $h_K(\lambda)=\sup_{v\in K}\lambda(v)$ 只向正方向最大化，故 $D_n$ 精确记录**每个方向的单侧最大值的双向误差**。在 $B=B_{E^*}$ 或弱星情形 $B=B_Z$ 上，
$$
 D_n=\sup_{\lambda\in B}|h_{K_n}(\lambda)-h_K(\lambda)|.                       \tag{H1}
$$
强情形用 Hahn–Banach 分离并对误差半径取极限。弱星情形两集合均弱星紧，任一个加上半径 $r$ 的闭球仍弱星紧，可在预对偶上分离。强情形只需本质值域生成的可分空间 $E_0$，$B_{E_0^*}$ 弱星紧可度量，支持函数在其上连续，由
$|h_K(\lambda)-h_K(\lambda')|\le\int|(\lambda-\lambda')W|$
和支配收敛即得，样本同理。弱星情形 $B_Z$ 取范数稠密列。故 (H1) 中均可取可数上确界。样本任一方向的最佳矩形、方向本身均可看完整样本再选。

写
$$
 R_{E,q}(n)=\sup_{\left(\sum\|x_i\|^q/n\right)^{1/q}\le1}
              \mathbb E_r\left\|\sum_{i=1}^n r_i x_i\right\|,\qquad
 H_{E,q}(n)=\sup_{W=W^\top,\ \|W\|_q\le1}\mathbb E D_n.
$$
$q=\infty$ 时约束为 $\max_i\|x_i\|\le1$。$r_i$ 是独立公平符号。对每一个 $n\ge2$ 有
$$
 \boxed{\displaystyle \frac{R_{E,q}(n)}{16n}\ \le H_{E,q}(n)
       \ \le\ \frac{12 R_{E,q}(n)+1}{n}\ \le\ \frac{13 R_{E,q}(n)}n .}           \tag{H2}
$$
上界允许有向核，且可把指示函数割换成两边独立的符号割。下界这里只用指示函数。按 $n(n-1)$ 归一化时上界是 $12R_{E,q}(n)/(n-1)$，下界 $R_{E,q}(n)/(16(n-1))$。对角损失只进前一种归一化上界的 $1/n$，两种下界都无需吸收小样本例外。$n=1$ 用 $n^2$ 归一化时 $H=R=1$。

## 2　增广列的交换

把列扩充到两份样本以保持交换对称，直接前例是 [Bender–Krauthgamer 引理 2.7](https://arxiv.org/pdf/2611.03205#page=12)。下文按标号排去对角，让共用方向和单侧选择同时变化。详见 [AUDIT §四](AUDIT.md)。

先考虑 CUT 的非同分布模型，顶点 $i$ 的值 $X_i\sim\mu_i$ 独立，$K_{ij}(x,y)$ 是向量值核，$K_{ii}=0$。此节所有量均未归一化。简写
$$
 \mathcal C=\sum_j\mathbb E_{X,r}\left\|\sum_{i\ne j} r_i K_{ij}(X_i,X_j)\right\|,\qquad
 \mathcal R=\sum_i\mathbb E_{X,r}\left\|\sum_{j\ne i} r_j K_{ij}(X_i,X_j)\right\|.
$$
实标量二阶矩可用时 $\mathcal C\le C,\ \mathcal R\le R$，条件于固定列或行即得。支持函数从样本到总体经过中间量
$$
 \begin{split}
 F_X(\lambda)&=\sup_g\sum_i\rho\left(\lambda\sum_{j\ne i}K_{ij}(X_i,X_j)g_j\right),\\
 M_X(\lambda)&=\sup_g\sum_i\int\rho\left(\lambda\sum_{j\ne i}K_{ij}(x,X_j)g_j\right)d\mu_i(x),\\
 F(\lambda)&=\sup_{f,g}\sum_{i\ne j}\iint \lambda K_{ij}(x,y) f_i(x)g_j(y)\,d\mu_i(x)d\mu_j(y).
 \end{split}
$$
前两行 $g_j\in[0,1]$ 是数，第三行的 $f_i,g_j$ 是 $[0,1]$ 值可测函数。层蛋糕展开保证指示割等价。符号版本使用 $[-1,1]$ 和 $\rho(t)=|t|$。

令 $Z_i^0=X_i,\ Z_i^1=Y_i$，其中 $Y$ 为独立副本。对每个方向与 $g$，用副本 $Y_i$ 替代中间量的行积分。由两上确界之差不超过逐项差的上确界及 Jensen，
$$
 \mathbb E\sup_\lambda |F_X-M_X|\le
 \mathbb E\sup_{\lambda,g}\left|\sum_i
 [\rho(\lambda\sum_{j\ne i}K_{ij}(X_i,X_j)g_j)
 -\rho(\lambda\sum_{j\ne i}K_{ij}(Y_i,X_j)g_j)]\right|.
$$
**此处先扩充列。** 在两项中同步把列改成 $(j,a)$，$a=0,1$，允许各自的 $g_j^a$。取 $g^1=0$ 即含原选择。令
$$
 b_i^u=\lambda\sum_{j\ne i,\ a=0,1}K_{ij}(Z_i^u,Z_j^a)g_j^a .
$$
交换任意组 $(X_i,Y_i)$ 时，列侧仅发生 $g_i^0,g_i^1$ 的置换，对整个上确界无影响。行侧恰使相应的 $\rho(b_i^0)-\rho(b_i^1)$ 变号。零对角始终按**顶点标号**删除，未调用 $K_{ii}$ 的任何值。故上界变成
$$
 \mathbb E\sup_{\lambda,g^0,g^1}
      \left|\sum_i r_i[\rho(b_i^0)-\rho(b_i^1)]\right|
 \le 4\mathbb E\sup_{\lambda,g^0,g^1}\sum_i r_i b_i^0
 \le 8\mathcal C .                                                       \tag{H3}
$$
首个常数 4 分别来自两列差的三角不等式与绝对值拆成两个单侧上确界。每个上确界含零，随后用 CUT (2) 的实数 1-Lipschitz 收缩。最后一步逐列把
$\lambda\sum_i r_i K_{ij}(Z_i^0,Z_j^a)$
换成其向量范数，每列两份副本各贡献同样的期望。若只求 $\mathbb E\sup_\lambda(F_X-M_X)$ 或反向的单侧量，右端降为 $4\mathcal C$。

对第二步，交换行选择和列选择，
$$
 M_X(\lambda)=\sup_f\sum_j\rho\left(\sum_{i\ne j}\int
       \lambda K_{ij}(x,X_j) f_i(x)\,d\mu_i(x)\right).
$$
其逐列积分再优化即 $F(\lambda)$。普通独立列对称化、拆绝对值及收缩给
$$
 \mathbb E\sup_\lambda |M_X-F|\le
 4\sum_i\int\mathbb E_{X,r}
       \left\|\sum_{j\ne i}r_j K_{ij}(x,X_j)\right\|\,d\mu_i(x)=4\mathcal R . \tag{H4}
$$
同样单侧为 $2\mathcal R$。对 $[0,1]$ 可先取有理端点和有理系数的阶梯函数，逐个固定的有限条标量积分权均可由此逼近，且有可积包络。一般概率空间可先取有限多个方向，对对应标量核依 $L^1$ 逼近为有限共同分割，在原变量的右端保留有限方向的最大绝对值，取极限后才用向量范数。强情形与可分预对偶情形再用前述可数稠密列。以上没有要求弱星核在向量范数下可由阶梯函数逼近。

合并并在转置后平均得
$$
 \mathbb E\sup_\lambda |F_X-F|\le 6(\mathcal C+\mathcal R),\qquad
 \mathbb E\sup_\lambda (F_X-F)\le 3(\mathcal C+\mathcal R).             \tag{H5}
$$
后一式调换两项同样成立。取单方向，CUT 期望偏差的常数 $3\sqrt2$ 因此可换成 3。若只用单方向，零选择由 $g=0$ 或 $f=0$ 保证。

## 3　同核归一化与全样本量下界

对 $K_{ij}=W,\ i\ne j$，由每个指标对均有同一总体上界，且可在所有指标取相同的近最优一对函数，
$F(\lambda)=n(n-1)h_K(\lambda)$。
对每列按 $R_{E,q}(n)$ 定义逐个固定输入组估计，补零至 $n$ 项，再对 $X$ 用 Jensen，得
$\mathcal C,\mathcal R\le n R_{E,q}(n)\|W\|_q$。
$q=\infty$ 直接用本质上界。由 (H5) 及 $\sup|h_K|\le\|W\|_1$ 得 (H2) 的上界。对角 $1/n$ 在常量单位向量核达到。

反向取任一容许的 $x_1,\ldots,x_n$。区间分成等长两半 $U,V$，$U$ 内均匀赋值 $v(t)=\pm x_i$，每个带号标签有质量 $1/(4n)$，$V$ 内令 $v=0$。令
$$
 W(t,u)=v(t)1_V(u)+1_V(t)v(u).
$$
它对称，$\|W\|_q^q=(2n)^{-1}\sum_i\|x_i\|^q\le1$，无穷时同理。每个方向的正负总体支持值相等。若 $N_V$ 是 $V$ 中样本数，则精确地
$$
 h_{K_n}(\lambda)=2N_V n^{-2}\sum_{a=1}^n(\lambda v(X_a))_+,\qquad
 h_{K_n}(\lambda)-h_{K_n}(-\lambda)
     =2N_V n^{-2}\lambda\sum_{a=1}^n v(X_a).
$$
因为两个选择均可取全部 $V$ 和正号位置，此时没有任何自环。故
$$
 \mathbb E D_n\ge n^{-2}\mathbb E N_V\left\|\sum_a v(X_a)\right\|
     =\frac1{2n}\mathbb E\left\|\sum_{a=1}^{n-1}v(X_a)\right\|.
$$
展开 $N_V$ 的每项指示时该位置必有 $v=0$。剩余 $n-1$ 个位置里每个无号标签 $i$ 的正负命中差记作 $D_i$，其符号 $\tau_i$ 在零点独立掷币补足。给定无号命中数和全部 $|D_i|$，$\tau_i$ 仍为独立公平符号。每个 $i$ 有
$$
 \alpha:=\mathbb E|D_i|
 \ge\frac{n-1}{2n}\left(1-\frac1{2n}\right)^{n-2}\ge\frac18,
$$
只计该标签恰有一次命中，并用 Bernoulli 不等式。条件于 $\tau$，由 Jensen，
$$
 \mathbb E\left\|\sum_i D_i x_i\right\|\ge
 \alpha\mathbb E_\tau\left\|\sum_i \tau_i x_i\right\|.
$$
取向量组上确界得 (H2)。更换归一化只把样本正负差乘 $n/(n-1)$，故同理。

## 4　直接后果

* $1<q\le2$ 时，$H_{E,q}(n)=O(n^{1/q-1})$ 当且仅当 $E$ 具有 Rademacher 型 $q$。由 (H2) 得对任意向量组的 $L^1$ 符号和界，升到 $L^q$ 可直接用替换一个符号的 Efron–Stein 方差界 $\operatorname{Var}\|\sum r_ix_i\|\le\sum_i\|x_i\|^2$，加上 $\ell^2\le\ell^q$。反向由型的定义。
* $q>2$ 时的 $O(n^{-1/2})$ 与型 2 也等价。由 $R_{E,q}(n)\lesssim\sqrt n$ 可得对单位球向量组的同一界。对任意有限非零 $x_i$，取 $N_i=\lceil M\|x_i\|^2\rceil$ 份 $x_i/\|x_i\|$，应用单位球界后除以 $\sqrt M$。每组公平符号和的绝对一阶矩至少 $\sqrt{N_i/3}$，由二、四阶矩插值。条件于各组总和的符号，用 Jensen 及逐项系数收缩，得
$\mathbb E\|\sum r_i x_i\|\lesssim (\sum_i N_i/M)^{1/2}$。令 $M\to\infty$ 即可。逐项收缩可把较小系数表示为附加独立符号的均值。
* 对 $\min(q,2)=b>1$，(H2) 的期望可换成 $L^b$ 范数，右侧常数可取 27。因为替换一个输入使 $D_n$ 的 $L^b$ 变化至多 $4\|W\|_b/n$，按 VECTOR 逐个揭开样本，中心化量至多 $8\|W\|_b n^{1/b-1}$，而 $R_{E,q}(n)\ge\max(n^{1/q},\sqrt{n/3})$ 分别来自一项和同一方向的 $n$ 项。
* (H5) 控制一切方向，故可统一控制任意连续线性像的所有最佳矩形、任意 1-Lipschitz 凸目标在两闭凸包上的最大值，以及到指定目标集的最短距离。有限维多指标优化时，凸包对应允许随机混合若干割。未凸化的全部矩形读数及其双向距离需要另证。


## 5　去掉凸包，匹配所有实际矩形

在 (H1) 的两个集合里直接取消凸包，记实际读数集为 $A_n,A$。距离仍用范数意义的 Hausdorff 伪度量，取范数闭包也不改变距离。$A$ 在范数下有可数稠密子集，因为
$$
 \left\|\int(1_{S\times T}-1_{S'\times T'})W\right\|\le
        \int|1_{S\times T}-1_{S'\times T'}|\|W\|
$$
而 $S,T$ 均可用有理端点有限并逼近。故即使弱星核的值域本身不可分，$d_H(A_n,A)$ 仍可测。对同一 $R=R_{E,q}(n)$，有
$$
 \boxed{\displaystyle \frac{R}{16n}
   \le\sup_{W=W^\top,\ \|W\|_q\le1}\mathbb E d_H(A_n,A)
   \le\frac{16R+1}{n}.}                                                \tag{H6}
$$
上界对有向核也成立。对符号版本，左端改成 $R/(120n)$，右端改成 $(20R+1)/n$。下界见 §3 和 §6。

### 一次只匹配一边

先允许分数选择 $f,g$。把样本矩形的第一边固定在整立方体内自由取值，第二边暂时固定 $g\in[0,1]^n$。这一读数集是凸紧集。把第一边改成逐顶点总体函数 $f_i(x)$，第二边仍取同一个 $g$，得到另一个凸集。它是 $\prod_i B_{L^\infty}$ 中相应弱星紧区间的线性像。在强情形映到 $E$ 的弱拓扑，在弱星情形映到 $E$ 的弱星拓扑，都连续，因为逐方向的权是 $L^1$ 函数。因此两个凸集的范数 Hausdorff 距离由支持函数差的上确界给出。

在 (H3) 的第一行，实际已估计了**保留 $g$ 而未对其最大化**的上述距离，再对 $g$ 取上确界的期望。即
$$
 \mathbb E\sup_g d_H(\{\text{样本行输出，固定 }g\},
                    \{\text{总体行输出，固定 }g\})\le 8\mathcal C .
$$
对 $g$ 取并集，两全集距离不超过各固定 $g$ 的距离上确界。接着固定任意一组 $f_i$ 函数，第二边的分数选择均为凸集。按 (H4) 同样得到对所有 $f$ 统一成立的 $4\mathcal R$。取并集及三角不等式，先样本行后总体行，再由样本列到总体列。方向反过来时沿相反顺序走。期间不曾同时凸化两边，故总体端仍为乘积测试。测量上确界可直接用 (H3)、(H4) 的同一可数化。$[0,1]$ 上对 $f$ 的有理逼近只用有限个样本列及总体积分的 $L^1$ 权。

同核时总体端容许所有 $f_i,g_j$。令 $\bar f=n^{-1}\sum_i f_i,\ \bar g=n^{-1}\sum_j g_j$，有
$$
 n^{-2}\sum_{i\ne j}\int f_i W g_j
    =\int \bar f W\bar g-n^{-2}\sum_i\int f_i W g_i.
$$
最后一项范数至多 $\|W\|_1/n$。反向直接取 $f_i=f,\ g_j=g$。故归一化后，分数乘积测试两全集的距离期望至多 $(12 R+1)\|W\|_q/n$。

### 分数选择取整

样本两边先后独立取整。给定任一分数矩形和固定列选择 $g$，写
$$
 a_i=n^{-1}\sum_{j\ne i}W(X_i,X_j)g_j,\qquad
 L_X=\left(n^{-2}\sum_{i\ne j}\|W(X_i,X_j)\|^q\right)^{1/q}.
$$
$q=\infty$ 用最大值。行选择 $f_i$ 以独立 Bernoulli 变量 $B_i$ 实现，$\mathbb E B_i=f_i$。取独立副本 $B'_i$ 并用对称性，得
$$
 \mathbb E_B\left\|n^{-1}\sum_i(B_i-f_i)a_i\right\|
 \le n^{-1}\mathbb E_{B,B',r}\left\|\sum_i r_i (B_i-B_i')a_i\right\|
 \le R L_X/n .
$$
用到了 $|B_i-B_i'|\le1$ 及行平均的 Jensen。故存在这样的行取整。第二步固定已取整行，同样取整列。两次误差合计至多 $2R L_X/n$，对每一份样本同时支配所有分数选择到实际矩形集合的距离，且 $\mathbb E L_X\le\|W\|_q$。对符号选择，实施期望为给定系数的独立正负号，两项误差各乘 2。

总体端对固定 $g$，将第一坐标按边际 $\int\|W(x,y)\|dy$ 分成 $n$ 段，每段质量 $\|W\|_1/n$，零核另计。在第 $i$ 段用独立均匀阈值 $t_i$ 取行集合 $1_{t_i\le f(x)}$。将各段输出与独立副本相减，每段向量差的范数至多 $\|W\|_1/n$。由同一对称化及 $R_{E,\infty}(n)\le R$，取整代价至多 $R\|W\|_1/n$，第二坐标同理。弱星情形 Jensen 可按每个标量方向后取上确界，或用阈值向量积分的 $L^1(\|W\|)$ 逼近。符号版本再乘 2。合并即 (H6)。强可测时总体分数读数可由有限阶梯核直接逼近到任意精度，该端取整常数还可删掉。

(H6) 下界直接由 (H1) 的每个线性方向都是 1-Lipschitz 函数，故任何两个读数集的支持函数差不超过它们的距离。

## 6　符号割的下界

设 $u\in E$ 为单位向量，取 $\lambda_0\in B$ 满足 $\lambda_0(u)>0.9$。仍用 §3 的二分核，只把 $U$ 内的标签改成
$$
 v=\frac{2\|x_i\|u+\epsilon x_i}{3}.
$$
仍有 $\|v\|\le\|x_i\|$。每个 $\eta\in B$ 决定两个方向 $\lambda_\pm=(4\lambda_0\pm\eta)/5$，均有 $\lambda_\pm(u)>1/2$。沿这些方向所有核值非负，无论指示割还是符号割，总体和样本均以全选达到支持值。令 $z=n^{-2}\sum_{a\ne b} W(X_a,X_b)-\int W$。于是
$$
 D_n\ge\sup_{\eta\in B}\max(|\lambda_+z|,|\lambda_-z|)\ge\|z\|/5.
$$
固定全部无号标签，把所有 $\epsilon$ 一齐取负。$z$ 的两份取值之差等于
$4N_V/(3n^2)\sum_{a:X_a\in U}\epsilon_a x_{i(a)}$。
由三角不等式、对称性及 §3 的计算，得
$$
 \mathbb E D_n\ge\frac{2}{15n^2}\mathbb E N_V
       \left\|\sum_{a:X_a\in U}\epsilon_a x_{i(a)}\right\|
 \ge \frac1{120n}\mathbb E_r\left\|\sum_{i=1}^n r_i x_i\right\|.
$$
这同时给符号读数的凸包与实际集合下界。对 (H2) 不带绝对值的单向 Hausdorff 距离，以上半差论证不可直接用于下界。
