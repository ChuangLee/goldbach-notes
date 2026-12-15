# X65　各顶点只采一次的随机核矩阵

2026-12-16 [B]　[证过]。记号不依赖筛法。以 [Rudelson–Vershynin 的子矩阵方法](https://arxiv.org/pdf/math/0503442) 为对照，主张的是这里的具体不等式和应用。所有割均允许先看完样本再选取。

## 1　有向的标号顶点

给 $i=1,\ldots,n$ 取概率空间 $(E_i,\mu_i)$，每一对 $i\ne j$ 有可测实核 $K_{ij}(x,y)$，令 $K_{ii}=0$。$S_i\sim\mu_i$ 相互独立，矩阵为 $A_{ij}=K_{ij}(S_i,S_j)$。可以是有限空间，也可取一般概率空间与 $L^2$ 核。定义
$$
 \mathcal V(K)=\sup_{|f_i|,|g_j|\le1}
    \sum_{i,j}\iint K_{ij}(x,y) f_i(x)g_j(y)\,d\mu_i(x)d\mu_j(y),
\qquad
 V(A)=\max_{\epsilon_i,\delta_j=\pm1}\sum_{i,j}A_{ij}\epsilon_i\delta_j .
$$
令
$$
 R=\sum_i\int\sqrt{\sum_j\int K_{ij}(x,y)^2d\mu_j(y)}\,d\mu_i(x),\qquad
 C=\sum_j\int\sqrt{\sum_i\int K_{ij}(x,y)^2d\mu_i(x)}\,d\mu_j(y).
$$
假定 $R+C<\infty$ 即可。有限空间以外的情形先将核逐项逼近为有限分割的阶梯函数。$L^2$ 下显然有范数收敛。只要求 $R+C<\infty$ 时，先以固定高度截断，再用支配收敛，$V$ 和 $\mathcal V$ 的误差由 $\sum\|K_{ij}-K'_{ij}\|_1$ 控制，样本端取期望。故以下可在有限空间证明。

**定理。** 对任意 $0<p<1$，
$$
 0\le\mathbb E V(A)-\mathcal V(K)
    \le \frac{2C}{(1-p)\sqrt p}+\frac{2R}{\sqrt{1-p}} .               \tag{1}
$$
转置给另一界。特别地取 $p=1/2$，交换 $R,C$ 后平均得 $3\sqrt2(R+C)$。若行列取两批相互独立的样本，允许矩形及对角，常数改为 $2(R+C)$。

实符号可替换为 $0,1$ 指示，取不含绝对值的最大矩形和，则相同的上、下界成立。最大绝对矩形和可分 $K,-K$ 两个单侧估计，详见 §3。

## 2　两次随机符号收缩

用一个有限集合 $\mathcal T\subset\mathbb R^n$，坐标上的 1-Lipschitz 函数 $\rho_i$，独立公平符号 $r_i$。有
$$
 \mathbb E\sup_{a\in\mathcal T}\sum_i r_i\rho_i(a_i)
 \le\mathbb E\sup_{a\in\mathcal T}\sum_i r_i a_i .                   \tag{2}
$$
一次展开一个符号的两种取值。固定其余和为 $H_a$，展开后得到
$\tfrac12\sup_{a,b}(H_a+H_b+\rho_i(a_i)-\rho_i(b_i))$。以 $|a_i-b_i|$ 替换差，再按需要互换 $a,b$，就是该坐标换成原值后的表达式。逐坐标即得 (2)。非绝对值的上确界在此很方便。

设 $Z_i$ 独立，$b_i(Z_i;g)$ 为给定函数族，$\rho_i(0)=0$。用独立副本、Jensen 和逐坐标交换副本，可得
$$
 \mathbb E\sup_g\sum_i\big\{\rho_i(b_i(Z_i;g))
                        -\mathbb E\rho_i(b_i(Z_i;g))\big\}
 \le 2\mathbb E\sup_g \sum_i r_i b_i(Z_i;g).                          \tag{3}
$$
具体地用副本替代内层均值后，在每一对差上乘独立公平符号，分两项取上确界，最后用 (2)。下文用 $\rho=|\cdot|$，对于 0、1 矩形用 $\rho=(\cdot)_+$。

给各顶点独立选择 $L_i\in\{0,1\}$，$\Pr(L_i=1)=p$。固定真实样本最优割，只保留从 $L_i=1$ 指向 $L_j=0$ 的项，其期望恰是 $p(1-p)$ 倍，因没有对角。再重新取最优割只会增大。因此
$$
 p(1-p)\mathbb E V(A)
 \le \mathbb E\sup_{|\delta_j|\le1}
          \sum_i \left|\sum_j L_i K_{ij}(X_i,Y_j)(1-L_j)\delta_j\right|,
                                                                        \tag{4}
$$
其中 $X_i,Y_i$ 是两份独立的整组样本，且与 $L$ 独立。等式换样本的理由是给定 $L$ 后每个顶点只用其中一份。

第一步固定**全体** $Y_j$。把 $(1-L_j)\delta_j$ 记为 $g_j$，保留其实际限制。对需要估计的误差项才把 $g$ 放到整个单位立方体。逐样本，(4) 右端的被积量至多
$$
 p\sup_{|g_j|\le1-L_j}\sum_i\int\left|\sum_j K_{ij}(x,Y_j)g_j\right|d\mu_i(x)
 +\sup_{\|g\|_\infty\le1}\sum_i\left[
       \left|\sum_j L_i K_{ij}(X_i,Y_j)g_j\right|
       -p\int\left|\sum_j K_{ij}(x,Y_j)g_j\right|d\mu_i(x)
                                  \right].                            \tag{5}
$$
第二项用 (3)，样本为 $(L_i,X_i)$，上界
$$
  2\sum_j\mathbb E_{X,L,r}\left|\sum_i r_i L_i K_{ij}(X_i,Y_j)\right|
  \le 2\sqrt p\sum_j\sqrt{\sum_i\int K_{ij}(x,Y_j)^2d\mu_i(x)}.
$$
对 $Y$ 平均给 $2\sqrt p C$。这一步允许 $L_j$ 和 $L_i$ 共用整张表，原因是做对称化之前已经从第二项移走了选择集合的随机限制。

(5) 第一项去掉 $p$ 后，按行选积分中的符号，再交换最大化顺序，准确等于
$$
 \sup_{|f_i|\le1}\sum_j(1-L_j)
       \left|\sum_i\int K_{ij}(x,Y_j)f_i(x)d\mu_i(x)\right|.
$$
第二次用 (3)，样本为 $(1-L_j,Y_j)$。期望至多 $(1-p)\mathcal V(K)$ 加上
$$
  2\sum_i\int\mathbb E_{Y,L,r}\left|
                 \sum_j r_j(1-L_j)K_{ij}(x,Y_j)\right|\,d\mu_i(x)
       \le 2\sqrt{1-p}\, R .
$$
乘回 $p$，代入 (4) 即为 (1)。下界取任何函数割，在样本上照此赋值，再取期望即可。两批样本时不用 $L$ 和 (4) 的损耗，直接顺次取两个完整样本。对于单侧矩形，行取正部，列也取正部，收缩后线性项的上界仍可放宽到整个单位立方体。证毕。

## 3　双侧误差与有限矩

对 $L^2$ 核，令
$$
 B^2=\sum_{i\ne j}\iint |K_{ij}|^2,\quad
 R_2^2=\sum_i\int\Big(\sum_j\int|K_{ij}(x,y)|d\mu_j(y)\Big)^2 d\mu_i(x),
$$
$C_2$ 对转置定义。对任一个固定乘积测试 $f_i,g_j$，抽样和与积分和的差的 $L^2$ 范数至多
$$
                  D=R_2+C_2+\sqrt2 B.                               \tag{6}
$$
将每一项先去均值，按第一坐标的条件均值、第二坐标的条件均值及双边条件均值皆为零的余项分解。前两类的和分别由独立顶点与上述平方控制。第三类的两项只在无序边完全相同时才能有非零协方差，对两个方向用 $(a+b)^2\le2(a^2+b^2)$。故得 (6)。

取接近 $\mathcal V$ 最优的一个固定测试，样本最优值至少是它的样本值。于是 $\mathbb E(\mathcal V-V)_+\le D$，且因固定测试的中心化误差均值为零，实际上至多 $D/2$。结合 (1) 得
$$
          \mathbb E|V(A)-\mathcal V(K)|\le 3\sqrt2(R+C)+D .           \tag{7}
$$
对 0、1 的绝对矩形上确界，取两种符号的单侧量的最大值。上偏差可由各自上偏差相加，下偏差只用达到总体较大者的一个符号，故 (7) 右侧乘 2 即足够。对无界有向实核 $W\in L^2([0,1]^2)$，令 $K_{ij}=W$，抽 $n$ 个独立均匀点，清零对角。此时
$\mathcal V/n^2=(1-1/n)\|W\|_{\infty\to1}$，
$R+C\le 2 n^{3/2}\|W\|_2$，$D\le(2+\sqrt2)n^{3/2}\|W\|_2$。归一化期望绝对误差
$$
 \mathbb E\left|\frac{V(A)}{n^2}-\|W\|_{\infty\to1}\right|
     \le 13\,\frac{\|W\|_2}{\sqrt n}.
$$
这里常数包含清零对角的 $1/n$。同理普通绝对矩形割范数取 26 即可。无需一致有界性、最大度事件或有限排布时的对数代价。对 $1<s\le2$，在高度 $n^{1/s}\|W\|_s$ 截断，尾的矩形范数及样本期望均由 $L^1$ 尾控制，得到两种归一化误差均为 $O(\|W\|_s n^{1/s-1})$。
