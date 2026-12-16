# 正项截短的斜率必须发散

2026-12-16 [B]。[证过] §§1–5 都是有限格点论证。用整数分拆和随机排列完成一个反向问题，适用范围是只读约数对数的交替和。§6 与 [HIGH](HIGH.md) 的校准联用。允许双端任意有限线性组合，不要求系数矩阵秩一。

## 1　命题

偶整数 $n\ge4$。实数 $h_0=1,\ h_j=0\ (j\ge n/2)$，其余任意。对 n 的每个整数分拆 $a_1+\cdots+a_k=n,\ k\ge2$，设
$$
         \sum_{J\subseteq[k]}(-1)^{|J|} h_{a_J}\ge0,\qquad
                  a_J=\sum_{i\in J}a_i.                                       \tag{C1}
$$
存在绝对常数 $\eta>0,\ c>0$ 使
$$
                     n(1-h_1)\ge c n^\eta.                                    \tag{C2}
$$
证明不求最优指数。有限格点的最小值另附精确有理证书。

若 $h:[0,\infty)\to\mathbb R$ 在 $t\ge1/2$ 为零，$h(0)=1$ 且在 0 有有限右导数，并且对每个实数正片分拆 $t_1+\dots+t_k=1,\ 2\le k\le K$ 满足相应的非负性，则
$$
                         -h'(0+)\gg K^\eta.                                   \tag{C3}
$$
确实，三片给 $1-h(a+b)\le1-h(a)+1-h(b)$，$a+b\le1/2$。把 $1/n$ 等分后令份数趋于无穷，即得 $n(1-h(1/n))\le-h'(0+)$。取 $n=2\lfloor K/2\rfloor$。故不存在具有这些端点条件且全阶非负的单个 h。若只要求在不同真素数的对数比例上非负，固定 K 和连续 h 时用素数定理逼近任意正片即可。这里的结论关于普遍形状要求，未假定某个偶中心实际包含所有形状。

## 2　任意短差分均由起点一步差控制

令 $T^d h(t)=h_{t+d}$ 表示网格平移。对任意正整数步长 $a_1,\ldots,a_q$，$q\ge1,\ A=\sum a_i\le n/2$，记
$$
                   H(t)=\prod_{i=1}^q(1-T^{a_i})h(t),\quad R=n-A .
$$
有
$$
            H(0)\ge0,\quad H(0)-H(1)\ge0,\qquad
            |H(t)|\le n(H(0)-H(1))\quad(t\ge0).                               \tag{C4}
$$
先补一片 R，因 $H(R)=0$ 得 $H(0)\ge0$。对 $r\ge1$，均匀随机排列 r 个符号，按各循环长度 b 分拆 r，有多项式恒等式
$$
                     \mathbb E\prod_{\rm cycles}(1-X^b)=1-X .
$$
证明可把乘积看成 $\det(I-XP)$，P 是排列矩阵。一次项负的期望为固定点数的期望 1。更高次项由至少两点的主子式组成，在相应点集内任意交换两行使其期望为零。

现用随机循环补足 R，(C1) 取平均便得 $H(0)-H(1)\ge0$。固定 $1\le t<R$，先补一片 t，再用随机循环补 $R-t$，得到
$$
                       H(t)-H(t+1)\le H(0)-H(1).
$$
分别从 0 或至 R 求和，用 $H(0)\ge0$、$H(R)=0$ 得 (C4)，$t\ge R$ 时 $H(t)=0$。

令 $\delta=1-h_1$。两片给 $h_j\le1$，三片给 $h_j\ge1-j\delta$，$0\le j\le n/2$。若 $\delta>1$，(C2) 已成。下文用
$$
                  1\le B=\max_{0\le j\le n}|h_j|\le n.                         \tag{C5}
$$

## 3　两种步长

任选整数 $m\ge1$，使 $2mq\le n/2$。各步独立等概取 $m,2m$。对同一 H，有
$$
       \mathbb E|H(t)|\le 2n\sqrt{n+1}\,B\, b^q,
       \qquad b=\max_{|z|=1}|1-(z+z^2)/2|=\frac9{4\sqrt2}.                     \tag{C6}
$$
由 (C4)，只需对平均后的 $H(0)-H(1)$ 估计。把 h 在整数轴上补零，$\mathbb EH=(1-(T^m+T^{2m})/2)^q h$ 的 $\ell^2$ 范数由 Parseval 至多为 $b^q\|h\|_2$。因 $|1-(z+z^2)/2|^2=2(1-u)(5/4+u)$，$u=\Re z$，在 $u=-1/8$ 取最大值。这里能先平均靠 (C4) 逐个步长成立。

定义 $P(z)=\sum_{t=0}^n h_t z^t$。对 $z=\exp(\sigma+i\theta)$，假设
$$
     0<\sigma m\le1/40,\qquad
                     m\theta\bmod 2\pi\in[\pi/2,2\pi/3].
$$
则
$$
             A_z=\tfrac12(|1-z^{-m}|+|1-z^{-2m}|)\ge5/3>b.                    \tag{C7}
$$
单位圆上两项平均为 $\sin(m\theta/2)+\sin(m\theta)$，这里用归入指定区间的相位。该凹函数的两个端点都不小于 $1+1/\sqrt2$。径向改变量代价至多 $3\sigma m/2$。这是让最高次增长受到约束的严格间隔。

## 4　多项式在复条带上的增长

记
$$
       U(s)=\log\max_{0\le t\le n}\frac{|h_t|e^{st}}{B},\quad
       0\le U(s)\le ns/2,\qquad
       \tau=1/8,\quad \lambda=\tau/2.
$$
证明存在绝对常数 $\rho<1$ 使每个 $0<s\le1/8$ 有
$$
             U(\lambda s)\le\lambda\rho U(s)+O(\log n).                      \tag{C8}
$$
令 $\sigma=\tau s,\ m=\lfloor1/(40\sigma)\rfloor$，则 $1/(80\sigma)\le m\le1/(40\sigma)$。取 $q=\lfloor\tau U(s)\rfloor$，必有 $2mq\le n/40$。$q=0$ 时由 $U(\lambda s)\le\lambda U(s)$ 直接得 (C8)。

设 $q\ge1$。逐步长直接有 $|H(t)|\le2^q B e^{U(s)-st}$。用 (C6) 与这个界按幂 $1-\tau,\tau$ 插值，
$$
    e^{\sigma t}\mathbb E|H(t)|
       \ll n^2 B e^{\tau U(s)}
                 \left(b^{1-\tau}2^\tau\right)^q.                            \tag{C9}
$$
再写
$$
   P(z)\prod_i(1-z^{-a_i})
        =\sum_{t\ge0}z^t H(t)
          +\sum_{J\subseteq[q]}(-1)^{|J|}z^{-a_J}
                          \sum_{0\le u<a_J} h_u z^u .
$$
最后一项绝对值至多 $nB2^q$。左侧取绝对值后平均恰为 $|P(z)|A_z^q$。因 $2^q\le e^{\tau U(s)}$，由 (C7)、(C9) 知对所有 (C7) 中的相位，
$$
 \log\frac{|P(e^{\sigma+i\theta})|}{B}
        \le C_0\log n+\tau U(s)-\gamma q,\qquad
 \gamma=\log(5/3)-(1-\tau)\log b-\tau\log2>0.                                \tag{C10}
$$
在整个 $0\le u\le\sigma$ 上不加相位限制，按每个系数直接有
$$
        \log\frac{|P(e^{u+i\theta})|}{B}
                   \le C_0\log n+(u/s) U(s).                                 \tag{C11}
$$

取 (C11) 左减右得到条带上的次调和函数，处处非正，右边界上指定弧段 $\le-\gamma q$。对任一中线点 $\sigma/2+i\theta$，右边界相差至多 $600\sigma$ 的范围内，(C7) 至少覆盖一段长 $\sigma$ 的区间。确实周期 $2\pi/m\le160\pi\sigma$，每段长 $\pi/(6m)\ge20\pi\sigma/3$。从中线点看右边界，调和测度密度为
$$
                \frac{1}{2\sigma\cosh(\pi v/\sigma)}
$$
其中 v 是纵向差。可将条带经 $w\mapsto\exp(i\pi(w-i\theta)/\sigma)$ 映至上半平面，观察点到 i，再用 $1/(\pi(1+x^2))$ 换元。于是上述一段的调和测度至少为 $\beta=1/(2\cosh(600\pi))>0$。这里常数故意放宽。次调和平均不等式给每个中线点
$$
 \log\frac{|P(e^{\sigma/2+i\theta})|}{B}
           \le C_0\log n+(\tau/2)U(s)-\beta\gamma q.
$$
也可再从上半平面映入单位圆，先在半径小于 1 的圆上用次平均，利用非正性取极限。两无穷端和零点不产生正误差。用圆上的 Cauchy 系数估计，取 $\rho=1-2\beta\gamma\in(0,1)$，便得 (C8)。

## 5　由增长回到第一格

令 $s_0=1/8,\ s_i=s_0\lambda^i$，反复 (C8) 得
$$
           U(s_i)\ll (\lambda\rho)^i n+\log n.
$$
记 $\alpha=\log\rho/\log\lambda>0$。选择首个 i 使 $n\lambda^{i(1+\alpha)}\le\log n$，则 $s_i\asymp(\log n/n)^{1/(1+\alpha)}$，$U(s_i)\ll\log n$。由 (C5)，若 $h_t\ge1/2$，则
$$
             t\ll n^{1/(1+\alpha)}(\log n)^{\alpha/(1+\alpha)} .
$$
在 $t=n/2$ 处用 $h_t\ge1-t\delta$ 得 $\delta\ge2/n$。选 $t=\lfloor1/(2\delta)\rfloor$，它不超过 $n/2$ 且 $h_t\ge1/2$。于是
$$
          n(1-h_1)\gg (n/\log n)^{\alpha/(1+\alpha)} .
$$
取 $\eta=\alpha/(2+2\alpha)$ 即证 (C2)。这条证明给出有效但很小的指数。

## 6　双端任意线性重编

设 $h(s,t)$ 为有限个乘积核之和，每个单边因子在 $[1/2,\infty)$ 为零、在 0 右可导，$h(0,0)=1$。记
$$
 d_s=-\partial_s h(0,0),\qquad d_t=-\partial_t h(0,0),
                  \qquad M=\partial_s\partial_t h(0,0).
$$
对任一 $2\le k,\ell\le K$ 的两组实正片，假定两端交替差分 $D_k^{(s)}D_\ell^{(t)}h$ 非负。这里 $D$ 直接作用在子集和坐标 $s,t$，对应 [HIGH](HIGH.md) 的自变量 $v=1-2s$。取 $d_K$ 为 (C3) 中所有允许单端核的斜率下确界。则
$$
              \boxed{\quad M-d_s-d_t\ \ge\ d_K(d_K-2)\quad}                   \tag{C12}
$$
对 $d_K\ge1$ 成立。

证明。单端非负差分的锥上，函数值 $E(f)=f(0)$ 非负，因为它正是二枚等长分拆的差分。另一个泛函 $T(f)=-f'(0+)-d_K f(0)$ 也非负。$f(0)>0$ 时由归一化，$f(0)=0$ 时用二枚分拆得 $f(u)\le0$ 对 $0<u<1/2$ 成立。先固定任一端的任一分拆，另一端的差分满足锥条件，因此在这一端用 E 或 T 后仍可在余端用 E 或 T。于是
$$
       d_s,d_t\ge d_K,\qquad
       M\ge d_K(d_s+d_t)-d_K^2.
$$
相减得 (C12)。这只用有限维双线性运算。

若各单端因子还符合 PAIRED (15) 的校准条件，保留全部两端均为合数的真实层后，总读数恰为 $g+M-d_s-d_t$。这是从总读数 M 减去两侧各自含素数的一列，再加回双素数 g。故想像 HIGH 一样在越来越多的前层保全非负性，并且只用这种线性组合，须扣除至少 $\gg K^{2\eta}$ 的已知量。若后层另作修正，还须独立估计其代价。本界不管读出单个素因子名称的权，也不管只要求某一批真实地址非负的算法。

## 7　有限格点的精确值

运行 `python3 -B cost_exact.py` 读取 [cost_search.json](cost_search.json) 的分拆名称，生成 [cost_exact.json](cost_exact.json)。只需标准库和本目录的 `shape_test.py`、`cross_test.py`。每格先在有理数上解出使所列分拆同时取零的候选 h，再对该 n 的所有分拆逐个检查 (C1)。反面解出非负有理系数，使相应分拆的线性组合正好等于 $r-h_1$，并检查 $r=h_1$ 在前一候选上取等。整个过程不使用搜索的浮点最优值。重做候选搜索可用 `python3 -B cost_search.py`，原环境 Python 3.11、NumPy 2.4.3、SciPy 1.17.1。搜索表的 slope 是 $n(1-h_1)/2$，精确表的 min_cost 和 value 都按本文的 $n(1-h_1)$ 计。

偶 n 从 4 到 40 共核对 $117840$ 个分拆。例如 $n=8$，将 $(2,2,2,2)$、$(1,1,2,2,2)$ 和全 1 分拆依次乘 $7/80,7/20,3/80$ 相加得到 $19/40-h_1$。最优表为 $h=(40,19,10,3)/40$，后面补零。故 $K\ge8$ 已强迫 $d_K\ge21/5$，双端扣除量至少 $231/25$。$n=40$ 的精确有理证书给 $d_{40}>9.4178$，双端扣除量 $>69.8597$。这里下界来自离散必要条件，未把网格最优核当作连续可行核。

两个基础工具的公开写法见 [来源记录](cost_sources.json)。外部结果只在循环分解与条带调和测度两处用于查对，§§2、4 自给这两处的推导。
