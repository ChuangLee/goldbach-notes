# 4　Poisson 乘积的门槛

**[猜想]（Kakutani 判据在本乘积上的自足证明，完整草稿待独立审稿）。** $m=\bigotimes_p m_p$ 为各圆周均匀概率的乘积。设 $\sigma>0$，$r_p=p^{-\sigma}$，

$$
 P_r(z)=\frac{1-r^2}{|1-rz|^2},\qquad \nu=\bigotimes_p(P_{r_p}m_p).
$$

则 $\sigma>1/2$ 时 $\nu$ 与 $m$ 等价。$0<\sigma\le1/2$ 时二者互相奇异。后一范围的 $\nu$ 无原子，特别包含端点 $1/2$。

若把每个圆上的 $r=1$ 额外定义为 $P_r m_p$ 在 $r\uparrow1$ 的弱极限，其每个 Fourier 矩均为 1，故是 $\delta_1$。此扩展约定下 $\sigma=0$ 给全环面单位点的原子。

**矩与归一化。** 两个几何级数相乘得 $P_r(z)=\sum_{j\in\mathbb Z} r^{|j|}z^j$，故每个因子质量为 1，概率乘积由相容的柱集边缘确定。若 $q=a/b$ 写成既约分数，各局部矩相乘即

$$
 \int X(q)\,d\nu=\prod_p p^{-\sigma|v_p(q)|}=(ab)^{-\sigma}.
$$

因此具有这些比值矩的测度恰为 $\nu$。在 $\sigma=1/2$ 对任意正整数 $i,j$ 得 $(i,j)/\sqrt{ij}$。

**亲和度。** 令 $h(r)=\int\sqrt{P_r}\,dm_p$。在 $|r|<1$ 用二项式展开 $(1-rz)^{-1/2}$ 并以字符正交积分，得到

$$
 h(r)=\sqrt{1-r^2}\sum_{\ell\ge0}
       \left(\binom{2\ell}{\ell}4^{-\ell}\right)^2 r^{2\ell}
     =1-\tfrac14 r^2+O(r^4).
$$

每个 $h(r)$ 严格为正且不超过 1，由 Cauchy–Schwarz 得到上界。故对于 $r_p\to0$，$\prod h(r_p)>0$ 当且仅当 $\sum r_p^2<\infty$。这是因为 $-\log h(r)=r^2/4+O(r^4)$，有限个初始因子不影响判别。

**乘积为正时。** 依次取前 $N$ 个素数，记 $D_N=\prod_{j\le N}P_{r_{p_j}}(z_{p_j})$。$\|\sqrt{D_N}\|_{L^2(m)}=1$。对 $N>M$，由独立性，

$$
 \|\sqrt{D_N}-\sqrt{D_M}\|_2^2
 =2\left(1-\prod_{M<j\le N}h(r_{p_j})\right).
$$

尾积一致趋于 1，故存在非负 $g$ 使 $\sqrt{D_N}\to g$ 于 $L^2(m)$，再由 Cauchy–Schwarz，$D_N\to g^2$ 于 $L^1(m)$。对依赖有限坐标的柱集，$\int D_N\,dm$ 给定的质量最终恒等于 $\nu$ 的该柱集质量，故 $\nu=g^2m$。交换 $\nu$ 与 $m$，有限维的反向密度为 $1/D_N$，每个反向亲和度仍是 $\int (1/\sqrt{P_r})P_r\,dm_p=h(r)$。同一论证给出 $m\ll\nu$。

**乘积为零时。** 选择 $N_j$ 使 $\int\sqrt{D_{N_j}}\,dm\le2^{-j}$，令 $A_j=\{D_{N_j}\ge1\}$。在 $A_j$ 上 $1\le\sqrt{D_{N_j}}$，故 $m(A_j)\le2^{-j}$。在补集上 $D_{N_j}\le\sqrt{D_{N_j}}$，按有限维边缘有 $\nu(A_j^c)\le2^{-j}$。Borel–Cantelli 给出 $m(\liminf A_j)=0$、$\nu(\liminf A_j)=1$，证明奇异性。

**代入素数与无原子性。** $2\sigma>1$ 时用 $\sum_{n\ge2}n^{-2\sigma}$ 控制。若 $\sum_p1/p$ 收敛，$\prod_{p\le x}(1-1/p)^{-1}$ 将有界，但展开该有限乘积已包含 $\sum_{n\le x}1/n$，矛盾。对 $2\sigma\le1$ 用 $p^{-2\sigma}\ge1/p$。最后，任何正质量可测集 $B$ 在第一个圆坐标上的限制测度 $(\pi_2)_*(\nu|_B)$ 受连续密度 $P_{2^{-\sigma}}m_2$ 控制，弧长分布函数连续，故能以一个圆弧切得 $\nu(B)/2$。这也直接排除了任意测度论意义的原子。

**[已知定理+出处]** 一般乘积测度的等价与奇异二分见 Kakutani, *On equivalence of infinite product measures* (1948)，书目信息已核，原文未读到。Cole–Gamelin (1986) 关于无限多圆盘的表述在背景资料中为转引，原文未读到。[Kakutani 的书目条目](https://doi.org/10.2307/1969123)
