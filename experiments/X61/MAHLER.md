# 从模一拟合到同一读数下的整数选择

[B] 2026-12-16，[推过]。适用于逐行二选一、每行有限选项、整数加总与同余读数。输出是同一个报告值下能达到多少种目标，另给少目标报告的质量上界。方法用 [Akhtari–Vaaler 定理 1.2](https://arxiv.org/pdf/1810.12413#page=3) 在每个报告上分别计单项。例子与程序见 [WIND](WIND.md)。文献读过的范围在 mahler_sources.json。

## 1　只需证明所有相位拟合都损失一截

独立选取有限个行状态 $X_j$，概率 $p_{j,s}>0$。状态 s 给出报告 $a_{j,s}\in A$、目标 $c_{j,s}\in\mathbb Z^k$。A 是有限生成交换群，可含有限循环因子。目标也可在有限生成的无挠交换群中，包括有限张实数表的精确加法。先在该群选整数基。总报告、总目标分别为
$$
 Y=\sum_j a_{j,X_j},\qquad Z=\sum_j c_{j,X_j}.
$$
设 $P_y=\Pr(Y=y)>0$，$d_y+1=\#\{z:\Pr(Y=y,Z=z)>0\}$。称同一 y 的所有选择为一个纤维。若 $k=1$，则同一报告下的最大整数差至少为 $d_y$，若所有目标差均为 g 的倍数，则至少为 $g d_y$。在多维时可以先固定所需的整数线性函数，直接把它当作新目标。

记 $e(u)=\exp(2\pi i u)$，$\theta$ 为 A 的角色，用加法值 $\theta(a)\in\mathbb T=\mathbb R/\mathbb Z$ 表示，$t\in\mathbb T^k$。全部积分按概率 Haar 测度。对行子集 J 定义
$$
 \varphi_j(\theta,t)=\sum_s p_{j,s}e\big(\theta(a_{j,s})+c_{j,s}\cdot t\big),
 \qquad
 \Phi_J(t)=-\log\max_{\theta}\prod_{j\in J}|\varphi_j(\theta,t)|^2 .
$$
允许 $-\log 0=+\infty$。写 $H_2(Y)=-\log\sum_yP_y^2$，$Y_B$ 为只加 B 中各行的报告。设
$$
 \Delta_J=H_2(Y)-H_2(Y_{J^c}),\quad
 G(t)=\max_J\{\Phi_J(t)-\Delta_J\},\quad
 B=\int G(t)\,dt .
$$
空集保证 $G\ge0$。独立和的碰撞概率至多为任一因子的碰撞概率，且至少为两者之积。前者由卷积是平移的凸组合，后者取两个因子各自碰撞。故 $0\le\Delta_J\le H_2(Y_J)\le\log|\mathrm{supp}\,Y_J|$。用后两项换去 $\Delta_J$ 得到可直接计算的较弱结论。若只取一个 J，可预先冻结其余行。

**定理。** 令 $\mu_y=P_y^2/\sum_{y'}P_{y'}^2$，则
$$
 \boxed{\quad \sum_y\mu_y4^{-d_y}\ \le\ e^{-B},\qquad
 \sum_y\frac{\mu_y}{1+d_y}\ \le\ \int e^{-G(t)}\,dt .\quad}                 \tag{1}
$$
特别地
$$
 \max_y(1+d_y)\ \ge\
 \max\left\{1+\frac B{\log4},\ \frac1{\int e^{-G(t)}dt}\right\},\qquad
 \mu\{d_y\le s\}\le 4^s e^{-B}.
$$
两界各有用处。全部行无报告、n 个公平二选一、每行目标 0 或 1 时，$G=-2n\log|\cos\pi t|$，$B=n\log4$，第一界等号。把目标改成 $2^j$ 后第二界给出 $2^n$，也取等号。若 $I(0)$ 表示三角多项式在 0 的值，$4^n$ 不能改为 $\binom{2n}n$。后者界的是常数项。

自然抽样也有保证。若 $R=|\mathrm{supp}\,Y|$，则
$$
 \Pr\{d_Y\le s\}\le 2^s\sqrt R \exp\left(-\tfrac12 B-\tfrac12 H_2(Y)\right)
 \le 2^s\sqrt R \exp\left(-\tfrac12\int\Phi_{\rm all}\right),                 \tag{2}
$$
$$
 {\bf E}\,d_Y\log4\ \ge\ B+H_2(Y)-H(Y)\ \ge\int\Phi_{\rm all}-H(Y).
$$
$H(Y)=-\sum P_y\log P_y$。同理，已给定报告 y 时，$d_y\log4\ge B+H_2(Y)+2\log P_y$。因此可以用非均匀的独立行概率把质量放到关心的报告附近。

## 2　逐报告证明

写
$$
 F_y(t)=\sum_z\Pr(Y=y,Z=z)e(z\cdot t),\qquad
 I(t)=\sum_y|F_y(t)|^2=\int_{\widehat A}\prod_j|\varphi_j(\theta,t)|^2\,d\theta .
$$
最后一步由角色正交。若只保留 $J^c$ 行，记所得为 $I_{J^c}$。因 $|F_y(t)|\le P_y$，
$$
 I(t)\le e^{-\Phi_J(t)}I_{J^c}(t)
 \le e^{-\Phi_J(t)}I_{J^c}(0),\qquad I(t)\le I(0)e^{-G(t)}.              \tag{3}
$$
$F_y$ 非零，多项式的对数模可积，所以 $\log I$ 可积，B 有限。

记 $M(F)=\exp\int\log|F|$。按任一有理无关方向对 $F_y$ 的 $d_y+1$ 个指数排序。Akhtari–Vaaler 对序号 $0\le i\le d_y$ 的系数给出上界 $\binom{d_y}i M(F_y)$，故 $P_y\le2^{d_y}M(F_y)$。用 $\log\sum_y\exp u_y$ 的凸性，
$$
 \log\sum_y P_y^2 4^{-d_y}
 \le\log\sum_y M(F_y)^2
 \le\int\log I(t)\,dt
 \le\log I(0)-B .
$$
中间一步也可按与 $M(F_y)^2$ 成正比的常数权重做加权 AM–GM。另一方面，目标再碰撞一次且在各 y 内用 Cauchy，
$$
 \sum_y P_y^2/(1+d_y)\le\sum_{y,z}\Pr(Y=y,Z=z)^2=\int I(t)\,dt .
$$
这证明 (1)。用 Cauchy 求和得 (2) 第一式，用权重 $P_y$ 对 $\sum_y P_y(P_y4^{-d_y})$ 取对数均值得第二式。

若只需标量整数最大差，可以直接对 $F_y$ 平移指数后用普通 Jensen 根式。设跨度 D，则 $F_y(0)\le2^D M(F_y)$。只在要求有多少种目标、或处理多维目标时需要稀疏版本。若目标在有限群，(1) 的第二式及 (3) 仍成立，改用该群对偶上的均值。第一式通常失效，因为有限群上多项式可以在正测度零掉。

## 3　用重叠整数关系给模一误差作证

以下每行只选 0 或 1。将两种状态之差写成列 $a_j,c_j$，映射分别记 A、C，公平概率。设 $\|u\|$ 为到最近整数的距离。由 $-2\log|\cos \pi u|\ge\pi^2\|u\|^2$，
$$
 \Phi_J(t)\ge\pi^2 Q_J(t),\qquad
 Q_J(t)=\min_{\theta}\sum_{j\in J}\|\theta(a_j)+c_j\cdot t\|^2 .
$$
选整数列 $h_i$ 支持在 J，$Ah_i=0$，$v_i=Ch_i\ne0$，权 $w_i>0$，设
$$
 \Lambda=\left\|\sum_i w_i h_i h_i^\top\right\|_{\rm op}.
$$
$h_i$ 的高度可以超过 1，行也可重复出现在不同关系中，因而 $h_i$ 本身无需是合法的二选一差。对任一 $\theta$，把各行误差取到 $[-1/2,1/2]$ 得向量 r。整数关系给 $h_i^\top r\equiv v_i\cdot t\pmod1$。于是
$$
 \boxed{\quad Q_J(t)\ge\Lambda^{-1}\sum_iw_i\|v_i\cdot t\|^2,\qquad
 B\ge\frac{\pi^2}{12\Lambda}\sum_iw_i-\Delta_J .\quad}                     \tag{4}
$$
最后用非零整数频率推送到圆上的均匀测度。若每个 $h_i$ 至多 s 个非零坐标、绝对值至多 b，且每行经过的权重之和至多 1，则由逐关系 Cauchy，$\Lambda\le sb^2$。若 $J$ 上取值 1 的概率为 $p_j$，则
$$
 \Phi_J\ge16\min_{j\in J}p_j(1-p_j)\,Q_J
$$
由 $-\log(1-x)\ge x$ 与 $\sin\pi\|u\|\ge2\|u\|$ 得到。也可用加权二次范数保留各行不同的概率。

## 4　频率碰撞决定指数种数

设 $\beta_i=(1-e^{-w_i/\Lambda})/2$，独立随机步 $\zeta_i$ 以 $1-\beta_i$ 的概率为 0，以各 $\beta_i/2$ 的概率为 $\pm1$。则
$$
 \boxed{\quad
 \sum_y\frac{\mu_y}{1+d_y}
 \le e^{\Delta_J}\Pr\left(\sum_i \zeta_i v_i=0\right).\quad}             \tag{5}
$$
因为 $\pi^2\|u\|^2\ge(1-\cos 2\pi u)/2$，把 $e^{-w_i x/(2\Lambda)}$ 在 $0\le x\le2$ 用端点弦线从上方压住可得
$$
 \exp(-\pi^2w_i\|u\|^2/\Lambda)\le 1-\beta_i+\beta_i\cos 2\pi u .
$$
将 (4) 的各项乘开，利用角色正交和 (1) 即证。实际上目标在任意有限生成交换群 (可含挠元) 时 (5) 都成立。若 $v_i$ 没有非零的 $\{-1,0,1\}$ 关系，返零概率就是 $\prod_i(1-\beta_i)$。一个整数轴上的 $v_i=2^i$ 已有此性质，不必假设各频率线性独立。由 (5) 还知 $\mu\{1+d_y\le s\}\le s e^{\Delta_J}\Pr(\sum_i\zeta_i v_i=0)$。

若只关心二次损失能否在多数 t 上同时出现，以下给出不用枚举的精确方差。令 $U_v(t)=\|v\cdot t\|^2$，$v\in\mathbb Z^k$ 非零。其均值 $1/12$。非平行 v,w 的协方差为 0。平行时去掉符号，写 $v=a u,w=b u$，正整数 a,b 互素，整数 u 可以不本原。则
$$
 {\rm Cov}(U_v,U_w)=\frac1{a^2 b^2}
 \begin{cases}1/180,&a,b\text{ 都奇},\\-7/1440,&\text{其余}.\end{cases}
$$
因为 $\|x\|^2=1/12+\pi^{-2}\sum_{m\ge1}(-1)^m\cos(2\pi mx)/m^2$，相乘积分只留下 $(m,n)=(b\ell,a\ell)$。同频方差 $1/180$ 也由直接积分得到。异奇偶时奇数项变负，比例为 $2/16-1=-7/8$。这个公式保留所有二阶共振，(5) 则看所有阶数下的短关系。

## 5　用法和局限

二选一差 $h$ 对应两张 0/1 表，正负两端可剔除共同项。若报告是逐约数计数、目标是素数行数，取所有可改动的真实地址作 J。$U=X^{1-1/K+o(1)}$、固定 $K$，每行规模 $O(X)$ 时，报告代价至多 $O(U\log X)$，相对 $X/\log^C X$ 为小阶。若能在真实地址上给出 (4) 的关系，或直接给 $Q_J$ 下界，便能从拟合一次得到许多同报告下的整数素数计数。每个 $h_i$ 必须保持**所有**报告，包括整窗总数；投影度数接近或有实数核不能自动代替模一误差。WIND 的第二个反例只有 0/1 列、列重至多 4、报告数为对数级。

在这个用途里，差距输出不指定得分最小者为零，也不指定实现它的子表。若要固定某个报告，必须另有 $P_y$ 的下界或采用该报告上的独立编码。普通 Bernoulli 重加权只提供可选的输入分布。
