# 单方向的极值对全部非零正归一化相同

[B] 交叉审阅，已见 HYPER 的 Rado 选取和整侧扰动。[推过] [首元一的构造](HYPER.md)。

令 $0\ne\delta\in\mathbb R^\Omega$ 总和为零，有 $p,q$ 个正负项，重排符号令 $p\le q$。置 $r=\lceil\sqrt{p+q-1}\rceil$，$D=\lceil\sqrt{|\Omega|-1}\rceil$。**任给 $d\ge D$ 和非零 $F\succeq0$ 属于 $\mathrm{Herm}_d$**，规定 $M_x\succeq0$ 且 $\operatorname{tr}(FM_x)=1$，关系空间恰为 $\mathbb R\delta$。则

$$
\min\sum_x(\operatorname{rank}M_x-1)=(r-p)_+ .
$$

$d<D$ 时张成维数不够。因而最少共同块阶和最少额外维数同时达到。首元一对应 $F=e_0e_0^*$，普通迹一对应 $F=I_d$。下界沿用共同和的像与秩和。下面证明上界中需要的局部性。

## 1　把两个概率向量同时作为参数

删去零系数并将两侧质量各归一。记目标为 $y^0=(a^0,b^0)$，在两个开概率单纯形的乘积内变动 $y=(a,b)$，每侧删末坐标作局部坐标。固定单位向量 $v\in\mathbb C^r$。存在 $y^0$ 的邻域以及其上的光滑 POVM 对 $E_i(y),E'_j(y)$，使两和均为 $I_r$，并集只有这一条关系，总秩 $\max(p,r)+q$，且 $v^*E_i(y)v=a_i$、$v^*E'_j(y)v=b_j$。当 $r=1$ 时两侧各一个恒等，直接成立。

在 $y^0$ 按 HYPER 的构造固定分组、两侧初始基和 Rado 所选向量。以下对每侧独立做，均保留同一 $v$。记该侧有 $n$ 项，目标概率为 $y_\ell$。

* 当 $n\le r$，先固定各项要合并的基投影个数 $s_\ell\ge1$，总数 $r$。将 $y_\ell$ 依固定正比例分成 $s_\ell$ 份。$n=r$ 时各份均为原项。以所有子质量的正平方根为坐标列 $x(y)$。最后每一项取其对应的基投影之和。由此 $p<r$ 时可任意分配小侧的 $r-p$ 个额外秩单位。
* 当 $n>r$，将 $n$ 项按个数尽量均分为 $r$ 组，组质量 $m_j(y)$，置 $x_j(y)=\sqrt{m_j(y)}$，$c_\ell(y)=\sqrt{y_\ell/m_j(y)}$。固定每组一个保留项，其余叫新增项。

两种情形的 $x(y)$ 都是光滑实单位向量。令 $x_0=x(y^0)$，初始酉基矩阵 $U_0$ 满足 $U_0 x_0=v$。取

$$
 K=x_0 x(y)^T-x(y)x_0^T,\qquad
 R=I+K+\frac{K^2}{1+x_0^T x(y)},\qquad U(y)=U_0R .
$$

直接相乘有 $R^TR=I$ 和 $R x(y)=x_0$。故新基 $e_j(y)$ 使 $v$ 的坐标精确为 $x(y)$。过渡矩阵无零项只需在中心成立。

对 $n>r$ 的每个新增项，保持原来选定的 $z_\ell\in v^\perp$ 在公共空间中不动。组内保留项取 $z_{\rm keep}(y)=-\sum_{\ell\ne{\rm keep}}c_\ell(y)z_\ell/c_{\rm keep}(y)$。对每侧用自己的 $Z(y)=\sum_{\ell} z_\ell(y)z_\ell(y)^*$。定义

$$
 f_\ell(y,t)=(I+t^2 Z(y))^{-1/2}\big(c_\ell(y)e_j(y)+t z_\ell(y)\big),
 \qquad E_\ell(y,t)=f_\ell(y,t)f_\ell(y,t)^*.
$$

组内一阶项相消，故各侧外积和精确为 $I$。$Z(y)v=0$，故结果的 $v$ 权重精确为 $y_\ell$。正定矩阵逆平方根在此光滑，也可用 $t$ 小时的幂级数。先在 $y^0$ 选好同一足够小的 $t_0>0$，使 HYPER 验出的 $p+q-1$ 阶子式非零。此后固定 $t_0$。在 $y^0$ 附近该子式仍非零，所有规定的秩由构造保持。这样不用随 $y$ 重新做 Rado 选择。

## 2　改用满秩或任意中间秩的归一化

令 $h=\operatorname{rank}F$，$s=\min(h,r)$。取含 $v$ 的秩 $s$ 正交投影 $P$，令

$$
 \rho_\varepsilon=(1-\varepsilon)vv^*+\varepsilon P/s .
$$

把两套 POVM 在 $\rho_\varepsilon$ 上的读数合为 $G(y,\varepsilon)=(\operatorname{tr}(\rho_\varepsilon E_i(y)),\operatorname{tr}(\rho_\varepsilon E'_j(y)))$。两侧和各为一，删去各末项即可使用普通实坐标。此表达式对小的正负 $\varepsilon$ 都光滑，负侧无需物理正性。因为 $G(y,0)=y$，其关于 $y$ 的导数在中心为恒等。由隐函数定理，所有充分小正 $\varepsilon$ 都有 $y(\varepsilon)$ 使 $G(y(\varepsilon),\varepsilon)=y^0$。此时 $\rho_\varepsilon$ 秩恰为 $s$。

取单射 $J:\mathbb C^r\to\mathbb C^d$ 使 $J^*FJ=\rho_\varepsilon$。在各自特征基内，把 $s$ 个正方向配对，按特征值比的平方根伸缩，再将 $r-s$ 个零方向嵌入 $\ker F$。这可行，因为 $r-s\le d-h$。若 $h>r$，只用其中 $r$ 个正方向，其他方向补零。矩阵的秩和线性关系均保持。普通迹一且 $d=r$ 时可直接取 $J=\rho_\varepsilon^{1/2}$。令

$$
 M_i=J E_i(y(\varepsilon))J^*/a_i^0,\qquad
 M'_j=J E'_j(y(\varepsilon))J^*/b_j^0 .
$$

归一化恰为一，且唯一关系的两侧权重是**原始** $a^0,b^0$。这一步必须除以目标质量。

## 3　零项和共同实现

零系数项可在同一 $d$ 内补。集合 $\{xx^*/(x^*Fx):x^*Fx>0\}$ 实张满 $\mathrm{Herm}_d$，因为任何消去它的 Hermitian 二次型在非空开集上恒零。每次挑当前张成空间外的一个秩一格，直到维数 $|\Omega|-1\le d^2$。加权复制地址时按等价类合并后再计 $D$，类内差本身也盲，严格的单方向关系在商地址上表述。

因此完整行列表的任一非零平衡方向，首元一和迹一单独都无需额外维数，甚至可分别使用最小公共块阶 $\lceil\sqrt{mn-1}\rceil$。要求同一张表保留全部方向且没有其他关系时，在 $m,n\ge5,\ m+n\ge12$ 的范围，首元一的额外维数是 $mn-\max(m,n)$，迹一的额外维数是 $mn-1$，两者相差 $\max(m,n)-1$。共同表的此项比较允许自由选择共同块阶。

## 审阅细节

HYPER 的同侧 $k<r$ 个组的商维余量为 $(k-1)(r-k-1)\ge0$。两侧均有新增项时，所需副本数的向上取整和至多 $2+\lfloor((r-1)^2-2)/r\rfloor=r-1$。当 $k=r$，产生该批方向的一侧必含全部基投影，故投到商后确实张满。Rado 的地面集可直接取各方向空间的任意有限基的并，副本数计重。统一的小 $t$ 由一个非零子式给出，不需交换极限和选择。

[数值] 在有 NumPy 的 Python 环境运行 `python3 -B hypercheck.py`，参考输出为 `hypercheck.json`。固定随机种子直接取新增方向，随后用同一套方向校正两列概率，检验 10 组共 32 个归一化实例，包括奇异权重、满秩权重、h>r 和补零。实坐标张成秩按奇异值阈值 1e−10 检查，样本最小正奇异值约 1.9e−6。另在 2≤r≤31 核两侧向上取整和商空间计数，共 231360 组。随机取方向只用于这些样本，存在性由上文论证。
