# X71　同一个标签反复进入高阶表

2026-12-16 [B]　[推过]。这里的行、列乃至所有位置必须用同一份划分，目标是整个可达集的双向逼近。用一次凸化同时产生全部测试，最后匹配的是一份真实标签。交换方法沿用 [Bender–Krauthgamer 引理 2.7](https://arxiv.org/pdf/2611.03205#page=12) 的增广思想和 [X65](../X65/HAUSDORFF.md)。稠密约束固定阶与固定字母表的精度指数已有 [Bei–Wu 定理 3](https://arxiv.org/pdf/2611.03468)，本文另证一般向量可达集版。量子情形见 [THERMAL](THERMAL.md)。

## 1　问题

$E\ne0$ 是实 Banach 空间。总体 $V=[N]$，在每个有序 $k$ 元组上给一个 $W(x_1,\ldots,x_k)\in E$。有重合顶点时取零。设 $2\le k\le q\le N$，$1\le p\le\infty$。$\|W\|_{p,*}$ 是在有序互异元组的均匀分布下取的 $L^p$ 范数。记 $b=\min(p,2)$，$\epsilon_i$ 为独立公平符号，沿用 [X65](../X65/HAUSDORFF.md) 的模量
$$
 R(u)=\sup_{(u^{-1}\sum_i\|v_i\|^p)^{1/p}\le1}
                                  \mathbb E\|\sum_{i=1}^u\epsilon_i v_i\| .
$$
$p=\infty$ 时按最大值。一个分数标签 $f$ 为每个顶点给定 $\Delta_m$ 中的一点，即 $m$ 个非负分量之和为 1。纯标签取其中一个标准基向量。对非空 $A\subset V$，令
$$
 \Gamma_A(f)_{\mathbf a}=|A|^{-k}\sum_{\mathbf x\in A^k} W(\mathbf x)
                  \prod_{\ell=1}^k f(x_\ell,a_\ell),\qquad \mathbf a\in[m]^k.
$$
输出表用 $\ell^1(E)$ 范数，所有格的向量范数之和。记 $K_A$ 为 $f$ 跑遍分数标签或跑遍纯标签所给的集合，两种口径分别比较。$S$ 均匀无放回取 $q$ 点。则
$$
 \boxed{\mathbb E d_H(K_S,K_V)
         \le C m k^{2-1/b}\,\frac{R(q)}q\,\|W\|_{p,*}.}                  \tag{S1}
$$
$C$ 为绝对常数。对分数标签，还可在右边乘 $(1-q/N)^{1/b}$。$d_H$ 是 Hausdorff 距离。可达集合无须凸。对给定的 $E,p,k,m,q$，$N$ 和 $\|W\|_{p,*}\le1$ 的对称核可自由选时，最坏期望距离至少 $cR(q)/q$，$c>0$ 也绝对。这里没有声称 $m,k$ 的代价尖锐。

用 $q^k$ 归一为了让论证中不同总体的概率积精确相消。若改用 $(q)_k=q(q-1)\cdots(q-k+1)$，对每个总体改变的期望距离至多 $(1-(q)_k/q^k)\|W\|_{p,*}$，取整版本也成立。两种口径的无条件上界相差至多 $k(k-1)\|W\|_{p,*}/q$。

## 2　把整张表压到一次匹配

令 $P_A$ 为顶点均匀平均，$\langle f,h\rangle(x)=\sum_a f(x,a)h(x,a)$。作测试集 $\mathcal H_\ell$。先选每格各一个 $\lambda_{\mathbf a}\in E^*$，$\|\lambda_{\mathbf a}\|\le1$，再对每个 $j\ne\ell$ 选独立的分数标签 $u_j$。允许各点总质量至多一。置
$$
 h_\ell(x,a)=\mathbb E_{\mathbf y}\sum_{\mathbf c\in[m]^{k-1}}
  \lambda_{\operatorname{ins}_\ell(\mathbf c,a)}
  (W(\operatorname{ins}_\ell(\mathbf y,x)))\prod_{j\ne\ell}u_j(y_j,c_j).
$$
$\operatorname{ins}_\ell$ 在位置 $\ell$ 插入一项，其余位置仍用原来的编号。$j<\ell$ 按 $P_S$，$j>\ell$ 按 $P_V$ 独立平均。各 $h_\ell$ 作 Minkowski 和，再取凸包，记 $\mathcal H$。只用有限张量值的线性包，测试均可在有限维紧集进行。对标签 $f$ 在样本、$g$ 在总体，将 $\Gamma_S(f)-\Gamma_V(g)$ 各位置逐个替换，取输出对偶，得
$$
 \|\Gamma_S(f)-\Gamma_V(g)\|\le
       \sup_{h\in\mathcal H}\{P_S\langle f,h\rangle-P_V\langle g,h\rangle\}.
                                                                        \tag{S2}
$$
同一个 $g$ 必须服务全部位置。固定 $f$，右边先对 $g$ 取下确界。因右端表达式双线性加仿射项，有限维紧凸极小极大定理允许交换 $\inf_g,\sup_h$。再对 $f$ 取上确界得到 $\sup_{h\in\mathcal H}(P_S-P_V)M(h)$，其中 $M(h)(x)=\max_{a\le m}h(x,a)$。交换两端角色同理，$\mathcal H=-\mathcal H$。故分数标签距离不超过
$$
             \sup_{h\in\mathcal H}|(P_S-P_V)M(h)| .                      \tag{S3}
$$
只有测试集合取了凸包。输出集合的凸包会额外允许随机混合多份划分。

## 3　交换一部分配对

取独立同律 $S'$，Jensen 将 (S3) 在期望中上界为换 $P_V$ 成 $P_{S'}$ 的表达式。设 $M_0=|S\setminus S'|$，若零则本项为零。否则把 $S\setminus S'$ 与 $S'\setminus S$ 均匀随机配对。均匀取其中 $s=\lceil M_0/k\rceil$ 对。固定 $S,S'$ 及配对，全部差的和等于所取差的和乘 $M_0/s$ 再取期望。上确界移入期望。

关键在此时改变测试集合。对 $\ell$ 之前的每个位置，把平均域扩大至 $U$，即 $S$ 加上所取的 $s$ 个同伴，分母仍用 $q$。因允许零标签，新测试 $\mathcal H^+$ 包含 $\mathcal H$。配对中每对独立交换两端，$U$ 不变，$\mathcal H^+$ 不变。给定交集、未选的定向对及所选未定向对时，所选方向是独立公平符号。写选定对为 $(X_i,X_i')_{i\le s}$，下一式在 $M_0$ 固定下取其余平均。先分开差的两半，再将绝对值拆为两个单侧上确界。由对称性和 $0\in\mathcal H^+$，(S3) 的相应期望至多为
$$
   \frac{4M_0}{s q}\mathbb E\sup_{h\in\mathcal H^+}
                              \sum_{i=1}^s\epsilon_i M(h)(X_i).         \tag{S4}
$$
$X_i$ 可取带随机方向的第一端，$\epsilon_i$ 另取独立符号。只选部分对保证 $((q+s)/q)^{k-1}\le e^2$。若选全部且将每个早期位置都扩充，就会出现 $2^{k-1}$。

对任意确定的向量值函数族，
$$
 \mathbb E_\epsilon\sup_h\sum_i\epsilon_i M(h)(X_i)
 \le\sum_{a=1}^m \mathbb E_\epsilon\sup_h \sum_i\epsilon_i h(X_i,a).
                                                                        \tag{S5}
$$
用 $\max(u,v)=(u+v+|u-v|)/2$，对绝对值用 [X65 CUT (2)](../X65/CUT.md)，再按 $m$ 归纳。各单侧线性上确界可直接拆回 $k$ 个原来集合。固定 $\ell$、其余 $k-1$ 个顶点 $\mathbf y$，先对 $i$ 合计，再按所有颜色乘积的质量至多一，得每个被积函数的上界
$$
       \left\|\sum_{i=1}^s\epsilon_i W(\operatorname{ins}_\ell(\mathbf y,X_i))\right\|.
$$
把扩充域改成均匀概率后外乘 $((q+s)/q)^{\ell-1}\le e^2$。在随机配对与其余位置的取点中，置换对称性使每个 $i$ 对应的元组为均匀互异或有重复。有重复时核取零。于是先用 $R(s)$，再用 Jensen，(S4) 至多为
$$
                    4e^2 mk\,\frac{M_0}{sq}R(s)\|W\|_{p,*}.
$$
这一步只需取平均的矩相同，元组之间无需独立。$p=\infty$ 直接用最大值。

对 $s\le q$，补零并改尺度给 $R(s)\le(s/q)^{1/p}R(q)$。把原向量组重复 $h=\lfloor q/s\rfloor$ 份再补零，每组符号和的绝对一阶矩至少 $\sqrt{h/3}$，由二、四阶矩插值。条件于各组总和的符号再用 Jensen 给 $R(s)\le\sqrt{6s/q}\,R(q)$。合并有
$$
      (M_0/s)R(s)\le\sqrt6\, k^{1-1/b}(M_0/q)^{1/b} R(q).
$$
最后 $\mathbb E M_0/q=1-q/N$，由凹性得 (S1) 的分数标签版。

## 4　同一个分数标签取整

在给定 $A$ 上，令 $n=|A|$。按分数标签 $f$，对每个顶点独立产生一个颜色 $L_x$，记输出的纯标签为 $\widehat f$。用 (S2)，其中所有坐标平均在同一个 $A$ 上，故
$$
 \mathbb E_L\|\Gamma_A(\widehat f)-\Gamma_A(f)\|
 \le n^{-1}\mathbb E_L\sup_{h\in\mathcal H_A}
       \sum_{x\in A}\left(h(x,L_x)-\mathbb E_{L'_x} h(x,L'_x)\right).
$$
以独立副本对称化，得到 $2/n$ 乘 $\mathbb E\sup_h \sum_x\epsilon_x h(x,L_x)$。把指示 $1_{L_x=a}$ 视为给定系数，用收缩及 (S5) 后面的线性上界，得
$$
    d_H(K_A^{\rm pure},K_A^{\rm frac})
       \le 2mk\,R(n)\,\|W|_{A^k}\|_{p,*}/n .
$$
右侧与 $f$ 无关，每个 $f$ 取一个好实现就够。对样本 $A=S$，矩范数的期望至多 $\|W\|_{p,*}$。对总体 $A=V$，$R(N)/N\le2R(q)/q$，把 $N$ 项分成至多 $\lceil N/q\rceil$ 段，尾段补零，依次用三角不等式与 Hölder 即得。三角不等式闭合 (S1)。

## 5　与模量同阶的下界

所有颜色格之和是有序总体平均，任何同份分数或纯标签均给同一个值，该线性映射范数至多一。取 $q$ 个向量 $v_i$ 接近实现 $R(q)$。在 $N$ 个顶点上等量分配 $\pm v_1,\ldots,\pm v_q$，$N$ 为 $2q$ 的倍数，顶点值记 $v(x)$。对互异元组取
$$
 W(\mathbf x)=\frac1k\sum_j v(x_j).
$$
$\|W\|_{p,*}\le1$。总体和为零，样本和为 $\alpha q^{-1}\sum_{x\in S}v(x)$，$\alpha=(q)_k/q^k$。固定 $q$ 令 $N\to\infty$ 得独立有放回的极限。各组第 $i$ 个向量的符号和记 $D_i$。其绝对值的均值至少等于恰取一次的概率 $(1-1/q)^{q-1}\ge 1/e$。给定全部绝对值，组符号独立公平，零项可补独立符号，故 Jensen 得样本期望范数下界 $\alpha R(q)/(eq)$，这里已对向量组取上确界。若 $\alpha<1/2$，改用常值单位向量核，极限差 $1-\alpha\ge1/2\ge R(q)/(2q)$。这也涵盖 $k$ 随 $q$ 增长的情形。

## 6　不同目标的代价

若只要稠密约束的值，每个有序元组依字母组合给一个绝对值至多 1 的报酬 $w(\mathbf x,\mathbf a)$。令 $E=\ell^\infty([m]^k)$，用同色格对应分量求和，范数至多一。按符号和的标量次高斯界逐分量合并，$p=\infty$ 时
$$
          \frac{R(q)}q\le\sqrt{2\log(2m^k)/q}.
$$
故同份标签的最优值期望误差为 $O(m k^2\sqrt{\log(2m)/q})$。若只比较最优值，纯与分数最优恰相同，因为无重复顶点，每点独立取整对该线性目标无偏。若报酬对所有格还是一个约束族，在 $E$ 中多加相应指标，全部目标的近似由同一个匹配实现。

这里 (S5) 仍线性支付 $m$。若只改变 $E$ 的表示，它不会跟随上述 $\sqrt{\log(2m^k)}$ 自动缩小。要获得 [Bei–Wu §8](https://arxiv.org/pdf/2611.03468#page=32) 所问的同时多项式阶数、多对数字母与平方精度，须在遇到 $\max_a$ 时找到更省的方式。X73 单独处理此步。
