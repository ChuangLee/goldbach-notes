# X57　整数分拆的大因子与短除数的正交投影

[B]　[推过]　取任意固定非空开区间 $I\subset(0,1)$。对**每个充分大的偶数** $N$，
$$
 \#\{n\text{ 奇}: n/N\in I,\quad
             P^+(n)>N^{189/250},\quad P^+(N-n)>N^{189/250}\}
       \gg_I N .                                                     \tag{1}
$$
这里 $P^+$ 为最大素因子，$P^+(1)=1$。因此有正比例的有序分拆
$N=ap+bq$，$p,q$ 均为素数，两个奇余因子 $a,b<N^{61/250}$。用乘法大筛、素数倒数和及初等运算。下面给出一种可以在别的分布问题上重用的投影公式。

## 1　从给定整数到两个分拆

取固定非负 $w\in C_c^\infty(I)$，积分为 1。赋奇数 $n$ 权 $2w(n/N)/N$，再按总和归一。把 $n$ 的不同素因子记为一组点 $\pi$，点的位置是 $t_p=\log p/\log N$。另一端 $N-n$ 给 $\pi'$。可重排各点为递减列，补零，取任意联合弱收敛子列。以下 $\mathbb E$ 指其极限期望。两边各自的分布都是 $\mathrm{PD}(1)$，其所需性质只有
$$
 \sum_{t\in\pi}t=1\quad\text{几乎必然},\qquad
 \mathbb E\!\!\!\!\sum_{\substack{t_1,\ldots,t_k\in\pi\\\rm distinct}} f(t_1,\ldots,t_k)
   =\int_{\sum t_i<1} f(t_1,\ldots,t_k)\prod_i \frac{dt_i}{t_i}.       \tag{2}
$$
不同是指选择不同的点。固定下限 $\epsilon>0$ 时至多有 $1/\epsilon$ 个点。这些阶乘矩确定该截断分布。第一个式子由一阶矩和总和不超过 1 得到。第二式对支撑离零与单纯形上边界有正距离的连续函数，由数整数倍和 Mertens 求和直接得出。删边界时用整数倍数至多 $N/\prod p_i$ 的上界，故正距离可以趋零。由此任意这样的子列都有相同边际。允许先指定 $k$ 个点的坐标再读剩余点，按阶乘矩加权时剩余点的同一公式把总长上限换成 $1-\sum_i t_i$。这是在 (2) 里多取若干个点，首先对全部点有正下限时可直接检验。右边非负或绝对可积时再作极限。

记 $b=1/2$。令 $\mathcal V$ 是常数和以下各函数在单端 $L^2$ 内的闭线性包
$$
       A_f(\pi)=\sum_{\substack{t_1,\ldots,t_k\in\pi\\\rm distinct}}
                              f(t_1,\ldots,t_k),\qquad \sum_i t_i<b,
$$
先用连续函数，支撑离各边界有正距离。定义输入的是每个子集的总长度，包括任意固定阶。

**分离引理。** 对任意 $A\in\mathcal V$ 及另一端任意平方可积的形状函数 $F$，
$$
           \mathbb E[A(\pi)F(\pi')]=\mathbb E A\ \mathbb E F.          \tag{3}
$$
两端可交换。这里用的是线性空间，平方或正部未必还在 $\mathcal V$。

证明只需处理两种阶乘和，第二端的总长可达 $1-\epsilon$。截去第二端靠 1 的薄带，代价由 (2) 与点数上界控制。把函数用固定小盒的张量积逼近，端点落在零测集。写 $d$ 为短侧若干不同素数的积，$P$ 为另一侧的乘积，$N-n=P a$。两者各自的系数为 $O_k(1)$。这些参数满足
$$
    N^\epsilon\le d<N^{1/2-\epsilon},\qquad
    N^\epsilon\le P<N^{1-\epsilon}.
$$
固定阶 $0$ 直接用边际。含有整除 $N$ 的素数的 $d$ 可按短侧边际删去，因 $p>N^\epsilon$ 时这样的素数只有 $O_\epsilon(1)$ 个。以下 $(N,d)=1$，且 $d$ 奇。需处理 $Pa\equiv N\bmod d$、$a$ 奇。主特征在合并 $a$ 的区间后给
$$
 \frac{1}{\varphi(d)}\sum_{\substack{a\ {\rm odd}\\(a,d)=1}}w(1-Pa/N)
        =\frac{N}{2Pd}+O_w(\tau(d)/\varphi(d)).
$$
另须 $(P,d)=1$。主项中删去共同素数的代价 $o(N)$，由 $\sum_{p>N^\epsilon}1/p^2=o(1)$。误差和也为 $o(N)$，因 $P$ 留有固定幂的余量，$\sum_{d\le N} \tau(d)/\varphi(d)\ll \log^{O(1)}N$。

非主特征按本原导子 $r$ 分，$d=rs$ 平方自由，$r\ge N^\epsilon$。固定 $s$，把 $(aP,s)=1$ 分给两个系数。将 $P\asymp U,\ a\asymp V,\ r\asymp R$ 作二倍分段，$UV\asymp_w N$，用 Mellin 反演分离 $w$，其相位系数有界，总变差有界。对本原特征分别应用乘法大筛和 Cauchy。每个盒的绝对上界为
$$
 \ll \frac{1}{\varphi(s)R}
          \big((U+R^2)U(V+R^2)V\big)^{1/2}.
$$
与 $N/\varphi(s)$ 的比值 $\ll_w (R^{-2}+U^{-1}+V^{-1}+R^2/(UV))^{1/2}$ 为固定负幂。求和 $\sum_{s\le N}1/\varphi(s)\ll\log N$ 与所有盒仍有节约。由固定截断上有界点数，阶乘和张成的空间可逼近任意截断形状的 $L^2$ 函数，再令下限趋于零。两边边际固定，用 Cauchy 取极限即得 (3)。证明也适用于给定固定全长子区间和任意上述光滑权。

## 2　投影的两个显式公式

若 $\pi$ 有点 $x>b$，称此点为大点，其余点为余因子。大点至多一个。写 $B$ 为有大点，$S$ 为没有大点。给 $\phi\in L^2(b,1)$ 设
$$
  F_\phi=x\phi(x)1_B,\qquad h=\int_b^1\phi(u)\,du,\qquad
  P_\phi=\operatorname{proj}_{\mathcal V} F_\phi.
$$
则
$$
 \boxed{\begin{aligned}
  P_\phi\big|_B
   &=\int_b^x \phi(u)\,du+(x-b)\phi(x)+\sum_{t\in\pi\setminus\{x\}} t\phi(x+t),\\
  \mathbb E P_\phi^2 &=h^2+\int_b^1 (x-b)\phi(x)^2\,dx .
 \end{aligned}}                                                     \tag{4}
$$
特别地 $P_1=F_1$，因 $F_1=1-\sum_{t\le b} t$。投影的正部不需要从小模数据单独恢复。

先证指数基 $\phi(x)=e^{-z(1-x)}$，$z>0$。对有限子集 $A\subset\pi$ 写 $s_A=\sum_{t\in A}t$，取
$$
 P_z=-\frac{e^{-bz}}{z}
       +\sum_{A:\,s_A\le b}(z^{-1}+b-s_A)\prod_{t\in A}(e^{-zt}-1).   \tag{5}
$$
包括空集。所有绝对值乘积之和至多 $\prod_t(1+zt)\le e^z$。先删小点、再截去靠边的集合可以在 $L^2$ 下逼近。非空集合总长等于 $b$ 的概率为零。故 $P_z\in\mathcal V$。

令 $v\ge0$。有
$$
 \sum_{k\ge0}\frac1{k!}\int_{\sum_i t_i\le v}
   (z^{-1}+v-\textstyle\sum_i t_i)\prod_i(e^{-zt_i}-1)\frac{dt_i}{t_i}
    =z^{-1}.                                                        \tag{6}
$$
对 $v$ 作 Laplace 变换，变量 $w>0$，左边变成
$$
  ((zw)^{-1}+w^{-2})
        \exp\!\int_0^\infty e^{-wt}(e^{-zt}-1)\frac{dt}t
      =((zw)^{-1}+w^{-2})\,\frac{w}{w+z}=\frac1{zw}.
$$
在有限 $v$ 上积分级数一致绝对收敛，变换可逐项作，故 (6) 成立。

固定一个短侧取样的点集 $D$，其长度 $s_D<b$。对 (5) 的每项按 $C=A\cap D$ 分开，剩余点可用总长 $1-s_D>b$ 的阶乘矩。因 $v=b-s_C\le b$，(6) 正好把未指定的部分积分成 $1/z$。对 $C\subset D$ 求和后得到
$$
   \frac{e^{-zs_D}-e^{-bz}}{z}
      =\int_b^{1-s_D}\phi(u)\,du .
$$
这是同一批指定点下 $F_\phi$ 的平均，因余下可选大点的强度为 $du/u$。对 $D=\emptyset$ 也成立。与所有短侧取样内积相同，证明了 (5) 为投影。

在 $B$ 上，式 (5) 中的 $A$ 正好是余因子点集的所有子集。乘开得到
$$
 -e^{-bz}/z+(z^{-1}+b)e^{-z(1-x)}
           -\sum_{t\ne x} t(e^{-zt}-1)e^{-z(1-x-t)},
$$
即 (4) 第一式。给定 $x$ 后，其右边的均值为 $h+(x-b)\phi(x)$。用 $\mathbb E P_\phi^2=\mathbb E F_\phi P_\phi$ 得第二式。指数函数的线性张成稠密于 $L^2(b,1)$。求和项在该范数下连续，因为其平方至多 $\sum_{t\ne x}t|\phi(x+t)|^2$，用 (2) 积分即有界。故 (4) 一般成立。

取 $R_\phi=F_\phi-P_\phi$。由 (4)
$$
 R_\phi\big|_B=b\phi(x)-\int_b^x\phi(u)\,du-\sum_{t\ne x}t\phi(x+t),
 \qquad
 \mathbb E R_\phi^2=b\int_b^1\phi^2-h^2.                             \tag{7}
$$
例如 $\phi=1_{(\alpha,1]}$ 时，大点超过 $\alpha$ 的余项恒为 $\alpha-b$。大点在 $(b,\alpha]$ 时余项是满足 $x+t>\alpha$ 的那些 $t$ 的负和。二维分布没有保留这份余因子信息。

## 3　在剩下的光滑部分只估一个正部

令 $H=\{x>\alpha\},\ M=\{b<x\le\alpha\},\ p=1-\alpha,\ m=\log(2\alpha),\ s=1-\log 2$。用 $\alpha\ge3/4$。以下取 $0\le\phi\le C$ 支撑于 $(\alpha,1]$。在 $B$ 上 $0\le P_\phi\le C$，在 $M$ 上 $\mathbb E[1_M P_\phi]=mh$。记
$$
 A=\mathbb E[1_S P_\phi],\qquad D=\mathbb E[1_S P_\phi^2].
$$
则有
$$
\begin{aligned}
 A&=\int_\alpha^1 (1/(2u)-\log 2)\phi(u)\,du,\\
 D&=\int_\alpha^1 \big[u(1-\log(2u))-1/(4u)\big]\phi(u)^2 du\\
  &\quad+\int_\alpha^1\int_\alpha^1
   \left[-1+\frac1{2u}+\frac1{2v}+\log(u+v-1)\right]\phi(u)\phi(v)\,du\,dv.
\end{aligned}                                                       \tag{8}
$$
第一式由大点条件均值扣除。第二式由 (4) 扣去大点条件二阶矩。具体地，给定 $x$ 后式 (4) 中最后一项的条件方差为
$$
 \int_x^1(u-x)\phi(u)^2du
 -
 \iint_{\substack{x<u,v<1\\u+v>1+x}}\phi(u)\phi(v)\,du\,dv .
$$
这来自 (2) 的对角和二点项。再用 $dx/x$ 积分，最后一项给 $\log(2(u+v-1))$，因 $u,v\ge\alpha\ge3/4$，下端不需截断。合并同类项即得 (8)。

令 $F'=x'1_{H'}$ 为另一端大点超过 $\alpha$ 的质量，取没有大点时为零。由 (3) 有 $\mathbb E P_\phi F'=hp$。又 $0\le F'\le F'_1$，而 $F'_1\in\mathcal V$，故给定第一端完整形状后 $\mathbb E[F'\mid\pi]\le b$。用 (8) 计算光滑部分的正部上界，
$$
 hp\le C\,\Pr(H,H') + b\,mh+\frac b2\big(A+\sqrt{sD}\big).
$$
于是有单侧测试的下界
$$
 \boxed{\quad
  4C\,\Pr(H,H')\ \ge\
    (4p-2m)h-A-\sqrt{sD}.\quad}                                      \tag{9}
$$
同一推导对不对称阈值成立，只把 $p$ 换成另一侧的上端长度即可。

取 $\alpha=189/250$，
$$
   \phi(u)=1+\frac45\left(\frac{u-\alpha}{1-\alpha}\right)^3
       \quad(\alpha<u\le1).
$$
(9) 右端大于 $0.0005$，有理数核查与误差界见 [certificate.py](certificate.py)。因此每个子列极限都有同一严格下界。边界为零测集，得到原整数上固定区间的 (1)。给定任意固定 $I$，分拆数再除以权重上界即可。

## 4　保留和丢失的信息

两端只各保留一个按对数抽样的素因子，短侧大筛及行列总和给出的对称阈值是 $3/4$。其极端模型能在大点区域把所有超过 $3/4$ 的质量送到另一边的中段。式 (4) 用相同的大筛再带入任意总长小于一半的多点读数，排除了这个模型。即便两端均有大点，余因子仍给出了额外信息。式 (1) 允许正幂量级的余因子，逐点双素数要求两边余因子都等于 1。
