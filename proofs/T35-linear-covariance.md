# T35　线性部分的伸缩二阶矩

[猜想] 条件定理，完整证明草稿，待独立审稿。GRH 按题设使用。本文对**零点对角项**求到 $o(1)$，再给出使它等于题中 $N$ 平均的精确条件。所有零点按重数计。$d=1$ 包含 Riemann ζ 函数。本文不使用关于移位素数对的猜想。

## 1　平均与结论

取一个有正密度的偶数剩余类 $N\equiv c\bmod m$，把 $2$ 并入 $m$。取非负光滑权 $w(N/X)$，支撑在 $[1,2]$，积分非零。$E_X$ 表示层内按此权归一化的**整数**平均。写
$$
\langle f\rangle=\frac{\int w(u)f(Xu)\,du}{\int w(u)\,du},\qquad t(x)=\log\sqrt{x}.
$$
证明也适用于固定紧区间 $[a,b]\subset(0,\infty)$ 上的有界变差权，特别是实验的矩形窗。每一对取同一个 $Q=Q(N)=\sqrt N$，$d\le Q$ 自带取整。原始矩记作
$$
P_k(X)=E_X\!\left[\ell_Q(N)\ell_Q(kN)W_k(N)\right],\qquad
W_k(N)=\sqrt{\mathfrak S(N)\mathfrak S(kN)} .
$$
本原特征在非单位上取零。为指定 $\ell$ 里一次零点和的求和法，每项先乘 $f_T(\gamma)=\exp(-\gamma^2/T^2)$，对固定 $X$ 先令 $T\to\infty$。这是对称显式公式的取值，在素数幂端点取左右均值。具体地，对 $-L'/L$ 的 Perron 公式移线，除零点外的极点和琐零项在 $u=\log N>0$ 处光滑。零点分布 $\sum e^{i\gamma u}/\rho$ 与归一化的阶梯函数 $-e^{-u/2}\sum_{n\le e^u}\Lambda(n)\chi(n)$ 相差这些光滑项。乘 $f_T$ 即在 $u$ 中用偶高斯近似恒等核卷积，故极限存在。这里只需逐个固定 $d,N$ 取极限。

**条件定理** [猜想，完整证明草稿，待独立审稿]。设 $k\ge2$ 固定。在 GRH 和第 2 节的 $H_k(w,c,m)$ 下，
$$
 P_k(X)=-\frac{4\Lambda(k)}{\sqrt k}\lambda_k\langle t\rangle+C_k+o(1).
 \tag{1}
$$
在 GRH 和 $H_1(w,c,m)$ 下，
$$
 P_1(X)=2\langle t^2\rangle+4g\langle t\rangle+V+o(1),
 \qquad g=-\gamma_E-\log(2\pi).
 \tag{2}
$$
$\lambda_k$ 是层内 $\sqrt{\mathfrak S(N)/\mathfrak S(kN)}$ 的平均。若层已固定各奇 $p\mid k$ 的整除状态，它就是题中的比值。$C_k,V$ 的收敛公式是 (7)、(8)。改以 $t_X=\log\sqrt X$ 作自变量时，令 $m_j=\int w(u)(\tfrac12\log u)^jdu/\int w$。式 (1) 的常数是 $C_k-4\Lambda(k)\lambda_k m_1/\sqrt k$，式 (2) 是
$$
 2t_X^2+(4m_1+4g)t_X+V+2m_2+4g m_1+o(1).
$$
这也指定了随窗口平移产生的全部常数。任意有限个剩余类的并按其自然密度加权，**对原始矩**逐类相加即可。

## 2　对角化到底假设了什么

用 $i=(d_i,\chi_i,\rho_i,r_i)$ 标记每个零点的每一份重数，$\rho_i=1/2+i\gamma_i$（下标 $i$ 与虚数单位按位置区分）。设 $h_i=h(d_i)$，$\mu_i=\mu(d_i)$。只取奇无平方因子的导子。定义谱交叉项
$$
\begin{split}
 U_{X,T}={}&4\sum_{i\ne j}
 \frac{\mu_i\mu_j f_T(\gamma_i)f_T(\gamma_j)\overline{\chi_j(k)}k^{i\gamma_j}}
 {h_i h_j\,\overline{\rho_i}\rho_j}\\
 &{}\ \cdot E_X\!\left[W_k(N)\,{\bf1}_{\max(d_i,d_j)\le\sqrt N}
 \chi_i(N)\overline{\chi_j(N)}N^{i(\gamma_j-\gamma_i)}\right].
\end{split}
\tag{3}
$$
**额外假设 $H_k(w,c,m)$** 为 $\lim_{X\to\infty}|\lim_{T\to\infty}U_{X,T}|=0$。误差是绝对 $o(1)$，只知 $o(\log X)$ 不够。同一特征不同零点、重零的不同副本、跨特征同高零点和中央零点之间的非同一配对都在 (3) 内。固定 $T,X$ 时求和绝对收敛。若把第二个 $\ell$ 的截断单独改为 $\sqrt{kN}$，对角截断仍是 $\sqrt N$，(3) 中第二个导子指标须相应放宽。

**严格恒等式。** 特征与零点的共轭对合使 $\ell$ 为实数。把第一个因子写成共轭，展开有限平滑乘积。相同指标每份只取一次，两个 $\mu$ 相乘为 1，分母为 $|\rho|^2$。对角零点和绝对收敛（单位高度带内零点数 $\ll\log(2d(2+|T|))$）。固定 $X$ 后去平滑，得到
$$
 P_k(X)=D_k(X)+\lim_{T\to\infty}U_{X,T},\quad
 D_k(X)=\frac4{\sqrt k}E_X\!\left[W_k(N)
 \sum_{\substack{d\le\sqrt N\\(d,kN)=1}}^{\rm osf}\frac{B_d(k)}{h(d)^2}\right],
\quad
 B_d(k)=\sqrt k\sum_{\chi\bmod d}^{*}\overline{\chi(k)}
       \sum_{\rho_\chi}\frac{k^{i\gamma}}{1/4+\gamma^2}.
\tag{4}
$$
“osf” 表示奇无平方因子，$h(1)=1$。以下各节给 $D_k$ 的计算只用 GRH。对固定的非零频差 $\delta$，短窗中的 $N^{i\delta}$ 有因子 $X^{i\delta}\int w(u)u^{i\delta}du/\int w$，模长一般不趋零。特征在受限剩余类上也未必正交。因此简单零点或通常的线性无关假设本身都没有给出 (3)。长对数平均能消去固定有限个不同频率，但导子随 $\sqrt N$ 增长时还需统一控制整个尾部。[已知定理+出处] 单位高度带的计数界见 Fiorilli–Martin 命题 5.4（读到原文）。[原文 §5.2](https://arxiv.org/pdf/0912.4908#page=58)

## 3　可直接计算的常数

对奇素数 $p$，令 $t_p=(p-1)/(p-2)$，$\theta_p$ 为本层 $p\mid N$ 的概率。$p\nmid m$ 时 $\theta_p=1/p$。$p\mid m$ 时 $\theta_p={\bf1}_{p\mid c}$。定义
$$
\begin{aligned}
 u_p&=\begin{cases}1+\theta_p/(p-2),&p\nmid k,\\
       \theta_p t_p+(1-\theta_p)\sqrt{t_p},&p\mid k,\end{cases}
 &W&=2C_2\prod_{p>2}u_p,\\
 A_p&=\begin{cases}(1-\theta_p)/u_p,&p\nmid k,\\0,&p\mid k,\end{cases}
 &A(d)&=\prod_{p\mid d}A_p,\qquad
 \lambda_k=\prod_{p\mid k,\ p>2}\left(\theta_p+\frac{1-\theta_p}{\sqrt{t_p}}\right).
\end{aligned}
\tag{5}
$$
$W$ 是 $W_k(N)$ 的算术平均。令 $b_2=0$，$b_p=A_p/(p-2)$（奇 $p$），定义
$$
 H(s)=\prod_p(1-p^{-1-s})(1+b_p p^{-s}),\qquad
 H_0=H(0),\quad u=H'(0)/H_0,\quad v=H''(0)/H_0 .
 \tag{6}
$$
有限例外外 $A_p=(p-2)/(p-1)$，$b_p=1/(p-1)$。逐素数相乘给 $W H_0=\lambda_k$，特别是 $k=1$ 时 $W H_0=1$。这是从点值奇异级数过渡到层平均时的加权。对不限制奇因子的偶数且 $k=1$，$W=2$，$H_0=1/2$。

对 $(d,k)=1$ 设 $R_d(k)=B_d(k)+\Lambda(k)h(d)$（$k>1$），设 $R_d(1)=B_d(1)-h(d)(\log d+g)$。用 $\sum'$ 表示对奇无平方因子且 $(d,k)=1$ 求和，包括 1。所求常数为
$$
 \boxed{C_k=\frac4{\sqrt k}\left[
 W\sum_d'\frac{A(d)R_d(k)}{h(d)^2}
 -\lambda_k\Lambda(k)(\gamma_E+u)\right].} \tag{7}
$$
方差各符号均在 $k=1$ 重算。取第一 Stieltjes 常数 $\gamma_1=-0.07281584548\ldots$，则
$$
 \boxed{ V=4\left[W\sum_d'\frac{A(d)R_d(1)}{h(d)^2}
 +\gamma_1-\gamma_E u-\frac{v}{2}+g(\gamma_E+u)\right].} \tag{8}
$$
这是按导子分组后绝对收敛的级数。下节 (10)、(11) 把 $B_d$ 全部写成素数侧和初等函数。导数也可逐素数计算，
$$
 u=\sum_p\log p\left(\frac1{p-1}-\frac{b_p}{1+b_p}\right),\quad
 v=u^2+\sum_p\log^2p\left(-\frac p{(p-1)^2}+\frac{b_p}{(1+b_p)^2}\right).
 \tag{9}
$$
特别地，$\log Q$ 前的线性方差系数 $4g$ 对所有固定同余层相同。

## 4　单导子的显式公式，含模 1

$D_\chi=L'(1,\chi)/L(1,\chi)$ 仅对非主本原特征使用。令 $a=0,1$ 分别对应偶、奇特征，$\psi=\Gamma'/\Gamma$。置
$$
 g_a(k)=-\log\pi+\psi((1+a)/2)-I_a(k),\qquad I_0(1)=I_1(1)=0 .
$$
对 $k>1$，
$$
 I_0(k)=(k-1)\operatorname{atanh}(1/k)+\log((k+1)/2),\quad
 I_1(k)=-\tfrac{k-1}{2}\log(1-k^{-2})+\log(2k/(k+1)).
$$
$d>1$ 时，对每个本原特征有
$$
 B_\chi(k):=\sqrt k\sum_{\rho_\chi}\frac{k^{i\gamma}}{|\rho|^2}
 =\log d+g_a(k)+kD_\chi+D_{\bar\chi}
 +\sum_{2\le n\le k}\Lambda(n)\chi(n)(k/n-1).
 \tag{10}
$$
$B_d(k)=\sum_\chi^*\overline{\chi(k)}B_\chi(k)$。模 1 的闭式是
$$
 B_1(k)=g_0(k)+(k+1)(1+\gamma_E)+(1-k)\log k
 +\sum_{2\le n\le k}\Lambda(n)(k/n-1).
 \tag{11}
$$
特别地 $B_1(1)=2+\gamma_E-\log(4\pi)$。$g=(g_0(1)+g_1(1))/2$，$g_0(1)-g_1(1)=-2\log 2$。$d>1,k=1$ 的 (10) 独立见 Fiorilli–Martin 引理 3.5。[已知定理+出处，读到原文](https://arxiv.org/pdf/0912.4908#page=27)

这也可以写成只含整数的收敛级数。对 $d>1$ 令
$$
 T_j(\chi)=\sum_{b=0}^{\infty}\sum_{a'=1}^d
 \frac{\chi(a')[-\log(bd+a')]^j}{bd+a'}\quad(j=0,1).
$$
在每个完整周期内减去被乘函数在 $(b+1)d$ 的值，由 $\sum_{a'}\chi(a')=0$ 和中值定理，周期和为 $O_d((1+\log(b+2))/(1+b)^2)$。在 $s=1$ 的邻域分组后同样能对 $\sum_n\chi(n)n^{-s}$ 逐项求导（任意 $\Re s\ge\sigma_0>0$ 的紧集上，周期和为 $O_{d,\sigma_0}((1+\log(b+2))(1+b)^{-1-\sigma_0})$，常数亦依赖该紧集）。故 (10) 中 $D_\chi=T_1(\chi)/T_0(\chi)$，分母由 $L(1,\chi)\ne0$ 保证。这样 (7)、(8) 的数值定义完全消去了零点。

**证明（GRH 下严格）。** 先取 $\beta=1/2+\epsilon$，$\epsilon>0$，$z=\log k$，
$F(t)=e^{itz}/(\beta^2+t^2)$，
$\widehat F(y)=(2\pi)^{-1}\int F(t)e^{-ity}dt=e^{-\beta|y-z|}/(2\beta)$。
对完成函数 $(d/\pi)^{(s+a)/2}\Gamma((s+a)/2)L(s,\chi)$ 的对数导数，用测试函数 $F((s-1/2)/i)$ 在 $\Re s=c,1-c$ 间取留数，其中 $1<c<1/2+\beta$。左边线用函数方程反射到 $c$，得到 $\bar\chi$ 的对数导数及反向测试函数。两个 Gamma 项各移到中线，合为 $\Re\psi((1/2+a+it)/2)$。常数项合为 $\log(d/\pi)$。右线的 $L'/L$ 展开为绝对收敛的 $-\sum\Lambda(n)\chi(n)n^{-s}$，其积分是 $\widehat F(\log n)/\sqrt n$。反射线给 $\widehat F(-\log n)/\sqrt n$。可取避开零点的水平边趋向无穷，局部对数导数界和 $F=O((1+|t|)^{-2})$ 使边积分消失。$d=1$ 时完成函数在 $0,1$ 各有一极点，移到零点和一侧贡献 $F(i/2)+F(-i/2)$。这给
$$
 \sum_\rho F(\gamma)= {\bf1}_{d=1}(F(i/2)+F(-i/2))
 +\frac1{2\pi}\int_\mathbb R F(t)\{\log(d/\pi)+\Re\psi((1/2+a+it)/2)\}\,dt
 -\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}
  \{\chi(n)\widehat F(\log n)+\overline{\chi(n)}\widehat F(-\log n)\}.
$$
这里只用完成函数的函数方程、零点计数和标准留数定理。函数方程见 DLMF 25.15.5（核查级别为综述）。局部对数导数界见 Fiorilli–Martin 引理 5.5（读到原文）。[DLMF §25.15](https://dlmf.nist.gov/25.15) · [Fiorilli–Martin §5.2](https://arxiv.org/pdf/0912.4908#page=59)

乘 $2\beta k^\beta$。令 $\epsilon\downarrow0$，由绝对可积支配可在零点与 Gamma 项取极限。为算 Gamma 项，代入
$\psi(s)=-\gamma_E+\int_0^\infty(e^{-v}-e^{-sv})/(1-e^{-v})\,dv$。在 $0<v<1$ 上，被积函数的绝对值为 $O(\min(1,(1+|t|)v)/v)$，对 $v$ 的积分为 $O(\log(2+|t|))$，乘上 $F$ 后可积。在 $v>1$ 端指数衰减，故可交换积分。利用 $\widehat F$，并置 $x=e^{-v/2}$，Gamma 项与 $k=1$ 时的差为
$$
 -\int_0^1 x^{a-1}\frac{\min(1,kx)-x}{1-x^2}\,dx .
$$
在 $k=1$ 时同一个 Poisson 核把 Gamma 项化为 $\psi((1+a)/2)$。上面积分在 $1/k$ 分段即给出 $-I_a(k)$。[已知定理+出处，综述，已核对公式] [DLMF 5.9.16](https://dlmf.nist.gov/5.9.E16)

正向素数核在 $n\le k$ 为 $n^\epsilon$，在 $n\ge k$ 为 $k^{1+2\epsilon}n^{-1-\epsilon}$。反向核为 $n^{-1-\epsilon}$。先对所有 $n$ 使用后段，再校正 $n\le k$。非主本原特征在 1 处正则且非零，故两条长和连同负号趋于 $kD_\chi+D_{\bar\chi}$，短和给 (10)。对模 1，极点的贡献是
$$
 (k+1)\frac{(1+2\epsilon)k^\epsilon}{\epsilon(1+\epsilon)}
 =(k+1)(1/\epsilon+1+\log k)+O_k(\epsilon).
$$
两条长和连同负号为 $(k^{1+2\epsilon}+1)\zeta'(1+\epsilon)/\zeta(1+\epsilon)$。由 $\zeta'/\zeta=-1/\epsilon+\gamma_E+O(\epsilon)$，极点抵消后得 (11)。这一步保留了 ζ 极点的有限部分。[已知定理+出处，综述，已核对 Laurent 约定] [DLMF §25.2](https://dlmf.nist.gov/25.2)


## 5　余项为何是收敛级数

**引理（GRH 下严格，证明草稿）。** 对固定 $k\ge1$，
$$
 |R_d(k)|\ll_k \tau(d)\log^2(2d),\qquad
 \sum_{d>D}'\frac{A(d)|R_d(k)|}{h(d)^2}\ll_{k,\eta}D^{-1+\eta}
 \quad(\eta>0). \tag{12}
$$
特别地，这里无须交换两个只条件收敛的无穷和。

**证明。** 对 $d>1$，本原特征正交关系是
$$
 J_d(n,k)=\sum_\chi^*\chi(n)\overline{\chi(k)}
 ={\bf1}_{(nk,d)=1}\prod_{p\mid d}\big[(p-1){\bf1}_{p\mid n-k}-1\big].
 \tag{13}
$$
局部式来自模 $p$ 全部特征扣掉主特征，再用中国剩余定理。在单位上乘开也等于 $\sum_{e\mid(d,n-k)}\mu(d/e)\varphi(e)$。非单位条件必须保留。反向素数核用 $J_d(nk,1)$。若 $(d,k)=1$，$J_d(k,k)=h(d)$。奇偶特征的和差用 $J_d(1,k),J_d(-1,k)$。

为在大 $d$ 时估计长素数和，设 $Y=(2d)^8$。对非主本原特征，
$$
 D_\chi=-\sum_{n\ge2}\frac{\Lambda(n)\chi(n)}n e^{-n/Y}
       +O(Y^{-1/4}\log(2d)). \tag{14}
$$
事实上，右侧素数和的 Mellin 积分核为 $-\Gamma(z)Y^z (L'/L)(1+z,\chi)$。从 $\Re z=1$ 移至 $-1/4$，在 0 取留数 $-D_\chi$。GRH 给 $\Re s=3/4$ 上 $|L'/L(s,\chi)|\ll\log(2d(2+|\Im s|))$，结合 Gamma 指数衰减即得误差。移线在整条闭带内合法，$3/4\le\Re s\le1$ 用同一型界，右侧用局部对数导数界或绝对收敛线。[已知定理+出处] 用于这里的统一界见 Fiorilli–Martin 命题 5.6（读到原文）。[原文 §5.2](https://arxiv.org/pdf/0912.4908#page=60)

把 (14) 用于 (10)。正向长和的 $n=k$ 贡献 $-\Lambda(k)e^{-k/Y}h(d)$，与定义 $R_d$ 中加回的项相差 $O_k(h(d)/Y)$。短和在 $n=k$ 的权为零。反向的等式 $nk=1$ 没有 $n\ge2$ 解。其余的 $n$ 允许按 $\sum_{e\mid d}\varphi(e)$ 乘对应同余指标来界。具体地，在 $Z\le n<2Z$ 内，任何有贡献的 $e$ 都满足 $e\mid n-k\ne0$ 或 $e\mid nk-1\ne0$，所以 $e\ll_k Z$。每个条件各占至多一个剩余类（$k$ 与 $e$ 互素），至多 $O_k(Z/e)$ 个 $n$。该区间给
$O_k(\log(2Z)e^{-Z/Y}/e)$。按二进区间求和为 $O_k(\log^2(2Y)/e)$。再乘 $\varphi(e)$ 并对 $e\mid d$ 求和即可。有限短和按同一同余条件给 $O_k(\tau(d))$。所有特征的 (14) 误差合计 $O_k(h(d)Y^{-1/4}\log(2d))$。

$k>1$ 时 $|J_d(1,k)|\le\sum_{e\mid k-1}\varphi(e)=k-1$，$|J_d(-1,k)|\le k+1$，因此导子和 Gamma 项为 $O_k(1+\log d)$。$k=1$ 时前者为 $h(d)$，恰好给 $h(d)(\log d+g)$，后者至多 2。连同 (11)，即得第一个估计。最后 $0\le A_p\le1$，$\tau(d)\ll_\epsilon d^\epsilon$，$d/h(d)=\prod_{p\mid d}(1-2/p)^{-1}\ll_\epsilon d^\epsilon$（对大素数逐因子与 $p^\epsilon$ 比较）。求尾和并缩小 $\epsilon$ 得 (12)。这证明了 (7)、(8) 中所有导子余项的绝对可和性。式 (14) 取 $Y\to\infty$，或按相邻二次幂作望远镜和，也给出只含 $\Lambda$ 的 $D_\chi$ 收敛表示。

## 6　层平均、锐截断与常数提取

**层平均（严格）。** 对 $(d,k)=1$ 的允许导子，
$W_k(N){\bf1}_{(d,N)=1}$ 在本层的算术均值为 $WA(d)$。下面给出足以将 $d$ 一直取到 $\sqrt N$ 的统一误差。

写 $c_k^*=2C_2\prod_{p\mid k,p>2}\sqrt{t_p}$。则 $W_k(N)=c_k^*\prod_{p\mid N,p>2}(1+z_p)$，其中 $z_p=t_p-1$ 对 $p\nmid k$，$z_p=\sqrt{t_p}-1$ 对 $p\mid k$。用 $z(r)=\prod_{p\mid r}z_p$ 支持在奇无平方因子上。乘上互素指标后可展开成
$$
 c_k^*\sum_{\substack{r\mid N\\(r,d)=1}}z(r)
        \sum_{b\mid(d,N)}\mu(b).
$$
在 $N\asymp X$ 的任一子区间内，用中国剩余定理数 $N\equiv c\bmod m,\ rb\mid N$，各项相对“区间长度乘密度”的**计数**误差为 $O(1)$，密度至多 $1/(rb)$。$\sum_{r\le O(X)}z(r)\ll_\epsilon X^\epsilon$ 且 $\sum_{r>X}z(r)/r\ll_\epsilon X^{-1+\epsilon}$，两式来自 $\sum_r z(r)r^{-\epsilon}<\infty$。归一化后的误差因而为 $O_{k,m,w,\epsilon}(\tau(d)X^{-1+\epsilon})$，包括把主项延伸到所有 $r$ 的尾部。分部求和允许有界变差权。阈值 $N\ge d^2$ 只将区间再截一次。算主项时各素数的局部均值相乘，在 $p\mid d$ 以 $1-\theta_p$ 代替 $u_p$，即得 $WA(d)$。由 (12) 以及显式加回的 $h(d)\Lambda(k)$ 或 $h(d)(\log d+g)$，误差乘 $|B_d|/h(d)^2$ 再对 $d\ll\sqrt X$ 求和是 $o(1)$。分母中的层内加权计数为 $X\int w/m+O_{m,w}(1)$，其归一化误差也包含在此界内。因此
$$
 D_k(X)=\frac{4W}{\sqrt k}
 \left\langle \sum_{d\le\sqrt x}'\frac{A(d)B_d(k)}{h(d)^2}\right\rangle+o(1).
 \tag{15}
$$
(5) 中 $W H_0=\lambda_k$ 也可直接核对。$C_2$ 的 $p$ 因子为 $p(p-2)/(p-1)^2$。$p\nmid 2k$ 时 $u_p(1+b_p)=t_p$，与 $C_2$ 因子及 $1-1/p$ 相乘得 1。$p\mid k$ 时所得为 $u_p/t_p$。素数 2 的因子是 $2(1-1/2)=1$。

**两种导子和（严格）。** 写 $a(d)=A(d)/h(d)$ 并在支撑之外置零。对 $\Re s>0$ 有 $\sum a(d)d^{-s}=\zeta(1+s)H(s)$。除有限素数外，$H$ 的因子是
$1+(b_p-1/p)p^{-s}-(b_p/p)p^{-2s}$，两个系数均 $O(p^{-2})$。若 $H(s)=\sum_e\eta(e)e^{-s}$（这里 $e$ 表示正整数），则对每个 $0<\delta<1/2$ 有 $\sum_e|\eta(e)|e^\delta<\infty$。故 $a$ 是 $\eta$ 与 $n\mapsto1/n$ 的 Dirichlet 卷积。

令 $T=\log Q$。分别代入
$\sum_{n\le y}1/n=\log y+\gamma_E+O(1/y)$，
$\sum_{n\le y}\log n/n=\tfrac12\log^2y+\gamma_1+O(\log(2y)/y)$。
第二式的常数由 Stieltjes 常数的定义给出，两个误差由求和与积分逐区间比较得到。乘开 $\log(en)$ 后得到
$$
\begin{aligned}
 \sum_{d\le Q}a(d)
   &= H_0 T+ H_0\gamma_E+H'(0)+o(1),\\
 \sum_{d\le Q}a(d)\log d
   &= \tfrac12 H_0 T^2+H_0\gamma_1-\gamma_E H'(0)-\tfrac12H''(0)+o(1).
\end{aligned} \tag{16}
$$
具体地，第二式每个 $e$ 的内和主部为
$\tfrac12T^2-\tfrac12\log^2e+\gamma_E\log e+\gamma_1$。因此没有 $T\log e$ 项。将 $e$ 延伸到无穷的尾部、以及调和和的误差，均由上述绝对矩界控制为 $O_\delta(Q^{-\delta'}(1+T)^2)$，其中 $0<\delta'<\delta$。逐因子对数求导即得 (9)。

**结论（条件证明完）。** 在 (15) 代入 $B_d=R_d-\Lambda(k)h(d)$，或 $B_d=R_d+h(d)(\log d+g)$。由 (12) 将 $R_d$ 的和延伸到无穷，误差对 $x\asymp X$ 一致为 $o(1)$。由 (16) 计算显式加回的两种和，再用 $WH_0=\lambda_k$ 得 (1)、(2)、(7)、(8) 的对角版本。最后 (3)、(4) 在各自的 $H_k$ 下把 $D_k$ 换成 $P_k$。到这里没有对 $y$ 作假设。

**换成长对数窗时可拆开零点条件。** 这是同一截断的一个充分条件。实验仍使用前述矩形窗。取 $X\le N\le X^2$、权 $1/N$，以该层的 $\sum1/N$ 归一化。在这个平均中，假定 (i) 不同零点标签的有符号虚部不同。(ii) 在 (3) 中只保留至少一个标签在 $\{d\le R,\ |\gamma|\le R\}$ 外的配对，所得和满足
$\lim_{R\to\infty}\limsup_{X\to\infty}|\lim_{T\to\infty}U_{X,T}^{\rm out}(R)|=0$。
则全部交叉项为 $o(1)$。证明是先固定 $R$。低标签的导子截断最终恒为 1。对每个低配对，把特征乘积按其固定周期拆成剩余类，第 6 节的因子展开给该算术权在 $N\le x$ 的和为 $a_{ij}x+O_{i,j,\epsilon}(x^\epsilon)$。分部求和后，频差 $\delta\ne0$ 的主项正比于
$\int_X^{X^2}t^{-1+i\delta}\,dt/\log X=O_\delta(1/\log X)$，误差为 $O_{i,j,\epsilon}(X^{-1+\epsilon})$。有限求和后用 (ii) 即可。对角估计在每个二进小窗的部分区间上一致，用分部求和加起来即给相同的 (7)、(8)。此时 $\langle t\rangle=3\log X/4$，$\langle t^2\rangle=7\log^2X/12$。这里的高标签一致性 (ii) 仍为额外假设。

## 7　二次项及与实测的接口

[猜想] 设 $Y_N=\sqrt{\mathfrak S(N)}\,\ell_Q(N)$，将全部余项定义为 $r_N=y(N)-Y_N$。在共同截断下记 $Y_{kN},r_{kN}$ 时也使用同一个 $Q(N)$。实测的中心化协方差与 $P_k$ 的**精确差**是
$$
 E_X[Y_Nr_{kN}+r_NY_{kN}+r_Nr_{kN}]-E_X[y(N)]E_X[y(kN)].
 \tag{17}
$$
因此若要对中心化的 $y$ 声称同一个常数，还要 (17) 为 $o(1)$。对于方差，即使二次项给 $\tfrac12\log^2 N+o(\log^2 N)$，也未规定余下的 $\log N$ 系数、常数及分层差。在样本中可以直接读到 (17) 的最后一项。其余各项还没有分离。实际的 $y$ 分解为主项、线性项、二次项并控制截断误差，本身也超出 (4) 的恒等式。

**二次项的一组充分条件。** 给出四阶配对条件的归一化，以说明两种所需精度。以 $L_N=\log N$，令 $G_a$ 为同一列独立标准实高斯变量，定义中心化二次模型
$$
 Z_N=\frac{L_N}{2\sqrt N}\sum_{a=1}^{N-1}
       (G_aG_{N-a}-{\bf1}_{2a=N}).
$$
Wick 公式给 $a,c$ 两个括号的协方差
$K_{NM}(a,c)={\bf1}_{a=c,\,N-a=M-c}+{\bf1}_{a=M-c,\,N-a=c}$。
在 $M=N$ 时两项各有 $N-1$ 解（中点的两次贡献均保留），在 $M=kN,\ k>1$ 时均无解。故模型严格给出
$\mathbb E_G Z_N^2=(1-1/N)L_N^2/2$ 和 $\mathbb E_G[Z_NZ_{kN}]=0$。

写真实的中心化二次项为 $L_N/(2\sqrt N)\sum_{a<N}z_{N,a}$，此处 $1\le a<N$，奇异级数归一化包含在 $z$ 中。一个充分的四阶假设如下。按上述两种相等关系将 $(a,c)$ 分成有配对和无配对两组。**每组分别**要求
$$
 \left|E_X\!\left[\frac{L_N L_M}{4\sqrt{NM}}
 \sum_{(a,c)\ {\rm in\ group}}
 (z_{N,a}z_{M,c}-K_{NM}(a,c))\right]\right|
 =\begin{cases}o(\log^2X),&M=N,\\o(1),&M=kN,\ k>1.\end{cases}
$$
代回给出二次项方差的首项及伸缩协方差的绝对 $o(1)$。若这里的“中心化”只指扣去每对的模型均值，改作实测协方差还须扣去实际的均值乘积。线性与二次的混合矩仍须按 (17) 处理。

仅由二阶能量不能推出伸缩配对为零。例如固定 $k>1$，把模型中的 $G_a$ 改成 $G_{a/k^j}$，其中 $k^j$ 是整除 $a$ 的最高 $k$ 次幂，各括号减去其实际均值。每个输入的二阶能量仍为 1，但 $a$ 与 $ka$ 用同一个高斯变量。$M=kN,c=ka$ 的 Wick 配对至少有 $N-1$ 个单位贡献，其余配对非负。协方差至少为 $(1-1/N)L_NL_{kN}/(4\sqrt k)$。这是对单凭能量所作推断的反例，不涉及实际 $\Lambda$ 数据。

[数值证据] 全部对账、两种有限对角复核与数值精度在 [实验记录](../experiments/T35-explicit/RESULTS.md)。应用范围限于平均二阶矩，没有从这里推出单个偶数的表示数下界，因而也没有使用二元筛的奇偶性突破。

