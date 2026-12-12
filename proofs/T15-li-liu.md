# T15 草稿 · Li–Liu 的全范数与一个方向

[依赖预印本: Jiamin Li–Jianya Liu] 按项目探索口径采用原稿的条件推论。下文的对象对照未经独立审稿。页码和式号均指 2026-11-13 山东大学版本。[作者发布页](https://mrc.sdu.edu.cn/english/info/1018/1514.htm) · [本地逐页文字](../refs/li-liu-conditional-goldbach.txt)

## 1　固定了什么

取非零、非负、关于 $1/2$ 对称的 $\phi\in C_c^\infty(\mathbb R)$，支撑在 $[1/3,2/3]$，$0\le\phi\le1$。$c_\phi=\int_0^1\phi^2,\ L=\log N$，
$\mathfrak S(N)=2\prod_{p>2}(1-1/(p-1)^2)\prod_{p\mid N,p>2}(p-1)/(p-2)$ 对偶 $N$ 定义。置 $F_N(a)=1_{(a,N)=1}\phi(a/N)$，$g_N=F_N\Lambda$，$b_{F,N}=\mu*g_N$。$G(N)$ 是原稿 (1.3) 的有序加权和，含 $1/N$。

[草稿] 两套表示真正相等的量为

$$
\frac1N b_{F,N}^{\,t} C_N b_{F,N}=G(N)
        =c_\phi\mathfrak S(N)-\langle T_Nv_N,v_N\rangle,\qquad
 \|v_N\|^2\ll_\phi1 . \tag{1}
$$

左边由[除数反演](T15-readout.md)无条件成立。右边是 Li–Liu 在 GRH$(N)$ 下构造的参考向量恒等式。GRH$(N)$ 量化所有导子整除 $N$ 的本原 Dirichlet 特征的每一个非平凡零点。窗、单位条件、双端各一份 $\phi$ 以及归一化缺一项都会改变这个等号。[原稿 (1.3)–(1.4)、(2.18)](../refs/li-liu-conditional-goldbach.txt#L87)

## 2　核与范数

在 $\Re s,\Re z>1/2$ 的绝对收敛域，令 $g_\chi(s)=(L'/L)(1/2+s,\chi)$，用有横杠的字符表示共轭特征。原稿的核是

$$
\mathcal P_N(s,z)=\frac{2}{\varphi(N)}
         \sum_{\chi\bmod N,\ \chi(-1)=-1}g_\chi(s)g_{\bar\chi}(z)
 =\sum_{(ab,N)=1}\frac{\Lambda(a)\Lambda(b)}
 {a^{1/2+s}b^{1/2+z}}
 (1_{a\equiv b\bmod N}-1_{a\equiv-b\bmod N}). \tag{2}
$$

求和为所有正 $a,b$，$s,z$ 是**端点 Mellin 变量**。正号产生对角线和 $a-b=\pm kN$，负号产生 $a+b=kN$（$k\ge1$）。设 $\mathcal E_N=\mathcal P_N-D_N-K_N$，$D_N(w)=\sum_{(a,N)=1}\Lambda(a)^2a^{-1-w}$，此处输入 $w=s+z$。由 (2.12) 延拓得到的 $K_N$ 满足下式。

$$
K_N(s,z)=\mathfrak S(N)(\pi/N)^{s+z}
 \prod_{\substack{p>2\\p\nmid N}}\left(1+\frac{p^{-(s+z)}}{p-2}\right)
 \zeta(1-s-z)X_1(s)X_1(z),\qquad
 X_1(s)=\frac{\Gamma((3/2-s)/2)}{\Gamma((3/2+s)/2)} .
$$

在 $N>e^{10}$ 且 GRH$(N)$ 下，$\mathcal E_N$ 在 $0<\Re s,\Re z<3/2$ 全纯。取 Hardy 条带 $1/L<\Re s<1/8$ 的两条边界 $\Gamma_N$，用正弧长测度定义

$$
(T_N h)(s)=\int_{\Gamma_N}
  \frac{\mathcal E_N(s,\bar z)}{(1+s)(1+\bar z)}h(z)\,|dz|. \tag{3}
$$

分母控制高处，$T_N$ 为紧自伴 Hilbert–Schmidt 算子。构造 $v_N$ 的泛函在 $1/L<\sigma\le1/9$ 沿 $\Re s=\sigma$ 积分，核为 $N^s\widetilde\Phi(s)(1+s)/(2\pi i)$，$\Phi(u)=\sqrt u\,\phi(u)$。换序及移线条件见原稿。施加这个向量后，窗使两组差族和 $k\ge2$ 的和族全部消失。估全范数需对任意单位向量，故 (2) 中的这些族仍在。[原稿 (2.6)–(2.17)、§2.5](../refs/li-liu-conditional-goldbach.txt#L267)

**假设 S 的量词。** 原文使用 “Fix beforehand a positive function” 和 “For every sufficiently large even N satisfying GRH(N)”。零点区域的边界取严格不等号。先给定 $h(N)>0,\ h(N)\to\infty$，最终
$\eta_N=h(N)^2L^3/(N\mathfrak S(N))\le1/4$。令 $\delta_N=L^{3/2}\sqrt{\mathfrak S(N)/N}$，$\mu_j$ 为 (3) 的非零本征值（计重数），$\mathcal X_N(q)=\prod_j(1-4\mu_j^2q(1-q)/\delta_N^2)$。对每个充分大的合格偶数，原稿要求四元数半空间 $\Re q>1-\eta_N$ 无零点，即

$$
\sup_{\|u\|=1}|\langle T_Nu,u\rangle|=\|T_N\|
 \le\frac{\mathfrak S(N)}{2h(N)\sqrt{1-\eta_N}}. \tag{4}
$$

若 $|\mu|>\delta_N$，相应两实根为 $(1\pm\sqrt{1-\delta_N^2/\mu^2})/2$，大根不能超过 $1-\eta_N$。其余根实部为 $1/2$，合并即 (4)，边界等号容许。GRH 单给 $\|T_N\|\le\|T_N\|_{\rm HS}\ll L^2$，保证宽度 $\asymp\mathfrak S(N)/(NL)$。S 将宽度放大约 $h(N)^2L^4/\mathfrak S(N)^2$，给 (1) 的绝对误差 $O_\phi(\mathfrak S(N)/h(N))$。强假设 R 等价于 $\|T_N\|\le\delta_N$。[依赖预印本: Fu 的形式化反证] Fu 已给原定义下 R 的反证，有些预定 $h$ 的 S 也失败。存在某个可用 $h$ 的版本仍开放，它才等价于 $\|T_N\|/\mathfrak S(N)\to0$。本轮未重编 Lean。[原稿 p.4 与 (2.23)–(2.30)](../refs/li-liu-conditional-goldbach.txt#L173) · [Fu 原仓定版，区分规定的 $h$ 与存在量词](https://github.com/RaymondVoldemortFu/li-liu-spectral-hypotheses-lean/blob/56090686f4dcc16147ea74548d52184b2cfa89cb/README.md)

## 3　用除数数据表述时的量词

[草稿] 对单个 $Z_N$，S 推出 $N^{-1}b_{F,N}^{\,t}C_N b_{F,N}=c_\phi\mathfrak S(N)+O_\phi(\mathfrak S(N)/h)$。T12 的方向界只要 $\langle T_Nv_N,v_N\rangle\le(c_\phi-\kappa)\mathfrak S(N)$（固定 $\kappa>0$，每个大偶数），亦即上述读出 $\ge\kappa\mathfrak S(N)$。去掉至少一端为真素数幂 $p^j,\ j\ge2$ 的项，归一化损失 $O(N^{-1/2}\log^2N)$，因此仍有 $\gg_\phi N\mathfrak S(N)/\log^2N$ 个有序中心素数对。一个给定向量的二次型无法反求一般自伴算子的范数。例如在其正交补上加一个秩一算子可任意改变该范数。这是逻辑区分的例子，未构造新的算术 $T_N$。[T12 链三](../notes/15-trajectory.md#L194) · [原作者的条件结论](https://mrc.sdu.edu.cn/english/info/1018/1514.htm)

若一定要给 S 一句**等价**的除数表语言，可用整个族 $(Z_H)_{H\ge2}$。由每个 $C_H$ 双重反演得 $J^{(H)}_{a,b}$。在 (2) 按 $H=a+b$ 求和，每层施加 $1_{N\mid a-b}-1_{N\mid H}$、互素条件及两个 Dirichlet 权。绝对收敛保证分层合法。由此重建 $\mathcal P_N$，减去上述精确对角与连续模型，延拓到 (3) 的条带。**S 恰是这个重建核在所有单位向量上满足 (4)**。只在原核中保留 $H=N$ 一层，足以取出 (1) 的反射和，却删去了其他向量可见的算术项。这里区分的是这两个公式的输入，已知整数 $N$ 本身当然也可另行构造原算子。所有固定和表已包含全部整数的加法几何，这种重写没有节省谱估计。原稿也没有把 (4) 识别为 Motohashi 展开中某个 Maass 系数、谱大筛常数或三重积周期的界。

## 4　方向的竖线确实可以截短

[草稿，依赖预印本: Li–Liu (2.24)、(2.36)–(2.39)] 当 $L>18$ 时取内部线 $\sigma=2/L$。在定义 $\ell_N$ 的积分中限 $|\Im s|\le T$，记新泛函的 Riesz 向量为 $v_{N,T}$。内部线的 $L^2$ 范数由两条边界的 Hardy 范数控制且常数为 1（在条带的 Fourier–Laplace 表示中用指数权的凸性）。另一方面 $N^\sigma=e^2$，而 $(1+s)\widetilde\Phi(s)$ 由反复分部积分在 $0\le\Re s\le1/9$ 各阶迅速衰减。因此由 Cauchy–Schwarz，对每个固定 $A>0,\ T\ge1$，一致有

$$
\|v_N-v_{N,T}\|\ll_{\phi,A}(1+T)^{-A},\qquad
|\langle T_Nv_N,v_N\rangle-\langle T_Nv_{N,T},v_{N,T}\rangle|
 \ll_{\phi,A} L^2(1+T)^{-A}. \tag{5}
$$

第二式展开两个向量之差并用原稿的 GRH 范数上界。这个二次型就是核的同一双 Mellin 积分截在两个高度内。若取 $h=\log\log N$，任意固定 $\epsilon>0$ 的 $T=L^\epsilon$ 已足以把此尾估到 $o(\mathfrak S(N)/h)$，选定 $A>3/\epsilon$ 即可。待估的是短矩形内部奇特征相关减去两项模型后的带符号积分。该截短利用了端点窗，(3) 对任意单位向量的范数以及 $Z_N$ 对除数权的取样没有随之截短。[原稿 §2.5、命题 7.4](../refs/li-liu-conditional-goldbach.txt#L647)
