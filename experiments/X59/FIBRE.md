# X59　保留一侧几乎全部整数信息

[B]　[推过]　同 [ITERATE](ITERATE.md) 与 [EXTEND](EXTEND.md) 的输入。把允许第一端留下的信息尽量增多。这里得到一个比两份形状独立更强的命题。

## 1　固定分解的条件分布

设 $L=\log N$，记
$$
 \mathcal P_N=\{p\text{ 素数}: L^{83}<p<\exp(5L^{.09})\},
 \quad D(n)=\prod_{p\in\mathcal P_N}p^{v_p(n)},\quad R(n)=n/D(n).
$$
固定 $n/N$ 的正长度开窗 $I\subset(0,1)$，以及可选的任一固定剩余类 $n\equiv a\bmod m$。记符合条件的全体为 $\mathcal A$，样本为等概率奇数时取 $m=2,a=1$。固定一个从正数开始的有限对数分格，$\mathcal C(y)$ 是 $y$ 中各格内的素因子个数，按重数计。$\mathcal C_\infty$ 是 $\mathrm{PD}(1)$ 中同一组格的个数。固定正整数 $k$。给定单个整数 $r$ 的条件下取
$$
  \mathcal A_r=\{n\in\mathcal A:R(n)=r\},\qquad
  Z(n)=(\Omega(n)\bmod k,\ \mathcal C(N-n),\ \Omega(N-n)\bmod k).
$$
令 $\nu=\mathrm{Unif}(\mathbb Z/k)\otimes
 \mathcal L(\mathcal C_\infty)\otimes\mathrm{Unif}(\mathbb Z/k)$。则
$$
 \boxed{\quad
 \frac1{|\mathcal A|}\sum_{r:\,\mathcal A_r\ne\varnothing}
  |\mathcal A_r|\,
  \big\|\mathcal L_{\mathcal A_r}(Z)-\nu\big\|_{\rm TV}\longrightarrow0 .
 \quad}                                                               \tag{F1}
$$
$n+N$ 有同一结论。只看另一端的格计数时，把 $k$ 取 1 即可，只需反复放大部分。$R(n)$ 给出了第一端除指定区间外的所有素因子及其重数，允许读取余下整数的准确值。对调两端同理。固定开窗可由光滑权和非负边界上界恢复。

## 2　证明与量词

先任取 $|A_N|\le1$，允许依赖 $N$、读数乃至知道每个 $\mathcal A_r$ 的完整答案。用 $A_N(R(n))$ 乘到第一侧。这个标签在每个放大候选的所有 $a$ 下不变，因为 $a$ 的全部素因子属于 $\mathcal P_N$。在 (5) 的反证中它只需满足三项性质：

1. [MARTINGALE](MARTINGALE.md) 式 (4) 中有统一上界，同一组选尺度时保持同一个标签。
2. [AMPLIFY](AMPLIFY.md) §1 对第一侧只用 $W(au)=\zeta_1^{\Omega(a)}W(u)$ 和有界性。
3. §2 的外层 Cauchy 后此标签完全消失，末端特征和只读另一端。因此在上确界下成立。若上确界沿子列不小，选出此列上的标签即满足相同前提。

对 $Z$ 的固定 Fourier 模，把 $\Omega$ 的两个相位记为 $\zeta_1,\zeta_2$，格计数的相位乘积为 $f_0$。若 $\zeta_1\zeta_2\ne1$，直接用 [TWIST](TWIST.md) 的 (1)。若 $\bar\zeta_1=\zeta_2\ne1$，按 EXTEND 的迭代。两者均为 1 时，对 $F=f_0-\mathbb E_{\mathrm{PD}}f_0$ 用 ITERATE，第一侧只用 $A_N(R(n))$，不需它本身有均值。因此对每个取值 $v$，
$$
 \sup_{|A_N|\le1}\left|\frac1{|\mathcal A|}\sum_{n\in\mathcal A}
         A_N(R(n))(1_{Z(n)=v}-\nu(v))\right|=o(1).
$$
这是有限 Fourier 反演，格内总数有固定上界。每个 $r$ 选对应误差的符号，得到分组后绝对值之和。取值 $v$ 的总数固定，求和除 2，得 (F1)。

可以将 $\Omega(n)\bmod k$ 换成 $\Omega(D(n))\bmod k$，因为给定 $r$ 只差平移。每个固定网格上的 $\mathcal C(n)$ 也完全由 $r$ 给出。单端格分布与 (F1) 立即推出 (E1)。

## 3　只留下多少种可能输入

按等概率样本，
$$
 \mathbb E\log D(n)
   \ll_{I,m}\sum_{p\in\mathcal P_N}\frac{\log p}{p-1}
   \ll_{I,m}L^{.09}.
$$
故给定任意固定 $\beta>.09$，以 $1-o(1)$ 的概率有 $D(n)\le\exp(L^\beta)$，并且 $R(n)\ge cN\exp(-L^\beta)$，这里先取内窗远离零。若开窗靠近零，可先将上界指数换成任意介于 $.09$ 和 $\beta$ 的常数，再丢掉 $n<N/\log N$。对这些 $r$，$\mathcal A_r$ 至多 $\ll_I\exp(L^\beta)$ 个元素。以二进制计，给定 $R(n)$ 后至多再给 $O(L^\beta)$ 位就能在这些组内确定 $n$。另一方面，由 (F1)，对每个固定 $J$，
$$
 \Pr_{n\in\mathcal A}(|\mathcal A_{R(n)}|\le J)=o(1).
$$
例如取 $k>2J$，仅看本端 $\Omega\bmod k$，这么小的组到均匀分布的全变差至少 $1/2$。这个推论也可由小素因子分布直接研究。

## 4　限制来自组的质量

(F1) 按 $|\mathcal A_r|$ 加权，允许丢弃总大小 $o(N)$ 的组或行。实际两个端点均为素数时，对充分大的 $N$ 有 $D(n)=1$。若内窗固定在 $(c,1-c)$ 内，$R(n)=n$ 是大素数，则 $\mathcal A_{R(n)}$ 只有这一行，因为允许的非平凡乘子至少 $L^{83}$。这些单行都落在可忽略的一群中。把恢复整数所需位数减少到 $O(L^\beta)$ 和给每个孤立行下界是两个不同问题。

反向检查：在整数配对的概率表中只对双素数行删权，或将其第二端与等量非素数行任意互换。改变的总质量为 $o(1)$，故 (F1) 对新表仍成立。互换可保两边整张边际，精确和只在改动处变化。对删除的例子可把 (F1) 写成分组计数减去组大小乘 $\nu$ 的一范数，改动 $s$ 行至多影响 $2s$。这也说明从一般形状转向稀薄单行时，下一份有用输入须在小质量支撑上保持精度。
