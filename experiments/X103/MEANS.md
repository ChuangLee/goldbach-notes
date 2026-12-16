# 集体对称留下哪些单站约束

[B] 独立反向复核，已见原方案。[推过] 先看输入和输出能落在哪里，交换子是沿某个方向看这组点的宽度。

令 $V\subseteq\mathrm{Herm}_d$ 实线性且含 $I$，$G=\overline{\langle\exp(iV)\rangle}$，$W=-i\operatorname{Lie}(G)$，$S_n(A)=\sum_j A_j$。对 $n$ 站纯态 $\psi$ 记 $b(\psi)$ 为各单站约化态的算术平均。每个 $n$ 都允许选任意纯态和同时对易所有 $S_n(V)$ 的酉 $U$，没有外部系统。则可达对

$$
 \{(b(\psi),b(U\psi))\}
 \longrightarrow \{(\rho,\sigma):\rho,\sigma\text{ 为密度矩阵},\ \rho-\sigma\perp W\}
$$

按 Hausdorff 距离收敛。对任意 Hermitian $h$，取两端在 $h$ 上的最大差。左边正是 $\max_U\|[S_n(h),U]\|/n$。右边为 $2\operatorname{dist}_{op}(h,W)$，因为 $I\in W$，其零化空间内迹范数至多二的矩阵恰为这样的密度差，应用算子范数对偶。

**为什么只剩这些均值。** 对易条件经指数、乘法和闭包等价于对易所有 $g^{\otimes n}$，对闭群求导给出全部 $W$ 守恒。反向取任意同均值两密度。在原站点中留 $r=o(n)$ 个作内部参考，令 $m=n-r$ 且 $m/r^2\to0$。参考块有纯态 $a$ 和测量，读出 $g^{\otimes r}a$ 时给出近似 $g$ 的 $b\in G$，忽略整体相位，满足 $\mathbb E\,d_{\rm proj}(g,b)^2=O(r^{-2})$。参考如何取得见下段。

从 $\rho,\sigma$ 的谱分解分别独立抽取 $m$ 个向量作乘积 $p,q$。把测量效果记为 $E_b$。令

$$
 T_0=\sum_b b^{\otimes m}|q\rangle\langle p|(b^*)^{\otimes m}\otimes E_b,
 \qquad T=\int_G (g^*)^{\otimes n} T_0 g^{\otimes n}\,dg .
$$

$T_0$ 为收缩，因 $\sum E_b=I$，对两端插入 $E_b^{1/2}$ 后用 Cauchy–Schwarz。$T$ 是严格对易的收缩。在 $|p,a\rangle$ 到 $|q,a\rangle$ 的矩阵元中，对抽样取平均得到

$$
 \mathbb E_{g,b}\big(\operatorname{tr}(\sigma g^* b)
             \overline{\operatorname{tr}(\rho g^* b)}\big)^m .
$$

$g^*b$ 接近标量时可去掉公共相位写成 $e^{iX}$，$X\in W$，$\|X\|=O(d_{\rm proj}(g,b))$。括号内的一次项为 $i\operatorname{tr}((\sigma-\rho)X)=0$。故平均矩阵元趋于一，因 $|1-z^m|\le m|1-z|$。这一步解释了单站均值为何足够。两份经验密度也依大数定律收敛，可同时选出满足这两点的一对确定乘积。有限维对易代数中的收缩是两个同代数酉的平均，逐简单块对奇异值 $s$ 取 $s\pm i\sqrt{1-s^2}$ 即可。因此可取真酉使输出与 $|q,a\rangle$ 的向量距离趋零。参考占比趋零，两端平均密度趋于目标。目标集紧，取有限网即得上面的集合收敛。测量和积分只用来定义矩阵，最后执行的只有该酉。

**现成的参考块。** [Kahn，§II、§V 与 Theorem VI.1](https://arxiv.org/pdf/quant-ph/0603115#page=7) 给同一未知 $SU(d)$ 变换平行作用在 $r$ 站上，无外部辅助，损失 $1-|\operatorname{tr}(g^*\hat g)/d|^2$ 的期望为 $O_d(r^{-2})$。整体相位无影响。该损失与 $d_{\rm proj}^2=\min_{|z|=1}\|g-z\hat g\|_{HS}^2$ 相差固定倍数以内。把读数舍入到 $G$ 的 $1/r$ 投影距离网，三角不等式保持所需阶。§V 式 (5.1) 后的重数不等号疑反向，正确条件为 §II 的 $M\ge D$。紧随的阶乘比给 $M/D\ge1$，因为所有行长均正时分母在 $(r-d+1,1,\ldots,1)$ 取最大。也可沿原方案把所需的多项式维辅助空间编码在原站中的行列式重数空间。

**能推翻哪些扩大解释。** 仅取 $V$ 会漏掉闭群方向。$V=\operatorname{span}_{\mathbb R}\{I,\operatorname{diag}(0,1,\sqrt2)\}$ 已经交换，但闭包为全对角环面，$h=\operatorname{diag}(0,0,1)$ 的响应恒零。只允许逐站操作也会失效，例如电荷 $\operatorname{diag}(0,1,2)$ 的单站对易酉不能改变中间能级的占比，集体操作却能交换 $|11\rangle$ 与 $|02\rangle$。结论只规定平均约化态。若指定输入必须是 $|1\rangle^{\otimes n}$，输出必须接近 $((|0\rangle+|2\rangle)/\sqrt2)^{\otimes n}$，虽然电荷均值相同，前者总电荷固定，后者在相应扇区的质量趋零。
