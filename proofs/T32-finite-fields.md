# T32 · 常数域扩张下的见证计数

## 1　见证集及 Frobenius 下降

取 $k=\mathbb F_q,\ E=\mathbb F_{q^\ell}$，$\ell$ 为素数。固定次数 $n\ge1$ 和 $A\in k[t]$，取

$$
 W_{E,n}(A)=\{(P,Q): P,Q\in E[t]\text{ 首一、不可约、次数均为 }n,\quad P+Q=A\}.
$$

第一项至多有 $|E|^n$ 种。以下用奇 $q$ 和 $A=2f$，其中 $f$ 首一、次数 $n$。这使两端和首项的约定相容。一般下降只要求目标和次数条件稳定，在偶特征中也成立。偶特征且目标非零时，交换没有对角点，有序数恒偶。写 $\sigma$ 为系数的 $q$ 次幂（固定 $t$），$\tau$ 为交换，$R=|W|,\ U=|W/\langle\tau\rangle|$。

**[猜想]（见证集表述的完整证明草稿，待独立审稿）。** 一对见证被 $\sigma$ 固定，当且仅当各系数属于 $k$。基域不可约多项式的 $n$ 个根是根上 $q$-Frobenius 的一条 $n$-圈。根上 $q^\ell$-Frobenius 在此圈上每次前进 $\ell$ 格，故分成 $(n,\ell)$ 圈。一个基域可约式也不能扩域后变不可约。因此

$$
 |W_{E,n}(A)^\sigma|=\mathbf1_{(n,\ell)=1}\,|W_{k,n}(A)|,\qquad
 R\equiv |W_{E,n}(A)^\sigma|\pmod\ell .
$$

第二式由轨道长度为 $1,\ell$ 得到。这里用到的两个 Frobenius 分别作用于**系数**和**根**。对奇 $q,\ A=2f$，交换另给 $R\equiv\mathbf1_{\{f\text{ 在 }E[t]\text{ 不可约}\}}\pmod2$。∎

## 2　二次首一见证的精确公式

**[猜想]（完整证明草稿，待独立审稿）。** 设 $q$ 为任意奇素数幂，$E=\mathbb F_{q^2}$，$f=t^2+a t+b\in k[t]$，$D=a^2-4b$，$A=2f$。记 $\chi$ 为 $k$ 的二次特征，规定 $\chi(0)=0$，$\epsilon=\chi(-1)$，$Q_0=q^2$。则

$$
 \phi_{\langle\sigma\rangle}=\phi_{\langle\tau\rangle}=\phi_G=0,\qquad
 \phi_{\langle\sigma\tau\rangle}
    =\frac{(q-\epsilon)(q+\epsilon-\chi(D))}{2}. \tag{F1}
$$

$$
 R=\begin{cases}
 Q_0(Q_0-1)/4,&D\ne0,\\
 (Q_0^2-1)/4,&D=0,
 \end{cases}\qquad U=R/2. \tag{F2}
$$

$$
 U\bmod2=\mathbf1_{\{D\ne0\}}\mathbf1_{\{q\equiv3,5\bmod8\}}. \tag{F3}
$$

当 $q\equiv3,5\bmod8$ 时，(F3) 在同一个域中区分重根目标和平方自由目标。取 $q=3^{2j+1}$ 可使这一区分在无穷多个常数域上成立。右端只用域大小和目标多项式的判别式。

**证明 (F1)。** 基域二次式都在 $E$ 分裂，所以 $\sigma$ 和 $\tau$ 均无不动点。奇特征下，二次式不可约当且仅当判别式是非平方。这是 Pellet–Stickelberger 在次数 2 的判据 [已知定理+出处]，重根时须剔除零。核查级别为读到原文。对任意奇有限域 $L$ 及其二次特征 $\rho$，后面两次使用

$$
 \sum_{z\in L}\rho(z^2-c)=-1\qquad(c\ne0). \tag{7}
$$

事实上 $y^2=z^2-c$ 等价于 $(z-y)(z+y)=c$，解数既为 $|L|-1$，也为 $|L|+\sum_z\rho(z^2-c)$。[Pellet 公式的现代陈述，Conrad 引理 4.1](https://kconrad.math.uconn.edu/articles/nonanalogy.pdf#page=7)

取 $k$ 的非平方 $\delta$ 和 $s^2=\delta$，于是 $\sigma(s)=-s$。$\sigma\tau$ 固定等价于 $Q=\sigma P$。满足迹条件的第一项唯一写成

$$
 P=t^2+(a+xs)t+(b+ys),\qquad x,y\in k.
$$

只需判 $P$ 一项不可约。其判别式为 $h+zs$，其中 $h=D+\delta x^2,\ z=2ax-4y$。固定 $x$ 时 $z$ 遍历 $k$。$E$ 的二次特征等于 $\chi\circ\mathrm N_{E/k}$，由 Euler 判别式即得，包括在零处。因此要数满足 $\chi(h^2-\delta z^2)=-1$ 的 $z$。

* 若 $h\ne0$，范数不为零，特征和由 (7) 等于 $-\chi(-\delta)=\epsilon$，所求为 $(q-\epsilon)/2$。
* 若 $h=0$，所有 $z\ne0$ 的特征为 $-\epsilon$，所求为 $(q-1)(1+\epsilon)/2$。

满足 $h=0$ 的 $x$ 有 $k_0=1+\chi(-D/\delta)=1-\epsilon\chi(D)$ 个。总和为

$$
 (q-k_0)(q-\epsilon)/2+k_0(q-1)(1+\epsilon)/2
 =(q-\epsilon)(q+\epsilon k_0)/2 .
$$

代入 $k_0$ 得 (F1)。标记公式 (1) 中的 $C_2\times C_2$ 表在这里给 $R\equiv\phi_{\langle\sigma\tau\rangle}\pmod4$。无对角点，因而 $U\equiv\phi_{\langle\sigma\tau\rangle}/2\pmod2$。因 $q+\epsilon$ 偶，$q+\epsilon-\chi(D)$ 为奇当且仅当 $D\ne0$。又 $(q-\epsilon)/4$ 是整数且为奇当且仅当 $q\equiv3,5\bmod8$，得到 (F3)。[标记公式 (1)](T32-marks-and-pell.md)

**证明 (F2)。** 在 $E$ 上直接参数化所有第一项，取 $P=t^2+(a+x)t+(b+y)$，$x,y\in E$，第二项为 $2f-P$。两判别式为 $h+z,h-z$，其中 $h=D+x^2,\ z=2ax-4y$。把 $h+z$ 换成自由变量 $v$，第二个判别式是 $2h-v$。记 $\rho$ 为 $E$ 的二次特征。每个 $k^\times$ 元素在 $E$ 中都是平方，特别是 $\rho(-1)=\rho(2)=1$。

固定 $x$。若 $h=0$，$v,-v$ 同时非平方有 $(Q_0-1)/2$ 个。若 $h\ne0$，先对全部 $v$ 求 $(1-\rho(v))(1-\rho(2h-v))/4$ 之和。线性项之和为零，积的特征和等于 $\sum_v\rho(h^2-(v-h)^2)=-1$，由 (7) 得出。再减去 $v=0,2h$ 两个位置的贡献 $(1-\rho(2h))/2$，得到

$$
 \#\{v:\rho(v)=\rho(2h-v)=-1\}=(Q_0-3+2\rho(h))/4.
$$

令 $k_1=\#\{x:D+x^2=0\}$，$S=\sum_x\rho(D+x^2)$。上述两行汇总为 $4R=Q_0(Q_0-3)+k_1(Q_0+1)+2S$。若 $D\ne0$，$-D\in k^\times$ 是 $E$ 的平方，$k_1=2$，(7) 给 $S=-1$。若 $D=0$，$k_1=1,\ S=Q_0-1$。两次代入即得 (F2)，也独立给出 (F3)。∎

## 3　三次的同判别式反例

**只读判别式的候选 [已证伪]。** 候选断言是在固定 $q=5,\ E=\mathbb F_{25},\ n=3$ 时，存在函数 $F:\mathbb F_5\to\mathbb Z/2$ 使每个首一三次式都满足 $R(2f)\bmod2=F(\operatorname{disc} f)$。

**反例 [猜想]（完整证明草稿，待独立审稿）。** $f_0=t^3-t$ 在 $\mathbb F_5$ 有三个不同根，$f_1=t^3+t+1$ 在 $t=0,1,2,3,4$ 的值依次是 $1,3,1,1,4$，故不可约。三次不可约式在二次常数扩张仍不可约。两者判别式由 $-4a^3-27b^2$（$t^3+at+b$）分别为 $4,-31$，在 $\mathbb F_5$ 都是 $4$。目标 $2f_i$ 的判别式也相同，因为缩放因子为 $2^4$。按 §1 的交换对角线，两个有序余数分别为 0、1。精确计数的直接穷举分别为 1936、1653，仅作数值核对。这里排除的是仅从目标判别式读出三次有序奇偶的函数。[枚举结果](../experiments/T32-equivariant/RESULTS.md)
