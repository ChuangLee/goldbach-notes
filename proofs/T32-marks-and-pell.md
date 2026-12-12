# T32 · 见证集的标记与范数 2 的 Pell 方程

标准标记公式标为 [已知定理+出处]。下文对见证集的推论，特别是式 (4)–(6)，均标为 **[猜想]（完整证明草稿，待独立审稿）**。

## 1　用哪个稳定子

设 $K/\mathbb Q$ 是素数次 $\ell$ 的循环全实扩张，$D=\operatorname{Gal}(K/\mathbb Q)$。在整数环 $\mathcal O_K$ 中，素元指生成非零素理想的元素。记 $x\gg0$ 表示所有实嵌入下均严格为正。对整元 $\alpha\gg0$ 取有序集

$$
 W_K(\alpha)=\{(x,y):x,y\gg0,\ (x),(y)\text{ 为素理想},\ x+y=\alpha\}.
$$

第一项的所有嵌入都落在开盒 $\prod_\iota(0,\iota\alpha)$ 内。整数环的嵌入像是格，第二项又由第一项确定，所以集合有限。写 $\tau(x,y)=(y,x)$，$r=|W|$，$u=|W/\langle\tau\rangle|=(r+|W^\tau|)/2$。对角线在无序计数中计一次。

为在单位传播时能比较同一行标记，令 $U^+$ 为全正单位群，$\Gamma=U^+\rtimes D$，$(v,g)x=v g(x)$。定义

$$
 G_\alpha=\Gamma_\alpha\times\langle\tau\rangle,\qquad
 \Gamma_\alpha=\{(v,g):v g(\alpha)=\alpha\}.
$$

投影 $(v,g)\mapsto g$ 把 $\Gamma_\alpha$ 同构到稳定主理想 $(\alpha)$ 的 $D$ 的子群。确实，唯一可能的乘子是 $\alpha/g(\alpha)$，理想相等恰使它为单位，两者全正又使商全正。故 $G_\alpha$ 有限，按两项同时作用及交换作用于 $W_K(\alpha)$。有限集的同构类给出 Burnside 环 $A(G_\alpha)$ 中的 $[W_K(\alpha)]$，该环以不交并作加法、笛卡尔积作乘法，再对加法作群完备化。对每个子群 $H$，标记为 $\phi_H([W])=|W^H|$。

若 $v\in U^+$，乘 $v$ 给出双射 $m_v:W_K(\alpha)\to W_K(v\alpha)$，逆为乘 $v^{-1}$。它对群同构 $h\mapsto m_vh m_v^{-1}$ 等变，因此传送整个 Burnside 类及每个对应标记。特别地，纯 Galois 作用 $g$ 传为 $x\mapsto(v/g(v))g(x)$。若只用逐点稳定 $\alpha$ 的纯 Galois 群，则可将这里的类限制到 $D_\alpha\times\langle\tau\rangle$。乘单位后应比较传送的作用。对有理 $N>0$，$\Gamma_N=\{(1,g):g\in D\}$，正好回到题给的 $G=D\times\langle\tau\rangle$。

## 2　同一条标记引理及全部整除条件

**标记引理 (M) [已知定理+出处]。** 设有限阿贝尔群 $B$ 作用于有限集 $X$，稳定子恰为 $L$ 的轨道有 $n_L$ 条。则

$$
 \phi_H(X)=\sum_{L\supseteq H}[B:L]\,n_L. \tag{M}
$$

每条轨道同构于 $B/L$。由于 $B$ 交换，$H\le L$ 时每个陪集都固定，否则没有固定陪集。对轨道求和即得 (M)，在等变双射下两边均不变。标记向量属于 $A(B)$ 当且仅当倒解出的各 $n_L$ 都是整数，因为 $[B/L]$ 构成整基。要求来自实际集合时还需这些数非负。以下所列为必要且充分的**通用标记同余**。算术另限制具体集合。核查级别为权威综述，已读 Bouc §2.3、§3.2。[Bouc, *Burnside Rings*](https://lamfa.u-picardie.fr/bouc/burnamscorr.pdf#page=6)

写 $S=\langle\sigma\rangle=D,\ B=\langle\tau\rangle,\ d=\phi_G,\ s=\phi_S,\ t=\phi_B,\ r=\phi_1$。

* **$\ell=2$** 时还有 $C=\langle\sigma\tau\rangle,\ h=\phi_C$。顶层 $n_G=d$。三条中间轨道系数依次为 $(s-d)/2,(t-d)/2,(h-d)/2$。自由轨道系数为 $(r-s-t-h+2d)/4$。故全部条件是

  $$
    s\equiv t\equiv h\equiv d\pmod2,\qquad
    r-s-t-h+2d\equiv0\pmod4. \tag{1}
  $$

* **奇素数 $\ell$** 时 $G=C_{2\ell}$ 只有 $1,S,B,G$ 四个子群。依次倒解 $n_G=d,\ n_S=(s-d)/2,\ n_B=(t-d)/\ell,\ n_1=(r-s-t+d)/(2\ell)$。全部条件是

  $$
    s\equiv d\pmod2,\qquad t\equiv d\pmod\ell,\qquad
    r-s-t+d\equiv0\pmod{2\ell}. \tag{2}
  $$

* 对一般 $\alpha$，若理想稳定子是整个 $D$，以上两表仍适用，$\sigma$ 取传送后的生成元。若理想稳定子平凡，则 $G_\alpha=\langle\tau\rangle$。仅有 $\phi_1\equiv\phi_{\langle\tau\rangle}\pmod2$。素数次假设穷尽了这些情形。

在有理 $N$ 的见证集中，$t=d=\mathbf1_{\{N/2\ \text{为惯性有理素数}\}}$。确实，交换强制 $x=y=N/2$。一个正有理整数若生成素理想，必为有理素数 $p$。此时 $(p)$ 为素理想正是 $p$ 惯性。合数、分歧素数及分裂素数都不满足。唯一可能的对角点也被整个 $G$ 固定。类似地 $s$ 等于两端均为惯性有理素数的有序计数。因此奇 $\ell$ 满足 $r\equiv s\pmod{2\ell}$ 和 $u\equiv(s+d)/2\pmod\ell$。右边后一项是无序惯性计数。没有单独稳定子为 $B$ 的轨道。

## 3　二次域的三种不动点

取 $\mathcal O=\mathbb Z[\sqrt2]$，$\sigma$ 为共轭。把有序点写成 $(a+b\sqrt2,N-a-b\sqrt2)$，其中 $a,b\in\mathbb Z$。正性的两个开条件为 $a>|b|\sqrt2,\ N-a>|b|\sqrt2$。对偶数 $N\ge4$，令 $m=N/2$。

| 子群 | 算术条件 | 标记 |
|---|---|---|
| $S$ | $b=0$ 且 $a,N-a$ 为惯性素数 | $s=\#\{a:\ a,N-a\text{ 都是 }\equiv3,5\bmod8\text{ 的素数}\}$ |
| $B$ | $a=m,\ b=0$，且 $m$ 为惯性素数 | $t=d$ |
| $C$ | 第二项等于第一项的共轭，即 $a=m$，且 $m+b\sqrt2$ 全正、为素元 | $h=d+2T,\quad T=\#\{b\in\mathbb Z_{>0}:m+b\sqrt2\gg0\text{ 为素元}\}$ |

奇素数是否惯性由 $X^2-2\bmod p$ 给出，二次互反补充律给 $(2/p)=-1$ 的两类 $3,5\bmod8$。在 $2$ 上有 $(2)=(\sqrt2)^2$。表中的条件分别来自 $\sigma,\tau,\sigma\tau$ 对两项的定义，且固定第一项（或指定其共轭为第二项）后，另一项的素性在后两行自动成立。代入 (1) 得

$$
 r\equiv s+2T\pmod4,\qquad
 u\equiv (s+d)/2+T\pmod2. \tag{3}
$$

## 4　一个平方检验给出模 4 的完整答案

**[猜想]（完整证明草稿，待独立审稿）。** 对每个 $N\ge4,\ N\equiv4\pmod8$，定义

$$
 e(N)=\mathbf1_{\{(N^2-8)/8\text{ 是整数平方}\}} .
$$

则自由轨道以外的 Burnside 类、计数的余数分别为

$$
 [W_K(N)]=e(N)[G/C]+j_N[G/1]\quad(j_N\in\mathbb Z_{\ge0}),\qquad
 r_K(N)\equiv2e(N)\pmod4,\quad u_K(N)\equiv e(N)\pmod2 . \tag{4}
$$

**证明。** $3,5\bmod8$ 的两项相加，只取 $0,2,6\bmod8$，故 $s=d=t=0$。在 $C$ 的一行，$m$ 偶，故 $m+b\sqrt2=\sqrt2(b+(m/2)\sqrt2)$。$(\sqrt2)$ 的商环为 $\mathbb F_2$，它是素理想。这个倍数若为素元，就与 $\sqrt2$ 伴随，故绝对范数为 2。反之，绝对范数为 2 的主理想指数是 2，一定为素理想。因要求全正，只取正范数。于是 $C$ 的条件恰为

$$
 m^2-2b^2=2,\qquad b\in\mathbb Z. \tag{5}
$$

方程本身保证 $m>|b|\sqrt2$，且 $m\ge2$ 使 $b\ne0$。给定 $N$，正 $b$ 唯一可能为 $\sqrt{(N^2-8)/8}$。因此 $h=2e(N)$。当 $e(N)=1$ 时，两个符号形成一条 $G/C$ 轨道，其他点的稳定子均平凡。由 (M) 得 (4)。右端只看 $N$，可用整数平方根计算。∎

**哪些目标给出非零余数。[猜想]（完整证明草稿，待独立审稿）。** 令 $\eta=3+2\sqrt2$，定义

$$
 N_j=(2+\sqrt2)\eta^j+(2-\sqrt2)\eta^{-j},\quad j=0,1,\ldots . \tag{6}
$$

这些恰是 (4) 中 $r\equiv2\pmod4$ 的所有目标。事实上写 $(2+\sqrt2)\eta^j=m_j+b_j\sqrt2$，初值为 $(2,1)$，乘 $\eta$ 给 $(3m_j+4b_j,2m_j+3b_j)$，保持范数 2、正系数与 $m_j\equiv2\bmod4$。反过来，任一 (5) 的正系数解在 $b=1$ 时为 $(2,1)$，$b=2$ 无解。对 $b\ge3$，乘 $\eta^{-1}$ 所得 $(3m-4b,3b-2m)$ 两坐标为正，因 $m>\sqrt2 b>4b/3$ 且 $9b^2>4(2b^2+2)$。其第一坐标小于 $m$，因 $m<2b$。下降终止于 $(2,1)$，证毕。由 (6)，非零目标至 $X$ 有 $\log X/\log\eta+O(1)$ 个，在这条等差数列中密度为零。另有整条零余数子列 $N\equiv12\pmod{24}$，因为 (5) 在 $3\mid m$ 时要求 $b^2\equiv2\bmod3$。零余数仍允许有自由轨道。∎
