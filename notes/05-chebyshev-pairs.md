# 05 · Chebyshev–格不等式能否数哥德巴赫素数对

**Q1 的结论。** 能造出一个整数，使 $N/2<p<N$ 的素数 $p$ 的整除性恰好判别 $N-p$ 的素性，而且它的总对数大小可以独立算准。例子是 $F_N=\prod_{q<N/2,\ q\ {\rm 素}}(N-q)$。尚缺的是把总大小中属于素数对的那一部分分离出来。下文把这一步化为关于余因子 $k\ge2$ 的一个带符号和，并算出它应有的中心项。Rubinstein 讲解稿的 (M) 控制同一个素数的 Frobenius 数据，没有给出这个带符号和的界，也没有给出 P2 的奇特征能量界。

按工程约定使用 RH 与 Dirichlet GRH。下文的“讲解稿”指 2026-11-22 的 v2。其 Part I、Part II §§1–6、Part III §§III.11–III.12 给出的证据层次不同。特别是 (M) 在 Part II 引自形式化工程，§III.11 在明列的输入下推出它，§III.12 则是独立完成的示例。本文涉及素数对的新推导标作**草稿**，未作独立审稿。[讲解稿全文](../refs/rubinstein-rh-exposition-v2.txt) · [项目基线 §5](03-post-GRH.md) · [障碍 B1–B4](01-landscape.md)

## 1　(M) 的量词、素数和误差

**[讲解稿引述，Part II (II.14)、(II.16)、(M)，§III.11 M1、M9、M11]** 以下用 $L=4n$ 表示讲解稿的二幂模，保留 $N$ 给哥德巴赫。给定充分小的 $\varepsilon>0$，有任意大的 $Z$，使每个 $x\in[Z,Z^{3/2}]$ 都能取到一组数据。辅助尺度满足 $x^{1/J}\le Y\le x$，$J$ 只依赖 $\varepsilon$。两个辅助素数满足 $q\equiv3\bmod8$、$d\equiv7\bmod16$、$q\mid d+1$，且 $\log q\asymp Y^{\varepsilon/5}$、$\log d\asymp Y^{\varepsilon/5}(\log Y)^2$。允许这对素数随 $x$ 变，同一 $x$ 的各平移须共用它们。令

$$
K=\mathbb Q(\sqrt{-d}),\qquad
E=\mathbb Q(\zeta_L+\zeta_L^{-1},\sqrt{-q},\sqrt{-d}),\qquad
H=(\mathbb Z/L\mathbb Z)^\times/\{\pm1\}.
$$

$n$ 为二的幂，$x^{2+8\varepsilon}\le n\le2x^{2+8\varepsilon}$，$\#H=n$。$\chi_d,\chi_q$ 分别为模 $d,q$ 的勒让德特征。表有两行、$n$ 列。对 $r=p^h$，$p\nmid 2q$，在标签 $t\in T\subset H$ 下，格子是

$$
i_t(r)=\big((1+\chi_q(r))/2,\ t[r]\big),\qquad [r]=\{r,-r\}\bmod L .
$$

取 $b=\exp(x^\varepsilon)$、$|a_t/b-x|\le1$。对平移 $u\in H$、第 $j$ 次提升，权表 $w=w_{u,j}$ 为正整数。在第一行（行号 $1$）的列 $uT_2$ 上，$b\le w\le b(1+1/(nx^2))$，其余格子满足 $a_t/w\ge \exp(x^{\varepsilon/3})/3$。$\delta=\#T_2/n\ge x^{-\varepsilon}$，$\#T/n\ge x^{-\varepsilon/8}/2$。令 $a=a_t$，定义

$$
\begin{aligned}
P_{u,t,j}
 &=\sum_{p\nmid2q}\sum_{h\ge1}
  (1-\chi_d(p^h))\log p\,
  \big(a/p^h-w_{u,j}(i_t(p^h))\big)_+,\\
M_{u,t,j}
 &=a\big(\log a-1-\gamma+c_d-\langle\log w_{u,j}\rangle\big),\qquad
c_d=\frac{L'}{L}(1,\chi_d),\qquad
\langle\log w\rangle=\frac1{2n}\sum_i\log w(i).
\end{aligned}
$$

这里及以下 $p$ 在素数中取值，$(s)_+=\max(s,0)$。主不等式为

$$
\frac1n\sum_{u\in H}\sum_{t\in T}\sum_{j=1}^m(P_{u,t,j}-M_{u,t,j})
\ \le\ \mathcal E,\qquad
\frac{\mathcal E}{B}\le x^{C\varepsilon}
\left(\frac{x}{m}+\frac{xm}{k}+m+\frac{k}{n^2}\right),
\qquad B=\#T\,m b\,\delta/2. \tag{M}
$$

$C$ 绝对，$x\ge x_0(\varepsilon)$。形式化工程在这里用的版本对每个 $u$ 已经控制 $\sum_{t,j}(P-M)$，取平均得到上式。单个格子的误差可以更大。$m$ 是一条链的提升次数，$k$ 是初始秩，每个平移下还另有许多条由不同权数据标记的链。

**局部计数。** 对 $p\nmid 2qd$，贡献来自在 $K$ 中惰性的 $p$ 的**奇次幂**，系数为 $2\log p$。分裂素数及偶次幂的系数都是零。$p=d$ 分歧，**每一幂**的系数均为 $\log d$，只可能在大截断下有贡献。$2,q$ 因 $\chi_d(2)=\chi_d(q)=1$ 可略。辅助条件还使 $Y^{\varepsilon/5}$ 以下的小素数分裂。格子权给出的核是 $w(a/(w p^h)-1)_+$。在尺度 $x$ 上被选中的幂还须是模 $q$ 的平方，且列须落在所选平移中。平均 $u$ 消去列条件，大尺度的其余格子由 Estimate C 消去。小尺度留下的系数（提取 $B$ 后）为 $(1+\chi_q(r))(1-\chi_d(r))$。在与 $2qd$ 互素的幂上，模 $q$ 平方且模 $d$ 非平方时为 $4$，其余为零。这里的两个测试都作用于 **同一个 $r$**。

**为何有这个主项和这个线性项。** 固定模数后，一格中有贡献的素数密度为 $1/(4n)$，乘 $2\log p$ 后的切比雪夫密度为 $\mu=1/(2n)$。设 $S_i(y)$ 为该格带核 $(y/r-1)_+$ 的和。分部求和给出 $S_i(y)=\mu y\log y+C_i y+R_i(y)$。各格相加是普通素数幂和减去 $\chi_d$ 扭转的和。$\sum_{r\le y}\Lambda(r)/r-\log y\to-\gamma$，核中的 $-1$ 再贡献 $-1$，减去扭转项贡献 $+c_d$。所以 $\sum_i C_i=-1-\gamma+c_d$。把 $y=a/w_i$ 代入并乘回 $w_i$，逐项相加便有 $P-M=\sum_i w_iR_i(a/w_i)$。这只用固定模数计算中心，不把固定模数的误差界外推至增长的模数。[讲解稿 Part II §5，特别是 (II.22)–(II.24)](../refs/rubinstein-rh-exposition-v2.txt)

格映射在两个方向上独立地给出同一表达式。

- **有限素位。** 在惰性素数处，高度二形式群的逆对数每次至多损失约 $1/(p^2-1)$ 的赋值，导数的阶乘每次给约 $1/(p-1)$。差为 $p/(p^2-1)=p^{-1}+p^{-3}+\cdots$。在 $p^h$ 这一级，Frobenius 后再复共轭所到达的位置有权 $w$，该处的每个子式在同一方向至多吸收一次微分，于是留下 $(a/p^h-w)_+$。乘积公式按平方范数计量，一单位共同赋值给 $2\log p$。实际定理还要支付数位、轨道重复及格指数损失。取 $a\simeq xb$，除以巨大 $b$，才使舍入损失可承受。
- **无穷素位与格的余体积。** 高斯平方范数 $\|z^a\|^2=a!$ 给 $a\log a-a$。Rallis 内积公式及核估计控制同一映射的高度。代数坐标带来 $-a\log\Omega_E$，其中 $\log\Omega_E=\gamma+\log(2\pi/\mathrm{rd}_E)-c_d$，$\mathrm{rd}_E$ 是根判别式。Weyl 维数、Siegel 质量与 Siegel–Weil 计数消去多余阶乘，等级计数贡献 $-a\langle\log w\rangle-a\log(\mathrm{rd}_E/(2\pi))$，等级素数的修正亦相消。合并恰得 $M$。若每次微分多一个未算准的常数，误差乘回 $a$，在目标尺度上至少达 $x$。[讲解稿 (II.54)–(II.59) 及 §III.11 引理 M5](../refs/rubinstein-rh-exposition-v2.txt)

**平方根从哪里来。** 链两端一次性的成本被 $m$ 次局部收益摊成 $x/m$。逐步的成本自身随 $m$ 增长，累积再归一化后留下 $m$。取 $m\asymp x^{1/2-\varepsilon/16}$，两项在 $x^{1/2+O(\varepsilon)}$ 平衡。取 $k\asymp x^{9/2+10\varepsilon}$，则 $xm/k=x^{-3+O(\varepsilon)}$，$k/n^2\asymp x^{1/2-6\varepsilon}$。前者来自计数及等级处的秩误差，后者来自高度界。若归一化的逐步成本成了 $m^2$，同一平衡只能到 $x^{2/3}$。

**通向 RH 的最后一步。** 写 $G_\zeta(x)=\sum_r\Lambda(r)(x/r-1)_+-x\log x+(1+\gamma)x$，非主特征的 $G_\chi$ 以 $+x(L'/L)(1,\chi)$ 定中心。上面的剩余类和定中心后等于 $G_\zeta+G_{\chi_q}-G_{\chi_d}-G_{\chi_q\chi_d}$。Estimate B 对同一对辅助素数的三个扭转给绝对界，Estimate C 已在远大于 $x$ 的尺度处理其余格子，故得到 $G_\zeta(x)\le x^{1/2+O(\varepsilon)}$。Mellin 核为 $1/(s(s-1))$，减主项后零点仍是极点。在全尾段有上界时可对最终定号的 $x^\theta-G_\zeta(x)$ 用 Landau 定理。讲解稿对长窗口用高阶 Mellin 导数局部化证明变体。这里需要的是一个极点若存在便强迫窗口中出现大振荡的定理。单个偶数缺少表示，没有已知的这种极点判据。[讲解稿 Part I §§I.1、I.6 及 Part II §§1、3、5](../refs/rubinstein-rh-exposition-v2.txt)

### 十三条输入各自允许怎样的“同时”

下表按 §III.11 的编号。“形式通用”指取得相应算术数据之后可以复用推理。更换域、等级或让导子随目标 $N$ 增长，仍须证明所用估计的常数一致。

| 输入 | 对原构造的依赖 | 可复用的部分与限制 |
|---|---|---|
| H0 参数、权、列、每个平移有可用的链 | 表来自 $E$ 的嵌入及 $H$，行来自 $\chi_q$ | Behrend 选列、密度与平移计数是组合步骤。换列群须重做密度与权的相容性。 |
| H1 配对高度 | $\Omega_E$ 中的 $c_d$ 绑定于一个 $K$。归一化还用该 $E$ 上的内积、局部指数、分母界 | 高斯估计可张量化。各分量的范数不产生反射素数对所需的线性项。 |
| H2 等级修正 | 两个等级素数处的局部指数须与同一构造匹配 | 对原有各条链有界。换等级或靶空间须重新核算。 |
| H3 两条链的高度差 | 比较同一族、同一归一化下的显式高度 | 比较法可对一族做，前提是族内差异仍在误差预算内。 |
| H4 等级素数与形式计数 | 质量公式、根判别式及该族权给出等级的双侧控制和族内比较 | 维数和质量均可用于族，精确的线性项及计数误差依赖该族。 |
| H5 起始格斜率 | 依赖该域与等级的形式格余体积 | 斜率定义通用，原有数值界有指定的格。 |
| H6 黏合格的整性、平均及最大斜率 | 局部赋值来自同一剩余特征 $p$ 下的高度二对数、特殊核的整性及对偶性。see-saw 使中间扭转共用最终配对 | 可逐素位选择扭转并黏合。此处各处的整性、范数和像空间属于同一张映射。 |
| H7 素数和与实际赋值收益之差 | 直接把 $\chi_d(p^h)$、Frobenius 轨道和权写进 $P$，控制十一类损失的总量 | **必须替换的局部命题。** 原有结论可逐链累加惰性素数的贡献。每份贡献仍只涉及一个素数。 |
| H8 从一族像的秩到平均斜率 | 指定 Bessel 配对的相对迹公式给一、二阶矩，保证像几乎张满共同靶格 | 秩到斜率的线性代数通用。这里的二阶矩是配对映射的矩。取遍奇特征所需的则是素数和的二阶矩。 |
| H9 斜率范围 | 用 $E$ 上 Galois 上同调长度控制分母，并用 H2 | 已含一族扭转的总成本。不同导子或不同域的总成本无现成界。 |
| H10 靶空间的损失比例 | 使用格所张子空间在靶空间中的余维比例 $\delta_p\le1/2$（$\delta_p$ 为原稿记号） | 是族上的条件，换成奇特征投影须重新估算。 |
| H11 各源空间秩为正 | 来自原有族的维数与子空间估计 | 正秩的逻辑通用，不能据此断定新的周期非零。 |
| H12 窗口供给 | 同一 $x$ 上须同时有 H0–H11 和与之匹配的好 $q,d$ | 能选辅助模数，能处理任意远的合适窗口。预先指定的每个哥德巴赫模数需要更强的量词。 |

原稿对 H0–H11 给出单尺度归约，对 H12 给出窗口归约。H7 的总损失被引用，H2、H3、H5、H9、H4 的第三部分与 H12 在讲解稿中作为输入。§III.12 用双纽线展示了局部收益和实际大小之间的差距。Le16 在 $p\equiv3\bmod4$ 给出 $[p](X)\equiv-X^{p^2}\pmod p$，Le18 给 $v_p(\mathrm{sl}^{(a)}(0))\ge\lfloor ap/(p^2-1)\rfloor$。Le9、Le19 说明这些非零导数的对数大小为 $a\log a+O(a)$，惰性素数的保证贡献仅为其一半。反向的例子是高斯整数的简单 θ 级数，其归一化系数 $r_{30}$ 有 $v_3(r_{30})=14$，相应局部目标是 $45$。Le22 对一个扭曲的双变量局部例子验证了全部次数的整性，两个变量仍在**同一个**剩余特征下。这些例子说明两侧必须在同一对象上同时达标。[讲解稿 §III.11 §§1、4、7 及 §III.12 Le9、Le16、Le18–Le22](../refs/rubinstein-rh-exposition-v2.txt)

**族版本已经做了什么。** §III.1 定理 III.1.1 对固定模 $M_0$ 的全体 $\xi$，同时处理 $\xi\chi_q^i\chi_d^j$ 的本原诱导特征，$(i,j)\ne(0,0)$，起始尺度可依赖 $M_0$。在 ζ 的构造中，Estimate C 同时控制表展开中的 $4n$ 个特征，截断须达到 $\exp(x^{\varepsilon/3})/3$。§I.10 还说明，对给定阶数 $o$ 的本原 $\psi$ 可扩张 $E$，在 $\psi$ 的循环族上控制 $G_\zeta+(3o+1)^{-1}\sum_{j=1}^{o-1}\Re G_{\psi_j}$，其中 $\psi_j$ 本原诱导 $\psi^j$。这些仍是 $\Lambda(r)$ 的**线性**统计。模 $N$ 的“奇”只要求 $\chi(-1)=-1$。例如 $N=2\ell$、$\ell\equiv1\bmod4$ 为素数时，唯一非平凡的二次特征是偶的，却有 $(\ell-1)/2$ 个奇特征。逐域叠加惰性指示函数，或把定模结论取 $M_0=N\asymp x$，均没有产生 $\chi(n)\overline{\chi(m)}$ 的反射项。

## 2　P2 真正要求的精度

**[本工程已证，P2]** 固定非负、非零、对称于 $1/2$ 的光滑函数 $w$，支撑在 $(1/3,2/3)$。令 $a(n)=w(n/N)b(n)/\sqrt N$，并在 $(n,N)>1$ 处置零。记 $A_\chi=\sum a(n)\chi(n)$、$D_b=\sum |a(n)|^2$、$G_b=\sum_n a(n)a(N-n)$。在模 $N$ 单位群上令 $Ja(n)=a(-n)$、$\Pi_-=(1-J)/2$。则

$$
\frac{2}{\varphi(N)}\underbrace{\sum_{\chi(-1)=-1}|A_\chi|^2}_{E_-(b)}
 =2\|\Pi_-a\|_2^2
 =\frac12\sum_{n\bmod N}|a(n)-a(-n)|^2=D_b-G_b. \tag{1}
$$

取 $b=\theta_{\mathbb P}$，其中 $\theta_{\mathbb P}(n)=(\log n)\mathbf1_{n\ {\rm 素}}$。此时严格不等式 $E_-<\varphi(N)D_b/2$ 等价于**该窗口、该互素支撑上**有一对素数。窗口外的表示应在全区间问题中另计。另若表示中的素数 $p\mid N$，则 $p\mid N-p$ 迫使两素数相等，所以限制到单位群只会删去 $N/2$ 为素数的对角表示。取 $b=\Lambda$ 时，$G_\Lambda>0$ 也可能来自高次素数幂。大于等于二次的素数幂至多 $O(\sqrt N)$ 个（平方至多 $\sqrt N$ 个，其余为 $O(N^{1/3}\log N)$ 个），每个位置的乘积至多 $O_w(\log^2 N/N)$。故

$$
0\le G_\Lambda-G_{\theta_{\mathbb P}}\ll_w N^{-1/2}\log^2N .
$$

写 $c_w=\int_0^1 w(t)w(1-t)\,dt>0$，$\mathfrak S(N)$ 为 §3(e) 明定的奇异级数。对上述两种权均有 $D_b\sim \|w\|_2^2\log N$，预测的 $G_b$ 为 $c_w\mathfrak S(N)$。因此一个足够的**新命题**是对所有充分大的偶数、某个固定 $\eta>0$ 有

$$
E_-(\Lambda)\le\frac{\varphi(N)}2\big(D_\Lambda-\eta c_w\mathfrak S(N)\big). \tag{2}
$$

(2) 留出的余量足以排除高次幂。用素数专用权时，任何严格亏损已足以证明窗口内存在表示。GRH 给光滑非主振幅 $|A_\chi|\ll_w\log N$，逐个平方再相加只给 $O_w(\varphi(N)\log^2N)$。即使用 Parseval 得到总能量 $\varphi(N)D_b$，分给奇特征的份额仍须在 $\varphi(N)\mathfrak S(N)$ 尺度上判定。按 B2 做替换，(1) 对该窗口和单位群上的任何实权都成立，包括支撑在 $\lambda(n)=(-1)^{\Omega(n)}=+1$ 上的权。不能凭这个恒等式把后一集合的加法行为认作素数的加法行为。[P2 恒等式与证明](../proofs/P2-energy-parity.md)

## 3　五个候选的局部信息与大小

### (a) 两个 CM 对象的乘积、导数或卷积

在 $\mathfrak p\mid p$ 处，外张量积把两个同特征纤维放在一起。对两个系数的积有 $v_{\mathfrak p}(AB)=v_{\mathfrak p}(A)+v_{\mathfrak p}(B)$。即使投影到“两个 CM 域都惰性”的分量，得到的也是两个 Frobenius 条件在 **$p$** 的交。若 $z$ 是形式群坐标，$g(N-z)$ 还需要指定一个有整模型的代数平移点，复数 $N$ 本身没有给出这种代数点。即使已选好平移，Leibniz 展开也只有 $\binom ai(-1)^{a-i} f^{(i)}(0)g^{(a-i)}(N)$，两因子均在 $\mathfrak p$ 约化。若 $z$ 是模参数，$N-z$ 落在下半平面。改取两个正频率级数的积，则第 $N$ 个系数确实是加法卷积，要另问这两个系数列数的是什么，见 (d)。

固定若干同余条件也说明了局限。在任一固定偶模的可逆类中，既有素数，也有两个素数的乘积（分别选取合适的可逆类，用等差数列素数定理）。固定 $p$，令这些数分别充当 $N-p$，可以保留这些同余数据。这个检验针对固定局部标签。若让域或模数随 $N$ 变，大模数甚至可以逐项编码素性，编码的构造和高度就必须计入证明。

**大小及 B1/B2/B4。** 纯张量的高度可以由两因子算出，只凭高斯增长估计，平方范数的对数仍有 $O(a)$ 的线性误差。两者都没有反射项的中心与精度。原 CM 赋值定义在一个真素数处。把第二个位置换成同局部标签的偶 $\Omega$ 数，不影响这一步（B2）。分别估计两个边缘分布得不到逐点相关（B1）。把第二个位置改成 $p+2$ 仍遇到同一缺口（B4）。普通乘积的提案至此终止。

### (b) 二项式、整系数多项式与分圆值

- $v_p\binom Nk=\sum_{h\ge1}(\lfloor N/p^h\rfloor-\lfloor k/p^h\rfloor-\lfloor(N-k)/p^h\rfloor)$。特别对 $N/2<p<N$，有 $p\mid\binom Nk$ 当且仅当 $N-p<k<p$。这是可逐点验证的区间条件，$N-p$ 可以是合数。Stirling 能把大小算得很准，指数记下的仍是进位。
- $\prod_{1\le n<N}n(N-n)=((N-1)!)^2$。在对称子区间取积也只是一个平方。逐个筛掉小素数时，$\ell\mid n(N-n)$ 意味着 $n\equiv0,N\bmod\ell$，两类在 $\ell\mid N$ 时合并。这恰好解释 HL 的局部密度。要让无小素因子自动等价于素数，筛到平方根所需的误差控制会重现 B2。
- 对整数 $A\ge2$，若 $p\nmid mA$，则 $p\mid\Phi_m(A)$ 等价于 $A\bmod p$ 的乘法阶为 $m$。固定 $A$ 时由分圆乘积式甚至有 $\log\Phi_m(A)=\varphi(m)\log A+O_A(1)$，误差由 $\sum_{d\ge1}|\log(1-A^{-d})|$ 控制。类似地，$T_m((u+u^{-1})/2)=(u^m+u^{-m})/2$ 把好素位上的 Chebyshev 多项式条件变为乘法阶条件。两者都没有把补数素性反馈给 $p$。
- 一个值得保留的特殊值是 $\Phi_m(1)$。由 $\prod_{d\mid m,\ d>1}\Phi_d(1)=m$ 归纳，它在 $m=\ell^j$ 时等于 $\ell$，其余 $m>1$ 时等于 $1$。故 $\lfloor\Phi_m(1)/m\rfloor$ 是精确素性指标。例如 $\prod_{p\le N-2}p^{\lfloor\Phi_{N-p}(1)/(N-p)\rfloor}$（$p$ 为素数）精确编码有序素数对。它的对数等于 $\sum_{p+q=N}\log p$，求大小仍需估计原来的素数对和。

**B1/B2/B4。** 进位、阶和局部根数是逐点可算的，但它们只筛局部条件。把第二个因子换成具有同一批局部分布的偶 $\Omega$ 权，基于这些分布的估计仍然通过。显式插入 $\Phi_m(1)$ 的素性指标区分了它们，代价在求大小时全数返回。对 $n(n+2)$ 也有同样的两类或一类禁余数。没有基于这些特例排除一切依赖 $N$ 的多项式的普遍不可能定理。

### (c) Gauss 和、Jacobi 和与奇特征投影

**[已知定理+出处]** 先区分有限域的特征与乘法特征的阶。在 $\mathbb F_Q$、$Q=\ell^f$ 上，$\xi,\xi',\xi\xi'$ 均非平凡时，$J(\xi,\xi')=\tau(\xi)\tau(\xi')/\tau(\xi\xi')$，$J\bar J=Q$。其理想只支撑在 $\ell$ 上方。写 $\xi=\omega^{-a}$、$\xi'=\omega^{-b}$，其中 $\omega$ 为 Teichmüller 特征，$s_\ell$ 为 $\ell$ 进制数位和。相应嵌入下的赋值（$v_\ell(\ell)=1$）为 $(s_\ell(a)+s_\ell(b)-s_\ell(c))/(\ell-1)$，$c\equiv a+b\bmod(Q-1)$ 取标准代表。它数的是指数的进位。即使让特征阶整除 $N$，这个范数和这个赋值也由剩余域及指数给定。对于本原 Dirichlet Gauss 和，同样有 $|\tau(\chi)|^2=\mathrm{cond}(\chi)$。[Evans 等，Stickelberger 数位和公式，定理 3.4](https://arxiv.org/pdf/math/9807029#page=9)

在真正的偶模 $N$ 上，将 Dirichlet 特征在非单位上延为零，则 $\sum_{x\bmod N}\chi(x)\chi'(1-x)=0$，因为 $x$ 与 $1-x$ 至少有一个为偶数。改成哥德巴赫的目标剩余类 $N\equiv0$ 后，

$$
\sum_{x\bmod N}\chi(x)\chi'(-x)
=\chi'(-1)\varphi(N)\,\mathbf1_{\chi\chi'=\chi_0}.
$$

这是完全和的退化。也不能把一般合数模的非本原、平凡或退化 Jacobi 和一律套入有限域中的 $J\bar J=Q$。讲解稿自身在 §III.9 讨论 Jacobi 和与 Stickelberger 型界，用途是控制分母所涉的上同调长度。那里以广义 Bernoulli 数的赋值上界控制负分量的长度，估计中没有出现 $A_\chi$。[讲解稿 §III.9 第 4 节](../refs/rubinstein-rh-exposition-v2.txt)

与 P2 的真实代数联系是 (1) 的反射投影。若用整数权，$2\Pi_-=1-J$ 就是一个整矩阵。乘法群代数中，卷积算子的奇分量可给出由 $A_\chi$ 组成的谱，奇分量上 $B^*B$ 的迹能给出平方和，行列式给出乘积。小行列式不能给大特征值之和以上界。即使改用整数素数指标，投影范数仍由 $a(x)$ 与 $a(-x)$ 的重叠决定。实际 $\Lambda(n)w(n/N)/\sqrt N$ 还含有对数和光滑权，不能直接把它的能量当作代数整数的范数。

**B1/B2/B4。** 普通 Gauss/Jacobi 和的大小可以精确求出，但没有窗口或素数权。置入不完全素数权就失去上述因子分解，逐点留下 (1) 的未知量。正交公式对偶 $\Omega$ 权逐字成立（B2）。全体特征在这里能精确挑出 $n+m=N$，却没有估计该单个系数（B1）。这个单模技巧用到了反射 $n\mapsto -n$ 和窗口长度小于 $N$。差为二时模 $2$ 只记录同奇偶，用大模数的加法平移 $n\mapsto n+2$ 也不是单位群上的乘以 $-1$（B4）。

### (d) see-saw、Siegel–Weil 和加法周期

加法约束本身有精确周期。用 $e(t)=e^{2\pi i t}$，令 $S(\alpha)=\sum_n\Lambda(n)w(n/N)e(n\alpha)$。其平方在加法圆上的第 $N$ 个 Fourier 系数是 $\sum_{n+m=N}\Lambda(n)\Lambda(m)w(n/N)w(m/N)$。对一般自守形式的 Fourier 展开也有同样的幺幂子群积分。讲解稿的 see-saw 起的作用是把提升链的**终端配对**辨认为 Bessel 周期，使中间 Hecke 扭转可变而最终配对可比，由此黏合整格。它没有将上述 $S$ 实现为自守输入。[讲解稿 Part II §§6.2、6.8 及 §III.11 对 H8 的说明](../refs/rubinstein-rh-exposition-v2.txt)

经典正交 θ 核中，幺幂元 $n(b)$ 在向量 $v$ 上给出相位 $\psi(bQ(v))$。直和 $Q_1\perp Q_2$ 的 θ 核确实把 $Q_1(v)+Q_2(v')=N$ 变成一个 Fourier 系数。在 Siegel–Weil 公式的适用范围内，对属作质量加权平均，可用 Eisenstein 系数和局部表示密度来计算。单个格还可能有尖点部分。最简单的检验是两个平方和格的直和，其系数为 $r_4(N)=8\sum_{d\mid N,\,4\nmid d}d$，故 $r_4(2^j)=24$（$j\ge1$）。这里相加的两个平方和值允许是任意被表示的整数。双曲平面 $Q(u,v)=uv$ 也只能在另行限制 $v=1$ 后给线性值，而 $u$ 仍遍历整数。[Li–Zhang 对经典及算术 Siegel–Weil 公式的表述](https://www.math.columbia.edu/~chaoli/KRO.pdf)

“$\mathrm{GL}_1\times\mathrm{GL}_1$ 上的 Eisenstein 乘积”须指定诱导、级数和测试向量。例如由两个 $\mathrm{GL}_1$ 特征诱导的 $\mathrm{GL}_2$ Eisenstein 级数，其好素位的 Fourier 系数是扭曲除数和 $\sum_{ab=n}\chi_1(a)\chi_2(b)a^s b^{s'}$（依归一化而异）。其乘积可处理加法除数问题。$\Lambda$ 出现在 Dirichlet 级数 $-\zeta'/\zeta$，提取 $\Lambda(n)=\sum_{d\mid n}\mu(d)\log(n/d)$ 需要乘法反演。把反演放到两个 Fourier 系数里，又要求对给定 $N$ 控制双重有符号尾和。没有从上述恒等式得到、以素数为支撑且给出 (2) 的周期公式。[Eisenstein 乘积的加法除数问题实例](https://arxiv.org/abs/2304.12572)

**B1/B2/B4。** 周期投影逐点正确，绝对值估计只给 $\int_0^1|S|^2\asymp_w N\log N$，目标是 $N\mathfrak S(N)$ 尺度。对 $N$ 平均可以取得抵消，要在单个 $N$ 上使用相位才补得回这个对数（B1）。通用投影对偶 $\Omega$ 权照样有效，二次型的局部密度也没有素性筛选（B2）。换为 $S\overline S$ 的第 $2$ 个系数即得到固定差的对应问题，普通周期仍在，素性估计仍缺（B4）。这里有可用的加法公式，但没有从它推出素数对非零性的步骤。

### (e) 移位素数的乘积如何识别素数对

**[草稿，以下为初等恒等式及已知估计的推导]** 取 $N\ge6$ 为偶数，令

$$
F_N=\prod_{\substack{q<N/2\\q\ {\rm 素}}}(N-q),\qquad h(N)=\log F_N .
$$

构造只需一次素数表。每个因子都在 $(N/2,N-2]$。故对 $N/2<p<N$，其中 $p$ 的唯一可能倍数就是 $p$ 本身。它一旦出现，重数即为一。于是

$$
v_p(F_N)=\mathbf1_{\mathbb P}(N-p),\qquad
T_1(N):=\sum_{N/2<p<N}v_p(F_N)\log p
=\sum_{\substack{q<N/2\\q,\ N-q\ {\rm 素}}}\log(N-q). \tag{3}
$$

例如 $F_{30}=28\cdot27\cdot25\cdot23\cdot19\cdot17$，超过 $15$ 的三个素因子恰好给出全部三个无序表示。对任意偶数，令 $d_N=\mathbf1_{\mathbb P}(N/2)$，$r(N)$ 计**有序**表示，则

$$
\frac{r(N)-d_N}{2}\log(N/2)\ \le\ T_1(N)
\le\frac{r(N)-d_N}{2}\log N. \tag{4}
$$

独立的大小估计只需素数定理。由带经典误差项的素数定理与分部求和，

$$
h(N)=\int_2^{N/2}\frac{\log(N-u)}{\log u}\,du+O(N/\log^2N)
=\frac N2+(\log 2)\frac N{\log N}+O(N/\log^2 N). \tag{5}
$$

第二式将被积函数写成 $1+\log((N-u)/u)/\log u$。置 $u=Nt$，$\int_0^{1/2}\log((1-t)/t)\,dt=\log2$。在 $u\ge\sqrt N$ 展开 $1/\log u$ 的误差可由 $|\log t|\log((1-t)/t)$ 的可积性控制，更小的 $u$ 总共只给 $O(\sqrt N\log N)$。所以**总大小的精度已经足够**。但只用 $T_1\le h(N)$，由 (4) 得 $r(N)\ll N/\log N$，对于 $\mathfrak S(N)$ 有界的 $N$ 仍大了一个对数。原因是每个合数因子的全部对数质量也计在 (5) 里。

#### 把已能估计的素因子扣除

固定 $0<\vartheta<1/2$，取 $D=N^\vartheta$。为免与 P2 的对角项混淆，这里的 $D$ 只表示除数截断。记 $\operatorname{Li}(y)=\int_2^y du/\log u$（$y\ge2$）。定义

$$
\begin{aligned}
M_D(N)&=\operatorname{Li}(N/2)
  \sum_{\substack{\ell^j\le D\\j\ge1,\ \ell\nmid N}}
                    \frac{\log\ell}{\varphi(\ell^j)},\\
T_{D,k}(N)&=\sum_{\substack{p>D,\ N/2<kp\le N-2\\N-kp\ {\rm 素}}}\log p
 \qquad(k\ge1).
\end{aligned}
$$

这里 $\ell,p$ 均为素数，$T_{D,1}=T_1$ 对充分大的 $N$ 成立。对**每个**偶数 $N$ 有

$$
h(N)=M_D(N)+\sum_{k\ge1}T_{D,k}(N)+o_\vartheta(N/\log N). \tag{6}
$$

证明只用三步。对 $\ell^j\le D$ 且 $\ell\nmid N$，每个 $\log\ell$ 的出现次数是 $q<N/2,\ q\equiv N\bmod\ell^j$ 的素数个数。用 Bombieri–Vinogradov（留固定余量 $\vartheta<1/2$）求和，权 $\log\ell\le\log N$，所得总误差为 $o_\vartheta(N/\log N)$。也可在工程的 GRH 下把逐模 $O(\sqrt N\log^2 N)$ 乘以 $\sum_{\ell^j\le D}\log\ell\ll D$。对于 $\ell\mid N$，只可能 $q=\ell$，这些素位共给 $O(\omega(N)\log N)$。对所有 $\ell^j>D,\ j\ge2$，即使把 $q$ 放宽为整数，总量也至多为

$$
\sum_{\substack{D<\ell^j\le N\\j\ge2}}
   (N/\ell^j+1)\log\ell
 \ll (N/\sqrt D+\sqrt N)\log^2N .
$$

这是把 $\sum_{j\ge2,\ \ell^j\le y}\log\ell\ll\sqrt y\log^2y$ 分段求和。剩下的每次一次幂 $p>D$ 以 $k=(N-q)/p$ 唯一入账。小素数的平方、立方等在 $M_D$ 内保留，它们可贡献次级项。[Bombieri–Vinogradov 的所用形式见 Lichtman (1.2)](https://arxiv.org/pdf/2309.08522#page=2)

**[数值证据]** 对 $4\le N\le1000$ 的全部偶数和 $4096,30030,65536,131072$ 共 503 个输入，直接因式分解逐一核对了 (3) 及有序计数的对角项。对 1500 组 $(N,D)$，(6) 作估计前的小素数幂、剩余高次幂和 $T_{D,k}$ 三部分，重组后在每个素位的指数均与直接分解相同。此项核验只涉及有限恒等式。

#### 余因子的局部密度能否算准到次级项

为检验还有没有一个未配平的主项，可把每个 $k$ 的 HL 模型写出来，而不假设任何一个 $T_{D,k}$ 服从该模型。记

$$
\begin{aligned}
C_2&=\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right),\qquad
\mathfrak S(N)=2C_2\prod_{\substack{\ell\mid N\\\ell>2}}\frac{\ell-1}{\ell-2},\\
\sigma_N(k)&=
\begin{cases}
\displaystyle\mathfrak S(N)\prod_{\ell\mid k}\frac{\ell-1}{\ell-2},&(k,N)=1,\\
0,&(k,N)>1,
\end{cases}\\
J_{D,k}(N)&=\frac{\sigma_N(k)}{k}
  \int_2^{N/2}\mathbf1_{\{u<N-kD\}}\frac{du}{\log u}.
\end{aligned}
$$

这是两个线性型 $p,N-kp$ 的局部根数。好素数禁止两个剩余类，$\ell\mid kN$ 且不同时整除二者时只禁止一个，$\ell\mid(k,N)$ 时每个类都被禁止。$N$ 为偶数，故 $(k,N)=1$ 时 $k$ 为奇数。大小积分中 $\log p$ 抵消了第一素数的密度分母，改变量 $u=N-kp$ 给 $1/k$。固定 $k$ 的 $J_{D,k}$ 只是预测。**把所有 $J_{D,k}$ 相加，中心项却可以严格核对。**

具体地，置

$$
C_N=-\gamma+
\sum_{\ell\nmid N}\frac{\log\ell}{(\ell-1)^2}
-\sum_{\ell\mid N}\frac{\log\ell}{\ell-1}.
$$

由 $\sum_{m\le D}\Lambda(m)/m=\log D-\gamma+o(1)$，取出 $\ell\mid N$ 的项，再用 $1/\varphi(\ell^j)-1/\ell^j=1/(\ell^j(\ell-1))$，得 $M_D/\operatorname{Li}(N/2)=\log D+C_N+o(1)$。第二个修正绝对收敛，截断 $\ell\mid N$ 的几何尾至多 $O((\log N)/D)$，故对这里的 $D$ 一致。

另一方面，$\sum_k\sigma_N(k)k^{-s}=\zeta(s) B_N(s)$（$\Re s>1$），其中

$$
B_N(s)=\mathfrak S(N)\prod_{\ell\mid N}(1-\ell^{-s})
                 \prod_{\ell\nmid N}\left(1+\frac{\ell^{-s}}{\ell-2}\right).
$$

逐因子计算得 $B_N(1)=1$、$\gamma+B_N'(1)=-C_N$。若 $B_N(s)=\sum_d b_N(d)d^{-s}$，则对任意 $\rho>0$ 有 $\sum_d|b_N(d)|/\sqrt d\ll_\rho N^\rho$。这是因为 $\ell\nmid N$ 的绝对值乘积在 $s=1/2$ 收敛，$\ell\mid N$ 的有限乘积连同 $\mathfrak S(N)$ 可被 $O_\rho(N^\rho)$ 控制。与调和和 $\sum_{m\le y/d}1/m=\log(y/d)+\gamma+O(d/y)$ 作卷积，并以同一个绝对值界估计 $d>y$ 的尾部，得到

$$
\sum_{k\le y}\frac{\sigma_N(k)}k
=\log y-C_N+O_\rho(N^\rho y^{-1/2}).
$$

取 $y=(N-u)/D\ge N/(2D)$ 并取充分小的固定 $\rho$，误差是 $o(1)$。把 $k$ 和 $u$ 的次序交换，$\log D+C_N$ 与 $\log((N-u)/D)-C_N$ 正好合成 $\log(N-u)$。因此，由 (5)、(6) 得到

$$
\begin{aligned}
M_D+\sum_{k\ge1}J_{D,k}&=h(N)+o_\vartheta(N/\log N),\\
T_1-J_{D,1}&=-\underbrace{\sum_{k\ge2}(T_{D,k}-J_{D,k})}_{\mathcal R_D(N)}
                      +o_\vartheta(N/\log N),\qquad
J_{D,1}=\mathfrak S(N)\operatorname{Li}(N/2). \tag{7}
\end{aligned}
$$

式 (7) 与 (M) 的相似之处在于，无穷处的次级项和所有余因子的局部密度配平，误差已小于要检测的量。难点在保留指定的余因子 $k=1$。以 $N=2^j$ 为例，固定 $k=3$ 的预测量就是 $J_{D,3}=\tfrac23J_{D,1}$（$3D<N/2$）。只留下这一项的未知波动就可能影响目标精度。式 (7) 需要其余各项的**总和**，并未要求逐一证明 $q+3p=N$ 等问题的渐近式。

#### 已经可以扣除哪些余因子

在工程采用的 Dirichlet GRH 下，令 $D=N^{1/3}$、$K_0=\lceil\sqrt N(\log N)^6\rceil$。对所有偶数一致地有

$$
\sum_{k\ge K_0}(T_{D,k}-J_{D,k})=o(N/\log N). \tag{7a}
$$

在实际和中先固定 $p$。此时 $D<p\le N/K_0$，所数的是 $q<N/2$、$q\le N-K_0p$、$q\equiv N\bmod p$ 的素数。$p\mid N$ 时只能 $q=p$，总权至多 $\log N$。其余素数模上，GRH 给 $\pi(t;p,N)=\operatorname{Li}(t)/(p-1)+O(\sqrt N\log^2 N)$，对 $2\le t\le N/2$ 一致。乘 $\log p$ 后的总误差为 $O(\sqrt N\log^2 N\cdot N/K_0)=O(N/\log^4 N)$，开闭端点的误差也在此范围内。把主项写成积分，其被积和为

$$
\sum_{\substack{D<p\le (N-u)/K_0\\p\nmid N}}\frac{\log p}{p-1}
  =\log\frac{N-u}{K_0D}+o(1)\qquad(2\le u\le N/2).
$$

这是素数定理的分部求和。两端都趋于无穷，去掉 $p\mid N$ 的代价至多 $\log N/(D-1)$。在模型一侧，取上面已算出的 $\sum_{k\le y}\sigma_N(k)/k$ 在 $y=(N-u)/D$ 与 $K_0-1$ 两处的差，得到相同的对数和一致的 $o(1)$。两侧对 $du/\log u$ 积分即得 (7a)。由此可把 (7) 中尚待控制的和限制到 $2\le k<K_0$。

**B1/B2/B4。** (3)、(5)、(7) 都对固定 $N$ 成立。对所有 $k$ 求和有足够精度，分离 $k=1$ 时仍要赢回一个对数（B1）。(3) 本身适用于任何代替素数的集合 $S$，右边随之变成 $\mathbf1_S(N-p)$。若直接取所有偶 $\Omega$ 数，连密度也会改变。若用在所测小模数、可逆剩余类及总质量上匹配的奇偶性筛模型，这些边缘估计则照样通过。因而 (3) 的素性识别是真实的，打破 B2 仍需对 $\mathcal R_D(N)$ 的算术估计。孪生素数也可用 $\prod_{X/2<q<X,\ q\ {\rm 素}}(q+2)$。对 $X/2+2<p<X+2$，其整除性恰好检测 $p-2$ 为素数，合数因子的对数质量也同样要扣除（B4）。

## 4　系数一的逐点上界能推出多强的下界

**[猜想 U]** 对上文的有序 $r(N)$，令 $H(N)=\mathrm{HL}(N)=\mathfrak S(N)N/\log^2 N$。目标是 $r(N)\le(1+o(1))H(N)$，沿**所有**趋于无穷的偶数成立。用无序表示时应将非对角主项除以二。系数 $1$ 本身仍是强的未解上界。一个可核对的无条件参照是 Lichtman 定理 1.2，在同样的 HL 归一化下给出 $3.3907+o(1)$。该文表中的 Bombieri–Davenport 常数为 $4$。“亏 $2$ 或 $4$”取决于筛与归一化，不能当作对所有方法的数值不可能定理。几乎所有偶数满足渐近公式则早已有圆法结果。[Lichtman，定理 1.2 及历史常数表](https://arxiv.org/pdf/2309.08522#page=2) · [Bazzanella–Languasco，经典几乎处处结果及短区间版本](https://research.unipd.it/retrieve/7b5ce69e-71b8-4f24-a06f-cd5daf13a84f/B-L.pdf)

**[由已知素数定理推出]** 有

$$
\sum_{\substack{N\le X\\2\mid N}}r(N)\sim
\sum_{\substack{N\le X\\2\mid N}}H(N)\sim\frac{X^2}{2\log^2X}. \tag{8}
$$

左边计三角形 $p+q\le X$ 内的有序素数点，用两次素数定理，面积常数为 $1/2$。奇数和至多涉及一个素数 $2$，贡献 $O(\pi(X))$。右边用偶数上 $\mathfrak S$ 的均值 $2$ 再分部求和。具体地，把 $\prod_{\ell\mid N,\ell>2}(1+1/(\ell-2))$ 按奇平方自由因子展开，均值乘上 $2C_2$ 为 $2C_2\prod_{\ell>2}(1+1/(\ell(\ell-2)))=2$，该乘积绝对收敛。[关于 von Mangoldt 加权总和的更精细结果见 Goldston–Yang](https://arxiv.org/abs/1601.06902)

**(U) 加 (8) 推出密度一。** 在 $I_X=(X,2X]\cap2\mathbb Z$ 上，设 $\epsilon_X=\sup_{N\in I_X}(r(N)/H(N)-1)_+$。(U) 给 $\epsilon_X\to0$，(8) 给 $\sum_{I_X}(H-r)=o(\sum_{I_X}H)$。于是

$$
\sum_{I_X}(H-r)_+
=\sum_{I_X}(H-r)+\sum_{I_X}(r-H)_+
\le o\Big(\sum_{I_X}H\Big)+\epsilon_X\sum_{I_X}H .
$$

因 $H(N)\gg X/\log^2 X$ 且 $\sum_{I_X}H\asymp X^2/\log^2X$，对每个固定 $\delta>0$，满足 $r(N)<(1-\delta)H(N)$ 的 $N\in I_X$ 只有 $o_\delta(X)$ 个。这给出相对渐近式在密度意义下成立。

**不能推出逐点正性。** 两种反例说明所缺的信息。

1. **整数列反例。** 对充分大的偶数取 $r^*(N)=d_N+2\lfloor(H(N)-d_N)/2\rfloor$，但在 $N=2^j,\ j\ge3$ 时置零。它满足精确上界 $r^*\le H$，还满足有序表示应有的奇偶性 $r^*\equiv d_N\bmod2$。取整的累计代价为 $O(X)$，删去二幂的代价为 $O(X/\log^2X)$，因为这些 $N$ 的 $\mathfrak S(N)=2C_2$。所以 (8) 成立，仍有无穷多个零。例外集即使至多对数大小，也能容纳这样的零。
2. **来自同一个集合的卷积反例。** 即便坚持对每个 $N$ 都有 P2，结论仍不随之而来。从素数集中，对每个 $j\ge3$ 删去一切 $p>2^{j-1}$、$2^j-p$ 为素数的 $p$。所得集合 $S$ 对 $2^j$ 没有表示，因为较大加数已删，而 $2^{j-1}$ 为合数。由已知常数上界 $r(2^j)\ll 2^j/j^2$，$X$ 以下删去的素数至多 $O(X/\log^2X)$（只需累加 $2^{j-1}<X$ 的各级）。它们参与的有序对至多 $O(X^2/\log^3X)$，故 $S$ 的表示数 $r_S$ 仍有 (8) 的渐近。**若**原素数满足 (U)，则 $r_S\le r$ 使 $S$ 自动继承同一逐点上界。所有模数、所有窗口对 $S$ 又都严格满足 (1)。这个构造限定了仅用上界、总和及 P2 的推理能力，对真实素数的哥德巴赫猜想没有给出反例。

还有一个符号问题。即使已经证明**同窗口、同权**的上界 $G_b\le H_w$，(1) 给的是 $E_-(b)\ge\varphi(N)(D_b-H_w)/2$，方向与 (2) 相反。反射对 $\{n,-n\}$ 中每对最多取一个点时，可以有 $D_b>0$、$G_b=0$ 和 $E_-=\varphi(N)D_b/2$。全区间未加权的 (U) 对给定窗口本身也不提供精确的 $c_w$。例如，若能把 $I_X$ 上的正亏损之和压到 $\min_{I_X}H$ 以下，一个零就会超出预算。由 (U)、(8) 得到的上界只有 $o(X^2/\log^2 X)$，而单个二幂的亏损只需 $\asymp X/\log^2 X$。另一条可能的路是证明一次零值必在可控制的区间制造一批亏损超过预算的偶数。P2 只联系同一个 $N$ 的量。

## 5　研究裁决与下一步

**保留 $F_N$ 作进一步检验。** 它在一个素位确实有二元判别式 (3)，高度有独立的次级项 (5)，余因子模型又能作独立的常数核对 (7)。对这个候选已无需重新猜 θ 核或周期的线性项。缺的精确命题可在 $D=N^{1/3}$ 上表述。下表中的估计均沿全体偶数取极限。

| 目标 | (7) 中所缺的不等式 |
|---|---|
| 系数 $1$ 的上界 (U) | $\displaystyle\liminf_{\substack{N\to\infty\\2\mid N}}\mathcal R_D(N)/J_{D,1}(N)\ge0$，由 (4)、(7) 知与 (U) 等价 |
| 有固定正比例的下界，因而哥德巴赫成立于充分大的偶数 | 对某个常数 $\eta>0$ 有 $\mathcal R_D(N)\le(1-\eta)J_{D,1}(N)$，这是充分条件 |
| 完整 HL 渐近 | $\mathcal R_D(N)=o(J_{D,1}(N))$ |

这里 $J_{D,1}\asymp \mathfrak S(N)N/\log N\gg N/\log N$，所以 (7) 的误差不会改变表中阈值。若坚持走 P2 的 θ–格路线，则需在同一范数下，给奇投影的整格映射建立导子随 $N$ 增长的高度界 (2)，并证明其局部收益包含反射配对或等价的混合相关。H6、H7 和 H8 原有的估计都不满足这个要求。单独提升两个 CM 对象、普通 Jacobi 和范数、未插入素数权的 see-saw，到此均应停下。

**可交给下一轮的两个小任务。**

1. **量出平方根附近一个区间的损失。** 取 $N=2^j$、$D=N^{1/3}$、$K=\lceil\sqrt N\rceil$，把 $K\le k<2K$ 的实际和写成 (7a) 两个截断之差。按 $N/(4K)\le p\le N/K$ 分段，对 $q\equiv N\bmod p$ 使用短区间 Brun–Titchmarsh 上界，并用平凡界处理区间长度小于 $p$ 的端点。验收是给出 $\sum_{K\le k<2K}T_{D,k}/\sum_{K\le k<2K}J_{D,k}$ 的显式上界常数，标清哪个区间损失最大。逐模使用 (7a) 中的 GRH 误差在这里仅给 $O(N\log^2 N)$，目标是 $o(N/\log N)$。Lichtman 定理 1.7 虽有容许大剩余类的版本，素模权却不满足定义 1.4 要求的三重卷积分解。把模数水平 $Q$ 拆成三个 $Q^{1/3}$，卷积在任何 $p>Q^{1/3}$ 的素数上必为零。这已经排除了直接代入该定理的做法。[Lichtman，定义 1.4 与定理 1.7](https://arxiv.org/pdf/2309.08522#page=3)
2. **检验带符号余量的来源。** 在 $N=2^j$ 与 $3\cdot2^j$ 上分别计算 $T_{D,k}$、$J_{D,k}$，单列 $k=1,3,5$，其余按 $2^s\le k<2^{s+1}$ 分组。报告每组有符号误差与绝对误差和，各除以 $J_{D,1}$。用精确素因子分解连同所有 $p^h\le D$ 和剩余高次幂核验 (6) 估计前的恒等式。比较 $3\mid N$ 与 $3\nmid N$ 时 $k=3$ 的变化，可检查是否误把局部不许可的项当作抵消。该实验能否定具体的逐块同号假设，不能用有限样本判断渐近符号。

**成功概率是对路线的主观估计。** 以接下来两轮推导与实验为限，我估计完成上述区间上界与分组实验的概率超过 $90\%$，从这条路线得到足以改进现有逐点上界常数的新估计约 $1\%$。直接达到 (U) 低于 $0.5\%$，推出所有充分大偶数的下界低于 $0.1\%$。差距集中在 $k$ 小时同一 $N$ 的双素数相关。式 (7) 虽有足够的次级精度，这些项的带符号和仍缺少任何所需方向的界。
