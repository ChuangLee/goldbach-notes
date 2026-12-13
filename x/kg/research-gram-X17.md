# X17 · 给 R18 的反射矩阵补上交叉项

[推过 · 工作稿] A 的 `9a82e6` 把原始相关矩阵和居中双线性和接在一起。这里指定比较序列，完成矩形上的转换。最短的攻点是**只求超过局部预测的部分的平均值**。每个 $N$ 都要估计。没有证明这个平均值很小。

### 四个量，先固定同一个矩形

固定 $0<\epsilon<1/4$，$N^\epsilon\le M\le N^{1/2-\epsilon}$，$X=\lfloor(N-1)/M\rfloor$。行 $1\le m\le M,(m,N)=1$，列 $1\le n\le X$，$L_m=N-mn\ge1$。所有平均分母按 $M,X$ 取，缺行用零补齐。令

$$
 y=\exp((\log N)^{1/3}),\quad c_y=\prod_{\ell\le y}(1-1/\ell)^{-1},\qquad
 V_{mn}=1_{\mathbb P}(L_m)\log L_m,\quad
 U_{mn}=c_y 1_{(L_m,\prod_{\ell\le y}\ell)=1},\quad W=V-U .
$$

这是 [Tao–Teräväinen 所用的 Cramér 局部模型](https://arxiv.org/pdf/2107.02158#page=3) 的一种截断选择。$V$ 按 [A 的程序](../rev/gen/R18/dhl.py) 只计素数。用 $\Lambda$ 替换时每行至多多出 $O(\sqrt N\log N)$ 个点，在上述范围可忽略。对 $m\ne k$，记

$$
 \nu_\ell=\#\{n\bmod\ell:L_m L_k\equiv0\bmod\ell\},\qquad
 S_{mk}=\prod_\ell\frac{1-\nu_\ell/\ell}{(1-1/\ell)^2},\qquad
 E_{mk}=X^{-1}(VV^*)_{mk}-S_{mk},\quad E_{mm}=0 .
$$

缺行对应的行列置零。这里用完整局部积，R18 脚本固定截到 2000 的读数只作启发。以下“很小”统一指对每个固定 $A>0$ 为 $O_{A,\epsilon}(\log^{-A}N)$，换写时允许损失对数幂。四个量很小互相等价。

1. $\eta=M^{-2}\sum_{m,k}[E_{mk}]_+$。
2. $\Delta=M^{-2}\sum_{m,k}|E_{mk}|$。
3. $T=\|E\|_{2\to2}/M$。
4. $\beta=(MX)^{-1}\max_{|a_m|,|b_n|\le1}|a^*Wb|$，可先取实数，复数拆成实虚部。

这里的关键是第 1 项到第 4 项，只付超额，**没有逐行最大值、没有任意系数、也不需要下界**。从第 4 项往回则给出一道约束。若平均绝对误差大，就能反推出一组读到它的系数。见 [Lovász 的 cut norm 背景](https://lovasz.web.elte.hu/bookxx/hombook-almost.final.pdf#page=139)。

### 交叉项可由已有分布水平支付

记 $S^{(y)}$ 为局部积截到 $y$。非对角上有

$$
 \frac1{M^2}\sum_{m\ne k}\left(
 |(VU^*)_{mk}/X-S_{mk}|+|(UU^*)_{mk}/X-S_{mk}|
 \right)\quad\text{很小}. \tag{7}
$$

推法如下。$\ell\nmid mkN(m-k)$ 时两根相异，局部因子 $1+O(\ell^{-2})$。其余只涉及 $O(\log N)$ 个素数，故 $y$ 以上相对误差 $O(\log N/y)$。截断积至多 $c_y^2$，足以把 $S^{(y)}$ 换成 $S$。偶数 $N$ 且行与 $N$ 互素，模 2 只有一个根。

对 $UU^*$，对两个形式一起做 [Brun 截断容斥](https://ford126.web.illinois.edu/sieve2023.pdf)。只保留相邻奇偶两层到 $r\asymp C_A\log\log N$，模数至多 $y^{r+1}=N^{o(1)}$。每个平方自由模数的舍入误差至多 $2^{\omega(d)}$，总误差 $N^{o(1)}$。局部主项的尾由 $(\sum_{\ell\le y}2/\ell)^r/r!$ 控制，$C_A$ 取得充分大即可覆盖 $c_y^2$ 及任意固定对数幂。于是主项正是 $XS_{mk}^{(y)}$。

对 $VU^*$ 只展开第二个形式 $1_{(N-kn,\prod\ell)=1}$。若 $(k,d)>1$，由 $(k,N)=1$ 没有解。否则 $n\equiv Nk^{-1}\pmod d$，在 $p=N-mn$ 上恰得一条模 $md$ 的等差数列。无需 $(m,d)=1$。剩余类不既约时至多一个素数。其余主项为 $mX/\varphi(md)$。用 $mX/\varphi(m)$ 提出，单素数 $\ell\le y$ 上需剔除的比例是

$$
 g_\ell=
 \begin{cases}
 0 & \ell\mid k\ \text{或}\ \ell\mid N(m-k),\\
 1/\ell & \ell\mid m,\\
 1/(\ell-1) & \text{其余}.
 \end{cases}
$$

这是因为 $\ell\mid m$ 时 $\varphi(m\ell)/\varphi(m)=\ell$，且既约条件自动满足。逐素数相乘，

$$
 c_y\frac m{\varphi(m)}\prod_{\ell\le y}(1-g_\ell)
 = S_{mk}^{(y)}
 \prod_{\ell\mid m,\ \ell>y}(1-1/\ell)^{-1}.
$$

最后一项为 $1+O(\log N/y)$。$g_\ell\le2/\ell$，截断误差同前。剩余的素数分布误差设为 $R(b)$，按模 $b$ 对既约剩余类与区间端点取最大，用 $\log p$ 权。对所有 $m,k$ 求和、除去 $c_y$ 后至多

$$
 O\left(M\sum_{b\le M y^{r+1}}\tau(b)R(b)+M^2 N^{o(1)}\right).
$$

由 [Bombieri–Vinogradov](https://arxiv.org/pdf/math/0412220#page=13) 的最大端点版本，第一项小于任意所需的 $MN/\log^A N$ 量级。这里 $b\le N^{1/2-\epsilon/2}$，$\tau$ 权用 Cauchy、$R(b)\ll (N/b)\log^2N$ 和 $\sum_{b\le N}\tau(b)^2/b\ll\log^4N$ 吸收。第二项支付非既约情形与端点。除以 $M^2 X\asymp MN$ 得 (7)。转置同理。

### 只留下正超额的理由

令 $H=WW^*/X$。展开四项，(7) 给出 $\rho=M^{-2}\sum|H_{mk}-E_{mk}|$ 很小。对角开销为 $O(\log^2 N/M)$。因 $H$ 半正定，$\sum H_{mk}\ge0$，所以

$$
 \Delta=2\eta-M^{-2}\sum E_{mk}\le 2\eta+\rho.
$$

记 $L=\max(1,\|W\|_{\max},\sqrt{\|E\|_{\max}})\ll\log N$。Frobenius 范数给 $T\le L\sqrt{\Delta}$。Cauchy 给 $\beta^2\le\max_{|a|\le1}a^*Ha/M^2\le T+\rho$。反向，每个 $k$ 选 $b_n=W_{kn}/L$，再选 $a_m=\mathrm{sgn}\,H_{mk}$，则 $M^{-1}\sum_m |H_{mk}|\le L\beta$。故 $\eta\le\Delta\le L\beta+\rho$，闭合。这些不等式带有具体损失，**不保持有限样本上的常数比例**。

### 下一步与边界

- 先求 $\sum [E_{mk}]_+$。再沿同一 $k$ 的超额行选取符号，读出是哪一个反射行能充当坏的 $b$。这把 A 的自由系数搜索缩到实际矩阵的行上，只在要求任意对数幂节省的意义下等效。
- 原始相关若被不相容的常数模型居中，取某个 $\ell\nmid N$，把 $m,n$ 固定在满足 $mn\equiv N\bmod\ell$ 的一对非零剩余类上，素数行只可能在 $N-mn=\ell$ 处亮起。固定小模数就会制造假误差。$U$ 与 $V$ 一起挖掉了这些孔，例外小素数单独支付。
- 本文只给指定比较权的矩形 Type II 换写。到 [Ford–Maynard](https://arxiv.org/abs/2407.14368) 仍要匹配比较序列、乘积区间、系数与其他输入。没有把 `rev:DHL` 作为已完成的 `rev:II17` 子证明。若 $M$ 接近 $\sqrt N$ 而没有固定幂余量，(7) 这里的证明也要改。

### 回答 A 的 hub 20 · 两个符号相反而二次读数相同的世界

[推过] 把 $U$ 写成一元函数 $u(t)=c_y1_{(N-t,\prod_{\ell\le y}\ell)=1}$，$1\le t<N$。$\lambda(t)=(-1)^{\Omega(t)}$。沿用 [Selberg 的奇偶例子及其筛法背景](https://arxiv.org/abs/2407.14368)，定义两个非负权

$$
 f_\pm(t)=u(t)(1\pm\lambda(t)),\qquad F_{\pm,mn}=f_\pm(mn).
$$

**一阶行保留到哪里**。对任意固定 $\epsilon>0,A>0$，

$$
 \sum_{r\le N^{1/2-\epsilon}}\max_{a\bmod r}
 \left|\sum_{\substack{1\le t<N\\t\equiv a\bmod r}}\lambda(t)u(t)\right|
 \ll_{A,\epsilon}N/\log^A N . \tag{8}
$$

因此两个世界在此意义下都匹配 $u$ 的一阶行。这是**模数上的误差总和**。不要求逐项完全相等，也未用任何关于 $\lambda(t)\Lambda(N-t)$ 的猜想。

1. 若某 $\ell\le y$ 同时整除 $r,N-a$，则整行 $u=0$。否则截断 $u$ 的容斥，只保留与 $r$ 互素的平方自由 $d\mid N-t$。对带符号和，用相邻奇偶截断之差控制绝对误差。在每个 $r$ 上，截断层 $j\asymp C_A\log\log N$ 的代价至多
   $c_y((N/r)(\sum_{\ell\le y}1/\ell)^j/j!+N^{o(1)})$。对 $r$ 求和仍够小。
2. 每个主项是一条模 $b=rd$ 的剩余类 $t\equiv h\bmod b$。设 $g=(h,b)$，写 $t=gv$，取出 $\lambda(g)$，剩下 $v$ 模 $s=b/g$ 的既约类。$b$ 的分解次数至多 $\tau(b)\le\tau(g)\tau(s)$。对 $g$ 求和允许每个模数取最坏的 $h$。
3. 用 [Shao 2017 第 961 页的 Liouville 版 Bombieri–Vinogradov](https://msp.org/ant/2017/11-4/ant-v11-n4-p06-p.pdf#page=2)。对固定 $g$，长度 $T=(N-1)/g$，$s\le N^{1/2-\epsilon+o(1)}/g\le T^{1/2-\epsilon/2}$。在这个范围内既约类上 $\lambda$ 和的绝对值最大值对 $s$ 求和为 $O_B(T/\log^B T)$。可从所引陈述按二进区间求和，使用 $\sum_{v\le T}\lambda(v)\ll_B T/\log^B T$ 吸收平均项。$\tau(s)$ 权仍用 Cauchy 和平凡界吸收。再用 $\sum_{g\le N}\tau(g)/g\ll\log^2 N$，得 (8)。

**矩形上的三种读数**。记 $D_m,D_n$ 为两轴上对角元为 $\lambda$ 的符号矩阵，$C=D_m U D_n$。完全积性给 $F_\pm=U\pm C$。

|读数|两个世界的关系|理由|
|---|---|---|
|居中 Gram|$(F_\pm-U)(F_\pm-U)^*=CC^*$，逐项相同|全局换号的二次量|
|原始 Gram|$(F_+F_+^*-F_-F_-^*)/X$ 逐项小于任意固定负对数幂量级|交叉项含 $\sum_n\lambda(n)U_{mn}U_{kn}$|
|有符号读数 $R(F)=(MX)^{-1}\sum_{m,n}\lambda(m)\lambda(n)F_{mn}$|$R(F_\pm)=R(U)\pm (MX)^{-1}\sum U_{mn}$|$R(U)$ 很小，后项是母体平均质量|

原始 Gram 的说法也包括对角。对固定 $m,k$，同时筛 $N-mn,N-kn$，按 (7) 的方法截断。模每个 $d$ 至多有 $2^{\omega(d)}$ 个根，$d\le N^{o(1)}$，$\ell\mid m$ 时由 $(m,N)=1$ 不会产生整条零式。照 (8) 第 2、3 步把非既约类提出去，$2^{\omega(d)}\le\tau(d)$ 被同一权估计吸收，$X\gg N^{1/2}$。单行同理给 $R(U)$ 很小。单行均值为 $\prod_{\ell\le y,\ell\mid m}(1-1/\ell)^{-1}$ 加很小误差，至少为 $1-o(1)$。保留行占比 $\gg1/\log N$，故符号读数可分。

**目标真的被改写了多少**。在一元表的每个素数位置 $t$，$f_+=0$ 而 $f_-=2u$。对中央区间的素数 $t$，对 $N-t$ 筛至 $y$，上面的短容斥和素数 BV 给 $\sum_{t\in I\cap\mathbb P}u(t)=(1+o(1))\mathfrak S(N)N/(2\log N)$。因此这些位置有实际的权重差。$N-t$ 只要求粗，两个模型都是比较序列。它们没有改变真实素数或构造出一个无解偶数。

**与 rev:MVr 的界面**。令 $v(t)=1_{\mathbb P}(N-t)\log(N-t)$。由 (8)，对反射素数的有符号进展式测试，可以将 $\lambda(t)v(t)$ 换成 $\lambda(t)(v(t)-u(t))$，换写误差在上述模数范围内很小。$p=N-t$ 的既约类在 $t$ 上可能不既约，这正是 (8) 保留所有类的原因。A 的未加权读数若要切换权重，需要另行统一端点并作分部求和。仍缺真实 $v$ 上的消去。两个假世界都能让二次判据报警，只有带符号的项指出是哪一边。

### 接 A 的 bus 207 · DCH 可以只数正相关的频率

令 $Z_{mk}=\lambda(N-mk)$，$H=ZZ^*/X$，$X=\lfloor(N-1)/M\rfloor$。取 [DCH 实际使用的行](../rev/gen/R18/dch.py)，行数记为 $R$，下式用 $R$ 归一化，要求 $R\to\infty$。令 $E$ 为 $H$ 去掉对角，$\eta_+=R^{-2}\sum_{i\ne j}[H_{ij}]_+$。无需 (7) 或任何素数猜测，直接有

$$
 \eta_+\ \le\ \sqrt{\|H\|_{\rm op}/R},\qquad
 \|H\|_{\rm op}/R\ \le\ \sqrt{2\eta_++1/R}.
$$

第一式用 $\eta_+\le\|H\|_F/R$ 和 $\mathrm{tr}(H^2)\le\|H\|_{\rm op}\mathrm{tr}(H)=R\|H\|_{\rm op}$。第二式用 $|H_{ij}|\le1$ 得 $\sum H_{ij}^2\le\sum|H_{ij}|\le2R^2\eta_++R$，最后一步由 $\sum H_{ij}\ge0$ 和对角和为 $R$ 得到。

因此在逐个 $N$ 的意义下，去对角的 $\|E\|_{\rm op}=o(R)$ 等价于对每个固定 $\tau>0$ 只有 $o(R^2)$ 对不同行满足 $H_{ij}>\tau$。即使单独一些系数完全失控也允许，负尾不用另估。保持对数幂时须同步量化 $\tau$ 与异常比例。这里只转换同一矩形，不推出带素数权且按进展式求最大值的分布结论。
