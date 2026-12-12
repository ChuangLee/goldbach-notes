# T20 · 带指定幂模的 Ramaré 平方和

[猜想]（待独立审稿）　[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。引用 [T19 混合盒组装](T19-mixed-typical.md)及[抽标记恒等式](T19-extraction.md)。假设 Dirichlet GRH。

**引理。** 对每个固定 $B,D>0$，存在 $r\ge1$ 和 $X_{B,D}$，使每个偶数 $N\ge X_{B,D}$、每个 $\ell\nmid N$、$q=\ell^e\le(\log N)^B$（$\ell$ 素，$e\ge0$），对[I 型引理](T20-type-I.md)的 $F$ 和 $M_z$ 有

$$
\sup_{|z|=1}|V_z-M_z|\le (N/q)(\log N)^{-D},\qquad
V_z=\sum_{\substack{W<n<N\\(n,N)=1,\ P^-(n)>Z}}\Lambda(n)F(N-n). \tag{1}
$$

当 $q$ 为固定正幂量级时，同一完整能量给出的单个中心盒预算为 $O_r(Nq^{-1/2}L^{-P/2})$，其中 $P$ 可任意预先固定，$L=\log N$。以下给出按 $q$ 缩放时这一步所需的量。

**证明。** 取 $J$ 为前 $3r+1$ 个带中最前面的 $3r$ 个不含 $\ell$ 的带，每个带排除 $p\mid N$。若没有污染，取最前 $3r$ 个。第 $1,4,\dots,3r-2$ 个入选带为活跃带，各选一素数的积记为 $a$。它们的对数尺度之比至少 8，倒素数和各在 $[1/8,3]$ 内。对固定 $r$，Mertens 公式给每带 $\log2+o(1)$，删去 $p\mid N$ 损失至多 $O(L\exp(-L^{1/64}))$。带素数的平方小于 $W$，且 $a=N^{o(1)}$。这些结论的起点可在选 $N,q,\ell$ 之前给定。

有 $(a,q)=1$。写 $\widetilde I$ 为被动带全命中。对 $(a,y)=1,\ y>0$，从定义逐项得到

$$
 F(ay)=1_{q\mid y}\,\widetilde I(y/q)\,z^r z^{\Omega(y/q)}. \tag{2}
$$

Ramaré 分摊权取各活跃带 $1/(1+\omega_i(y))$ 的乘积，$\omega_i$ 只计带内不同素数。去掉活跃素数平方的项后，(2) 正是所需的、与所选 $a$ 无关的余因子权。模长至多 1，常相位与其共轭相乘为 1。素数端仍用原粗 Möbius 系数 $\alpha_s$ 和原粗系数 $\beta_t$（$\sum_{d\mid t,d>W}\Lambda(d)$ 加单位、粗性和盒截断）。尤其优弧要求的 $\alpha_s$ 没有扭转。[K3 的一般有界测试函数接口](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L732-L767)

**完整盒。** 设两条边的尺度为 $M,K$，$X=MK$。原劣弧取 $H=h=N$。它要求 $h\mid H,\ He^{-(\log H)^{3/5}}\le h,\ h/L^{P+5}\le X\le2h,\ M,K\ge h^{1/50}$。原大面积盒满足这些条件，素数变量 $st$ 仍在长度 $N$ 的范围内。对 $Y=2^i$，$\eta_Y(a)$ 为原来支撑在 $a\asymp Y$ 上的实光滑分档权。置

$$
 D_Y(y)=\sum_a\eta_Y(a)
       \sum_{\substack{s,t\text{ 在盒内}\\st+a y=N}}\alpha_s\beta_t,\qquad
 E_q(Y)=\sum_{\substack{y>0\\ q\mid y}}|D_Y(y)|^2 .
$$

两次碰撞满足 $N-st=qa u,\ N-s't'=qb u$，故

$$
 b st-a s't'=N(b-a),\qquad st\equiv s't'\equiv N\pmod q . \tag{3}
$$

行列式模 $N$ 的格保留了。仅有行列式等式时，余因子 $(N-st)/a$ 还须是 $q$ 的倍数。在 $(a,q)=1$ 和原整除关系下，加上 $st\equiv N\bmod q$ 可以恢复这一条件。$Nq\mid N(b-a)$ 一般要求的 $q\mid b-a$ 在原式中没有。把盒尺度换成商长 $x=N/q$、保持 $h=N$，则面积 $X\asymp x$ 会要求 $q\ll L^{P+5}$。直接取 $h=N/q$ 对 $e\ge1$ 连整数模数都不给出。若把一条边按模 $q$ 参数化，$t=t_0+qv$ 的 $t_0\equiv Ns^{-1}\pmod q$ 随另一条边变动，也不能直接套原盒。[CK 劣弧的全部尺度条件](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L12868-L12894)

完整能量是所有整数 $y$ 的模平方和。除以各活跃带倒素数和之积的平方后，它等于原优弧与劣弧之和。两者合计给 $\sum_y |D_Y(y)|^2\ll_r N Y L^{-P}$（原劣弧给 $XYL^{-P}$，优弧给 $NYL^{-P}$）。对于 $0<y\ll N/Y$，(2) 留下 $O(N/(qY))$ 个正倍数，非空时该界也适用于最后一项。Cauchy–Schwarz 遂给

$$
 |S_Y(q)|^2\ll \frac{N}{qY}E_q(Y),\qquad
 E_q(Y)\le\sum_y |D_Y(y)|^2\ll_r N Y L^{-P}. \tag{4}
$$

第一式针对已抽标记的盒贡献。只有非负的**完整**平方和可以删项。不能分别给带符号的优弧或劣弧加 $q\mid y$ 后引用原界。[能量定义](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L8517-L8549) · [平方和与 Cauchy 的连接](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L16244-L16276)

**对数幂模的组装。** 此处甚至可以用原来较松的 $O_r(NL^{-P/2})$ 单盒界。取 $t=\lceil B+D\rceil+10,\ b=t+5,\ P=2(b+t+8),\ s=b+t+5$，再取原劣弧返回的 $r(P),A_0(P)$ 和原优弧起点。几何宽度 $\kappa=L^{-b}$，盒参数 $H_1\ll L^{b+1}$。一般有界测试函数接口的支撑和分解由 (2) 提供，底边取 I 型引理的 $s$。在 T19 原始盒预算中，除以 $N$ 后各项合为

$$
 O_r\!\left(L^{2-b}+L^2/W+L^{b+3-P/2}
       + L^{b+3}e^{-L^{1/64}}+ L^{b-2-P}+L^{b+1-s}\right).
$$

这些都是 $O_{B,D}(L^{-t})$。再用 I 型引理取精度 $t$，由于 $q\le L^B$ 可将隐常数吸收到 (1) 的起点。因此 (1) 对同一个 $r,X_{B,D}$ 和全部 $e,z$ 成立。[T19 盒数与开平方核算](T19-mixed-typical.md) · [K3 原始不等式](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L732-L785)

**固定幂的缺额。** 取任意固定 $0<\theta<1/2$，例如 $N=2^m$ 上 $q=3^{\lfloor\theta\log N/\log3\rfloor}\asymp N^\theta$。在 $X\asymp N$ 的盒上，(4) 所给的上界与目标 $xL^{-D}$ 的比值尺度为

$$
 \sqrt q\, L^{D-P/2}\longrightarrow\infty\qquad(P,D\text{ 固定}). \tag{5}
$$

即使只求压过该层正质量，整个模型也至多 $xL^{O(1)}$。用现有界的右端比较仍无余量。完整能量给出的信息容许能量集中在 $q\mid y$ 上。(5) 只比较已给的上界。原引理的次序是先定 $P$ 再取 $r(P),X_P$。其具体构造 $r(P)\gg P$，可用不同带共 $O(\log L)$ 个，取 $P\asymp \log q/\log L$ 也超出这项构造。

例如，下面的单列估计足以补足 (4)。固定 $0<\theta<1/40$。对每个 $P\ge10$，存在 $r\ge1,C>0,N_0$，使对每个偶数 $N\ge N_0$、奇素数 $\ell\nmid N$、$1\le e,\ q=\ell^e\le N^\theta$，以上述规则选带，对所有 $M,K\ge W,\ N/L^{P+5}\le MK\le N$ 的原 Vaughan 盒以及所有有标记支撑的档 $Y=2^i$，均有

$$
 E_q(Y)\le C\,\frac{NY}{q L^P}.
$$

这里只要求实际的 $\alpha_s=1_{(s,N)=1,\,P^-(s)>Z}\mu(s)$ 和 $\beta_t=1_{(t,N)=1,\,P^-(t)>Z}\sum_{d\mid t,\,d>W}\Lambda(d)$（后者允许原盒的子区间截断，两边在盒外取零）。由 (4) 单盒即给 $O(\sqrt C\,xL^{-P/2})$。这是一个充分输入，最终存在性还可能由更弱的单侧估计得到。

为定位**最初**的断点，可只试固定 $0<\theta<1/40$。几何分档所留的双曲线边缘满足 $(N-1)/(1+3\kappa)<st<N$，因为 $t$ 档的两端之比至多 $1+3\kappa$。不足面积的盒有 $st\le 4N/L^{P+5}$。对任意区间 $I\subset[1,N]$、$(D,N)=1$，

$$
 \sum_{\substack{n\in I\\n\equiv N\bmod D}}\tau(n)
 \le 2\sum_{\substack{d\le\sqrt N\\(d,D)=1}}
      \left(\frac{|I|}{dD}+1\right)
 \ll |I|L/D+\sqrt N .
$$

每对因子至少一个不超过 $\sqrt N$，另一因子在一条单位类中，故此式成立。用 $D=q$ 给上述边缘与小面积部分按 $x$ 计的预算，另加 $O(\sqrt N L^{O(1)})$。可对分档的并集计数，每个 $(s,t)$ 在原分拆中有界重数。活跃素数 $p$ 的重复标记只在 $p^2\mid m$ 出现。分摊后的标记总权至多 1，每带分母 $1+\omega_i(m/a)$ 至少为 $\omega_i(m)$。所以可对 $D=qp^2$ 用上式，乘 $|\beta_t|\le L$，再对 $p>\exp(L^{1/64})$、$p\le N^{o(1)}$ 求和。总成本 $\ll xL^2e^{-L^{1/64}}+N^{1/2+o(1)}$，任意固定次对数的分档数也可吸收。原取整界中的 $O(NL^2/W)$ 在 $\theta<1/40$ 直接为 $o(xL^{-D})$。因此已经在任意小的固定幂上，需要相对纤维的大盒估计。没有由此推出算术命题在该范围失败。∎
