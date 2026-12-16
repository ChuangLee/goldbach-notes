# X56 · 允许实零点的除数权逼近下界

[推过] 固定参数的独立证明。§1 到 §7 只用经典输入，保留 Landau–Page 可能的例外实零点。§8 单列使用 2026 年零点半平面预印本的短证。原始资料及查重位置见 [sources.json](sources.json)。

## 1. 命题与对偶

写 L=ln X，Y=exp(L^.4)，D₀=X/Y，I=(X/2,X]。偶数 N∈[1.5X,1.65X]，令
$$
T_N=\{x\in I\cap\mathbb Z:N-x\in I \text{ 且为素数}\},
\qquad G_N=\sum_{x\in T_N}1_{\mathbb P}(x).
$$
除 o(X) 个 N 外，同时对所有实系数 c_d，d≤D₀，满足 Σ c_d²/d≤exp(L^.01)，有
$$
\sum_{x\in T_N}\left|1_{\mathbb P}(x)-\sum_{d\mid x}c_d\right|
\ge (1-o(1))G_N .
$$
系数可在知道整张真实表后选定。c=0 取得 G_N。

令 λ 为 Liouville 函数。构造 |w_N|≤1 的权，且在所保留 N 上一致为 1+o(1)。取对偶向量 −λ(x)w_N(x)。左侧至少
$$
(1-o(1))G_N-\left(\sum_d c_d^2/d\right)^{1/2}
\left(\sum_{d\le D_0}d\,|S_d(N)|^2\right)^{1/2},
$$
其中
$$
S_d(N)=\sum_{dm\in I}\lambda(m) w_N(dm)\,1_{\mathbb P\cap I}(N-dm).
$$
这里 λ(dm)=λ(d)λ(m)，不要求 d 平方自由，也不要求 (d,m)=1。证明
$$
\sum_N\sum_{d\le D_0} d\,|S_d(N)|^2
\ll X^3 \exp(-2 L^{.02})
\tag{1}
$$
即可。对拟舍弃的同余类可令 w_N 恒为零。由 Markov，大多数偶数的第二个平方根≤X exp(−L^.02/2)。§7 补证 G_N≫X/L² 对所需区间的几乎所有偶数成立。这样自然得到对所有 c 的同一个好集合。

## 2. 选参和经典输入

取 H=exp(L^.16)。[Tao 254A Notes 2](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 命题 51、练习 54–55 给出经典零点区、Landau–Page 唯一性及带实零点主项的进展素数定理。取绝对小常数 c₀，使所有导子≤H 的本原特征在 |Im s|≤2H、Re s≥1−c₀/ln H 上至多有共同的一个简单实零点 β，属于一个非主本原实特征 χ。

* 若存在且导子 q≤exp(L^.055)，保留该 χ，取 A=exp(L^.066)，R=exp(L^.09)。
* 若没有或导子较大，令 q=1，不保留特征，取 A=exp(L^.025)，R=exp(L^.045)。此时下文 模数≤R 不会诱导被略去的特征。

两种选择都有 q=A^o(1)，A^C=o(R)，(qR)^C=exp(o(L^.16)) 对每个固定 C 成立。若保留 χ，则 q→∞，因为有限组固定模的实特征在 1 处都非零。用 e(v)=exp(2πiv)，e_r(v)=e(v/r)。下文用两条估计。

**素数。** 对 h≤qR 及 (b,h)=1，在 |θ|≤R/X 一致有
$$
\sum_{\substack{p\in I\\p\equiv b\bmod h}}e(\theta p)
=\frac{V_0(\theta)-1_{q\mid h}\chi(b)V_1(\theta)}{\varphi(h)}
+O(Xe^{-c L^{.16}}),
\qquad
V_j(\theta)=\int_{X/2}^X \frac{v^{j(\beta-1)}e(\theta v)}{\ln v}\,dv.
\tag{2}
$$
q=1 时删除第二项，取 V₀ 中的幂为 1。用进展素数定理去掉素数幂再作分部求和即可，损失 O(1+R)。进展定理可能另列实零点，若其 β'≤1−c₀/ln H，则 (X/2)^(β'−1)≤exp(−c L^.84)，吸收到误差。

**Liouville。** 若 ψ 模 h≤qR，不由保留的 χ 诱导，则
$$
\sum_{m\le U}\lambda(m)\psi(m)\ll Ue^{-c L^{.16}}
\quad\left(Y/(4qR)\le U\le X\right).
\tag{3}
$$
给出细节以固定统一性。其狄利克雷级数为 L(2s,ψ²)/L(s,ψ)。取 κ=c₀/(10 ln H)。在 Re s≥1−κ、|Im s|≤H 上逆 L 函数至多 L 的固定次幂。对非主特征，可在 1+κ+it 为圆心、半径 4κ 的圆盘取 log L，中心由 Euler 乘积界为 O(log ln H)。圆盘上 |L(s,ψ)|≪ln H，由级数截到 H⁴，尾用周期和≤h 分部求和。故实部上界 O(log ln H)。Borel–Carathéodory 给半径 2κ 内 |log L|≪log ln H。更右由 Euler 乘积直接估计。主特征用 ζ，|t|≥1 的同一估计由截断 ζ 并补 (H⁴)^(1−s)/(s−1) 得到。|t|≤1 用 1/ζ 在 1 附近解析及经典非消失。删因子 Π_{p|h}(1−p^(−s))^−1 至多 (ln(2h))^C，因为 p^κ≤exp(o(1)) 且 Σ_{p≤h}1/p≪ln ln(3h)。

截断 Perron 取高度 H，端点改作 ⌊U⌋+1/2，初线 1+1/ln U，截断误差 O(U log(2U)/H)。向左移到 1−κ，全程无极点，分子绝对有界。新积分至多 U L^C(U^(−κ)+1/H)。因 ln U≫L^.4，κ ln U≫L^.24，得到 (3)。本证明从不要求对例外特征本身求出 Liouville 的留数。


## 3. 按两个符号作局部投影

q=1 时取 w_N=1。q>1 时先固定偶数 N，写
$$
U_N=\{u\bmod q:(u(N-u),q)=1\},\qquad
T=|U_N|,\quad C=\sum_{u\in U_N}\chi(u),\quad
J=\sum_{u\bmod q}\chi(u)\chi(N-u).
$$
有
$$
T\gg q/(\ln\ln(3q))^2,\qquad
C=\mu(q)\chi(N),\qquad J=\chi(-1)c_q(N),
\tag{4}
$$
其中 c_q 是 Ramanujan 和。第一式逐素数乘局部因子，2 处因 N 偶保留一半，奇素数处至少 1−2/p，用 Mertens。第二式展开 1_{(N−u,q)=1}。模 q 的真因子 h 上，指定 u mod h 的 χ 和为零，由本原性可在还原映射的核中选一个 χ 值不为 1 的单位相乘。第三式用本原实特征的 Gauss 和平方 χ(−1)q 及离散 Fourier 反演。因此 |J|≤(q,N)。

若 (q,N)>√q，令 w_N=0。这类输入至多 Σ_{h|q,h>√q}(X/h+1)≪τ(q)(X/√q+1)=o(X)。否则，对符号 σ=±1 设
$$
\rho_\sigma=\frac{C+\sigma J}{T+\sigma C},\qquad \rho=\max_\sigma|\rho_\sigma|=o(1).
$$
令
$$
 w_N(x)=\frac{1}{1+\rho}
 \begin{cases}
 1-\rho_{\chi(N-x)}\chi(x),& x\bmod q\in U_N,\\
 1,&\text{其余}.
 \end{cases}
$$
只使用 N mod q 和 x mod q。w_N 在好类上落在 [(1−ρ)/(1+ρ),1]。对每一符号组，
$$
\sum_{\substack{u\in U_N\\\chi(N-u)=\sigma}}\chi(u) w_N(u)=0 .
\tag{5}
$$
逐项代入即得。更一般地，对所有整数 a 和 j=0,1，
$$
\sum_{u\in(\mathbb Z/q)^*}\chi(u)w_N(au)\,1_{(N-au,q)=1}\chi(N-au)^j=0 .
\tag{6}
$$
若 (a,q)=1，换元 x=au 后用 (5)。否则 au 只依赖 u 模 q/(a,q)，每个纤维的 χ 和为零。非单位 d 的处理由此完成。

## 4. 同时对各 d 做小弧均方

令
$$
P(\alpha)=\sum_{p\in I}e(p\alpha),\qquad
B_{d,b}(\alpha)=\sum_{dm\in I}\lambda(m) w_b(dm)e(dm\alpha),
$$
这里 b 为 N mod q，w_b 为同一份周期权。q 偶时只用偶类，q 奇时每类取一个偶代表。则 S_d(N) 为 P B_{d,b} 的第 N 个 Fourier 系数。

主弧包括所有既约分母≤R 的分数，再加入所有 a/(qt)，1≤t≤R，(t,q)=1，(a,t)=1，a 取模 qt 的代表。合并重复中心。每弧半宽 R/X，因最大分母 qR，弧两两不交。记余集为 m。先对每个固定 b 用 Bessel，求全部整数 N 的小弧系数平方和，末尾对 b 求和，至多损失 q。

取二进制段 D≤d<2D，截于 D₀，M=X/D≥Y。若 D≤A，则
$$
\sup_{\alpha\in\mathfrak m}|P(\alpha)|\ll X A^{-3}.
$$
由 [Tao 254A Notes 8 命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/) 取 δ=A^−4，若某个子区间的 von Mangoldt 和超 δX，就有分母 ≪A⁸ L^C，距离 ≪A²⁰ L^C/X 的逼近，必在主弧。去掉高次幂、分部求和即得。由 Parseval，Σ_{d∼D} d ∫|B_{d,b}|²≪DX，所以该段小弧加权平方和 ≪X³ A^−5。

若 D>A，直接展开 Σ_{d∼D}|B_{d,b}(α)|²。对每对 m,m'，满足 dm,dm'∈I 的 d 为一个整数区间。按 d mod q 分开后 w_b(dm) 和 w_b(dm') 均为常数，d 上为等比和。对角项 ≪DM，非对角按 h=|m−m'| 合并，得到
$$
\sum_{d\sim D}|B_{d,b}(\alpha)|^2
\ll DM+qM\sum_{1\le h\le M}\min(D,\|h q\alpha\|^{-1}).
$$
对 qα 用分母上限 ⌈X/R⌉ 的 Dirichlet 逼近 a/r。若 qr≤R，就给 α 一个分母≤R、距离≤R/X 的逼近。因此 R/q<r≤⌈X/R⌉。由 |qα−a/r|≤1/r²，每段长 ⌊r/2⌋ 的 h 的像间距≥1/(2r)。故上式后面的和为
$$
\ll (M/r+1)(D+r\ln(2r)).
$$
除以 DM² 后，各项总量 ≪1/M+q(1/r+L/D+1/M+rL/X)≤A^(−1+o(1))。于是
$$
 \int_{\mathfrak m}|P(\alpha)|^2
 \sum_{d\sim D}d\,|B_{d,b}(\alpha)|^2\,d\alpha
 \ll X^3 A^{-1+o(1)} .
$$
这里仅用了 ∫|P|²≤X。对 q 个 b 和 O(L) 个段求和仍给 X³ A^(−1+o(1))，强于 (1)。此处可以把 λ(m) 换成任意固定的有界序列。


## 5. 合并整组主弧

每个 t≤R，(t,q)=1，先把 a/(qt) 中 (a,t)=1 的所有中心视作一组。约分后分母的与 q 互素部分恰为 t，各组无交。尚未分组的既约分母 r≤R 必有某素数 ℓ|q 且 v_ℓ(r)>v_ℓ(q)。用 (2) 于 r 时，主特征给 μ(r)=0。例外项只在 q|r 时存在，此时平移单位类 b→b+r/ℓ 保持单位性及 χ 值，使加法相位转过非平凡的 ℓ 次单位根，故同样为零。q=1 时没有未分组的弧。

在一组 t 中，统一写 α=a/(qt)+θ。把 (2) 用于 h=qt，乘 B_{d,b}(α)e(−Nα)。对所有 a mod qt，(a,t)=1 求和。将 a/(qt) 的加法特征分成模 q 的所有加法特征和模 t 的本原加法特征。模 q 的求和把素数类强制为 N−dm mod q，乘 q。模 t 的素数单位类求和为 μ(t)，剩余相位给 c_t(dm−N)。因此对 j=0,1 分别，主项为
$$
(-1)^j e(-N\theta)V_j(\theta)\frac q{\varphi(q)}
\sum_{dm\in I}\lambda(m)e(dm\theta)\,F_j(m),
\tag{7}
$$
其中
$$
F_j(m)=w_N(dm)\,1_{(N-dm,q)=1}\chi(N-dm)^j
\frac{\mu(t)c_t(dm-N)}{\varphi(t)} .
$$
j=0 时不取特征因子。q=1 时仅有 j=0。F_j 以 qt 为周期，模不超过 1。公式 (7) 使用整组求和，在单个分母的弧上未作点态消失假设。

按 g=(m,qt) 分组，写 m=gu，h=qt/g，于是 (u,h)=1。在模 h 单位群把 F_j(gu) 展成乘法特征，归一化系数绝对值≤1。保留的例外特征若出现，必有 q|h，于是 g|t。其系数的模 q 部分正是 (6) 中 a=dg 的和，模 t/g 的其余因子仅依赖 u mod t/g，故系数严格为零。所有其他特征可用 (3)。等式 λ(gu)=λ(g)λ(u) 无互素限制。以分部求和带回 e(dguθ)，只损失 O(1+R)。每个和的上界 U 在 Y/(4qR) 和 X 之间，故 (7) 中的 m 和为
$$
\ll (qR)^C(X/d)e^{-cL^{.16}}.
$$
对 θ 积分长 2R/X，|V_j|≤X，再求 t 和，得到每个 N,d 的主弧贡献至多 (X/d)exp(−c' L^.16)。各处 (2) 的误差同样成立，因为弧、单位类和有限展开一共至多 (qR)^C 项，B_{d,b} 平凡界为 O(X/d)。对 O(X) 个相关 N 和所有 d 加权平方求和，代价 ≪X³ L exp(−2c' L^.16)。

## 6. 合并与量词

(1) 的 N 总和取 N∈[1.5X,1.65X] 偶。小弧部分只在应用 Bessel 时扩大到全体整数。主、小弧平方和用 |u+v|²≤2|u|²+2|v|² 合并。按 §1 的对偶和 Markov 即得到绝对误差下界。权 w_N 仅依赖周期信息，未用 c，估计的均方中也未对 c 取网或枚举。由此允许任意依赖 N 和实际信息的 c。

## 7. 真素对在所取内段的量级

为明确内段端点，补上标准圆法的短证。参考 [Tao 254A Notes 8 练习 34](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/) 的全段结论。设 Z=L^100，W(α)=Σ_{m∈I}Λ(m)e(mα)。标准主弧取 r≤Z、(a,r)=1，半宽 Z/X。对余集由同一讲义命题 18 或 Vaughan 显式界得 |W|≪X/L³。若只取命题 18 中未展开的对数常数，把 Z 的指数 100 改为更大的固定数即可。Parseval 给 ∫|W|²≪X L，故余集贡献的 Fourier 系数平方和 ≪X³/L⁵。

主弧用 Siegel–Walfisz 及分部求和得
$$
W(a/r+\theta)=\frac{\mu(r)}{\varphi(r)}\int_I e(v\theta)\,dv+O_B(XL^{-B}),
$$
其中 B 可任大。用此式平方后取第 N 个系数，主项为
$$
\left(\sum_{r\le Z}\frac{\mu(r)^2 c_r(N)}{\varphi(r)^2}\right)
\left(\int_{-Z/X}^{Z/X} \left(\int_I e(v\theta)\,dv\right)^2e(-N\theta)\,d\theta\right).
$$
取 B 足够大则总误差 o(X)。后一因子由 Fourier 反演为 2X−N+O(X/Z)，因为 |∫_I e(vθ)dv|≤min(X,1/|θ|)。前一因子可对几乎所有 N 换成全 Euler 积，误差 o(1)。确实 |c_r(N)|≤(r,N)，平均 (r,N)≤Σ_{k|r}φ(k)/k≤τ(r)，这里平均可放到 1≤N≤⌊2X⌋。因此尾部的平均绝对值 ≪Σ_{r>Z} τ(r)/φ(r)^2=o(1)。全积为 Π_{p|N}p/(p−1) Π_{p∤N}(1−1/(p−1)²)，N 偶时有一致正下界。2X−N≥.35X，含真高次幂的端点共贡献 O(√X L³)。除以 L² 给出 G_N≫X/L²。

## 8. 使用新半平面的另一证法

[推过，引用预印本] [OpenAI 2026 年 9 月 30 日稿定理 1.1](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf#page=4) 声明全部 Dirichlet L 在 Re s>7/8 无零点。[Baker–Harman 的指数分段](https://arxiv.org/pdf/2204.04613#page=1) 在该处给 σ=15/16+ε，即
$$
\sup_{\theta}\left|\sum_{n\le V}\mu(n)e(n\theta)\right|\ll_\epsilon V^\sigma .
$$
用 λ=μ∗1_{平方数} 和 Σ_{j≥1} j^(−2σ)<∞ 得 λ 的同一界。此转移已有 [2612.00503 §5](https://hexagonmath.org/pdf/2612.00503v1#page=19)。现在可把 w_N 恒取 1，而且不用在主弧中指定素数。由 Parseval，
$$
\sum_N\sum_{d\le X/Y}d|S_d(N)|^2
\ll\frac X{\ln X}\sum_{d\le X/Y}d(X/d)^{2\sigma}
\ll_\epsilon\frac{X^3}{\ln X}\,Y^{-1/8+2\epsilon}.
$$
故任意 2≤Y≤X，若系数预算 E 满足 E(ln X)^3 Y^(−1/8+2ε)→0，仍有 §1 的结论。给定 η<1/8，取 E=Y^η，Y≥(ln X)^C 及固定 C>3/(1/8−η) 即可。若输入加强至 GRH，Baker–Harman 的 σ=3/4+ε 相应把 1/8 换成 1/2。这里引用半平面陈述，未以本轮工作复核其全篇证明。

**一般第二端。** 此短证对任意固定复权列 P_y 也成立，把 X/ln X 换成 Σ_{y∈I}|P_y|²。若第二端为任意固定 0/1 表且能另外给出多数目标的第一端素数质量下界，就得到对应的绝对误差结论。前面的经典证明则使用了真实素数的分布。

## 9. 有理数复验

[数值] 运行 `python3 -B local.py > local.json`。取 q=3、4、5、7、8、12、15、20、24、35、40、60、65 的本原实特征。仅检验特征和，不假设这些模实际出现近 1 的实零点。对 212 组非退化偶数类核验 (4) 和 (6)，共 17904 次局部投影，其中 7576 次乘数与模不互素。再取 t=1、2、3、4、5、6、9、11 中与 q 互素者，核验 (7) 的 11200 次整组系数。去掉两个符号的区分，单用 1−(C/T)χ(x) 时，q=5、N=2、a=1 对 j=1 的相关为 −4/3，实际需要两条投影。每个例子与错误投影的第一组失败均保存在 [local.json](local.json)。
