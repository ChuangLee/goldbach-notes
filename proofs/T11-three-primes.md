# T11 · 中心区间三个大素因子补数的上界

2026-12-09。证明草稿，已复核盒边、重复素因子与半数门槛，尚待整链验收。固定充分大的偶数 $N$，记 $L=\log N$、$z=N^{1/4}$，取 $I=[\lceil N/3\rceil,\lfloor2N/3\rfloor]\cap\mathbb Z$、$H=\#I$。令

$$
\mathfrak S(N)=2\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right)
 \prod_{\ell\mid N,\ \ell>2}\frac{\ell-1}{\ell-2},\qquad
 M=\frac{\mathfrak S(N)H}{L}.
$$

两处乘积均取素数。对 $v=N-p$ 记 $B_j=\sum_{p\in I\cap\mathbb P}\log p\,1_{P^-(v)>z,\,\Omega(v)=j}$，其中 $\Omega$ 计重数。这正是 T9 候选 1 的归一化。[候选定义](../notes/12-wild-proofs-atlas.md)

**[猜想]（有证明草稿）。** 定义无量纲常数

$$
 \Delta=\{(u,v):u,v,1-u-v\ge1/4\},\qquad
 J=\frac16\iint_\Delta\frac{du\,dv}{uv(1-u-v)}.
 \tag{1}
$$

有 $B_3\le (4J+o(1))M$，其中 $4J\le 2/3<3/4$。下述十二月输入进一步给出

$$
 B_3\le \bigl(KJ/2+o(1)\bigr)M,\qquad K=6.78273257,\qquad KJ/2<0.49927925 .
 \tag{2}
$$

各 $o(1)$ 对所有偶数 $N\to\infty$ 一致。第一界在项目接受的 Dirichlet GRH 下有下列短证明，并有无条件的卷积大筛证明。第二界标为 [依赖预印本: Wang–Zhu–Song，命题 4.1]。[乘积盒定理](https://arxiv.org/html/2612.04863v1#S4)

## 1　换元、重因子与中心质量

若 $N-p=abc$，$a,b,c>z$ 均素且互异，则三个因子有六种标号。仍有重素因子的补数至多有

$$
 \sum_{r>z}\lfloor N/r^2\rfloor\ll N/z
$$

个，这里可以让 $r$ 遍历所有整数。它们对 $B_3$ 的贡献 $O(N^{3/4}L)=o(M)$。以下给有标号三元组计数，最后除以六。每个 $p\in I$ 的对数都是 $L+O(1)$，并有 $p\leftrightarrow N-p$ 使 $I$ 保持不变。

将每个素因子的实轴用从 $z$ 起、公比 $1+L^{-2}$ 的半开区间覆盖，筛掉等于 $z$ 的端点。取与实域 $\lceil N/3\rceil\le abc\le\lfloor2N/3\rfloor$ 相交的全部长方盒。每一坐标为 $\gg N^{1/4}$、$\ll N^{1/2}$，故每轴有 $O(L^3)$ 个区间，三轴共 $O(L^9)$ 个互不重叠的盒。设盒 $U$ 的素三元组数为 $X_U$，包含盒内所有乘积。盒的外包只将 $abc$ 的两端各扩张 $O(N/L^2)$，扩张后的乘积仍在 $[cN,c'N]$，其中 $0<c<c'<1$ 为常数。

各边长 $P/L^2$ 且 $P\gg N^{1/4}$。素数定理的经典误差 $O_A(P(\log P)^{-A})$ 在这种边长给素数计数 $\int dt/\log t$ 以相对 $o(1)$，对所有盒一致，起点为 $z$ 的边同样适用。乘三边后相加，利用内域和外扩域夹住盒的并集，得到

$$
 \frac16\sum_U X_U=(J+o(1))\frac{H}{L}.
 \tag{3}
$$

具体地，令 $t=abc$、$u=\log a/L$、$v=\log b/L$，第三指数为 $w_t=\log t/L-u-v$。连续密度为 $dt\,du\,dv/(Luv w_t)$。对两端都在固定比例内的 $t$，平面 $u+v+w_t=\log t/L=1+O(1/L)$ 上、三指数皆至少 $1/4$ 的截面积分一致趋向 (1) 的六倍。外扩部分质量为 $O(N/L^3)$。式 (1) 中 $\Delta$ 面积为 $1/32$，分母 $uvw$ 的最小值为 $1/32$，因为凹函数 $\log u+\log v+\log w$ 在三角形顶点之一达到最小值。因此 $J\le1/6$。[素数乘积径向密度的另一定式，式 (6.1)](https://arxiv.org/html/2612.04863v1#S6)

## 2　水平 $1/2$ 的换元上筛

对每盒筛整数 $N-abc$，取筛素范围 $y=N^{1/5}$、余项水平 $D=N^{1/2}L^{-B}$，只使用 $\ell<y,\ \ell\nmid 2N$ 的素数，乘积记为 $P_N(y)$。所有盒内的 $a,b,c>y$，故对 $d\mid P_N(y)$ 全为单位。若 $X_U(d)$ 数盒内 $abc\equiv N\pmod d$ 的三元组，特征正交给

$$
 X_U(d)=\frac{X_U}{\varphi(d)}+
 \frac1{\varphi(d)}\sum_{\chi\bmod d,\ \chi\ne\chi_0}
 \overline{\chi(N)}\prod_{h=1}^3\sum_{r\in I_h\cap\mathbb P}\chi(r).
 \tag{4}
$$

对非主特征，在尺度 $P_h$ 上 Dirichlet GRH 的显式公式与部分求和给每个素数和 $\ll \sqrt{P_h}\log^2(2dN)$，包括非本原特征。因 $P_1P_2P_3\asymp N$，(4) 的非主项绝对值 $\ll\sqrt N L^6$。从而跨盒、跨 $d\le D$ 的绝对误差和 $\ll N L^{15-B}$。对任意固定 $A$ 可选 $B>A+16$ 使它 $\ll_A N L^{-A}$。

此步也可无条件完成。以下给出所用卷积大筛的细节。每盒将第一因子写作素指示 $\alpha_m$（尺度 $U_1$），其余两因子写作乘积计数 $\beta_n\le\tau(n)$（尺度 $V_1$）。它们满足 $U_1V_1\asymp N$，$\max(U_1,V_1)\ll N^{3/4}$，$\sum|\alpha_m|^2\ll U_1$、$\sum|\beta_n|^2\ll V_1 L^3$。由于 $d\mid P_N(y)$，系数支撑上的每个特征都等于诱导它的本原特征。对本原导子 $r>1$ 重组 (4)，复制权满足 $\sum_{d\le D,\,r\mid d}1/\varphi(d)\ll L/\varphi(r)$，由 $\varphi(rk)\ge\varphi(r)\varphi(k)$ 及 $\sum_{k\le D}1/\varphi(k)\ll L$ 可得。取 $R_0=L^C$。当 $r\le R_0$ 时，Siegel–Walfisz 给 $\sum\alpha_m\chi^*(m)\ll_{C,T}U_1 L^{-T}$，这是两个素数前缀之差，$T$ 可任取。配以 $\sum|\beta_n|\ll V_1 L$ 及每导子不超过 $\varphi(r)$ 个特征，总计 $\ll_{C,T} NL^{2+C-T}$。当 $R<r\le2R, R\ge R_0$ 时，对两系数应用乘法大筛和 Cauchy 不等式，一档的上界为

$$
 \ll \frac{L^{5/2}}{R}\sqrt{U_1V_1(R^2+U_1)(R^2+V_1)}
 \ll L^{5/2}(\sqrt N D+N^{7/8}+N/R_0).
$$

每盒有 $O(L)$ 档。依次把 $B,C,T$ 取足够大，即得与 GRH 段同样的绝对误差和。Karalis–Cleveland 引理 2.2 的 (2.4) 也给同类乘积盒的无条件换元上筛及因子 4。该引理按整个 $m<N$ 陈述，这里通过内外盒处理中心窗。[Karalis–Cleveland，§2](https://zenodo.org/records/24956994/files/A-prime-plus-a-product-of-two-or-three-large-primes.pdf?download=1#page=6) · [乘法大筛，定理 2](https://www.renyi.hu/~gharcos/large_sieve.pdf)

局部密度为 $g(\ell)=1/(\ell-1)$（上述允许素数），其余素数取零。一维线性上筛适用，因为从所有奇素数的密度乘积中删除 $\ell\mid N$ 只会减小 $\prod_{w\le\ell<y}(1-g(\ell))^{-1}$，后者有标准的一维乘积上界且常数独立于 $N$。Mertens 公式逐因子比较给

$$
 V_N(y)=\prod_{\ell<y}(1-g(\ell))
 =(1+o(1))e^{-\gamma}\frac{\mathfrak S(N)}{\log y}.
$$

在此比较中，$\ell>y$ 且 $\ell\mid N$ 的缺失因子合计相对 $O(\log N/(y\log y))$。因 $s=\log D/\log y\to 5/2$，$F(s)=2e^\gamma/s$。对每个盒的筛余相加，主项为 $(4+o(1))\mathfrak S(N)\sum_U X_U/L$，余项由 (4) 控制为 $O_A(NL^{-A})$。所有目标素数 $p\in I$ 均超过 $y$，故用此筛余作上界，除六、乘回外权 $\log p\le L$，用 (3) 即得 $B_3\le(4J+o(1))M$。[线性筛及 $F(s)$，定理 2](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)

## 3　十二月的系数与严格的半数门槛

[依赖预印本: Wang–Zhu–Song，命题 4.1] 对固定正下界指数、固定秩的素数乘积盒，记 $X_U$ 为其素元组数。该命题给 $N-m$ 为素的元组数以上界 $(K+o(1))C(N)X_U/L+\varepsilon_U$，其中 $C(N)=\mathfrak S(N)/2$，对所用多对数个盒有 $\sum_U|\varepsilon_U|=o(C(N)N/L^2)$。本处秩为三，最小素片尺度在 $N^{1/4}$ 与 $O(N^{1/3})$ 之间，且 $m\asymp N$、$m<N$。原文 §3.7 在秩至少三时取最小素片为双线性第一因子，其余乘积的系数有界。§3.12 和 §6 的外包论证允许径向变量 $m/N$ 落在 $[1/3,2/3]$，边缘按 (3) 消失。也可以遵循原文次序，先固定任意相对盒宽和密度容差，令 $N\to\infty$，再使宽度和容差趋零。允许删除整除 $N$ 的原始素因子。若它同时整除 $m$ 且 $p=N-m$ 为素，便有 $p\mid N$，中心窗至多损失 $O(L\omega(N))=o(M)$ 的外权。跨盒求和后，误差乘 $L$ 仍为 $o(M)$，因为 $H\sim N/3$。同样除六、乘回外权、处理重合素元，得 (2) 的系数 $KJ/2$。[Wang–Zhu–Song，§3.7、命题 4.1 和 §6](https://arxiv.org/html/2612.04863v1#S4)

精确比较 $KJ/2$ 与 $1/2$ 可用有理运算。在 $(t_1,t_2,t_3)=(u,v,1-u-v)$ 上置 $s_i=4t_i-1$。新单形为 $s_i\ge0,\ \sum_i s_i=1$。写

$$
 W=\frac{s_1s_2+s_1s_3+s_2s_3+s_1s_2s_3}{2}.
$$

由面积雅可比 $1/16$ 及 $(1+s_1)(1+s_2)(1+s_3)=2(1+W)$，(1) 化成 $J=\frac16\mathbb E[(1+W)^{-1}]$，期望取新单形上的均匀概率。逐项积分给 $\mathbb E[s_1^a s_2^b s_3^c]=2a!b!c!/(a+b+c+2)!$。展开 $W^j$，前四矩依次为

$$
 \frac2{15},\quad \frac{193}{10080},\quad
 \frac{177}{61600},\quad \frac{2039}{4586400}.
$$

因 $W\ge0$，$1-W+W^2-W^3+W^4-(1+W)^{-1}=W^5/(1+W)\ge0$。代入四矩得到

$$
 J\le\frac{44567111}{302702400},\qquad
 \frac{KJ}{2}\le\frac{30228679533050527}{60540480000000000}<0.499314<\frac12 .
$$

若要更紧的数值，令 $J_r=\frac16\sum_{j=0}^r(-1)^j\mathbb E[W^j]$。有限几何级数给 $J_{2m-1}\le J\le J_{2m}$。上面的矩公式直接给

$$
 J_9=\frac{988511124657570407}{6714485718804864000},\qquad
 J_{10}=\frac{3922412181159890582551}{26643079332217700352000}.
$$

例如可从 $W^0=1$ 开始，将每一单项式 $c\,s_1^a s_2^b s_3^d$ 分别乘 $s_1s_2/2,s_1s_3/2,s_2s_3/2,s_1s_2s_3/2$ 得到下一阶，再用上式积分。这两端给 $4J<0.588883$ 和 $0.49927923<KJ/2<0.49927925$，整个比较只涉及有理数。

令 $O_z=\sum_{p\in I\cap\mathbb P}\log p\,1_{P^-(N-p)>z}(1-\lambda(N-p))/2$，$\lambda=(-1)^\Omega$。因 $N-p<N=z^4$，筛下只可能有一、二、三个素因子，故 $O_z=B_1+B_3$ 精确成立。由 (2)，若所有充分大偶数的 $O_z\ge M/2$，则 $B_1>0$，即得中心素数对。此处关于 $O_z$ 的下界为 [猜想]。

## 4　筛限退到次幂时的奇质量

[依赖预印本: Lin 定理 1.3] 固定 $0<\alpha<1/2$，取 $y=\exp(L^\alpha)$。将上面的 $O_z$ 换成同一定义的 $O_y$，则在项目所取的 GRH 下，逐个大偶数有

$$
 O_y=\frac{H}{2}V_N(y)+O_{\alpha,\epsilon}(NL^{-1/2+\epsilon})
     =\left(\frac{e^{-\gamma_E}}{2}+o_\alpha(1)\right)
                    \frac{\mathfrak S(N)H}{\log y},
 \qquad
 V_N(y)=\prod_{\ell\le y,\,\ell\nmid N}
                     \left(1-\frac1{\ell-1}\right).
$$

这里 $\gamma_E$ 为欧拉常数，误差式中可任取 $0<\epsilon<1/2-\alpha$。先对无符号粗数质量作包含排除，截到 $r=\lceil C_A\log L\rceil$ 个不同素因子。保留项和 Bonferroni 边界的模数都至多 $y^r=N^{o(1)}$。每个模数 $d$ 在中心窗、单位类 $N\bmod d$ 的 $\log p$ 质量为 $H/\varphi(d)+O(\sqrt N L^2)$。中心素数即使整除 $N$ 也不可能等于一个筛素，故 $\ell\mid N$ 的素数不参与此容斥。所有进展余项共 $N^{1/2+o(1)}$。截断的主系数与 $V_N(y)$ 及两次边界误差都由 $(\sum_{\ell\le y,\ell\nmid N}1/(\ell-1))^r/r!$ 控制。取 $C_A$ 足够大，即得无符号质量 $HV_N(y)+O_A(NL^{-A})$。本论证不需对任意带符号权作上下筛。

对另一半的 $\lambda$ 权直接用 Lin 定理 1.3(1)，BV 权取中心区间指示；去掉首端高次素数幂花 $O(\sqrt N L^2)$。其界正为 $(N/\log y)L^{-1/2+\alpha+\epsilon}=NL^{-1/2+\epsilon}$。最后用 §2 的局部乘积和 Mertens 公式即得第二式，因为 $\ell>y$ 而 $\ell\mid N$ 的局部校正相对至多 $O(L/(y\log y))$。这一步确实给出正的粗奇质量，但其中含五个或更多素因子的补数。即使以后能独立计算每个合数层主项，现有裸奇质量的绝对误差与一个 $M$ 的尺度仍差约半个对数幂（局部因子另计）。[Lin 定理 1.3、1.4](https://doi.org/10.5281/zenodo.24635814)
