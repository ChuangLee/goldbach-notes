# T16 草稿 · 用一个 Frobenius 条件全局排除许多余数的代价

**[草稿，条件推导，未经独立审稿]** 设 $K/\mathbb Q$ 有限 Galois，$C$ 为其群中非空共轭不变集。取一组不同奇素数 $L$，每个 $\ell\in L$ 指定一个非零类 $b_\ell$。假定除有限多个素数外，凡 $\mathrm{Frob}_p(K)\in C$ 的未分歧素数 $p$ 都满足 $p\not\equiv b_\ell\pmod\ell$，对全体 $\ell\in L$ 同时成立。则
$$
 [K:\mathbb Q]\ge 2^{|L|}.
$$

对固定 $\ell$，若 $K\cap\mathbb Q(\zeta_\ell)=\mathbb Q$，二者的合成域群是直积。取第一坐标落在 $C$、第二坐标作用为 $\zeta_\ell\mapsto\zeta_\ell^{b_\ell}$ 的共轭类。Chebotarev 正密度定理给出无穷多反例，故交域 $F_\ell$ 非平凡。不同素导子的圆分域线性无关的具体含义为 $\operatorname{Gal}(\mathbb Q(\zeta_{\prod\ell})/\mathbb Q)=\prod(\mathbb Z/\ell)^\times$。所以这些子域的合成次数为各 $[F_\ell:\mathbb Q]$ 的乘积，且合成域含在 $K$ 中，结论得证。此步只用定性定理。

**应用范围。** 想先选一个 Frobenius 类，再保证只要找到这个类里的素数，第二端就自动避开全部 $\ell\le\sqrt N$，取 $b_\ell=N\bmod\ell$、剔除 $\ell\mid N$ 即是引理的前提。此时 $|L|=\pi(\sqrt N)-O(\log N)$。各 $F_\ell$ 在 $\ell$ 分歧，故 $K$ 亦然。对 Galois 域，局部不同指数至少 $e-1$，所以 $\log|D_K|/[K:\mathbb Q]\ge\tfrac12\sum_{\ell\in L}\log\ell$。巨大次数和判别式进入通用有效 Chebotarev 的误差或最小素数上界。这些上界无法认证所需的长 $O(N)$ 区间，不能据上界反推实际最小素数很大。引理不涉及**只在一个有限区间**碰巧准确的分类，也没有排除编码新几何对象后使用非交换群表示。[项目的 12 月 7 日输入范围](../notes/18-weight-interpolation.md)

例如，对指定共轭类使用 Bach–Sorenson 的 ERH 最小素理想界时，上界显含 $\log|D_K|$ 的平方尺度。这里连根判别式项乘上次数都已过大。这只检验该上界的用途。[Bach–Sorenson，定理 3.1、5.1](https://www.ams.org/mcom/1996-65-216/S0025-5718-96-00763-6/S0025-5718-96-00763-6.pdf)

**II 型的量词。** 数域 Dedekind ERH 与 Artin 全纯性在题设中容许对固定扩张、共轭类及随扩张变化的参数作有效计数。非交换 Artin 迹是 Dirichlet 特征以外的函数。Droll §10 的线性检验清单也没有保证对所有非交换迹都保留同样精度。若另有有界复杂度的映射把两个独立乘法变量的抵消化成该迹的可控平均，工具有机会参与。但定理的自变量是未分歧素理想。一般的 $uv$ 为合数，$N-uv$ 是否为素数、改变 $u$ 后域及导子如何变化，均非该定理的输出。ABC、Vojta、有效 Mordell/Roth 的输入是高度、截断计数、点或逼近。在主报告列出的四个编码中也没有得到这种双线性信息。[高度输入的原量词](../notes/07-abc-leverage.md)
