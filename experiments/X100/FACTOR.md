# X100 · 从等差计数到任意整数的确定性分解

[B] [推过] 算法及证明草稿。写 \(L=\log N,\ z=\log L,\ H=L^{1/3}z^{2/3},\ V=L^{2/3}z^{1/3}\)。复合数和各递归子问题都以二进制给定。

## 主张 C

采用下列已列出的数学输入，任意 \(N\ge2\) 的完整素因数分解可在确定性经典位时间
\[
                    \exp\big(O(V/z^{1/6})\big)
                  = \exp\big(O(L^{2/3}z^{1/6})\big)
\]
内求出，输出含重数。空间上界 \(\exp(O(H))\)。主项里的常数未作优化。

* [依赖预印本: OpenAI, The Exponential Time Hypothesis is False，2026-10-25，附录 D 的定量收缩证明] [源文件](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex)。所改之处写在 [A 及 A⁺](CONTRACTION.md)。
* [依赖预印本: Cogentic 确定性分解稿](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/deterministic_factoring_l34/paper.pdf#page=37) 的 §§7–10、引理 7.3–7.5。采用 gldanoob 的[整数标记固定参数](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-deterministic-two-thirds.md)、[光滑数窗](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dirichlet-smooth-windows.md)和[非负得分](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-conditional-score.md)的研究稿结论。使用 Dirichlet GRH。明确使用的命题列在 C1。
* 最后一步用 [同一个底数的阶倍数与平方链](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-dense-exponents.md#L37-L43)。因此删去原算法中代价仍为 \(\exp(\Theta(V))\) 的指标饱和步骤。

### C1 · 外部数学输入的接口

对足够大的奇合数，先处理完全幂、至 \(B\) 的小素因子以及构造的直接 gcd 出口。固定 \(B/2<\ell\le B\) 的素数。取上述整数标记版的固定参数，\(d\sim (L/z)^{1/3}\)，\(\log B\sim1000H,\ \log A\sim10000H,\ \log U\sim100000V\)，其他参数与其固定表相同。系数宽度取 \(S_0=UA,S_1=U\)，均为二次幂。使用如下结论。

1. 两个数域中各有两个独立扰动整数 \(u_{i0},u_{i1}\)。中心为 \(\bar u_j=L_0^2S_j\)，取宽度 \(S_j\) 的离散高斯。预剥离得分 \(P\) 非负、均值 \(o(1)\)，对当前模数及目标素数一致。允许盒内 \(P<1\) 时，精确的 TryPair 给出可验证的正偶数 \(E_\ell\)，满足 \(\ell^{E_\ell}=1\bmod N\)。固定系数后 TryPair 时间与输出位长为 \(\mathrm{poly}(A,B,L)=\exp(O(H))\)。
2. 得分是 \(K\le\exp(O(H))\) 个布尔函数的实线性组合。可用 \(\exp(O(H))\) 的代价列一个包含它们的测试表，无需求出组合系数。每项只涉及常数个仿射同余和每场最多两个整数标记 \(a\)。一次标记检测
\[
       |C_{ia}+D_a (u_{i0}+a u_{i1})|,\quad
       C_{ia}=f_i^{(0)}(a),\qquad D_a=P_0\ell(a-m),\qquad
       m=\lceil N^{1/d}\rceil
\]
是否为平方自由数，且全部素因子都在 \((\sqrt B,B]\) 内并与 \(k_0k'_0\) 互素。零值不通过。各常数及被测量均有 \(O(V)\) 位。见[布尔分解清单](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-universal-score-sampler.md#L21-L29)。

第二项的来源可直接从得分展开看出。令 \(I_i(a)\) 为上述标记。每个被允许的中心 Gram 元素是 \(\sum_a h_{jk}(a) I_1(a)I_2(a)\)，权 \(h_{jk}(a)\) 与扰动量独立。平方产生 \(a,a'\) 两个标记，根行存在、导数为零以及共根均是仿射同余。质量项的平方、范数、对角项和常数项只需相同类型或更少的条件。枚举所有标记对与至多常数个根行的组合即覆盖所需表，根行候选数 \(\le2B^2+d\)。可多列无用或重复项。直接按 \(d\log A=O(V)\) 及固定表的高度界计算 \(C_{ia}\)，无需求出实数权中的 \(\varphi\) 值。能由系数取模算出的根行不需要预知多项式的根。

把每坐标换为整数区间 \([\bar u_j-2S_j,\bar u_j+2S_j)\) 上的均匀变量。每个点的概率至多是原高斯的 \(e^{4\pi}/2\) 倍，因为归一化因子至多 \(1+S_j\)。区间均落在允许盒内，得分在四坐标联合均匀分布下仍有均值 \(o(1)<1\)。用 \(b=4\log_2 U+2\log_2 A+8=O(V)\) 位均匀串解码，见[有限随机位](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-finite-coins.md#uniform-integer-boxes)。以下彻底去掉随机选择。

### C2 · 计数一个前缀下的一个测试

设 \(F_1,\ldots,F_K\) 为上述布尔表。对任一前缀 \(w\) 求
\[
      C_j(w)=\#\{x\in\{0,1\}^b:x\text{ 延长 }w,\ F_j(x)=1\}.
\]
在 [B](SMOOTH.md) 的同一个网络中接至多四组乘积树。自由变量为四坐标的未固定输入位，前缀位钉死。常数次加乘、比较、取绝对值均只花线性边。仿射同余用带唯一有界商的等式，余数取标准代表。标记位置常量可在网络外先算。每个自由赋值在每棵树至多有一个分解见证，故联立计数保持精确。可在外部因子块中试除至 \(B\) 并用 gcd 判别资格。

取统一 \(s=\Theta(V)\) 足够大，\(\log s=\Theta(z)\)，\(\log B=O(H)=o(s/k)\)， \(k=2^{\lceil(\log_2 s)^{1/3}\rceil}\)。多棵树的总线数及最大度满足 A⁺。每项每前缀只需确定性位时间 \(\exp(O(V/z^{1/6}))\) 和多项式空间。若信号被多次使用，从唯一源接复制门，不能让每个谓词另选一份变量。等式中常数位长统一控制所有中间整数，禁止模截断。

### C3 · 只保留 \(K+1\) 个前缀

这一步是有限维凸组合压缩，参见 [Karger–Koller 所述紧支持分布方法](https://ai.stanford.edu/~koller/Papers/Karger%2BKoller%3A97.pdf)。取
\[
                v(w)=(2^{|w|-b}C_j(w))_{j=1}^K .
\]
空串权重 1。每层把每个现有前缀 \(w\) 换为 \(w0,w1\)，各取原权一半。因 \(v(w)=(v(w0)+v(w1))/2\)，加权平均仍为 \(v(\varnothing)\)。保留正权的列 \((1,v(w))\)。只要线性相关，取一条非零整数关系 \(\sum d_w(1,v(w))=0\)，取
\[
       \theta=\min_{d_w>0}\lambda_w/d_w,\qquad
       \lambda'_w=\lambda_w-\theta d_w .
\]
关系有正负两种符号，至少一列消失，权仍非负。每层最后至多 \(K+1\) 个前缀。求关系前列统一乘 \(2^b\) 后用一组基本列与一列非基本列的子式，关系的位长 \(O(K(b+\log(K+1)))\)。同分母存权，每步分母只需乘一个正的 \(d_w\)。共 \(O(bK)\) 次消列及 \(b\) 次分半，位长、总线性代数成本均为 \(\mathrm{poly}(b,K)\)。可用有理数消元或无分数消元。

到叶子，均值等式对每个测试严格成立。因此对完全未知的任意实数组合系数 \(c_j\) 也有
\[
         \sum_x\lambda_x P(x)=\sum_j c_j v_j(\varnothing)
                                  =\mathbb E P<1.
\]
至少一个叶子满足 \(P<1\)。逐一用精确 TryPair 验证，保留第一个通过模幂测试的输出。前缀选择无需计算 \(P\)、高斯积分、真实数域根或归一化因子的近似值。精确提取器自身按原算法执行。

### C4 · 分裂及所有开销

对每个目标素数独立运行 C2–C3。若 \(p,q\mid N\) 为两个不同的奇素数，令 \(v_2(p-1)\ge v_2(q-1)\)。不等时用模 \(p\) 的二次特征，相等时用模 \(p,q\) 的二次特征之积。它是导子至多 \(N\) 的非主特征。在该二进区间由 Dirichlet GRH 的显式公式，有 \((1/2+o(1))\) 比例的目标素数取负号，因为 \(\sqrt{B}\log^2(NB)=o(B)\)。这些底数对 \(p,q\) 的阶有不同的二进赋值。

将 \(\ell\) 先提升至幂 \(E_\ell/2^{v_2(E_\ell)}\)，再反复平方，每一步取 \(\gcd(x-1,N)\)。总有一步恰被 \(p,q\) 中一个整除，给出真因子。重复素因子不影响此结论。算法无需知道这对素数，枚举底数即可。由此**不计算**原固定参数全文末段的 \(K_{\rm idx}\) 试除与最小公倍数。只对 \(\le B\) 的素数试除及构造中 \(a\le A\) 的 gcd 出口操作；原剥离及提取要求的互素性可由这些检验满足。

每底数至多 \(O(b K^2)\) 次前缀计数，外部线性代数、构造、底数个数、逐叶验证及分裂代价都为 \(\exp(O(H))\)。计数时顺序调用并复用多项式空间，外表及有理权总空间 \(\exp(O(H))\)。因 \(H=o(V/z^{1/6})\)，即得所述界。开头用确定性素性检验和完全幂检测。对每个真因子递归，含重数至多 \(2\log_2 N\) 个节点。小规模守卫失败或走完底数仍无分裂时可试除兜底，按 C1 这只涉及有界的输入规模。每个分裂都做整除检验，最后校验素性和乘积。

## 范围

C1 中的固定参数矩、得分和提取依赖上游研究稿。C2–C3 的组合只要求这个接口。空间中的 \(\exp(O(H))\) 来自压缩表及原提取器。\(1/6=1/3-1/6\) 是 \(\log\log N\) 的幂，\(\log N\) 的幂仍为 \(2/3\)。这是全输入、确定性、无建议串的渐近界。
