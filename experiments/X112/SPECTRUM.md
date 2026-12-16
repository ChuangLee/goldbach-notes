# X112 · 谱、四圈与两侧度数

[B] 推过。记 \(\rho=\mathfrak S(N)/\log N\)，\(\mathfrak S\) 含 2，\(A_{qv}=1_{\mathbb P}(N-qv)/(\rho\sqrt{|Q||V|})\)。两侧单位常向量为 \(u,w\)，归一密度 \(D=u^*Aw\)。比例箱固定，\(U=N^\beta,\ 1/8\le\beta\le1/2\)，各 \(N-qv\asymp N\)。

## 取舍

* 若 \(N\asymp X\) 且箱数为多项式量级，令 \(k=\lceil\log^2 X\rceil\)。全中心全箱 \(\sum\operatorname{tr}(AA^*)^k\) 开 \(2k\) 次根，落在最大谱范数与它的 \(\exp(O(1/\log X))\) 倍之间。中心平均没节省坏点的成本。
* 真正逐点削弱为 \(D\le \min(\|Aw\|_2,\|A^*u\|_2)\le\|A\|_{\rm op}\)。中项就是分别从两侧出发的归一度数均方根。可逐箱选方向，再按 \(|Q||V|\) 加权，以每个中心合计为准。若仍须总中心高矩，可先合计再取幂。展开固定方向时，各个二星只共用中心。四圈修正和谱范数一般无逐点强弱关系。
* 归一行度已有一个直接界。令 \(s=(1/2-\beta)/\beta>1,\ t=(1-\beta)/\beta\)。[线性筛与 BV](https://arxiv.org/pdf/math/0412220#page=33) 给
\[
 \|Aw\|_2\le \frac{F(s)}{e^\gamma\omega(t)}+o(1).
\]
固定素 \(q\nmid N\)，在 \(p\equiv N\bmod q\) 的对应窗内筛 \(v=(N-p)/q\) 至 \(U\)。上筛余项以 \(qd\le N^{1/2}/L^B\) 截，按 \(q\) 合并用最大端点 BV，模数重数有界。主项用 \(\prod_{\ell<U,\ell\nmid N}(1-1/(\ell-1))\sim\mathfrak S(N)e^{-\gamma}/\log U\)，除以粗数密度 \(\omega(t)/\log U\) 与 \(\mathfrak S(N)\)。这里 \(L=\log N\)。余项的行平均任意负对数幂，归一行度平凡 \(O(L)\)，故同一上界可用于任意固定正整数矩开根。首箱 \(\beta=1/8\) 得 \(2/(3\omega(7))\approx1.1874\)，可付 1.20，未达 1.15。后续箱不能照此过关。

## 小模数是确定性贡献

若 \(3\nmid N\) 则每条边有 \(qv\equiv-N\bmod3\)。矩阵分两块，理想均匀情形已有两个顶奇异值 1。只减常数矩阵再求小谱会失败。

固定有限个不整除 \(N\) 的奇素数，乘积记 \(W\)。按两侧模 \(W\) 单位类的归一指示压缩 \(A\)。每类顶点渐近均分，素数用固定模素数定理，粗数按有界个素因子拆开后对最大素因子用同一定理。对每个 \(\ell\mid W\)，把行任意置换并同时置换各自禁止的列。积群在许可格上传递。压缩不增 Schatten 范数，置换平均由凸性也不增。平均矩阵为 \(D(1+o(1))\) 乘各局部矩阵的张量积，局部矩阵是全一减一个匹配后除以 \(\ell-2\)。其奇异值为 1 和 \(\ell-2\) 个 \(1/(\ell-2)\)。故固定 \(j\ge2\) 有
\[
 \operatorname{tr}(AA^*)^j\ge (1-o(1))D^{2j}\prod_{\ell\mid W}\{1+(\ell-2)^{1-2j}\}.
\]
令截止随证明先固定再放大，\(j=2\) 可除尽局部积。除 3 外最大积约 1.0484024，计入 3 可达约 2.0968048，四次根约 1.20334。固定四圈上界若按该积校准，容许自然量的 \(1.15^4\) 倍。只控原始四圈至 \(1.15^4\) 会被若干模类的自然密度击穿。

## 可借的前例

[Hatami §2.3](https://arxiv.org/pdf/0806.0047#page=5) 给偶圈和 Schatten 范数的标准对应。[Helfgott–Radziwiłł](https://arxiv.org/pdf/2103.06853#page=1) 控制删例外后的中心化素数整除图。[OpenAI 的加权膨胀图定理 3.5](https://mathcommunity.github.io/oai-math-revised/papers/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/paper.pdf#page=12) 以理想算子小范数换特定端点的平均高矩，式 (3.7) 限位置返回而标签自由，直接启发常向量测试。其根替换用的是受控模数和整除同余。这里边上保留大素数 \(N-qv\) 的检验，无法原封代用。[Aquila 的 RE](https://hexagonmath.org/pdf/2611.00959v1#page=2) 所需反射双线性平方仍是额外假设。现阶段优先两侧度数加权，局部校准的四圈用作独立算术试题。
