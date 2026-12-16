# 只允许改动少量字，失败会在各层留下多大的量

[B] **推过** 两个命中判据和一般布尔表上的边界。**灵感** 分解验证器在给定中心上的界。直接读算法是否交出正确答案。

取 [X100 的 C1](../X100/FACTOR.md)。对一个固定输入和底数，把 \(b=\Theta(V)\) 个随机位分成 \(n=\lceil b/l\rceil\) 个字，\(l=\lceil\log_2 b\rceil\)，每字 \(q=2^l\) 种状态，末尾补不读的位。令 f 为验阶通过的指示函数，\(\mu=\mathbb E f=1-o(1)\)。写
\[
 L=\log N,\quad H=L^{1/3}(\log L)^{2/3},\quad V=L^{2/3}(\log L)^{1/3},
       \qquad \sqrt n\log b=\Theta(H).
\]
将字串看作 \(\mathbb F_q^n\)，用归一化加法 Fourier 展开，\(|u|\) 是非零字数。取一组中心组成的线性码 C，也允许 \(C=\{0\}\)。记
\[
 a_j=\sum_{\substack{u\in C^\perp\\ |u|=j}}\widehat f(u),\qquad
                         A(z)=\sum_{j=0}^n a_jz^j .
\]
用非平凡加法特征和域内点积约定对偶码。平移所有中心 h 后，各项再乘相应特征在 h 的值。平均 h，则
\(\mathbb E_h\sum_j|a_j(h)|^2=\sum_{u\in C^\perp}|\widehat f(u)|^2\le\mu\)。
以下假定的是公开中心上的量。

## 一个必要的失败信号

取码字均匀，每个字以概率 \(1-z\) 换成独立均匀字，\(0\le z\le1\)。则 A 就是通过概率。若离任一码字少于 k 个字处都不通过，则
\[
                  (1-z)^k\mid A(z),\qquad A(0)=\mu .             \tag{1}
\]
因为少于 k 次更新时通过概率为零。整除等价于对次数低于 k 的所有多项式 p 有 \(\sum_j a_jp(j)=0\)。

**路线一。** 中心只有零。若 \(\sum|a_j|^2=O(1)\)，则只需尝试至多 \(O(\sqrt n)\) 个字非零的输入。由 [Krasikov 定理 3，式 (13)](https://arxiv.org/pdf/math/0204317#page=5)，(1) 强迫
\[
               \sum |a_j|^2\ge
                \mu^2\frac{(n-k)!(n+k)!}{n!^2}
                \ge \mu^2\exp(2k^2/(2n+1)).                   \tag{2}
\]
取 \(k=C_1\sqrt n\)，常数足够大即冲突。和 [X112](../X112/HAHN.md) 处理反射数一样，此处控制的是离散多项式在端点的代价。只在一个方向取各层系数之和，普通 Fourier 绝对质量可以大得多。

**路线二。** 先用 [Reed–Solomon 多项式取值码](https://mosullivan.sdsu.edu/Teaching/Coding04/RScodes.pdf#page=4)。中心为域上次数小于 \(d=\lceil\sqrt n\rceil\) 的多项式在 n 个固定互异点的值向量。任意 d 字均匀独立，故 \(a_1=\cdots=a_d=0\)。这次允许更大的量
\[
                         \sum_{j>d}|a_j|\le \exp(O(n^{1/4})).     \tag{3}
\]
仍然只需在每个中心改 \(O(\sqrt n)\) 个字。

令 \(T_r\) 为 Chebyshev 多项式，取
\[
 p(j)=T_{k-1}\!\left(\frac{n+d-2j}{n-d}\right)
        \bigg/T_{k-1}\!\left(\frac{n+d}{n-d}\right).
\]
则 \(p(0)=1\)，在 \(d\le j\le n\) 上模至多
\(2\exp(-2(k-1)\sqrt{d/n})\)，由
\(\operatorname{arcosh}((1+t^2)/(1-t^2))=2\operatorname{artanh}t\)。
若全部失败，(1) 给
\[
                   \sum_{j>d}|a_j|\ge(\mu/2)e^{2(k-1)\sqrt{d/n}} .
\]
再取 \(k=C_1\sqrt n\) 即得结论。两路的枚举成本至多 \(q^d(nq)^{O(k)}=e^{O(H)}\)。半径常数未知可逐层外扩，逐候选运行原有的验阶与分裂。以上任一路的工作假设成立，沿用 Dirichlet GRH 和 C1，均给全输入确定性 \(L_N[1/3,O(1)]\)。

## (2) 在真正的布尔表上也能接近

**推过。** 不加算术结构时，仅凭成功率趋于 1 不能显著增强 (2)。对 \(k=\Theta(\sqrt n)\)，\(q\ge n\)，可以用确定性布尔判据让所有小于 k 个非零字的输入失败，均匀成功率趋于 1，平方和至多为 (2) 的 \(1+o(1)\) 倍。

记 \(c=(n-k)!(n+k)!/n!^2=O(1)\)。按非零字数 i 取成功比例
\[
 h_i=c\frac{\binom i k}{\binom{i+k}k},\qquad 0\le i\le n .
\]
它递增到 1。先允许实值，用
\[
 P(z)=\sum_{i=0}^n\binom ni h_i(1-z)^i z^{n-i}
 =(1-z)^k\sum_{j=0}^{n-k}
 \frac{\binom{j+k-1}{k-1}\binom{n-j}k}{\binom n k}\,z^j .
\]
等式由二项卷积得到。将右侧和中的系数按 j 延成次数 \(2k-1\) 的多项式 t。它在 \(1-k,\ldots,-1\) 和 \(n-k+1,\ldots,n\) 上为零。故 P 的系数在 \(j=1,\ldots,n\) 上是同一个次数小于 k 的多项式 \(p(j)=\sum_{a=0}^k(-1)^a\binom ka t(j-a)\)，而 \(p(0)=1-c\)，实际常数项为 1。因 \((1-z)^k\mid P\)，有 \(\sum_j [z^j]P\cdot p(j)=0\)，故 P 的系数平方和恰为 c。

换成真实 q 元字后，均匀更新还可能给零。此时生成式为 \(P(1/q+(1-1/q)z)\)，常数项 \(1+O(1/q)\)。系数变换矩阵非负，列和为 1，行和至多 \(1/(1-1/q)\)，因此平方和至多 \(c/(1-1/q)\)。最后在 i 层按字典序取前 \(\lfloor h_i\binom ni(q-1)^i\rfloor\) 个词通过。层内秩可用二项式多项式时间计算。取整使整个生成式系数绝对和的改变量至多
\(\sum_{i\ge k}(2/q)^i\)，因为每个具体词的非零字给 \((1-z)/q\)，零字给 \(1/q+(1-1/q)z\)。到此上下界相合。真实分解验证器是否能形成这种分层，留给 (2)、(3) 的算术研究。
