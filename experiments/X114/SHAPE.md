# 模数消掉以后，一组整数只看它们的间距

[B] **推过** 等价变换和随机检验。**灵感** 对真实整数的式 (2) 上界。延续[独立分路的互素化](prior/direction.md)，保留完整素数带。这里把所有模数、余数、截点也消去。

## 一条单边估计

取 \(B\to\infty,\ Y=\lfloor\exp(\log^2 B/\log\log B)\rfloor,\ M=\prod_{\sqrt B<p\le B}p\)。取
\[
 m=4\left\lceil\frac{\log(Y+1)}{4\log B}\right\rceil,\quad
 s=3m/4,\quad u=\lceil2\log(Y+1)/\log B\rceil .
\]
需要的是 \(Y^{1/m}\le B,\ u=O(m),\ u\log(mu)=O(\log B)\)。

从 M 的非平凡因数中取 m 个**两两互素**的整数，允许任意顺序，\(1<n_i\le Y\)。把它们都摆到能同时容纳它们的最疏等距格上，记
\[
 D=\gcd_{i\ge2}|n_i-n_1|,\quad D_2=2^{v_2(D)},\quad
 Z=\max n_i,\qquad E=\sum_{i=1}^m(n_i-n_1).
\]
间距 D 为正偶数。因 m 偶，\(E/D\) 的奇偶与选谁作起点无关。只用这些量组成

\[
 \Xi(B)=\sum_{\mathbf n}
 \left[\left(\frac{D}{Z}\right)^s-\left(\frac{D}{Y+1}\right)^s\right]
 \left[(-1)^{E/D}+\frac{1-(2/D_2)^s}{2^s-1}\right].                 \tag{1}
\]

**推过。** 下列两条等价，允许绝对常数改变。

* 只要求总量的单边上界
\[
                               \Xi(B)\le B^{O(m)} .             \tag{2}
\]
* 对所有偶 \(q\le x\le Y\) 和 \((a,q)=1\)，有
\[
 \left|\sum_{\substack{1<n\mid M,\ n\le x\\n\equiv a\bmod q}}
                      (-1)^{(n-a)/q}\right|\le B^{O(1)}(x/q)^{3/4}.     \tag{3}
\]

(3) 比 [X100 的引理 D](../X100/windows/LIFT.md) 所需范围更宽。该处 \(\log B\ge3\sqrt{\log q\log\log q}\) 且 \(x\le q^{41/20}\)，故 \(x\le Y\)。加回 1 代价至多 1。取 (2) 为工作引理，沿用 X100 的数域筛输入、Dirichlet GRH 和验阶分裂步骤，就得全输入确定性 \(L_N[1/3,O(1)]\)。计算 \(\Xi\) 不在算法内。

## 消去三个参数

记 (3) 中的和为 S。对 \(q=2^jr,\ r\) 奇，取 \(c_q=2^{js}J_s(r)\)，其中 \(J_s(r)=r^s\prod_{p\mid r}(1-p^{-s})\) 为 [Jordan 函数](https://dlmf.nist.gov/27.2)。有 \(c_q\asymp q^s\)。定义正测度下的范数
\[
 \mathcal R^m=\|S\|_m^m=
 \int_1^{Y+1}\frac{s\,dx}{x}
 \sum_{\substack{2\mid q\\2\le q\le x}} c_q x^{-s}
                  \sum_{a\bmod q}^{*}|S(q,a,x)|^m .
\]
它与 (3) 左侧除以 \((x/q)^{3/4}\) 后的上确界只差 \(B^{O(1)}\) 倍。上界直接数类。反向取达到最大值的整数截点 t，在 \([t,t+1)\) 上 S 不变，尺度最多变 2 倍，取 m 次根后吸收区间质量。

因 m 偶，展开 \(S^m\)。只留两两互素的元组时，一个模数恰好在 \(q\mid D\) 时贡献，且只有一个简化类。积分给 \(c_q(Z^{-s}-(Y+1)^{-s})\)。符号为 \((-1)^{E/q}\)。对奇部求和用 \(\sum_{r\mid D/D_2} J_s(r)=(D/D_2)^s\)。二幂达到 \(D_2\) 时取 \((-1)^{E/D}\)，比它低的二幂全取正号。相加正好给 (1)。第二个小正项由这些粗格产生，逐项扔掉它会破坏等价。

## 为何可以抹去共享素因子的所有项

对 \(d\mid M\) 令 \(S_d\) 只收 \(d\mid n\) 的项，并写
\[
 H_h=\left(\sum_{\omega(d)=h,\ d\mid M}|S_d|^2\right)^{1/2},\qquad
 U=x/q .
\]
于是 \(H_0=|S|\)。对 \(1\le h\le u\) 有
\[
 \|H_h\|_m\le(\mathcal R+B^{O(1)}) B^{-h/9}+B^{O(1)}(2u+2)^h .       \tag{4}
\]
只用 \((d,q)=1\)，其他项为零。若 \(d>U\)，一个类内至多一个命中，平方和按 n 数至多 \((U+1)u^h\)。若 \(d\le U\)，除去 d 并用逆卷积禁用它的素因子，有
\[
 S_d(q,a,x)=\sum_{\operatorname{rad}e\mid d,\ de\le x}
          (-1)^{\Omega(e)}\sigma(a,de) S^+(q,a/(de),x/(de)).
\]
\(S^+\) 加回 1，\(\sigma=\pm1\) 来自代表元选择。对 \(de>U\) 每项至多一次命中，每 d 至多 \((u+1)^h\) 项，d 的总数至多 U。以上两项除以 \(U^{3/4}\) 都有统一界，积分取根只多付 \(B^{O(1)}\)。

对 \(de\le U\)，变元 \(y=x/(de)\) 后 \(y\ge q\)，余数置换，范数缩放 \((de)^{-3/4}\)。由 Minkowski 把平方和放到 m 范数外，代价至多
\[
 (\mathcal R+B^{O(1)})
 \left(\sum_{p>\sqrt B}p^{-3/2}(1-p^{-3/4})^{-2}\right)^{h/2}
 \le(\mathcal R+B^{O(1)}) B^{-h/9}.
\]
这给出 (4)。

对每 p，写 \(z_i=1_{p\mid n_i}\)，插入指标
\[
 1_{\sum z_i\le1}=1+\sum_{J\subseteq[m],\ |J|\ge2}
                   (-1)^{|J|-1}(|J|-1)\prod_{i\in J}z_i .
\]
所有 p 取常数项给 \(\mathcal R^m\)。每个其余项中，一个选定素数同时约束至少两行。第 i 行有 \(h_i\) 个约束，先合并该行整数成 \(S_{d_i}\)，再取绝对值。可以放宽不同行间额外的素数互异要求，保留行内互异。逐个消去素数变量，若它出现 j 次便用 Hölder 的 j 范数再放大到 2 范数。故每行只付 \(\sqrt{h_i!}H_{h_i}\)，对地址再用一次 Hölder。对 \(J_*=\sum_i h_i\) 个位置，所有连法、阶乘和容斥系数共至多 \((Cmu)^{O(J_*)}\)。

若 \(\mathcal R>B^K\)，K 充分大，由 (4)，全体非空项除以 \(\mathcal R^m\) 之和的绝对值不超过
\[
 \left(1+\sum_{h=1}^u(Cmu)^{O(h)}
        (2B^{-h/9}+B^{O(1)}(2u+2)^h/\mathcal R)\right)^m-1=o(1).
\]
用到 \(u\log(mu)=O(\log B)\)。所以大偏差一定给 \(\Xi=(1+o(1))\mathcal R^m\)。若 \(\mathcal R\le B^K\)，同一展开给 \(|\Xi|\le B^{O(m)}\)。这就得到了单边等价。

## 真实间距上随机符号的量级

只把 (1) 的每一组再乘 \(\prod_{p\mid n_1\cdots n_m}\epsilon_p\)，各带素数取独立公平符号。期望为零，二阶矩中两组总积必须相同，因为各自平方自由。给定总积至多 \(m^{mu}\) 种分配。平方和估计得到
\[
 \mathbb E|\Xi_\epsilon|^2
 \le 4m^{mu}\sum_{\mathbf n}(D/Z)^{2s}
 \le 4m^{mu}mY^2=B^{O(m)} .
\]
末步固定最大项 Z、其位置和 D，每个其余项有至多 \(Z/D\) 个候选，且 \(2s\ge m-1\)。这保留每个真实整数和每个间距。最重要的特殊点是所有 \(\epsilon_p=1\)，此点需要式 (2) 的算术估计。下一次可以直接研究 \(D_2\) 达到最高层时，间距奇偶和粗格正项之间的关系。
