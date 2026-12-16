# [B] X106 · 同一档素数只偏向同一个符号

[推过] 条件推论及反例。已见 X102 的 TRACE_REVIEW、LIFTS、DILATE。建议只试一件事。对给定向量作一次随机乘法求和，把一档素数的符号概率都往正方向推一点，看这个和在通常样本上会不会放大。普通无偏实验对所有向量几乎都会通过。

## 观测及条件

沿用 DILATE 的 $I=[1/3,2/3]$、$L=\log N$、$F_\alpha$ 与素数档 $\mathcal P_P=(P,4P/3]\cap\mathbb P$，档中去掉 N 的素因子。用区间外为零的 $F_\alpha$，暂不扣群均值。对每个固定紧内坐标及充分小的固定 $\delta>0$，取 $N^\delta\le P\le N^{.35}$。在各素数上独立取 $\sigma_q=\pm1$，均值为
$$
 \mu_q=1_{q\in\mathcal P_P}L^2(\log q)/\sqrt P .
$$
在单个整数和中同一素数总用同一符号。令
$$
 Z=\sum_{\substack{n\in NI,\ (n,N)=1\\ n\ {\rm squarefree},\ P^-(n)>N^\delta}}
            F_\alpha(N-n)\prod_{q\mid n}\sigma_q .
$$
[灵感] 所问条件是逐偶数 $\sup_P\Pr(|Z|>\sqrt N L)=o(1)$，不索取概率的衰减率。单个素数的偏置趋零，但 $\sum_q\mu_q^2\asymp_\delta L^5$。因此不能从无偏模型沿全体素数连续传递。

## 为什么读到给定方向

Z 的次数至多 $1/\delta$。由 [Mossel–O’Donnell–Oleszkiewicz，命题 3.11、3.12 与定理 3.14](https://annals.math.princeton.edu/wp-content/uploads/annals-v171-n1-p05-p.pdf) 的乘积超收缩，$\|Z\|_4\ll_\delta\|Z\|_2$，每个原子的概率最终都大于 $1/4$。对 $Z^2$ 用 Paley–Zygmund，观测条件即给 $\mathbb EZ^2\ll_\delta NL^2$。

写 $B=N/P$。对 $B/4\le b\le 2B/3$ 中与 N 互素、平方自由且 $P^-(b)>N^\delta$ 的 b，取正交标号 $\prod_{q\mid b}(\sigma_q-\mu_q)/\sqrt{1-\mu_q^2}$。只有 $n=b p$ 能贡献。确实 $n/b$ 必须完全由档内素数组成，又在 $[P/2,8P/3]$ 内。故该系数恰为
$$
 \prod_{q\mid b}\sqrt{1-\mu_q^2}\ \frac{L^2}{\sqrt P}\ M_b,\qquad
 M_b=\sum_{\substack{p\in\mathcal P_P\\p\nmid b}}\log p\,F_\alpha(N-bp).
$$
乘积一致趋一。由正交性，$\sum_b |M_b|^2\ll NP/L^2$。因此 DILATE §4 的每档线性测试费用至多 $O(L^{-1}\sqrt{B/L}\sqrt{NP/L^2})=O(N/L^{5/2})$。总共 $O(L)$ 档，足够得到 $o(N/L)$。固定形状的稀疏性、斜率光滑因子冻结和重复素因子删除均沿用该节。在项目 GRH 下，可直接接该节的高层结论，无需全群异常集假设。Z 还看见删除多枚档内素数的项，条件可能更强。

## 为什么换成随机方向就看不见了

[证过] 把均值改为 $\eta_q\mu_q$，其中 $\eta_q$ 是另取的独立公平符号。对两层随机性一起取平均，所有 $\sigma_q$ 又独立公平，所以 $\mathbb E Z^2=\sum_n|F_\alpha(N-n)|^2\ll_\delta NL$。这里仅用 $|F_\alpha|\ll L$ 及粗数个数 $O_\delta(N/L)$。因而打乱方向的对照自动通过，对绝大多数固定方向也一样。

取合成向量 $F(y)=1_{y\in NI}\operatorname{sgn}(y-N/2)$。它的群均值严格为零。在 $[B/3,3B/8)$ 内取与 N 互素的素数 b，有 $\gg B/L$ 个。对所有档内 p 都有 $N/3<bp<N/2$，故 $M_b\asymp P$，真行能量至少为 $cNP/L$。同向观测必失败，打乱方向仍自动通过。这个反例只检验观测，合成向量不满足真实因子形状条件。

**去留。** 同一批整数上能分开两种实验。定向偏置把一个给定素数方向的能量转化成发生概率有固定下界的大值。下一步只值得查有偏随机乘法和在确定的 $F_\alpha(N-n)$ 权下能否保持通常规模。若新工具只给无偏符号正交、随机方向平均或任意权估计，上述反例已排除此路。新算术输入仍是同向观测条件。外部前例与未命中见 [前例记录](../../x/kg/surveys/X106-shift.json)。
