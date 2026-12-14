# [B] X23 · 总体恢复里已经有了这个秩响应

[检索与对照表](surveys/X23-rank.json) · [素因子量词](surveys/X23-primes.json) · [置换与同一行联读](surveys/X23-trade.json)

## 1. 换掉随机变量的名字

[M53](research-escape.md) 在一行里先标一枚，记比它小的坐标数为 $j$，再用与行独立的非负整数 $L$ 作容斥深度。$j=0$ 的响应为 1，$j\ge1$ 时

$$
 q(j)=\sum_{r=0}^{j}(-1)^r{j\choose r}\Pr(L\ge r)
     =\sum_{m=0}^{j-1}(-1)^m{j-1\choose m}\Pr(L=m).
$$

[Polyanskiy–Suresh–Wu，式 (89) 及其后两行](https://arxiv.org/pdf/1702.05574v3#page=24) 已有这两种表示。取其中的 $f(j)$，外因子 $\epsilon^j$ 属于擦除通道。随机截断改写成生存概率权也出现在 [Orlitsky–Suresh–Wu 的平滑估计](https://arxiv.org/pdf/1511.07428v3#page=14)。回看 `tool:M53-prefix` 的 `new`，应把秩响应、特殊函数和筛上的组合分别记录。

* **二项深度**。$p=c^{-2}$，$L\sim\mathrm{Bin}(M,1-p)$。由 [DLMF 18.20.7](https://dlmf.nist.gov/18.20#E7) 的终止级数，两上参数可交换，$q(j)=p^M M_M(j-1;1,p)=p^M M_{j-1}(M;1,p)$。代入 [18.23.4](https://dlmf.nist.gov/18.23#E4)，得到 M53 的 $p^M(1-z/p)^M/(1-z)^{M+1}$。
* **泊松深度**。$L\sim\mathrm{Poi}(\lambda)$。[同一论文第 25 页](https://arxiv.org/pdf/1702.05574v3#page=25) 给出 $q(j)=e^{-\lambda}L_{j-1}(\lambda)$ 和 $|q(j)|\le e^{-\lambda/2}$。这里 $L_n$ 为 Laguerre 多项式。所有正秩共用一个上界。

## 2. 从完整的泊松响应退回有限标记

[推过] 沿用 M53 式 (6) 的对象和假设。对固定 $a>0,\ 0<\beta<1/8$ 及任意固定前缀 $k_0$，取整数 $U$，每个 $U$ 先对 $N$ 取极限。只需首枚再加至多 $\lceil4\log U\rceil$ 枚较小标记，即得

$$
 \sum_{k>k_0}V_k(U)\gg_{a,\beta,k_0}\frac{U^\beta}{(\log U)^2}.
$$

写 $X=\log U,\ M=\lceil4X\rceil,\ K=M+2,\ h=2K,\ \lambda=2\beta X$。对同一个 $J_K=(1/(2h),1/h]$ 和绝对门槛 $1/U$，用 $\Pr(L=m)$ 混合深度 $0\le m\le M$，舍去其余权，保留原归一化。所有实际使用的标记幂次和都小于 $1/2$。第 $r$ 阶费用只付 $\Pr(r\le L\le M)\le\lambda^r/r!$。代入 M53 式 (6) 下方的误差估计，得到

$$
 |\Phi|\ll_{a,\xi}U^{-1+\xi}\exp(2\sqrt{(1+\xi)\lambda X})=o(1/K).
$$

这里取足够小的固定 $\xi>0$ 使 $-1+\xi+2\sqrt{2\beta(1+\xi)}<0$，$h^2/U$ 仍被吸收。

**只在估计每一行的响应时补全泊松尾。** 每个被读坐标的深度乘数绝对值至多 $2^k$。由 M53 的整数层表，$V_2(U)=O_a(1+X)$，$k\ge3$ 时 $V_k(U)\le4X^{k-1}/(k-1)!$。第一层没有落在 $J_K$ 的坐标。因此补全对整张表的影响至多

$$
 \Pr(L>M)\sum_{k\ge2} k\,2^k V_k(U)
 \ll_a (e/16)^{4X}(1+X)U^2=o(1/K),
$$

因为 $\lambda/M<1/16$。估计只用逐行有限组合，未对超过 $M$ 的标记要求筛界。

完整响应中，$j=0$ 仍给 M53 式 (3) 的 $-d_K$，$d_K\gg_a1/K$。每行至多有 $2h$ 枚坐标落在 $J_K$，每枚正秩响应至多 $U^{-\beta}$。于是 $2h U^{-\beta}\sum_{k\ge2}V_k(U)\gg_a1/K$。任何固定前缀的质量上界是 $X$ 的多项式，删掉后得到所列不等式。指数下界仍为 $1/8$，原来取的附加深度为 $\lceil X^3\rceil$。

## 3. 两条复用边界

[推过] [Kuperberg–Lovett–Peled，第 3 页](https://www.ias.edu/sites/default/files/math/csdm/11-12/slovett_probabilistic_existence_of_rigid_combinational_objects.pdf#page=3) 给出置换的低阶均匀性。四个位置固定两个像后，每种奇偶恰有一种补全。这处理了 M53 的两位置投影。[算术部分](../../experiments/M53/RESULTS.md) 还需要低除数与商的最小因子合起来只看两处，再逐一验证反射整数。单读零比特、联读一比特与 [Shamir 的门限性质](https://courses.csail.mit.edu/6.857/2011/files/secret-shamir.pdf) 对应。

[Bharadwaj–Rodgers 引理 8](https://arxiv.org/pdf/2402.11884#page=6) 覆盖固定阶、正坐标和低于分布水平的紧支撑连续测试。[OpenAI 的前驱问题](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026) 随机选素数 $p$ 后观察 $p-1$。M53 的变差比较还要在同一份重排上保持全部整数门槛、标记和筛约束，并区分逐 $N$ 的反射与固定移位。几种量词已分开进入图谱。

**重放**用 `python3 x/kg/test_prior.py` 检查有限秩恒等式、有理费用与跨领域查询。用 `python3 x/kg prior il:f2cab7` 取下一次优化的出发点。
