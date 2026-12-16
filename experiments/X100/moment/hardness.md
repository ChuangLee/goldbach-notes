# X100 · 电路下界到确定性分解

[B] 独立查新及正向比较。状态为条件推过。假设只涉及一个可用指数时间计算的布尔函数的最坏情形电路大小。可直接走 Google 随机分解稿，也可从本轮固定整数标记的判据走。前一条不使用 GRH。

## 1　已知变换与所需强度

令 $L=\log N,\ z=\log L,\ H=L^{1/3}z^{2/3}$，$E=\bigcup_{c>0}\mathrm{DTIME}(2^{cn})$。令 $\mathcal C(g_n)$ 表示计算 $g$ 在长度 $n$ 上的非一致布尔电路的最少门数。以下每个硬度假设均要求对每个充分大的长度成立。只在无穷多长度上成立的下界不能直接替代。

[Impagliazzo–Wigderson 1997](https://www.math.ias.edu/~avi/PUBLICATIONS/MYPAPERS/IW97/proc.pdf) 给出指数硬度下的去随机化。这里取 [Shaltiel–Umans，Simple Extractors for All Min-Entropies and a New Pseudorandom Generator，§5.4 Definition 5.9、Corollary 5.10](https://users.cms.caltech.edu/~umans/papers/SU01-final.pdf#page=25) 的单侧命中集，便于调节硬度。把该文的 $\log n$ 改记为 $n$。若 $g\in E,\ \mathcal C(g_n)\ge S(n)$，则可在 $2^{O(n)}$ 时间构造和枚举一个输出 $m=S(n)^{\Omega(1)}$ 位、种子长度 $O(n)$ 的命中集。每个 $m$ 门、在 $m$ 个均匀位上接受概率至少 $1/m$ 的电路均接受某个输出。可额外给电路无用的输入位。原证明用的是全部候选生成器的并，不能把任意一个候选当成已知合格的生成器。真值表可用 $g$ 的统一算法直接算出。

因此对均匀随机位上的高密度验证电路，只要电路规模与位数都至多 $\exp(cH)$，固定足够大的 $C$ 后令 $S(n)\ge \exp(CH)$ 即可。位时间和由时间得到的空间上界为 $\exp(O(n+H))$。

| 独立的电路假设 | 可取的硬函数输入长度 | 完全确定性分解的位时间 |
|---|---|---|
| $\mathcal C(g_n)\ge 2^{\Omega(n)}$ | $O(H)$ | $\exp(O(H))=L_N[1/3,O(1)]$ |
| $\mathcal C(g_n)\ge 2^{\Omega(n^{2/3}(\log n)^{2/3})}$ | $O(\sqrt L)$ | $\exp(O(\sqrt L))$ |
| $\mathcal C(g_n)\ge 2^{\Omega(n^{2/3})}$ | $O(\sqrt L\log L)$ | $\exp(O(\sqrt L\log L))$ |
| $\mathcal C(g_n)\ge 2^{\Omega(n^\alpha)}$, $1/2<\alpha\le1$ | $O(H^{1/\alpha})$ | $\exp(O(H^{1/\alpha}))$ |

第二行的幂次来自 $(\sqrt L\log\sqrt L)^{2/3}\asymp H$。这一行优于惯用的 $L_N[1/2,O(1)]$。第三行只达到相同的主幂，仍多一个对数因子。第一行已经是经典 IW 假设的直接应用。本文不将命中集或一般去随机化归为本轮新定理。

## 2　直接接随机分解稿

[Google Research / Cogentic 的说明，L3–24](https://github.com/google-research/google-research/blob/master/cogentic_research_papers/integer_factorization/README.md#L3-L24) 陈述固定多带机、每一输入的 Las Vegas 期望时间 $L_N[1/3,105]$、顺序公平币及可直接验证的完整素因子表。这里引用这一算法结论。取整数时钟 $T$，使 $\log T\sim107H$，或使用更大的简单可计算包络。对每个充分大的 $N$，Markov 不等式给出 $\Pr[\mathrm{time}>T]=o(1)$。到时即停，只接受已确认完整分解的输出。定时运行只需 $O(T)$ 位公平币。验证候选表时先检查总长度和指数上界，随后做素性及乘积核对。任何不合格候选都拒绝。给定 $N$ 的这个接受判据可将逐步配置摊开成 $T^{O(1)}=\exp(O(H))$ 门的布尔电路。电路只在证明命中性质时使用，运行时顺序执行原机即可。

对每个种子，取所需的输出前缀，重跑定时机并验证。总数与单次代价相乘仍在上表内。若全部候选都失败则试除兜底，在所列条件下只涉有限小输入。原稿常数 105 只用于设置时钟，去随机化后的常数没有固定为 105。这一路无需 Cogentic 两场秩分析的后续版本，也无需 OpenAI 的收缩定理。

## 3　只接整数标记的判据

沿 [C1](../FACTOR.md) 及 [整数标记核查](projection.md)，对每个当前合数和目标底数 $\ell$ 先固定全部公共数据。在 $O(V)$ 个均匀盒输入位上，$P<1$ 的概率 $1-o(1)$，由非负性及均值界得到。验证电路只判断定时后的 TryPair 是否给出正偶数 $E_\ell$，并直接检验 $\ell^{E_\ell}=1\bmod N$。它在盒上接受的比例至少同样大，规模为 $\exp(O(H))$。命中之后仍在同一个 $\ell$ 上做平方链和 gcd。枚举 $\exp(O(H))$ 个底数和处理递归子输入都在总界内。这一路使用原固定版的 Dirichlet GRH 和矩界。命中集无需知道得分的实数系数。它直接检查最终输出，允许反复读取同一串随机位。

两个入口都只需假设存在 $g$。若不希望硬编码未知的 $g$ 和时间常数，可按常规交错模拟所有确定性候选程序，在总时钟逐次翻倍时给第 $j$ 个程序至少常数倍 $2^{-j}$ 份额。只采信经过独立核验的完整分解。含所需 $g$ 的固定程序有与 $N$ 无关的编号，模拟多项式损失不改变这里的阶。并列试除使任何条件失效时仍能结束。该统一化本身不给出无假设的速度结论。

## 4　前例边界

[Gldanoob 的统一取样 L29–45](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-universal-score-sampler.md#L29-L45) 利用输入本身提供随机性，得到少量例外的结论。本文的命中集从硬函数得到，覆盖每个固定输入及其内部判据。[Brox 的建议串路线](https://github.com/JoseBrox/Factoring_after_Google/blob/c474b1f517fb27b55313952d2c9ea1d7e5e123ae/docs/linear_advice_half_scale.md#L44-L82) 对每个输入长度另有建议。这里的算法统一。电路下界本身属于额外猜想，本文没有从 ETH 的真伪或标准 GRH 导出它。
