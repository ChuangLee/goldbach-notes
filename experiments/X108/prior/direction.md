# [B] X108 · 估计标记的均值，绕开逐串识别

沿用 X100 的 $L,H,V$ 及 C1–C4。**押均值或直接命中。** [OpenAI 的概率估计](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Exact-Derandomization-of-Logarithmic-Space-L-equals-RL-equals-BPL-September-23-2026/build/sections/introduction.tex#L40-L60)允许误差 $e^{-O(H)}$，相应时间因子也只有 $e^{O(H)}$。关键限制是新鲜随机位。[编译器](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Exact-Derandomization-of-Logarithmic-Space-L-equals-RL-equals-BPL-September-23-2026/build/sections/compiler.tex#L96-L109)只缓存当前格。[Cheng–Wu，推论 6](https://arxiv.org/pdf/2609.23603#page=56)允许双向逐格移动，若每格访问至多 $p$ 次，时间上界含 $2^{O(p(S+\log(n+T)))}$，其中 $S,T,n$ 为工作空间、时间、输入长度。

## 真盒上的障碍 · 推过

[得分中的质量项](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-conditional-score.md#L7-L37)为 $64(C-1)^2$，$C=\sum_a w_{\rm eq}(a)I_1(a)I_2(a)$。均匀盒上其均值 $o(1)$，所以几乎每串都有成功标记。由[权重总量](https://github.com/gldanoob/int-fac/blob/2b406e74ae68e4df1e401a34724b6bb50148b336/research/cogentic-universal-score-sampler.md#L31-L35)至少一个固定标记在两场同时成功的概率 $\delta\ge e^{-O(H)}$。同样的下界适用于该标记在第一场单独成功的概率。

按 C1 四个二进制坐标顺序放随机带。固定另三坐标及额外私币，切开第一坐标的高低两半，奇数位时再固定一位。令 $M=2^t,t=\Theta(V)$。候选值为

$$
n=C'+D(Mx+y),\qquad x,y\in[0,M),\qquad D\ne0.
$$

跨切口时传递配置，通信记录把输入分成至多 $\exp(O(p(S+\log(n_{\rm in}+T))+H))$ 个矩形。这里 $n_{\rm in}$ 指机器输入长度，附加的 $O(H)$ 位允许程序自己输出一个标记。若主项为 $o(V)$，可选缓慢趋零的 $\eta$，使任一边短于 $M^{1-\eta}$ 的矩形总质量为 $o(\delta)$。

对剩下的 $X\times Y$，取 $\alpha\to0$ 满足 $\eta+H/t=o(\alpha)$，固定 $0<\beta<1/4$。令 $Z$ 计数带外素数 $M^\alpha\le r\le M^\beta,\ r\nmid D$ 中整除 $n$ 的个数，$\lambda=\sum_r1/r\sim\log(\beta/\alpha)\to\infty$。对 $d=r$ 或不同素数之积 $rr'$，用加法字符展开整除判据。非零频率约分为分母 $f\mid d$ 后，$DM,D$ 在模 $f$ 下都置换既约频率。[加法大筛](https://www.renyi.hu/~gharcos/large_sieve.pdf#page=1)给出

$$
\sum_{f\le M^{2\beta}}\sum_{a\bmod f}^{*}
  |\mathbb E_{x\in X} e^{2\pi i ax/f}|^2
  \ll (M+M^{4\beta})/|X|\ll M^\eta .
$$

另一边同理。对每个分母累计 $1/d$ 至多 $(1+\lambda)M^{-\alpha}$，故两边用 Cauchy 得 $\sum_d|\Pr(d\mid n)-1/d|\ll(1+\lambda)M^{\eta-\alpha}$。于是 $\operatorname{Var}Z\le\lambda+o(1)$，全带成功率至多 $\Pr(Z=0)=o(1)$。这个界对固定的另三坐标和输出标记一致。

所以自己挑一个标记的成功率也是 $o(1)$。若只识别固定密度 $\delta$ 的那项，接受的大矩形中真阳性占比 $o(1)$，均匀误差至少 $(1-o(1))\delta$。这里针对原带上的固定切口。随机访问、只保均值、换输出分布均留在范围外。

## 两条可替换的正向接口 · 条件推过

* **持久随机带。** 单个 $F_j$ 用 $O(H)$ 工作位反复读盒串，逐素数算余数。非零 $n$ 的 $\log|n|-\sum_{r\mid n,\ r\text{ 合格}}\log r$ 是 0 或至少 $\log2$，取常数精度的对数值，单个素数的误差压到 $O(1/V)$ 即可。补长至 $n_{\rm in}=e^{O(H)}$ 后，均值与给定门槛相差至少 $\epsilon=e^{-CH}$ 的承诺判定属于 [BP*L](https://eccc.weizmann.ac.il/report/2023/211/download/#page=14)，抽样次数为输入长度的多项式。若此类判定可在确定性多项式时间完成，扫描门槛得每个前缀的均值误差 $O(\epsilon)$。C3 逐层精确保留近似列，累计真误差 $O(b\epsilon)$ 乘得分总变差后仍为 $o(1)$，总位时间 $e^{O(H)}$。
* **更窄的工作引理。** 只猜存在统一 $2^{O(d)}$ 时间函数 $f_d$，对每个充分大 $d$，与规模 $2^{\gamma d}$ 的多数门套线性阈值门的符号相关至多 $2^{-\gamma d}$，允许其至多 $d^2$ 个输入各先换成任意依赖至多 $\gamma d$ 位的布尔函数。取小常数 $\gamma>0$。单个 $F_j$ 确为两层门，仿射同余先逐位权取余，再将互斥的整倍数等式各写成两阈值之差，绝对值对数按区间近似，所有非负缺口合并，零值与失败同余另罚。整数取整、重复后的规模仍为 $e^{O(H)}$。按 [NW 设计](https://www.cs.columbia.edu/~rocco/Teaching/S24/Scribe/2024-04-09-scribe-notes.pdf#page=5)在 $O_\gamma(d)$ 位中贪心取 $b$ 个大小 $d$、两两交至多 $\gamma d$ 的子集。令 $d$ 为 $H$ 的足够大常数倍，逐位混合给每项误差 $O(b2^{-\gamma d})$。枚举种子直接做 TryPair 即得 $e^{O(H)}$。随机真值表满足相关条件的并集界，统一构造仍是猜想。
