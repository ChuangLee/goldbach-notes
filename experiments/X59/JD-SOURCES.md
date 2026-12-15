# X57、X59 独立分路　读过的前例、位置和适用条件

2026-12-16 [B]。按直接读到的范围记录。从其他分路合并时 access 为 secondary。检索题录另见 jd-search.json，未在此列出的只看检索片段。

## JD

[原项目目录](https://github.com/openai/math/tree/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026)，[原 README](https://raw.githubusercontent.com/openai/math/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/README.md)，[本次实际阅读的 84 页 PDF](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf)。通过[索引 Open PDF](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/) 打开镜像读正文。先试 [GitHub 固定版本文件](https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf) 及 main 分支，工具没有取到 PDF。未作镜像与仓库的逐字节比较。本地 notes/11-missing-definition.md 第 158、217–219 行只取来源和固定 $+1$ 的量词。索引页的自动注记没有作为证明。

1. [第 3–5 页 §1.2](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=3)　读相位网格、辅助系数、剖面、平方、位移与特征。核心约定为先固定 $B$ 再令 $x$ 趋于无穷，端点差为 $j$。第 12–13 页短区间、参数固定性由检索定位。本文的步长 $N$ 及素数区间随 $N$ 变化，不能直接取其最终定理。
2. [第 14–18 页 §§3、3.1](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=14)　读 $T,P_0,\mathcal P,R,\ell$ 定义，(3.1)、局部估计的输入及排除低素数的损失。另定位第 23、33、54、60 页 $P_0$ 的显式用法。早期不交区间方案 TRANSFER 另须审移动 $P_0$ 的全部内部常数。最终 MARTINGALE 和 TWIST 保留原式 $B^{1000}$。其余正则定义和第 6 节的技术估计按原命题使用，未逐行重证。
3. [第 26–35 页 §4](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=26)　读式 (4.1)–(4.5)、引理 4.1–4.3 和加法乘积集中度、§4.4 一次矩去正则的盒估计和余集条件概率、二次矩末端、引理 4.4 和命题 4.5 及对角处理。MARTINGALE 的条件均值在原 §4.4 的无条件局部概率以外。TRANSFER 将 (4.3) 的固定极限轮廓替换为多尺度平均。
4. [第 36–41 页 §5](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=36)　读 §5.1 的双射、引理 5.1、(5.4)、(5.7)–(5.11)、引理 5.2 及命题 5.3 的额外根碰撞、第二位、Bernstein 估计。TRANSFER §§5–6 对 $p\nmid N$ 给出精确模平方同构。$p\mid N$ 的候选 $c$ 由额外一条求和估计删除。
5. [第 50–54 页 §7](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=50)　读式 (7.1)–(7.4)、命题 7.1、引理 7.2–7.3、共用因子与两独占部分拆、Schur 控制和第 54 页 (7.2) 的结尾。TWIST 使用 (7.1) 的有相位版。独占乘积的消相位证明另做，不要求原文对复指数的 Selberg–Delange 拓展。
6. [第 56–62 页 §8.1–8.3](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=56)　读引理 8.1、式 (8.1)–(8.4)、(8.6) 附近、保留 $q\le B^{.4}$ 的分母、(8.8)–(8.11) 的细格 Parseval、合并和分母求和。另核后续第 63–65 页余类投影及粗格逼近的进入位置。TWIST 的有相位表达式直接在 (8.11) 后趋零，不依赖后续 (8.12)–(8.19) 形成的非零比较核。
7. [第 67–71 页 §9](https://mathcommunity.github.io/oai-math-revised/papers/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf#page=67)　核命题 9.1 及引理 9.2–9.4 的包络、条件度、平方和、抽列、条件单点比较和有界差分。传递的是割范数，不是对实际标签的独立假设。TWIST 的实、虚两部分都以原正对称包络控制。JD §10–11 没有用作相位衰减的证明。

## 其他直接使用和适用域

* [Tao 254A Notes 8](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)　读命题 24 及前后说明。命题 24 在 $\xi=0$，对 $d\le(\log x)^2$ 全部加法特征作有限 Fourier 反演，误差预留任意对数幂，即给 TWIST (5) 的 Siegel–Walfisz 范围。素数幂代价可用 $O(\sqrt x\log^2 x)$。
* [Klurman–Mangerel–Teräväinen, Multiplicative functions in short arithmetic progressions](https://arxiv.org/pdf/1909.12280#page=4)　读摘要、定理 1.3–1.5 中的典型模、例外集及 GRH 附款，另读第 9 页末至第 10 页 §3.4、§3.5 起首。典型模限制消除小素因子分组障碍。没有从中引出所有模的极短方差。
* [OpenAI #007 的实际 PDF](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=3)　读摘要、第 3–4 页定理 1.1、1.2 和仿射参数的统一性说明。$a_i,b_i$ 固定，$a_i>0$，给 $\lambda$ 节省和定性的修正 Elliott。本文 $N\pm n$ 拥有随 $N$ 变化的常数项，反射又有负斜率。未从该稿的内部方法排除其他迁移。
* [Pouly, An inverse theorem for affine correlations of multiplicative functions](https://hexagonmath.org/pdf/2612.02133v1#page=1)　读摘要、定理 1.1 和 1.4 的设置、§1 第 4 页关于固定仿射式和外部余因子检验的比较、参考文献第 51–52 页 [18]–[34]。含 GRH 且不提供形成本身的统一性。[Vojdanovski](https://hexagonmath.org/pdf/2612.02033v2#page=1) 读第 1–2 页定理 1、2，固定正斜率。[Pouly 相邻余因子符号](https://hexagonmath.org/pdf/2611.01204v1#page=1) 读摘要、第 2 页定理 1.1 及固定类附款。上述编号为 Hexagon，直接按 [arXiv 同号](https://arxiv.org/abs/2612.02133) 会命中量子码论文，已排除。由 [34] 转到 [Zhu–Luo](https://zenodo.org/records/25153564) 未取到正文。
* [Teräväinen 二点对数相关](https://arxiv.org/abs/1710.01195) 与 [Tao–Teräväinen 定量相关](https://arxiv.org/abs/2512.01739) 仅核摘要。保留固定差量词、普通密度与对数平均的区别。
* 收到主分路材料后读 ITERATE.md 和 TERMINAL.md 的公式 (4)–(10)、(T1)–(T8)，仅在此后加入共轭相位的 GRH 末端意见。主分路长进程证明和 GRH 来源需随其正文另审。未把预印本或形式化工程当作已核验的 GRH 证明。

## 未覆盖

检索 jd-search.json 中的 jointdirect、stepN、omegasum、oaiordinary、swref、omegaRecent 各列。未穷尽法文、日文论文和不同技术记号的多重移位逆定理。尤其还须看 2026 年末 Hexagon、Zenodo 中是否有对**随尺度变大的移位**给全量一致性的版本。此处只报告已读到的结论与前提。


## 补记　移动反射的直接前例

* [Brice Pouly, Reflected Liouville correlations and joint smoothness laws](https://hexagonmath.org/pdf/2611.01210v1#page=1)，读摘要、§1 第 2–5 页的定理 1.1、1.2 和比较。另读[第 8 页命题 2.2 与 (2.11)](https://hexagonmath.org/pdf/2611.01210v1#page=8)、第 15 页备注 4.4 处的检索定位、[第 54 页推论 8.7](https://hexagonmath.org/pdf/2611.01210v1#page=54)和 §9 条件回顾。对全部正整数总和、任意区间及两端的四种 Liouville 符号，在 (2.11) 三类源的前提下给光滑阈值 $s,t\in[0,1/4]$ 的联合乘积律及绝对 $o(N)$。其标记包含正则染色、互素和受限来源观察，命题 2.2 标为候选，未审 §§6–7 的候选证明。此条与主分路的有符号联合分布直接相邻，须保留其阈值、相位和输入的原范围。
* [A formal proof of the Corrádi–Kátai conjecture under the generalized Riemann hypothesis，v2](https://hexagonmath.org/pdf/2612.01196v2#page=1)，读摘要、前两页的定理声明、输入与后续稿比较。另由 [v1 第 23 页](https://hexagonmath.org/pdf/2612.01196v1#page=23) 的搜索摘录核对 Karalis–Cleveland 与 Lin 题录。正文说明 GRH 来自工程内的 Lean 声明，未本地构建该工程。
* [Aquila 2612.00985v1](https://hexagonmath.org/pdf/2612.00985v1#page=1)，第 2 页比较了 Lin、Karalis–Cleveland 诸稿给单端素数情形的 $\mu,\lambda$ 幅度和前提。它的定理 A 是给定 $N$ 的真正反射。§2 的反射平方另交 X60。
