# [B] M55 · 哪些操作已有前例

2026-12-14。逐条对照 [M51](../M51/RESULTS.md) 和 [M55](RESULTS.md) 的输入、允许共用的变量与输出。本轮把已有最小加数表当作测试集，把已有的端点覆盖当作小素数程序的一维基准。

## 最接近的三项

1. **指定一枚小素数，令补数为合数。** [Oliveira e Silva、Herzog、Pardi 的项目页](https://sweet.ua.pt/tos/goldbach.html)在最小分拆中定义 $p(n)$ 和反函数式的首现表 $S(p)$。2011 年 11 月 30 日与 2012 年 1 月 16 日的两个加数分别为 9629 和 9781。项目验证到 $4\cdot10^{18}$。M51 链尾的 1009 在这个一维指标上远小于已知样本。M55 给首现表添加到两个三等分点的距离，见下节。
2. **每个模数选一个余数，铺满小素数集合。** [Math Discoveries 第五版，2026-12-06](https://mathdiscoveries.org/results/goldbach-residue-coverings) 直接优化这件事，另有[搜索说明](https://mathdiscoveries.org/walkthroughs/goldbach-residue-coverings)。其 $z^*(y)$ 容许用 $q=p$，$Z(y)$ 要求 $q\ne p$。用 $q=p$ 时覆盖的是 $q\mid N-p$，只要 $N>y+z$ 就给出真因子。本轮端点分支取前者。两者在 $y=53$ 都能覆盖到 607，下一枚 613 不能再覆盖。把三个 $s$ 合并后，M55 的端点式与 $z^*$ 用同一余数选择空间。M55 新加的内点式要求同一个 $W$ 还要满足两条反射线的整除条件。
3. **两端均可用小因子排除。** [Ziller–Morack，2017，定义 2.1、命题 3.2、定理 4.1](https://arxiv.org/pdf/1706.00317#page=3) 研究两条同步前进的整数列。取 $(t,t-N)$，整除性与 $(t,N-t)$ 相同。他们提出的配对 Jacobsthal 函数统一上界能推出哥德巴赫。另文[计算至末素数 73 的素数阶乘](https://arxiv.org/abs/1706.03668)。一般配对函数允许两条列的起点移动。锁住一个 $N$ 后，两端模每个素数的禁类是 $0,N$，内点中心也要随同一个 $N$ 移动。故不能将 73 和 53 当作同一张表的两个进度。

[数值] 一次最有价值的回读来自 [完整首现表](https://sweet.ua.pt/tos/goldbach/t0.txt.gz)。若只拿其中 $p$ 刷新纪录的 69 行，联合门槛是 7979。去掉这个预筛后，门槛跳到 11653。最强一行的最小加数排名低于 9629 和 9781。用这个门槛重选模数余数，生成了 [T=12103 的样本](extend.json)。两次选择的实际整数规模见[主表](RESULTS.md)。

## 其余操作应怎样归类

| 操作 | 可以直接复用的前例 | 此处用到哪一步 |
|---|---|---|
| 余数覆盖与重叠 | [Ford、Green、Konyagin、Maynard、Tao，第 3–4 节](https://arxiv.org/pdf/1412.5029#page=9) 用剩余类及覆盖工具造长素数间隔 | 共用模数，调整一列会使先前挡住的行重新出现。这里优化反射素数对的多个窗口 |
| 真因子投影相同，相交数不同 | [Hara、Takemura、Yoshida，摘要及第 1 节](https://www.keisu.t.u-tokyo.ac.jp/data/2007/METR07-49.pdf#page=3) 的固定行列和二次移动 | M51 的 $b=6$ 例在 $2\times3$ 表里是一次四格交换。用真实素性实现两份表还要找同一个 $N$ |
| 同一 $W$ 出现全部素性图样 | [Tao–Teräväinen 定理 1.6](https://arxiv.org/pdf/2107.02158#page=5) 计数线性部两两不成比例的素数线性形式 | [M51 的密度一推演](../M51/masks.md) 是一次、二次矩应用，平均时让 $W$ 变化。指定一个 $W$ 后线性部可以成比例。4096 个图样是另行给出的整数见证 |
| 从共享下标决定运算代价 | [OpenAI 算术张量几何，2026-12-11 版](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) 在指定误差模型下研究共享索引的几何代价 | M51 借了先固定哪些量共用的操作。这里的代价由整数整除和最小素因子下界给出。$b\log_2 3$ 来自最多 $3^b$ 种状态，信息量作为筛选指标 |
| 两次代入的公素因子 | [Bodin–Drouin](https://arxiv.org/abs/2409.01224) 讨论多项式值的最大公因数与结式 | M55 直接对两个一次式作消元，再让一批互素行共享同一个三次乘积上界。这个上界约束保留证据的移动 |
| 对二次幂按阶排序 | [Proth 数和素性判据](https://mathworld.wolfram.com/ProthPrime.html) 与二进赋值 | M51 的 $2^{370}$ 样本按阶枚举，最小乘法阶与最小加数分列。此次未找到同时按两端乘法阶统计的同口径表 |

[灵感] 下一次先对预筛条件做反向试验。看旧表时，先保留被原指标淘汰、但在另一维极端的行。看覆盖程序时，先去掉每行的因子标签，保留各行可选的全部来源。可检索的词包括 least Goldbach prime、minimal partition、residue covering、paired Jacobsthal、common difference、prime patterns、Proth pair、resultant。多窗口共同余数的最优门槛和 211 行换因子图，作为这次的实验输出保留。

## 历史数据和复现

历史表中的问号表示验证区间内没有给出该 $p$ 的首现值。对其余 1101 行直接用作者的 $E=p$，从 $|3p'-N|$ 由小到大查到 $3E$ 即停。分拆两端用前 12 枚素数的强测试，输入界见 [Sorenson–Webster 定理 1.1](https://arxiv.org/pdf/1509.00864#page=2)。[history.json](history.json) 只记录重算的三倍距离序列、汇总和前七行，序列按有首现值的 $p$ 递增。对头七行另做完整的最小加数和内部窗口复核，包括所有边界的递归证书。

~~~sh
curl -fsS https://sweet.ua.pt/tos/goldbach/t0.txt.gz -o /tmp/goldbach-t0.txt.gz
python3 experiments/M55/history.py /tmp/goldbach-t0.txt.gz --check
~~~

原始下载 SHA-256 为 `fa5e73f253154342e2d13ad095f32bab4a1670c517baaf9b3da42751f8010fce`。
