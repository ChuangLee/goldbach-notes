# X102 · 最小跨度、短除数与高窗匹配的前例

[B] [推过] 前例可直接覆盖的部分。[灵感] 迁移方向和取舍。对照 [SPAN](SPAN.md)、[PACK](PACK.md)、[WORDS](WORDS.md)、[ORDER_WEAK](ORDER_WEAK.md)。

## 1　编码论能直接推出哪一段

[Forney 定理 3](https://arxiv.org/pdf/0910.4336#page=8) 把最短基的首末位置性质和每个区间子系统具有内部基联系起来。[Kan–Shen 定理 6(1)](https://www.researchgate.net/publication/220234020_Trellis_Properties_of_Product_Codes) 给出两组最小跨度基的张量积仍为最小跨度基，[期刊页](https://globals.ieice.org/en_transactions/fundamentals/10.1093/ietfec/e88-a.1.353/_p) 可核摘要。只需最小跨度性，(2) 的首选字典序条件无须使用。

将乘积偏序的任一线性扩张作码位次序。每个张量的首、末点恰是相应的首、末元组，因为它们在自身支撑内分别是偏序最小、最大元。故各自不同，Forney 的区间性质直接适用。对任意序凸区域 C，先排 $\downarrow C\setminus C$，然后 C，最后其余点，各内部取线性扩张。第一段与前两段的并均是下闭集，故得到合法总序。于是 [SPAN §2](SPAN.md) 的区间基判据是已有最小跨度理论的直接推论，目标为乘积、宽度按和计时的可加性也随之得出。换成实数域时，同一消元证明成立。

离散层析也有相邻方格前例。[Hajdu–Tijdeman 定理 1](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf#page=4) 在二维矩形上处理若干方向的投影核，[Stolk–Batenburg 定理 8.3](https://arxiv.org/pdf/0906.0711#page=13) 扩展到格凸区域。乘积带常缺少欧氏凸性，此处优先引用编码论。

## 2　整数部分另需什么

把平方自由整数视为素因子集合，短除数读数恰是所有 $\sum_{p\in S}\log p\le\theta\log X$ 的子集包容计数。[Ghorbani 等](https://arxiv.org/pdf/1810.02296#page=2) 的 [t]-trade 对所有大小至多 t 的子集匹配计数。[Kahle 定理 5](https://arxiv.org/pdf/0809.0786#page=3) 用最小非面大小 g 给出层次模型的正负支撑下界 $2^{g-1}$。这里单个大素数就能给出 $g=1$，且该界只数行数。整数轴上的距离与行数之间还隔着算术问题。

[Erdős–Turk](https://users.renyi.hu/~p_erdos/1984-17.pdf#page=1) 研究短区间内整数乘积相等及乘法相关。读全体单素数指数时才有直接的等积约束，单个大素数行已经说明缺失的大素数读数会改变问题。[Ford–Maynard](https://arxiv.org/pdf/2407.14368) 有截断 Linnik 恒等式和筛障碍，能解释短卷积观察的来源。上述材料没有直接给出 SPAN 所用的存活行分解与整数间距。值得保留的组合是用截断卷积对数强制 r 个同尺度因子、两两合并成可独立变化的坐标，再利用奇偶与模数取得 $s[2,M]$ 和 $2s[2,M]$ 的首项。固定模的取到方向保留 SPAN 指定的假设 H。

[PACK](PACK.md) 的容量上界另用每一对底素数都必须有另一个粗邻居，把一枚存活底行变成同时通过 $r+\binom r2$ 道局部条件的候选。上界工具是 [Elkies 的 van der Corput 讲义](https://people.math.harvard.edu/~elkies/M229.18/vdc.pdf#page=3) 和 [Ford 定理 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)。下界用 [Guth–Maynard 推论 1.4](https://arxiv.org/pdf/2405.20552#page=3) 或固定模的相应均方输入，再加正小盒内的二次图案假设 (B)。[Achenjang–Woo 猜想 1.1 和定理 A](https://arxiv.org/pdf/2611.16062#page=2) 中的猜想按中心对称盒书写，定理 A 涉及一个虚二次范数。正小盒内整族 $x_i x_j+\sigma m$ 仍应把 (B) 单列。临界宽度能否装下一个开关、同宽度能否藏起自然量级的素数总质量是两种判据，后者有对数幂损失。

## 3　高窗匹配更接近定量的分块正交

在 [ORDER_WEAK](ORDER_WEAK.md) 的记号下，(W) 经 Markov 给高边总数 $\le X^{3-c+o(1)}$，可推出任意固定 $c>2$ 的匹配假设。端点 $c=2$ 没有这个直接推论。匹配允许放过少量端点关联的任意多条边，因此应保留匹配版。对已有数论定理，关键差别是必须同时控制由两段序列自身选出的许多互异高窗对。

若匹配有 $\gg X$ 条边，从该匹配中贪心选一条就删掉有任一端与已选窗相交的边，因起点互异，每步只删 $O(H)$ 条。余下可选出 $\gg X/H$ 对各侧互不相交的高窗，覆盖各侧正比例的长度。每窗平均对数增益超过 $cL/H\asymp1/(L^2l^2)$。因此一个可用的强输入是对任意这种分块、跨段配对给出正部总量的定量消去，容许配对从数据自适应选择。反向从一批不交窗只能恢复 $X/H$ 量级的匹配，两者不直接等价。

* [El Abdalaoui 等，定义 6](https://arxiv.org/pdf/1704.03506#page=4) 的 strong MOMO 处理可移动分块正交。这里的对端词来自另一段同一粗合数序列，缺少固定低熵系统及所需速率。
* [Matomäki–Radziwiłł–Tao–Teräväinen–Ziegler](https://arxiv.org/pdf/2007.15644#page=3) 的短区间高阶均匀性和符号模式结果处理的测试、尺度与这里不同。[Kuperberg 猜想 1.3 和定理 1.4](https://arxiv.org/pdf/2210.09775#page=3) 涉及素数元组和短区间矩，猜想中 $k\le(\log\log x)^3$、移位至多 $\log^2 x$，与这里 $H\asymp L^3l^2$ 的整词、不同的合数权及自适应排列有三重差距。
* [Mérai](https://arxiv.org/abs/1603.01018) 对随机二元序列的互相关提供比较模型。将同一确定算术序列的两个区间视作独立随机符号会改变问题。[ORDER](ORDER.md) 另有低阶信息对照。

就哥猜的下一步，我优先选 [TRACE 的混合比值接口](TRACE_PRIOR.md)，因算术权能直接变成既有解析对象。高窗匹配保留作检验新假设是否过强的独立路线。编码论判据可直接复用，整数临界容量可另作短除数逆问题研究。
