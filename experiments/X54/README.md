# 同一真实首端表上的单目标小模计数

## 结论与使用范围

[精确上界](EXACT.md) 和 [全割下界](QUERY.md) 一起给出未知子表的最坏整窗查询数。除 $o(X)$ 个偶中心外，精确值、模数、存在性、零对一全部同阶 $\mathfrak S(N) X/(\log X)^3$。每问只给 $p\equiv N\pmod d$ 一个目标类的计数。上界允许离线预处理全部候选行，下界允许先读全部 $d\le X/(\log X(\log\log X)^2)$，再自适应随机询问。[实验](EXAMPLES.md) 有同价输入和失效例。

[完整证明](PARITY.md)以 $x=N-p$ 编号，首端 $p$ 是实际真素数。对几乎所有 $N\in[3X/2,33X/20]$ 的偶数，有两张真实、无重子表同时保留原表 $1-o(1)$ 比例的行，所有 $d\le X^{1/2+\nu}$ 的 $p\equiv N\bmod d$ 计数完全相同，一张保有原表全部真表示，一张为零。把两表之差从原表中减去，得到权重为 $0,1,2$ 的无表示复制，所有单目标计数与原表逐项相同。实权复制还可使原合数行权一致远离 0 和 2。这里 $\nu>0$ 是存在常数。

证明第 7 节允许先固定任意有限个数的窄带，再对所有带中心同时有上述存在性，按带中心选表。相关 Type II 项逐项为零。第 8 节列出与 Ford–Maynard 的关系及实验选择。保持同一完整无重复的真素数表、给出所有剩余类、要求不同 $N$ 共用相同的首端权重，均为更强的输入条件。

## 阅读顺序

| 条目 | 用途 |
|---|---|
| [EXACT](EXACT.md) · [COST](COST.md) · [独立推导](COST-REVIEW.md) | 环序、对数的一次项、变化的 Brun 筛与光滑数尾 |
| [QUERY](QUERY.md) | 交替路径、整数最大流、问窗口后的变化 |
| [EXAMPLES](EXAMPLES.md) | 两种查询表、逐行核验、真实输入纠错与精度跳变 |
| [HYBRID](HYBRID.md) · [MOMENTS](MOMENTS.md) | 实整数矩与模逆幂合并取整，最少改动的含平方因子行数 |
| [BUCKET](BUCKET.md) · [BUCKET-POWER](BUCKET-POWER.md) | 小模数目标类再分二幂桶，二幂可达 $X^{1/50}$ |
| [CHAIN](CHAIN.md) · [SQUARE](SQUARE.md) · [TWIST](TWIST.md) | 奇数箱、禁带、带权 Möbius 与 Liouville 和 |
| [RECOVER](RECOVER.md) · [UNIVERSAL](UNIVERSAL.md) | 全部类重建、局部进位和共用系数高度 |
| [AUDIT](AUDIT.md) · [REVIEW](REVIEW.md) | 独立审查与修订 |
| [PARITY](PARITY.md) | 真实子表全换、完整计数复制、有限多条窄带 |
| [AP](AP.md) | 对数幂模数下单位行、三因子、平方行的实际供给和共同例外 |
| [PRECISION](PRECISION.md) | 任意精度的二元 Newton 位、最坏代价及算术跳变，配合 MOMENTS 使用 |
| [DYADIC](DYADIC.md) | 二进逆幂相位在任意密子集上的反集中，作为 HYBRID 的独立变体 |
| [SWAPS](SWAPS.md) | 三换三、真素数和半素数的区别、均方基线 |
| [HEIGHT](HEIGHT.md) | 第 5 节给出整数放大参数和偶数中心同时平均的估计，其他节给高度上下界 |
| [RESULTS](RESULTS.md) | 第 4 节给出上界筛的计算，其他节为三元地址问题 |
| [RESIDUE](RESIDUE.md) | 截断 Möbius 和保留真素补数的分母 |
| [CARRY](CARRY.md) | 从有地址标记的余数精确读出整数表示数 |
| [来源](sources.json) | 实际阅读定位、使用范围与本次差别 |

## 复现

- 只复算查询定价执行 sh replay.sh query。脚本核验 cuts.json 中既有的路径与割。重新寻路用 python3 -B check.py。
- 快速核验执行 sh replay.sh parity。程序只使用 Python 标准库，重算形状、真实有限交换，再通过首端余数独立核验。
- 只验主要原件，执行 python3 -B verify_parity.py。实际读取的是 [两表各自独占的行和完整向量](parity-witness.json)，核验另建素数表。共有 25782 条原始行、1050 个模数，2372 个真表示清至零。
- 完整复算执行 sh replay.sh。除上述内容，还复算各分路的数值实验和核验查询证书。common.py 的较大样例需要约 291 MB 的两张位表及额外临时内存。
- [有限实验总表](parity.json)保留原例、去掉零坐标调整的第一轮、改模数和分箱等对照及未参与选择的迁移例。有限算法逐步检查是否超出各坐标可用行数，证明的随机取整另在正文。符号标签验证和真素数列分开。
- [指数间隔](packets.json)用有理数验证窄带构造的几何分离，程序见 [packets.py](packets.py)。小例能检查列运算，不能从成功或失败的有限阈值推出渐近常数。
