# X61 · 补数形状与整数三层

[B] 2026-12-16。最新入口、依赖、脚本和未结事项见 [INDEX](INDEX.md)。[HARMONIC](HARMONIC.md) 给逐中心的整数频率正向条件。[RANDOM](RANDOM.md) 讨论指定字典的随机化转折。补数形状和三层极值共享标记思想。通用整数化另从 [MAHLER](MAHLER.md) 进入。任意 K 的整组结论见 [CYCLE](CYCLE.md)，关键解析估计见 [BOX](BOX.md)。再读 [PHASE](PHASE.md) 的可见范围和 [TRUE](TRUE.md) 的真表定量，再读 [PAINT](PAINT.md) 的有限规划。下表把正式输入与后来的交叉比较分开。

| 稿件 | 状态与结论 | 所需条件和来源 |
|---|---|---|
| [ENDPOINT](ENDPOINT.md) | 推过。折点阶数 $\alpha>\sqrt2-1/2$ 的极限形状恒等式，中心、平移均可。$b_1$ 的加权绝对半径至少 $3/(2\sqrt2)$ | X50 RESULTS §§3–5 的 BV、双线性式和内盒容量。先冻结光滑宽度。独立于 X19 C、T 的有限 N 审计 |
| [PAINT](PAINT.md) §§1–4 | 推过。覆盖抽样推成有限置换形状，低总重循环边际的显式相对误差 | X50 同三项。仅借 ENDPOINT §一的光滑尾步骤，不用其二频论证 |
| PAINT §5 | 推过。精确低循环边际的单次有限 LP 最值收敛到全部低标记形状模型的最值 | PAINT (2) 与 (1)，三片严格内点。无需 TRUE 或 TRIANGLE 的最优值估计。真实固定 N 到该模型单向成立 |
| [TRIANGLE](TRIANGLE.md) §§1–3、5 | 推过。真实整数限前 3 层和 $X^{.501}$ 低约数，实权与两张 0/1 表的最大素数差极限相同。六行打包另一个极限。两者均夹在 .89317634476 与 .89377381191 | 普通素数定理，X57 PD (3) 与 ARITHMETIC (I) 的三片替换，逐格证书、独立抽样。无需 X50 和 PAINT |
| TRIANGLE §4 | 推过。固定 N 正向充分条件只取一个半素数盒及高层有号超额，三因子免估。两项真实输入开放 | PAINT §2 的低标记普通等式，独立于有限 LP、三片证书和真表平均 |
| [TRUE](TRUE.md) | 推过。上述三层两种极值在真实 $N-n$ 素数地址上保持，几乎所有 N 的所有对数短窗 | TRIANGLE §§2、3、5 的三层结构。X54 HEIGHT §5、QUERY §§4–5 的均方方法，加入有号乘积权、统一分箱与坏首素数删除 |
| [PHASE](PHASE.md) | 推过。三层的数量级转折，固定 K 的逐中心上界，固定 b 的闭式常数 | 上界由 X54 EXACT §A 环序加极小素数消去，双线性式。三层下界用 TRUE §§2–3 和 X54 QUERY §1–5。只求阶时不依赖证书和 PAINT |
| TRIANGLE §6 | 推过。若改动限平方自由至多三枚，只加一次 Liouville 总和可把素数差缩到小阶 | TRIANGLE §2 或 TRUE §3 的过渡带估计 |
| [FOUR](FOUR.md) | 推过。四层 $\Delta^3+L^{-1}$ 同阶转折 | PHASE 逐中心上界，TRUE 均方，X54 QUERY 的逐格路径。先严格对齐可见二元，再修单点 |
| [FIVE](FIVE.md) | 推过。五层 $\Delta^4+L^{-1}$ 同阶转折 | 同上并用 FOUR §5，分拆平均后按可见投影修复 |
| [MAHLER](MAHLER.md) | 推过。用模一误差给出同一个报告值下目标种数、尾概率及频率碰撞界 | 仅需 [Akhtari–Vaaler 定理 1.2](https://arxiv.org/pdf/1810.12413#page=3)。独立于前几项 |
| [WIND](WIND.md) | 证过。实数拟合、去掉报告代价和单频测试的反例 | MAHLER 的公式与 TRUE 的六行样本 |
| [BOX](BOX.md) | 推过。乘积取样抵抗见不到至少一坐标的任意乘子，中心平均有任意对数节省 | KKL 命题 6.2，Leng 定理 7，Tao–Teräväinen 定理 2.5。读过范围见 box_sources.json |
| [CYCLE](CYCLE.md) | 推过。任意固定 K 的真实 K! 行不交组，对数短窗同时，及整窗转折同阶 | BOX，BV，TRUE 的素数行计数。整窗另用 PHASE 上界和 X54 QUERY 的半素数底 |

## 复算与保留对象

```sh
sh replay.sh
```

普通 Mac Python 标准库。前五次运行分别验证 161868 格的有理证书、真实整数六行、真素数补数六行、循环边际和模一相位。整数表见 table.json，真实反射及同条件错位见 true_table.json，抽样见 paint.json。证书是两个 tri990-2-*.bin.xz 与 tri.json。trimal.py 仅用于重新搜索，需 NumPy 和 SciPy。重搜时在副本中运行，因优化器可给不同的等价可行证书。minmax.py 仅是近中线零误差的加强模型，建议运行参数 9 13 17 21 25 29。较大 33、37 的试探停止于 33，未出结果。minmax.log 只含前六个数字。该实验不进入任何证明。

[数值] signs.cpp 以普通单纯形为源，抽取最大最小坐标之比 $e^d$。d 在重要性抽样下为形状 $k-1$、速率 $3/2$ 的 Gamma 变量，中间对数坐标独立均匀，除以总和后按权重校正到 $\nu_k$。以两个半集合的有号子集和逐行估计正负部。六因子正部约 $.219829$，单计此层乘 4 就高于 $2-2\log2$。这是放弃仅用每层独立正部的一项数值理由。以 `/usr/bin/clang++ -std=c++17 -O3 signs.cpp -o signs && ./signs 24 1000000` 生成 signs.log。不同标准库的随机序列可不同。这里是连续参考测度，实际整数的读数另见上表。

## 前例与差别

* X19 research-even、research-even-box 处理一次折线、逐层异号和内盒容量。X20 research-mark、research-mark-step、research-mark-limit 处理同一批标记上的换带和倍率问题。M50 research-minimum 由最小因子累计偏差约束整层倍率。X50 RESULTS §§3–6 给二次、三次的总量和正部预算，奇偶对手覆盖低层。这里允许同层内任意密度，低标记可取任意固定阶。
* [Ford–Maynard](https://arxiv.org/pdf/2407.14368) §6 定义 6.2、(6.2)、定理 6.3、6.4 给有限层的 Type I 积分相容、分拆与真实序列构造。§7 定理 7.4 已在做构造和筛界的对偶。§8 第 69 页在特定区域给三、四、五片到素数的系数 2、0、−6。本组采用固定双边幅值、严格逐约数或完整小循环边际，另求抽样误差、有限最优值收敛和删层极值。X57 PD §7 已有置换奇偶端点，§2 的三片和 ARITHMETIC §4 的实际合并是本轮直接前例。
* [Berestycki 讲义](https://www.stat.berkeley.edu/~aldous/206-Exch/Papers/berestycki.pdf#page=20) p20 将 Ewens 循环分拆和 paintbox 联系起来。这里的单纯形 $\nu_k$ 是局部有限的稀少层，抽样要求覆盖全体素因子，每行另除以样本数 M。
* [BV 定理 8](https://arxiv.org/pdf/math/0412220#page=13)、[互异素数乘积定理 3.2](https://link.springer.com/article/10.1007/s40993-017-0089-3#Sec3)、[线性筛引理 2.5](https://arxiv.org/pdf/2405.19063#page=5)、[Ford 定理 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) 沿 X50 的用法核查。[Siegel–Walfisz](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11) 与 [Bell 定理 7](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/) 沿 X54。另查近期陈氏定理变式和补数 Möbius 有号条件，所读范围与其余检索片段逐个列在 sources.json。

## 写回时的文件范围

全部 Markdown 正文及 INDEX.md、README.md、sources.json、mesh_sources.json、cycle.py/json、pratt.json、six.py/json、six_cert.py、six_pratt.json、six_test.json、mixed.py/json、leaves.py/json、harmonic.py/json、random_probe.py/json、harmonic_sources.json、random_sources.json、box_sources.json、mahler_sources.json、mahler.py/json、replay.sh、check_tri.py、tri.json、两个 tri990-2-*.bin.xz、trimal.py、paint.py/json、table.py/json、true_table.py/json、minmax.py/log、signs.cpp/log。其余旧格试算、编译产物和缓存可略。
