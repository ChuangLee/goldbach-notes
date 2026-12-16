# X93 · 从可校准的观察反推误差价格，再检查所有层的共同盲区

2026-12-16 [B] · [机器读数](../../x/kg/terms/X93.jsonl) · [上一轮](../X89/README.md) · [图谱](../../x/kg/research-X93.md)

## 主判断

[推过] [逐偶数归约](SEVEN.md)中，令 $g_N$ 为固定正长内窗中双素计数除以奇异级数主项。存在同一批固定、有界、参考绝对可积的有号权，$k,\ell$ 为左右平方自由整数的素因子数，
$$
  \liminf_{\substack{N\to\infty\\2\mid N}}
 \left(g_N-\sum_{k,\ell\ge3,\;8\le k+\ell\le D_*}
                     \int V_{k\ell}\,d\Delta_{N;k\ell}\right)>.0101 .
$$
有限 $D_*$ 及权先固定。$\Delta$ 是实际形状计数与乘积参考的差。七片已从未知项中消去。另有 [不同的归约](PAIRGAIN.md) 取总层七起、常数任小于 $.899201495316$。两份余项不同。

[证过] [全层反例](SHADOW.md)通过这整批校准，仍可取 $g=0$。此例对每个自由槽只看核在槽末端的一阶导数。一个末端平坦就让共同方向消失。对手在八层起给出足量的负偏差，精确收支见式 (3)。**下一个待证量是现实中排斥这种偏差的机制。** 只做同类扩域能重排未解释的量，不能独立推出双素数存在。

## 先看哪几个实验

| 读数 | 反例或可校准的新量 | 去掉哪一步就失效 |
|---|---|---|
| [PRICE](PRICE.md) 与 [LICHT](LICHT.md) | 43 格，令双素为零需在新读数上付出至少 .0054520126 的绝对偏差之和。551 项带符号组合足以检测 | 同一批新格作无权和，或只给正向，数值门槛回到零 |
| [BOUND](BOUND.md)、[POLY](POLY.md) | 提取阈值 89/200、截断直线和二阶段校准。五项参考上界合计 .989877767544 | 同一个三三观察会在四三留下有价裂片，必须先选实现、再结算 |
| [GHOST](GHOST.md)、[ORDER](ORDER.md) | 给全部一次合并后，识别最小交错见证只需每侧上取整 $\log_2 k$ 次同址联读，覆盖全部有号盲差需 $k-1$ 次 | 在四片给全部 256 种两次子集和，仍有 48 个原子相消。第三次在费用 309/461 首次可见 |
| [ADDRESS](ADDRESS.md)、[ADAPT](ADAPT.md) | 两个实际偶数上各找到十个地址，五标记及任意小素数的加性汇总可相同，除数 15 与 21 的差分别是正负半个单位 | 允许旧工具直接读取完整复合除数或余数时，表内优势消失。整表估计不自动隔离十行 |

## 推导顺序

* 先用 [DELETED](DELETED.md)、[BOX](BOX.md)、[FOUR](FOUR.md) 看删去观察造成的假障碍。[HIGH](HIGH.md) 把有实现的高层地址消去，给出全层绝对包络。[DUAL](DUAL.md) 反过来延拓不可见世界。[GHOST-criterion](GHOST-criterion.md) 给光滑目标的方向导数判据。
* [FREE](FREE.md) 给三自由整数的 Poisson 结构，[FACTOR](FACTOR.md) 与 [BOTH](BOTH.md) 再作模数和两侧平均。[KUZ](KUZ.md) 留两边各两个自由整数。[PAIR](PAIR.md) 用大余数谱界校准两个方向。逐条可用范围见 [AUDIT](AUDIT.md)，合并用其 §§1–4 的补充。三三常数路线见 [TRIANGLE](TRIANGLE.md) 和 [PAIRGAIN](PAIRGAIN.md)。
* [CUTS](CUTS.md)、[DISP](DISP.md) 的有限表先失败，[LICHT](LICHT.md) 反向加行后改判。[INVERSE](INVERSE.md)、[LOCK](LOCK.md)、[TRANSFER](TRANSFER.md) 先把最后的七层问题局限到紧内，随后用 [SEVEN](SEVEN.md) 一起处理。积分独立复核见 [POLY-AUDIT](POLY-AUDIT.md)。
* [QUAD](QUAD.md)、[MOMENT](MOMENT.md) 是继续扩大校准域的推导稿。主归约未调用它们。所有分路的前例、检索和适用缺口见[阅读表](../../x/kg/surveys/X93-price.json)。

## 复演

从仓库根运行。Python 3.10+、C++17、Boost.Multiprecision 头文件。整数与有理证书只需标准库及该头文件，重搜线性规划才需 SciPy。

~~~sh
python3 -B experiments/X93/verify.py --costs
python3 -B experiments/X93/verify.py
python3 -B experiments/X93/verify.py --full
~~~

第一条重算五项费用，预算以 $10^{-12}$ 为单位。第二条再核有理原对偶、秩、结构恒等式和真整数地址。第三条另换锥顶复核，按未化简的式子枚举裂片和价格边界，重算早期各阶 C++ 格。浮点删组扫描见各节，复演只要求整数证书、归档读数与程序内部断言。解析推导按正文复核。
