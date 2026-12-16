# 入口、依赖和复演

[B] 2026-12-16。先看下表，再用 [README](README.md) 查最初的三层、形状与整数化细节。正文的 [推过] 意为有逐步推导，有限证书与真实算例单列。

| 优先入口 | 目标 | 直接依赖与范围 |
|---|---|---|
| [RANDOM](RANDOM.md) | 三层一次随机高频，确定须对数次。四层起随机也须对数次 | HARMONIC (10)、CYCLE 等量格、SPECTRUM，预留交换使 0/1 噪声降到任意给定 $L^{-B}/K$ |
| [HARMONIC](HARMONIC.md) | 十个单边谐波条件、精确系数门槛、各 N 统一恢复式 | X50、ENDPOINT、ODD。六个有限样本的实测低模项不可省略 |
| [LEAVES](LEAVES.md) | 真实反射矩阵的秩、割误差曲线、自适应实线性测量 | 独立。X63 的对象、X65 远筛的参数。无需 GRH。远筛的匹配数只给同阶 |
| [MESH](MESH.md) | 固定 k，只换第一与第 k 层。$b\ge1-1/k$ 时 $SX\eta^k/L^{k+1}$ 双侧同阶 | BOX、CYCLE §§3–4 局部筛、TRUE 的素数行和上界筛、相对染色延拓、局部引理。几乎所有中心下界，全部中心上界 |
| [ODD](ODD.md) | 每个 d 按奇偶分开，$1/2<b<2/3$ 时 $SX\eta^2/L^3$ 双侧同阶 | MESH §§4–5、TRUE。全层上界仅需普通筛。第一与第三层给下界 |
| [SPECTRUM](SPECTRUM.md) | 每窗额外给层标签、周期及分箱矩。置换组合的精确判据 | 有限部分独立，真表部分用 CYCLE。与各 d 独立分箱的区别见 ODD |
| [CYCLE](CYCLE.md) | 任意固定 K 的完整置换真组及转折 | BOX、BV、TRUE。转折上下界另用 PHASE 和 X54 QUERY |
| [MULTI](MULTI.md) | 多仿射多项式的平均联合素性 | BOX、BV。相同支撑须归一首项两两不同 |
| [BOX](BOX.md) | 任意固定阶缺变量乘子和真正乘积取样 | KKL 命题 6.2、Leng 定理 7、Tao–Teräväinen 定理 2.5 |
| [PHASE](PHASE.md)、[TRUE](TRUE.md)、[TRIANGLE](TRIANGLE.md) | 低层极值、分段上界、三层实体化 | X54 的环序及均方、X57 三片。FOUR 与 FIVE 保留独立低阶手法 |
| [PAINT](PAINT.md)、[ENDPOINT](ENDPOINT.md) | 形状测度与有限置换边际 | X50 的 BV 与内盒。独立于上述置换组的构造 |
| [MAHLER](MAHLER.md)、[WIND](WIND.md) | 报告碰撞、模一误差与目标种数 | Akhtari–Vaaler 定理 1.2。独立于乘积盒 |

## 核验与复现

运行 `sh replay.sh`。只用 Python 标准库，所有程序不加优化标志，以便执行 assert 检查。前五项及证书重新搜索见 README。其余如下。

* `python3 -B harmonic.py --verify` 检查六个真中心的晶格频率、实测低模及两次截尾，需 table.py。
* `python3 -B random_probe.py --verify` 核对 1536 次高频、固定表和随频率重选，需 true_table.py 与 table.py，Python 需支持 Decimal.ln。
* `python3 -B cycle.py --verify` 验 K=4 与 K=5 两中心，原始循环素数及报告在 cycle.json，递归满阶证书在 pratt.json。去掉 --verify 可重搜。
* `python3 -B six_cert.py --verify` 验 K=6 的 720 行，原始数据 six.json，递归证书 six_pratt.json，读数 six_test.json。重搜用 `python3 -B six.py`，本机种子 65 约 272 秒。再用 `GP=/path/to/gp python3 -B six_cert.py` 借 PARI/GP 分解 $p-1$ 生成证书。重验无外部依赖。素性由 $p-1$ 全分解与满阶元递归确定，搜索时的快速概率判断不参与最终证明。
* `python3 -B mixed.py --verify` 在同一 N 混合四份三层与一份四层，见 SPECTRUM §4。需 cycle.py、cycle.json、pratt.json 及 mixed.json。
* `python3 -B leaves.py --verify` 验五个精确秩、同地址误判和打乱对照，见 LEAVES §7 及 leaves.json。可独立复制这两个文件和 LEAVES.md。

| k | 中心 | 指数 b | 行数 | 有命中的低模 | 素数差 | 首个非零差 d |
|---:|---|---:|---:|---:|---:|---:|
| 4 | 47# | .74 | 24 | 17 | 6 | 12531451568789 |
| 5 | 47# | .79 | 120 | 86 | 24 | 91657601684609 |
| 5 | 23 × 47# | .79 | 120 | 86 | 24 | 1110372523987421 |
| 6 | 83# | .827 | 720 | 517 | 120 | 537712937348142669476915813 |

所有行均有 $N-n$ 真素数，取 $X=\lfloor5N/8\rfloor$。四例均直接核对 $d\le\lfloor X^b\rfloor$ 与子积覆盖不超过 $k-2$ 个标签的等价。有限例允许比 CYCLE 的渐近条件 $4/L\le\Delta$ 更贴近阈值，有限通过只由证书和逐个 d 给出。六层有 415 个不同循环素数、720 枚不同补数和 8703 条递归满阶证书，种子 65 以完全图的五个完美匹配分批选二元标签。另一中心的五层样本在第一中心之后选择。

## 待补与可移植范围

1. 重新独立审查 MESH §4 的条件化、§5 的逐组局部引理及 ODD 的近阈值常数。当前有限证书覆盖完整置换组及额外标签，尚无 MESH 高层真复形的通用搜索器。
2. MESH 提供 $b<1$ 固定幂余量，不取代 X54 可到近 X 的大模不交路径。ODD 未在全部奇层变动下给 $b\ge2/3$ 的匹配上界。
3. LEAVES 给全部任意标签的矩形障碍。指定的整数频率随机化另见 RANDOM，逐个 N 的正值充分条件另见 HARMONIC，不能从确定性秩曲线外推。
4. 原始文献范围见 sources.json、box_sources.json、mahler_sources.json、mesh_sources.json、harmonic_sources.json 及 random_sources.json。写回时保留正文、复演所用 JSON 和压缩证书。忽略临时日志、编译产物、六层中途快照和缓存。
