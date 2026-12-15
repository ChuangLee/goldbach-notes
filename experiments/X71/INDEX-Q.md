# 量子支线复现索引

2026-12-16 [B]。本目录分开存主设想的独立验证、补强与前例。量子分支停止扩展时的读法如下。

1. [INDEPENDENT.md](INDEPENDENT.md) 给逐次条件边际、公共前缀、均方迹范数与显式反平方根下界。[QUANTUM-SOURCES.md](QUANTUM-SOURCES.md) 记入文献比较。
2. [DIMENSION.md](DIMENSION.md) 给二元最优维数幂及固定顺序的反例，[DIMENSION-CHECKS.md](DIMENSION-CHECKS.md) 给 224 常数和实测。
3. [HIGHER.md](HIGHER.md) 给固定任意阶同一可分态的均方迹范数。用局部 POVM 的有限三阶设计，阈值只用于分析。此项保留推过，独立核查补充见 [复核](REVIEW.md)。
4. 本目录可直接复现，主机普通 python3 没装 NumPy 时，使用已备 Python 3 与 NumPy 2.x 的环境。

```sh
python3 -B quantum_replay.py
OPENBLAS_NUM_THREADS=1 python3 -B dimension_replay.py
OPENBLAS_NUM_THREADS=1 python3 -B dimension_tight.py
OPENBLAS_NUM_THREADS=1 python3 -B higher_replay.py
```

同名 JSON 为一次冻结结果。后两项直接调用 dimension_replay.py 的有限设计，辅助回归也会执行。数值断言容许浮点和简并谱基底误差，不要求不同平台逐字相同。

## 高阶数值再审

[higher_replay.py](higher_replay.py) 取 15 个实例、58 次方向层。初始样本含异维复 Wishart 态，见证为相关差的符号或其单体受限块。迁移例把 $K$ 取成两个粒子，分别与左右端纠缠，加入不对易混合扰动。原先扰动 $0.16$ 的测试全部在末阈值前落入零子空间，因此新增 $d=3$、扰动 $0.003$ 的近双 Bell，末阈值 $8/3$ 仍有权重范数 $0.99999894$，闭合项实际上被测试。删条件例把 $i,K$ 放 Bell，另乘独立混合态 $j$。若略去 $\Delta Z$，Jensen 差为零，待估观测量为 $1.5$，恢复低阶项后等式成立。

结果见 [higher_replay.json](higher_replay.json)。H4–H8 的代数等式最大数值残差 $4.25\cdot10^{-15}$，58 层偏迹估计、换向及 28 次历史压缩均通过。另检查 83 组删点计数。从实际矩阵计算 H5 的最优差、条件更新和 H8 的两侧。各处使用的粗数值上界为测试断言，正文阶数常数的证明不依赖测试阈值。此程序重点是单层与换向，未遍历高阶所有全局状态。D9 三种全轨迹系统由另一程序覆盖。

## 交换对称情形的补查

[Optimal Quantum de Finetti Theorems via Argmax Rounding，arXiv:2608.02590](https://arxiv.org/abs/2608.02590) 摘要与 [正文 §1](https://arxiv.org/pdf/2608.02590#page=4) 给玻色对称态及交换不变态的更强维数率，后者为 $O(kd/N)$。本文保留各地址，原始输入没有置换对称要求。另读 [J. A. Zeiss，HexagonMath 2612.00375v2](https://hexagonmath.org/pdf/2612.00375v2#page=3) 的摘要和 Theorems A、C 及 §7 定位，是独立置换扩张及 PPT 假设下的速率。该编号仅指该站，[arXiv 同号](https://arxiv.org/abs/2612.00375) 是分类问题，已排除。未逐页复核二文证明。
