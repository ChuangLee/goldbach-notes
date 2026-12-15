# X47 · 全局评估的三个小验证

[全图判断和推算](../../x/kg/research-X47.md) · [冻结计划](plan.json) · [精确记录](audit.json) · [新尺度](fold.json) · [排序](assessment.json)

[推过] 用 X22 的普通筛包络完成 R21 `a2e58f`。原参数的 `v(C)²≥.999990341…+o(1)`、`v(F)²≥.999988278…+o(1)`。限定于 X22 形状乘积模型，真实地址重权与形状乘积的两种公式分别登记。

[推过] m 条匹配边上的均匀 K 元独立集给一张固定总数的共同表。目标和在每张表均零，所有非目标不同地址的二点矩相对均匀 K 元子集只变 `1/(2m−2)`。这是经典独立集分布在目标匹配上的应用，前例与旧 N10/X42 的关系写在研究笔记。

[数值] 穷举 560、14,784 张表；核对全部一阶、二阶和所有和。三组 X22 参数全部用有理包络。四个未见偶数全部核对旧有限恒等式，高层合并界最小 .4220705736，轮换最小 .3133708497；其中一例 Z 为负。八因子行每段只有两行，质量单列。

仓库根运行：

```sh
python3 -B experiments/X47/audit.py > /tmp/X47-audit.json
cmp /tmp/X47-audit.json experiments/X47/audit.json
PYTHON=/usr/bin/python3 sh experiments/X47/replay.sh --fold
python3 x/kg prior X47-fruit
```

`audit.py` 只需标准库。`fold_probe.py` 需要 NumPy；本机 `/usr/bin/python3` 和 NumPy 2.0.2 完成计算。默认 `python3` 指向无 NumPy 的 3.14，所以复现入口允许显式选解释器。Linux 数值入口用 `tools/run-limited.sh sh experiments/X47/replay.sh --fold`，并用 `PYTHON` 指定有 NumPy 的解释器。

`replay.sh` 的轻量部分逐字比较确定产物。浮点复验允许绝对误差 `2e-9`。两个旧程序的轮换方向不同；表内 `rolled` 全部取 `blocks.py` 的原方向，有限门槛只与真实表比较。没有将轮换的通过当作保持全部真整除关系的对照。
