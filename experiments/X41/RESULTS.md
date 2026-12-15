# X41　把同一张表用于整段偶数

[主实验和算术条件](../../x/kg/research-X41-characters.md) · [全图压缩与有号反射](../../x/kg/research-X41.md)

[数值] 每段预先固定二次特征。前六列的交叉卷积奇偶漏掉 17608、62202、122662，前七列在 2050 至 262144 的 130048 个偶数上全覆盖。每个漏点的前 15 项都是正偶数。七列是输出的位数，预处理要用 K+32 个辅助模数。计算覆盖是有限结果。下一次考察更高区间是否能强制同一特征族的交叉系数同时为零。

[证过] 只需标准库即可复核二次特征证书。以仓库根为工作目录。

```sh
python3 -B experiments/X41/verify.py
```

[数值] 完整重算用 Python 3.11 以上和 NumPy。各程序向标准输出写 JSON。以下在 [B] 执行，每个程序都可单独运行。context 读取 08d3b40 的 Git 归档，按种类合并全部节点和边，保存候选、短句与接口。verify 读取已保存的 characters，bits 读取 folds，blocks 读取 folds 和 shapes。复现时对照同名 JSON。

```sh
python3 -B experiments/X41/context.py
python3 -B experiments/X41/characters.py
python3 -B experiments/X41/circuits.py
python3 -B experiments/X41/folds.py
python3 -B experiments/X41/bits.py
python3 -B experiments/X41/shapes.py
python3 -B experiments/X41/blocks.py
```

[数值] circuits 的发现阶段读分解，复核只用互异半素数、小因子筛、平方和乘积。若干行共同强制一条同偶层配对，12 个偶数共得 3052 组。folds 先结算 plan 中两个预测。bits 放开上半区标签做组内最坏重排。shapes 的高层抽样淘汰逐行扣费的优先级，blocks 把六因子以上合成有号和。不同组的对照不能互换。下一次只对完整有号和作一次单边比较。
