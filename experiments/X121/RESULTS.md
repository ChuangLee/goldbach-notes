# X121　重新安排同一批观察

[B] 2026-12-17 · [判断与下次变异](../../x/kg/research-X121.md) · [文献账](../../x/kg/surveys/X121-history.json)

## 最短入口

| 改动 | 保留的材料 | 先看哪里 |
|---|---|---|
| 改变两处的距离，或多开一处 | 全部间距、两个窗口的全图案、小模直方图、固定真素左端 | [两窗](WINDOWS.md) · [整数](windows.json) |
| 共用原件、分批重抽 | 同 134 个查询，同一张 79 组条件图 | [余数](ADDRESS.md) · [批次读数](atlas.json) |
| 把时刻换成隐藏状态上的操作 | 一条非负、只降不升的存活曲线 | [过程](HISTORY.md) · [三环真整数](history.json) · [条件图](deck.json) |
| 只改变绝对位置 | 一边所有相对图案，另一边真素数 | [原点](ORIGIN.md) · [20 次](origin.json) |
| 改变“有无”和“多少”的量词 | 对称表每行总量和加权量，或 X48 实际输入 | [分离](FACES.md) · [固定与重编](project.json) |

## 跨域与独立评估

开头三路独立查乘法、反造与可用性。主要修正是同址遗漏要整组计价，允许合数进入的规则须区分遗漏一端与同时遗漏两端，真旧表能访问原地址时须重编。后面三路在未给出主解时各取不同的母题。

* [材料老化](physics/RESULTS.md)的做法是从同值时刻继续。七张牌的两路存活数每档联合分布相同，“有差、无差、有差”发生率 0 和 $1/105$。
* [音系和顺序选择](structures/DECISION.md)先把证据转交再擦掉。六份报告，检查全开和逐个撤回都漏掉一个反例。预先指定任意一份合条件名单，都能把差别只放在它上面。
* [游动和随机泵](transplant/PUMP.md)倒放控制记录，系统仍向前弛豫。交叉时已见镜像双链提示。缺任何一个开关，其余任意周期词都零流。齐全时合适的回文控制给有向净流。每次取周期稳态的期望。
* [独立复演](cross.py)检查了七牌、四至八项选择、小泵和两个限制性反例。交叉后，一路指出均匀洗牌访问全环的机会至多为阶乘的倒数，一路把隐藏方向限制到总乘积为一，检测次数减半。原点评估另有两路各自给出余类碰撞的检查。两窗的合成阶段已交换模型、镜像和投影建议。

## 前一轮灵感留下的工具

[规则](RULES.md)从一枚素数在各表中的联合缺席出发。$1/3<\tau<1/2$，粗合数至多有两个素因子。按一整列遗漏与可回收量定价。[单向传递](TRANSFER.md)说明，新增反射配对比删去真配对还要再过一道筛。后续[两端同时遗漏](JOINT.md)给出单点反应完全相同的规则。$\tau=5/13$ 时，同一乘积可给两张或三张表复用，能否维持主量级的漏素随之改变。[边界](BORDER.md)记录容量和跨中心复用。

[三表实验](FACES.md)在 $N=2097152$ 固定真素表 4808 个有序配对，重新分配人工表的标签，保留一列有号报告，第一张人工表从 0 变到 2384。给旧程序原始标签即可直接重数。X48 的 87 个输入标 $S$ 都能迫正，格内轮换也都能迫正。分开报告可检测性、是否为真实配对、以及如何拿到观察。

## 复现

Python 3.10 及以上，标准库。Mac 直接运行。Linux 在每个实验命令前加 `tools/run-limited.sh`。核对脚本读已有记录，逐项重做 17 份结果并比对 JSON，不写回原件。

~~~sh
python3.11 -B experiments/X121/check.py
tools/run-limited.sh python3.11 -B experiments/X121/check.py
python3.11 -B x/kg think run term:windows121
python3.11 -B x/kg think run term:prime121
python3.11 -B x/kg think run term:batch121
python3.11 -B x/kg think run term:root | python3.11 -B experiments/X121/address.py -
python3.11 -B x/kg think run term:root | python3.11 -B experiments/X121/routes.py -
~~~

后三个命令分别取固定的分组读数和实时图谱的两套合成。`routes.json` 固定认领时的输入。输入变化时保留原图作对照。`address.py -` 可接收 `{"routes":[["a","b"],["b","c"]],"schedule":[["a","c"],["b"]],"emit":true}`。`emit` 请求两个点集。`schedule` 的一行共用一份抽样。

| 程序 | 结果 | 检验 |
|---|---|---|
| `windows.py` | `windows.json` | 两窗恒等式的输入条件、实际距离与余数、撤回与迁移 |
| `origin.py` | `origin.json` | 真素数及模型的所有可放位置、配额损失 |
| `address.py` | `atlas.json` | 支撑编译、各组删项、重抽安排 |
| `history.py`、`routes.py`、`cross.py` | `history.json`、`deck.json`、`cross.json` | 前缀、主动准备、方向限制、跨域 |
| `face.py`、`x48.py` | `faces.json`、`project.json` | 特征分离、固定及分格重标，读取 X48 原表 |
| `law.py`、`integer.py`、`reopen.py` | `laws.json`、`integers.json`、`again.json` | 规则、中心、配额首次失败 |
| `joint.py`、`reroute.py`、`usage.py` | `joint.json`、`spread.json`、`usage.json` | 整表复制、按小端轮选、可复用次数 |
| `fixed.py`、`switch.py`、`hull.py` | `fixed.json`、`switch.json`、`hull.json` | 固定逐点总量、两边交换、多边抵消 |
