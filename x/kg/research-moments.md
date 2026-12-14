# M65 · 把读数、反例和裁决放在同一条程序里

从仓库根开始。

```sh
python3 x/kg state hit-product
python3 x/kg run @M65-five
python3 x/kg run @M65-raw
python3 x/kg run @M65-four
python3 x/kg run @M65-fails
python3 x/kg run @M65-six
python3 x/kg run @M65-one
python3 x/kg run @M65-next
python3 x/kg run experiments/M65/five.json --index 0
python3 x/il/il.py replay x/il/M65.il
```

## 观测语言

| 输入 | 动作 | 交出的信息 |
|---|---|---|
| 起点 | `hitgrid` 加八行八列非负整数表 | 显式表，回执标记 recorded |
| 起点 | `middle N z actual` 或 `shift210` | 按 [M65](../../experiments/M65/RESULTS.md) 重建的中段，需 NumPy |
| 表 | `report total k` | 零到 k 阶的总命中二项矩 |
| 表 | `report mixed k` | 完整单端二项矩与总阶不超过 k 的混合项 |
| 报告 | `truncate k`、`retain [[u,v],…]` | 降阶、只留指定交叉项。两者都不能取回已删项 |
| 报告 | `zero min` 或 `zero max` | 非负有理质量的最优值及可由 price.verify 重验的证书 |
| 报告 | `minor [根列表]`、`minor2 [[u,v,系数],…]` | 逐格验算并取有理下界。给整数计数另作上取整 |
| 报告 | `challenge` 加另一张表 | 核对交出的每一项，通过后返回另一张表的零格 |
| 表 | `fold [[u,v,系数],…]` | 交叉矩阵须秩一。仅交出左右直方图、单个乘积和及固定函数 |
| 乘积报告 | `tighten` | 固定乘积，抬高各单端系数至逐格约束取等，返回前后数值 |

系数使用整数或分数字符串。二元权作用于 C(i,u)C(j,v)。回执把输入指纹和观测指纹分开。求界函数只接收上一步输出。相同观测、不同底表可以有不同的零格。程序允许传入任意表，只有重新执行 middle 或独立筛才核实算术来源。

例如，在有 NumPy 的环境中检验四阶混合下界。

```sh
printf '%s\n' '[["middle",33554508,7,"actual"],["report","mixed",5],["truncate",4],["zero","min"]]' | python3 x/kg run -
```

## IL 的 expect 字段

在一条带 `was` 和 `outcome` 的结算行上，追加下列六项。完整例子在 [M65.il](../il/M65.il)。

```text
| expect:all 27/32 experiments/M65/four.json#bf95c943b451a7911fe7bc13ddb3c97ab17ad9812503f51fe9beca6f88eb274f reading.value = 0
```

第一项可取 all、any，第二项为符合比较式的条数和样本数。第三项为仓库内程序包或 @程序名，井号后为展开后有序程序数组的 SHA-256。即使单例也对数组求指纹。后三项给出读数字段、比较符和有理数。比较符可取 =、!=、<、<=、>、>=。check 核对语法和裁决是否相容，replay 重放全部程序，核对指纹和计数。全称预测通过 27/32 判 miss，首个未通过的下标从 0 开始。没有可重放项会报告错误。该字段仅覆盖可表达为单项数值比较的裁决，程序包由 X29 的 learn 生成。

## 用 M65 检验研究流程

重放分路时，正向读取公式，反向核对坐标集的必要性，对手核对窗口与错位。运行 `python3 -B experiments/M65/team.py` 会重新取帧并合并。程序由当前任务直接引用时，应出现在正向候选列表里，按需加宽才读取更多正文。

首次执行时正向角色只能恢复每个任务的第一段程序。对 3 个带程序的任务冻结 [修改前](../../experiments/M65/before.json) 和 [修改后](../../experiments/M65/after.json) 的结果，正向候选从 3/17 到 17/17，默认三帧仍为 4065、4091、4009 字节。这里计算进入候选列表的数量。用 `python3 -B experiments/M65/frames.py` 复查现状，用 `python3 -B experiments/X29/live.py` 在全任务盘核对关键读数。
