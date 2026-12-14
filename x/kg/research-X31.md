# X31 · 调研结论跨轮复用

## X31　从同一个判断到下一次操作

[数值] M67 换了叫法之后重走了 M54。沿原始判断 `il:19787d` 回查，可以直接得到 [M67 的换元](surveys/M67-zero.json) 和 [M54 的输入条件](surveys/X31-unify.json)。没有旧编号时，也能用算子本身找候选。

~~~sh
python3 x/kg prior 19787d -k 2
python3 x/kg prior --form '["nonnegative",["tensor",["mat",[[0,1,0],[0,0,1],[1,-1,-1]]],"$n"]]'
python3 x/kg prior --form fact:X25-rectangle.cycle
python3 x/kg state fact:M67-zero.basis
~~~

调研表是结论正本。[编译器](conclusion.py)把主题默认值、阅读定位、旧状态前缀和新换元写法还原成同一个对象。[字段与入口](README.md#前例图谱)供两机共用。IL 可以写 `| fact:M67-zero.invert M67-zero.basis`，从新判断查旧结论。也可以从旧 IL 行反查哪些结论用过它。发布新版本只需沿已有 `supersedes` 查到有效后继，旧编号仍能打开当时的内容。

`sources` 包括引用、对照和换元输入。`basis` 只列明确标出的共同依据。图里的 `map-input` 指向该集合的成员，合用的几项留在同一个判断中。同一论文可以有多个阅读位置。M67 的基结论只取一张卡时返回第 5.3、5.4 条所在的 `paper:M67-ABbasis`，仍保留同稿 5.9 的引用。旧换元没有标出具体输入时，`basis` 为空。`grade` 表示项目状态，旧记录没有状态就留空。引用与派生的区分沿用 [PROV-DM `5.2](https://www.w3.org/TR/prov-dm/#component2)。

### 结构候选和适用边界

[推过] 有序前缀项沿用项目的操作树写法。`$` 变量按首次出现编号，保留重复、次序和字面常数。`mat` 为整矩阵，`compose` 在所有操作数均为整矩阵时按从左到右的乘积求值。普通算子不额外化简。M54 登记下面两个矩阵的乘积，M67 直接登记右边的矩阵。输入按 $1,x,y$ 排列，输出按 $L,R,D$ 排列。

$$
\begin{pmatrix}1&-1&0\\0&0&1\\0&1&-1\end{pmatrix}
\begin{pmatrix}1&0&0\\1&-1&0\\0&0&1\end{pmatrix}
=
\begin{pmatrix}0&1&0\\0&0&1\\1&-1&-1\end{pmatrix}.
$$

[推过] 第二组对照只匹配一个操作，即闭路乘积为单位元。X26 的二元平移没有非单位元的不动点，[Rybnikov–Zaslavsky 引理 5.2](https://arxiv.org/pdf/math/0210052#page=9) 覆盖其可满足性，另见[置换游戏定理 1](https://arxiv.org/pdf/1608.06661#page=4)。X25 的四环斜率只能给线性部分。映射 $t\mapsto t+1$ 的斜率为一，截距阻止整点不动。这个反例只针对抽掉截距的操作。

`candidates` 单列同形项，各自保留原来针对谁、依据和范围。查询不产生图边。检索设计参考 [Tangent 摘要](https://arxiv.org/abs/1507.06235) 的表达式查询和 [SKOS `10](https://www.w3.org/TR/skos-reference/#mapping) 对相近映射与精确映射的区分。当前只有这两组共四条显式项，测的是已标注结构的重找能力。下一步从未见问题的原始输入式出发，记录漏标、错配和实际改变的操作。

### 全局回放

[数值] 以 `328d94f` 的 [61 张表、49 个任务](../../experiments/X31/before.json) 为固定集合，和[更新后](../../experiments/X31/after.json)逐项比较。旧 456 条结论的原字段摘要相同，来源按集合排序，新分级、换元依据和结构标注单列。检索分母是明确登记的引用。角色帧按 4096 字节计算，必要组沿用 X29 的目标与核心输入、读数、首个动作和工具。

| 回放对象 | 原来 | 现在 |
|---|---:|---:|
| 182 条 IL 行反查已登记的引用，前五命中 | 15/228 | 228/228 |
| 单查和批查各自保留的换元 | 36/36 | 36/36 |
| 任务摘要、状态、完整证据卡各自保留的换元 | 0/36 | 36/36 |
| 四角色必要组完整 | 172/196 | 196/196 |

[数值] [同价实验](../../experiments/X31/policy.json)在旧提交上固定每张卡的成本，单独切换选择次序。去掉无登记数值任务的特殊分支，统一用 X29 的顺序。148 帧中原来 124 帧齐全，统一后全部齐全，角色材料保持 148/148。代价是八帧各少一条可选结论，总数 187 → 179，合计字节 552609 → 552791。其余 48 帧原来已用该顺序。短帧中只投影数值时，用编号读完整状态。复用时可查 `reuse.py --audit-all` 的 `coverage` 查看未标明依据的存量。

[数值] [同步 M66 补记后的全库](../../experiments/X31/live.json)含 63 表、479 条判断。187 条 IL 反查的 236 对引用全部进入前五，五个入口各保留 43/43 个换元。268 条有显式状态，6 个换元注明具体共同依据。其余结论仍可按原文和来源查回。已有 11 表只有引用可供反查阅读范围。

### 复现

~~~sh
python3 -B x/kg/test_conclusion.py
python3 -B x/kg/reuse.py --audit-all
python3 -B experiments/X31/audit.py
python3 -B experiments/X31/audit.py --live
python3 -B experiments/X29/live.py
~~~

默认按旧清单复查，`--live` 读当前任务和新表。字节数随在途任务和 IL 内容变化。单独重建历史基准时，从项目根目录运行以下命令，无需切换分支。

~~~sh
base=$(mktemp -d)
git archive 328d94f | tar -xf - -C "$base"
python3 -B experiments/X31/audit.py --freeze "$base" | cmp - experiments/X31/before.json
python3 -B experiments/X31/policy.py "$base" | cmp - experiments/X31/policy.json
~~~
