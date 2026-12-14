# x/kg · 为下一轮研究提供上下文

从仓库根运行。Python 3.9+，标准库 SQLite 须启用 FTS5。无网络、模型或服务端依赖。默认只读研究材料，索引写到本地 `x/kg/.cache/`，输出是 JSON。

```sh
python3 x/kg start -k 4
python3 x/kg start mark -k 1
python3 x/kg sources rev:MK20
python3 x/kg next --history
python3 x/kg find '模三 六步'
python3 x/kg find cut:C6
python3 x/kg bridges F29
python3 x/kg audit
python3 x/kg/test_atlas.py
```

**历史入口。** 收到 [A] 的 [R11](../rev/gen/R11/x01all.json) 后，主攻问题移到 [X14–X15](research-shift.md)。在同一批补数上，同时读最早被哪一段小素数删掉、带着多少枚中等素因子。要找到一个能限制两者联合变化的操作。X06 的逐目标响应经 X08 扩到容量约束，用补表把下界转成上界。原双标记修正保留在 X10。

```sh
python3 x/kg start pair
python3 x/kg drift
python3 x/kg why X14
python3 x/kg erase x/kg/split.json --upper
python3 x/kg ladder 9 --gates 2 4 6 --brief
python3 x/kg signal
python3 x/kg shadow --n 14400 --period 30 --pairs 3 --background 4
python3 -m unittest discover -s x/kg -p 'test_*.py'
```

[探索记录与复用来源](research-shift.md)中，X07–X09 是三列绕数、整表擦除及四列临时格子，X10–X13 记录两条充分条件和一组反模型，X14–X15 区分历史读数与新门槛。`drift` 默认只读 R11。加 `--path` 时传入各阶段的 [名称,白票数,蓝票数] 数组。`erase` 的输入给三套边际和完整格子容量，不给原始权表。`--upper` 对补表运行。`start gates` 和 `start recipients` 分别给出正向工具和反例分支的下一问。

## 全局观察与旧图回放

```sh
python3 x/kg observe
python3 x/kg observe rev:MK20 --without o:MKcenter
python3 x/kg next --without o:MKcenter
python3 x/kg observe rev:EV19 --at 53b593f --seed R19
python3 x/kg start rows -k 1
python3 x/kg start residual -k 1
python3 x/rev/gen/X21/replay.py
python3 x/rev/gen/X21/relay.py
```

`start` 的 `attention` 把目标局部的待补路径与全图选题放在一起。`parallel` 给其他选题建议。用 `observe` 取完整证据。

| 能力 | 机器入口与边界 |
|---|---|
| 共同障碍 | `routes.top` 按最小待补集合计数。`packing` 给一组最多的两两无共用前提路径，`hit` 给一个能阻断全部路径的最小前提集。两者分开求，只比较登记的叶名。 |
| 操作检索 | `hypotheses.contacts` 在不同 IL 文件间找共享动作和变化项，排除直接回复或引用的行对。`--seed` 取 IL 文件去掉扩展名的名字。争议在 `contests` 单列。 |
| 反事实 | `observe --without` 可重复，禁用指定的未补输入。`--assume` 和 `--world` 先决定环境。已满足时 `active=true,hit=null`，全部被挡时 `paths=0`。`next --without` 移除相应路线对选题的贡献，允许选择尚无充分路径的项目。 |
| 共同结构 | `finite.cross` 给不同文件触发的换序试验，`pooled_collision` 给同值异果的两行，`minimal_extensions` 搜索预选坐标中最少还需增加几项。三素数指数取 0 到 3，丢行记 null，常数单项式记 [0,0,0]。 |
| 旧题复活 | `hypotheses.revisit` 按重开条件里的动作匹配较晚的 IL 文件。时间取该文件对应轮次的首条结果，`park_ref` 可补早期共用交接名。重开仍需独立证据。 |
| 偏差检查 | `bias` 给方向分布、未被开放项目直接点名的前提和禁用首要缺口前后的全图优先项。用 `other_root_focus` 检查本轮是否又选中同一族。 |

[旧图回放](../rev/gen/X21/replay.json) 只从相应提交取模型、树、切集、任务、事件、总线及 IL 数据，使用当前的解析器、词表和算子。无需切换分支。53b593f 时 EVcenter 出现在 4/4，R19 的文字匹配把 X19、X16 排在第 5、6 位。补充的换序试验由 X16 的标记与 R19 的 μ 触发，最小见证是 q²。标记解释为删一枚指定因子，sf 为平方自由投影，sign 为保留偶次数，thin 为去掉含指定因子的行。算子解释由研究者提供。历史重放检验检索和组合能力，前瞻命中率留给没有读过答案的新轮次。b52a54b 时禁用 MKcenter 剩 MKsecond。be4cc7e 时 M50 和 R19 进入同一组候选。

[本轮闭环](research-interval.md) 从保留素数名字得到布尔区间，再用固定层价格降低重复标记的优先级。另取 [X17 与 R19c 共用的列](research-rows.md)，按最小因子重排，正向产生两种二阶矩和上尾条件，反向给[短除数的正交残差](research-rows-sieve.md)。复核 `rev:RFbase` 时保留 X17 宽区间。把结果写回 IL、条件树、坐标和任务，再用 `observe` 查看共同输入。

## 按缺口反查文献

用 `python3 x/kg sources rev:MK20` 先列出默认环境下的各条最小待补路径，再沿每项前提给出资料和适用缺口。`without_paper` 指本表尚未登记资料的前提。直接查询 `rev:MKjump` 这类诊断节点也可以。资料表在 [literature.jsonl](literature.jsonl)，按 `input`、`method`、`countermodel`、`limit`、`lead` 区分已用部件、借用方法、对照模型、适用限制与待查线索。`access` 记录查到的材料层级。每篇的 `gap` 记录还缺什么。引用边不会自动满足条件树的前提。

## 研究调度

1. `next` 返回建议、正在处理的任务、搁置理由、最近 [B] 自检和此后的未闭合认领。`start <id>` 合并任务、原始路径、文献编号、结构迁移候选与目标邻域。用 `find src:M9` 读来源，用 `find bus:150` 看另一台机器的复核。
2. [projects.jsonl](projects.jsonl) 的每行有方向、世界、目标、输入、问题、成功信号、停止条件和重开条件。并行挑选按尚未覆盖的方向、目标、直接点名的单个前提最多覆盖多少根路径、未覆盖的世界、是否接到 H1/H2、双世界及反例方向依次比较，同分按任务 id。`next` 只给建议，保留直觉跳转。方法取自 [A] 的 [复盘](../rev/meta.json) 和 [MAP-Elites 的多样性思路](https://arxiv.org/abs/1504.04909)。当前在有限任务中选互补方向，未训练评分模型。
3. `record <id> claim|release|park|reopen|finish <证据节点> '理由'` 追加 [事件](events.jsonl)。支持从 open 认领、暂停或完成，从 active 释放、暂停或完成，重开暂停项须换一条证据。程序核对节点和状态，是否实质改变判断由研究者决定。与总线分工，记录项目内的选择，不代发双机认领。`next --history` 回放。新增任务直接追加 JSONL。当前暂停给 G15 加步数和扩写指定圈目录，保留各自重开条件。`slice` 已完成的分离例继续输入 `pair`。
4. 做完一轮，优先保存**能改变哪一步选择**的证据。能否更换一个最小前提，使原来相同的两条路线分开？能否保持其他条件，把唯一失败移到另一位置？同一操作移到另一尺度还成立吗？旧表里没有分离见证时保留未知。沿用 [七轮自检](../../AGENTS.md)，这里的任务事件不占 M 轮。

## 比较不同假设

```sh
python3 x/kg impact abc
python3 x/kg why G18 --n 98 --assume near-fixed
python3 x/kg why gb --n 100 --assume near-fixed
python3 x/kg why G00 --n 100 --assume near-fixed
python3 x/kg gap G12 G10 --assume large-coprime --assume a1
python3 x/kg why rev:R0 --assume o:OL4 --assume o:MLB
python3 x/kg world --world W4 --world W6 --assume large-window
python3 x/kg why X01
python3 x/kg equiv
```

- [model.json](model.json) 明列工作假设、互斥组、逐偶数路线和额外规则。多个 `--world` 取并，替换默认 project。可显式再加 `--world project`。`--assume` 与 `--drop` 均可重复，后者优先。project 借用 abc、Siegel、GRH 和 [A] 标为 k 的叶。W0 不借入，W1 借 abc 与 Siegel，W2 借 GRH，W3 假定当前偶数有解，W4 假定无解，W5 标记正常底表，W6 排除 N09 的大规模同向伙伴。F22、F24、F25 等无前提条目表示可直接调用相应恒等式。
- `gb` 指当前偶数，`rev:R0` 指充分大，`G00` 指从 4 开始的全称。三者分开。`--n` 只检查整数范围和模三分支，`near-fixed` 须另外提供。没有传入 N 时，`mod3` 保持未定。G18 的输入必须沿用 [指定算子](../ideas/notes/rotations.md)。其他条件继承卡片的完整阈值、母体和同参约束，作为原子输入。程序不会替人估计这些量。
- 采用 [de Kleer 的 ATMS](https://dekleer.org/Publications/An%20Assumption-Based%20TMS.pdf) 的最小环境与不相容集。`supports` 是结构前提，`missing` 是当前环境下仍可补的极小集合，`[[]]` 已满足，`[]` 当前没有允许的补法。`gap A B` 的 only_left 指在当前前提上最少增加什么恰能调出 A 而调不出 B。这里的“调不出”只涉及登记的规则。`impact` 撤销一个已借入的前提，追踪可用性和极小缺口变化。相互矛盾时返回冲突集。
- 导入 [反向树](../rev/spec.json) 的 AND、OR 和根。o、c、k 叶分别以 `o:`、`c:`、`k:` 开头，GRH 单列为 grh。x、n、e 依照上游的剪枝语义处理。根再与 [最新存活割集](../rev/cuts.jsonl) 取交，保留已借条件的来源。`cut:C6` 是 [A] 七个精选方向中的第六个，`C6` 是 [B] 首达矩阵条件树。`N05` 和 `src:N5` 也分开。`G12` 的两种预算不可混搭。`G15` 保留逻辑入口，其步数增益已被复核否定。
- [equations.json](equations.json) 分作用域登记等式。[同余闭包](https://arxiv.org/abs/2004.03082) 只对已登记的基项合并相同函数的等价输入。历史模型读数相同、文献共引和结构相似均不会触发逻辑合并。未做任意公式的自动等价判定。

## 如何让项目管理改变数学问题

```sh
python3 x/kg panel 1
python3 x/kg panel 2
python3 x/kg panel 3
python3 x/kg transfer OL4 WZ3 MLB
python3 x/kg band --r 5 --q 3 --s 7 --h 2 --rows 1 11 41 51 --target 136
```

- [M42](../../experiments/M42/RESULTS.md) 把“最少补什么”带进 `gap` 和 `panel`。在 [历史判别表](../rev/kill.json) 上，用两行的异或支撑作为待命中的集合，去掉支配项，记忆化求精确最少列数。参照 [最小测试集](https://epubs.siam.org/doi/10.1137/0906067)。34 列中区分 11 个单条件只需 4 列。计入常真、常假及至多两项、三项的合取，分别需要 12、21 列。旧的 4 列会把 OL4 与 MLB 的合取混同于 CN3s。选列只保留给定表内的区别，不能当成对新尺度的验证。`audit` 另列不同表之间的分离证据。
- [M43](../../experiments/M43/RESULTS.md) 直接变成 `transfer`。在同一张表内，先筛只差一项的列，再找移动失败位置时牵动其他条件最少的两列。`16384|0.3` 的 01、00、02 号列在另外八项读数上相同，分别单独失去 OL4、WZ3、MLB。`16384|0.1` 与 `65536|0.1` 的列里看不到 MLB 单独失败。只报告旧表中的见证，尚未给出真正的模型间变换。
- `audit` 同时核对 [R6 生成器](../rev/gen/R6/kill.py) 的 Bstar、Bstar_cell、[R8 摘要](../rev/final.json) 及分组程序。以 C6 为例，逐点最优 0.3802，分组最优 0.4248。迁移同一分组程序时取后者。
- `response` 把任意列距和多个共享倍率一起读，给出列系数或改写见证。`band` 实现 [X05](research.md) 的逐目标线性响应。`locked=true` 表示任何满足三套边际的线性差都改不了目标。否则返回一个稀疏有符号改写，需另核可用权和整性。输入是抽象行标签，示例没有选取算术样本。

## 存储和边界

`build` 重建，`stats` 检查内容哈希并在变化后自动重建。`find` 采用 [GraphRAG 的局部检索思路](https://microsoft.github.io/graphrag/query/overview/)，中文双字、英文词和公式词通过 FTS5/BM25 召回，按有类型的边扩展 0 到 3 跳。`via` 中 `^` 表示逆向，分数只用来决定上下文顺序。`bridges` 将 [ports.jsonl](ports.jsonl) 登记的输出与需求配对，默认跳过已有直接卡片关联，`--linked` 可包含它们。保留两端的适用条件，匹配本身只生成问题。

SQLite 中的 node、edge、ft、meta 可直接查询。规则本身也是节点，以 requires、concludes 表示合取超边。卡片正文以 [index.jsonl](../ideas/index.jsonl) 为准，修改后先用原有 vault 工具更新。资料包括卡片、树、文献、研究笔记、证明、M 轮结果、交接总线和上游清单。上游清单只索引已冻结的元数据与提交链接。历史原始日志、大型二进制、未登记的全文和外部服务均不参与。`atlas.py` 中的 PATTERNS 给出缓存输入，`.cache` 和 Python 缓存不提交。没有调用外部大模型、向量嵌入或云端图数据库。
