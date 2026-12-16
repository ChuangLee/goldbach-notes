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

## 前例图谱

选题时用直觉短句查 IL，从 `facts` 进已知结论，沿来源、别名和换元补查相近工作、强定理与反例。已有定位和适用条件直接复用。版本更新、不同量词、缺页和新方向联网补查。参考 [X23](research-prior.md) 和 [X31](research-X31.md)。

~~~sh
python3 x/kg recall '三态逆变换能否判定无配对填法' --work X31
python3 x/kg prior 17ade5
python3 x/kg prior arXiv:1702.05574
python3 x/kg/reuse.py rev:SCrect C4 'gain graph'
python3 x/kg prior --form fact:M67-zero.invert
python3 x/kg state fact:M67-zero.basis
python3 x/kg build
python3 x/kg/reuse.py --audit-all
python3 x/kg prior --export > /tmp/goldbach-prior.json
~~~

**查到哪一层。** `work` 汇集同稿的 arXiv 版本、摘要、PDF 和 10.48550 DOI，`traces` 保留每次出现的位置。普通 URL 保留路径及业务参数，页内锚点在原引用上。不同站点同号分开。`paper` 记录一次阅读的版本、深度和定位。`fact` 是带条件的单条判断。`direct` 列显式关联，包括边界和排除，`-k` 限制展开量。`reuse.py` 单列重名的 `aliases`。`mode` 区分编号、全词、部分命中和未命中。`local` 指向项目原件。结构匹配留在 `candidates` 中，证明规则归 `logic.program`。

**只写一份。** 文献逐一进入 [literature.jsonl](literature.jsonl)，包括只读摘要、未采用、重复发表和误命中。沿用已有 `paper:编号`。新版本或新阅读深度另给 `id,title,url,locator,access,borrow,gap,links`。`access` 取 `text / preprint / abstract / secondary`。已核实的同稿地址可放 `aliases`。调研正本是 [surveys/轮次-主题.json](surveys/X31-unify.json)，由 [conclusion.py](conclusion.py) 编译。

| 对象 | 写入和复用 |
|---|---|
| 一次调研 | `id,date,question,aliases,queries,targets,scope,next,facts`。`scope` 写查到哪里，`next` 写待补差额。`reading_log` 里的 `read / reused / pending` 分别是新读、复用、待查的卡号。 |
| 一条判断 | `id,statement,relation,locator,sources`。`scope,targets` 可从主题继承。`grade` 取灵感、数值、推过、证过。旧记录沿用句首标注，未标记保留空值。`supersedes` 指向被更正的 `fact:主题.条目`，原记录可回查。 |
| 与已有工作的关系 | `same / implied` 给换元 `"map":{"from":["paper:编号"],"via":"换元及方向"}`。`from` 列表是共同依据，自动计入 `sources`，输出为 `basis` 和换元文本 `map`。旧字符串保留文本、依据未单列。`component / analogy` 记部件和类比，`boundary / rejected` 记边界和排除，`lead` 记线索，`local` 记项目推导或计算。 |
| 复用 | IL 写 `\| fact:M67-zero.invert M67-zero.basis`。`prior`、`start`、`state` 和 `reuse.py` 读取同一判断。`form` 可选，用有序前缀项跨术语找候选。`steps` 与 `measure` 供 `grow` 和读数回放。 |

**判断潜力之前。** `think idea` 自动提示联网核对并列出已登记的后续换元线索。`python3 x/kg think novelty X97` 或 `think review X97-tools` 会看到旧记录里哪些本地命题缺对照、哪些后来被 X101 拆开处理。逐条打开 `follow`，后文可能只解决原句的一部分。按单一命题拆写。原定理换元即得，用已有 `same / implied` 与 `map.from / via`。有剩余问题时，在那一条事实内写

```json
{"contrast":{"from":["paper:..."],"via":"最接近原定理怎样代入","delta":"尚须增加哪条结论或改变哪个前提","test":"能改变判断的特例、反例或实算位置"}}
```

`from` 入原有引用图。命题对照复用阅读清单，`mapped` 列已声明的换元，`residual` 列具体差额，`gaps` 列未逐项比较的本地命题。缺少已登记原文或含间接资料的对照进 `indirect`，待查卡另列 `pending`。完整的 `think review ID` 和单表 `reuse.py --audit ID` 自带这份核对，分路题面仍只给各自输入。`ok` 只检查账目。程序既不联网也不判首创，研究者须同步查原文，复核最强定理、同构和反例后再报告范围。

**核对。** `build` 检查引用、换元和勘误链。`reuse.py --audit X31-unify` 查缺卡、漏引、漏记，`--audit-all [前缀]` 跨表核对，按新读、复用、待查、推断顺序去重。`without_ledger` 只可从引用推断。`coverage` 显示分级、结构、换元和明确依据的覆盖量。`prior --export` 导出文献位置、阅读卡、调研、结论和边，保留历史。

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

SQLite 中的 node、edge、ft、meta 可直接查询。规则本身也是节点，以 requires、concludes 表示合取超边。卡片正文以 [index.jsonl](../ideas/index.jsonl) 为准，修改后先用原有 vault 工具更新。资料包括卡片、树、文献、研究笔记、证明、M 轮结果、交接总线和上游清单。上游清单只索引已冻结的元数据与提交链接。前例索引另扫 Git 跟踪的研究文本及当前调研单，忽略通信配置。大型二进制、外部服务和未入库的历史资料不参与。`atlas.py` 的 PATTERNS 与 `prior.documents` 共同给出缓存输入，`.cache` 和 Python 缓存不提交。没有调用外部大模型、向量嵌入或云端图数据库。

## 图谱生长

[X24](research-growth.md) 把“从这个结果怎样走到下一个实验”写进调研条目。`start` 的 `growth` 列出本题可出发的节点。例子如下。

~~~sh
python3 x/kg grow -k 5
python3 x/kg start delay-grid -k 3
python3 x/kg grow M55 --to fact:X24-return.skip
python3 x/kg grow X16 --to fact:X24-sign.tail
python3 x/kg grow fact:X24-grid.det --depth 4 -k 2
python3 x/kg/test_growth.py
~~~

- 不给起点时，按至少两组记录共用且还没有阅读卡的来源列出候选。只收 arXiv、DOI 和可辨认的 PDF 地址。同一实验的多份记录合并。普通研究笔记按文件计，条数只用于安排回读次序。新卡的 `edition-of` 边使它在下次重建时退出清单。
- 给出节点编号时，沿显式有向操作广度优先搜索。默认最多 16 步，`--to` 返回一条最短路线。缺少显式路线时 `paths` 为空。每次访问至多一次，忽略已被勘误取代的节点。未指定终点时先列末端，再按深度排序。
- 在 `facts` 的条目上可添 `steps` 数组，每项包含 `from`、`kind`、`move`、`guard`。起点用已有图节点编号，终点就是本条。类型依次可用 `translate` 换元、`derive` 推导、`test` 检验、`break` 失效、`repair` 修正、`branch` 分支。写清动作和成立条件。同一目标每个起点只保留一项，过程差异放在中间条目。重建时检查引用，`prior --export` 同步导出 `grow:*` 边。路径只传递研究动作，每步的逻辑强度由本条关系与证据另定。

## 工作帧与程序合成

`python3 x/kg pulse` 用一帧读取两机状态。`python3 x/kg pulse orientation --role opponent` 单独取反例方向。`python3 x/kg adversary` 追原始对手判断，`python3 x/kg recall '共同秩权' --work M57` 召回 IL。用 `python3 x/kg weave '3&11&33/%1..600/^7' experiments/X26/rows.json` 合成同一张二值表与冲突证书。完整协议、字节预算、角色回收及离线重放见 [X26](research-pulse.md)。

## 单侧权重与两份报告

[M62](../../experiments/M62/RESULTS.md) 的两个入口都用标准库。把文件名换成 `-` 可读标准输入。以下例子分别检查同址项、从两张表求最小配对数，以及在新任务中回溯两组检验。

~~~sh
python3 x/kg weigh experiments/M62/mask.json --expand
python3 x/kg weigh experiments/M62/margins.json --margins
python3 x/kg pulse weight-audit --role opponent
python3 x/kg grow il:ec70a4 --to fact:M62-cross.floor
python3 x/kg grow --compare fact:M62-cross.nine fact:M62-cross.ten
~~~

- 多项式输入 `n` 和 `terms`。每项为 `[系数,左位下标数组,右位下标数组]`。下标从 0 开始，最左位为 0 号。系数与表值可用整数或有理数字符串。`allow` 列允许同时取两端的位置，默认空。`weights` 可用 `1000*` 这样的指示串，或左字到 0 至 1 权重的表。`totals` 为各左字下未加权的读数总和。表中缺项作零。
- 输出 `rays` 为互不相交、峰值归一的可行权重，`blocked` 为被迫取零的状态及原因。提供 `totals` 时，`maximum` 对所有可行非负权求最大值，指定权重实得值另列 `check.sum`。`check.witnesses` 给出翻位前后左字、右单项位串和两系数。`--expand` 要求 `weights`，输出布尔乘积和按无配对约束约简后的多项式。枚举 $2^n$ 个左字，适合短链。
- `--margins` 输入 `m` 为两行两列容量，`row` 与 `col` 为每个位置读 $1-$ 左素位 $-$ 右素位的两份边际和。`pairs` 是允许按这些和与容量重填时的最小配对数，`table` 是达到表，`interval` 是左上格的全部整数取值范围。`separate` 表示两份报告分别能否零配对重填。若都能而合并后不能，`cut` 给出冲突行、列、容量及强迫位置。

## M63 · 回溯与实验比较

从 `python3 x/kg grow --to fact:M63-words.full` 反查起点，或用 `python3 x/kg grow il:3fb93a --to fact:M59-share.proper` 验证 17 步长链。指定目标时默认查完整可达关系。显式深度不足时给所需长度和 depth_limit。

`python3 x/kg grow --check-values` 核对全部活跃 measure 记录。用 `python3 x/kg grow --compare fact:M63-cost.proper fact:M63-cost.strict` 查看两个数字背后变动的条件。字段、快照和测试见 [M63 回溯](research-route.md)。

## X28 · 观测表的最优值与证书

```sh
python3 x/kg pulse rough-cover
python3 x/kg price @X28-cover-bound --check
python3 x/kg price @X28-cover-bound --drop coverage
python3 x/kg price @X28-edge
python3 x/kg price @X28-next
python3 x/kg grow --compare fact:X28-cover.six_model fact:X28-cover.four_model
python3 x/kg grow fact:M62-cross.price --to fact:X28-flow.sharp
sh experiments/X28/replay.sh
```

[案例表](cases.jsonl)的每行把原问题、证书、所用事实及检查的目标相连。`build` 检验每份证书，案例内容参与缓存摘要。`pulse` 优先保留任务指定的第一份证书。`price @案例名` 重新求解，`--check` 只做代数验算，`--drop 行名` 重算撤掉该观测后的表。文件入口 `python3 x/kg price problem.json > solution.json`，随后 `python3 x/kg price problem.json --check solution.json`。标准输入用 `-`。有理数写成整数或字符串，拒绝浮点读数。

| mode | 输入和含义 |
|---|---|
| `table` | `target` 指定非负未知量上的目标，`sense` 默认 `min`，可选 `max`。`bounds` 每项含唯一 `id`、`row` 以及 `lo` 或 `hi`。可用 `price.normalize` 将正且有界的分母编译为附带缩放列的表。 |
| `uniform`、`minorant` | `target` 是逐位置目标，`cells` 每行是一条可读的线性观测，`cost` 为可选的逐行误差。最小化一致误差加权重绝对值费用。`minorant` 要求逐点不超过目标，允许负值。 |
| `margins` | `m` 是非负整数矩形容量，`row`、`col` 是 `1−左素位−右素位` 的两份整数边际总和。按共同位置自由重填，求最少双素数。先做一次最大流，若缺口不超过最小格容量就直接构造最优证书，其余交给有理规划。 |

```sh
echo '{"mode":"margins","m":[[33,8,8],[25,33,8],[8,25,33]],"row":[33,8,8],"col":[8,8,33]}' | python3 x/kg price -
```

这个三组例子最少 10 对，任何单次切分至多给 9。详见 [X28 第七节](research-X28.md)。`certificate` 节点只核输入表的有限结论，数论前提单列在 `fact` 和 IL 中。`grow --check-values` 另查测量文件与字段，`grow --compare` 在筛限不同时保留差异并不给出增量。

图谱增长后，历史阅读卡可能离开原来的 4096 字节窗口。回放时可用 `pulse.frame_for_reads(db, focus, role, reads)`，按需扩至 8192、16384、32768 字节。可指定上限。只接受该角色在新窗口内实际取到的卡，缺项时列出编号。合并仍逐份核对窗口与引用。

### M64 · 有标签的反例与分开的投影

```sh
python3 x/kg fibers
python3 x/kg fibers X27-clash --minimum
python3 x/kg fibers M61-corners --only A B C
python3 x/kg fibers M64-six --at 54 --minimum
python3 x/kg fibers M64-five --mix 1 -2 -1 1 1 --mod 6
python3 x/kg fibers M64-32768 --minimum
python3 x/kg fibers M64-real
python3 x/kg fibers M64-rolled
```

`fibers/*.json` 各记一张表。`rows` 每行是样本名、整数目标、按 `reads` 排列的整数读数。`refs` 指向图中来源，`sources` 记实验 JSON 相对路径及 SHA-256。查询时核对输入摘要，索引不执行实验程序。`python3 experiments/M64/panels.py` 复核八张表内容，更新数据后加 `--write` 重建。新表通过 `replay` 边进入 `pulse` 的对手视图。

`ambiguous` 计目标不同且联合读数无法区分的样本总数。`conditional_bits` 用表内行等权计算目标在联合读数下的条件熵。`--at` 限定该样本所在格，求最小列集时仍与全表的异目标行比较。`--minimum` 把每对异目标行的可区分列作为一条边，删除含有更小边的边，再枚举最小基数击中集和每条保留边的一对证人。返回 `null` 表示全部列也不够，零表示目标恒定。最坏时间随列数指数增长。`--mix` 按指定顺序先线性合并，`--mod` 再逐列取余。求最小列集只用原列。

可选 `contrast` 指定两个等长非空样本名列表，允许重复计数。未指定 `--at` 时同时报告各列总和、各列直方图、联合元组直方图是否相同。若各列直方图相同，`additive_lower` 是两组目标均值之差绝对值的一半，约束各读数分别作用任意函数后相加的最坏误差。重新混合会改变可用函数类。表的适用范围见 `scope`，全域结论另见 [M64](../../experiments/M64/PRICE.md)。

## X29 · 可执行的工作记忆

```sh
python3 x/kg state screen-control
python3 x/kg pulse screen-control --role reverse
python3 x/kg run @X29-transfer
python3 x/kg run @X29-collision
python3 x/kg run experiments/X29/learn.json --index 4
sh experiments/X29/replay.sh
```

`state` 恢复带版本的证据，`pulse` 成组选择读数，`run` 重放有类型的程序。`programs` 数组经 `--learn` 可抽取重复指令，再用 `--index` 选择程序。原始证据、预算实验、条件错位和短式失效例见 [X29](research-memory.md)。

## M66 · 分层定价与按需重编码

```sh
python3 x/kg run @M66-signed
python3 x/kg run @M66-collision
python3 x/kg state sector-shift
python3 x/kg grow --compare fact:M66-memory.before fact:M66-memory.after
sh experiments/M66/replay.sh
```

`bands` 用公开序号和各端因子生成相邻分组，接 `forget filter layers` 输出各层最优值、流量与整数填表。`sectors` 给逐组双标记报告，`binary` 接收固定码、带问号码或 `auto`。问号只标明选择阶段索取的位。`sectors.specialize` 从旧缺口矩阵提取变化位。输入约束、重排和跨尺度比较见 [M66](../../experiments/M66/RESULTS.md)。

## M65 · 交集矩和裁决重放

从 [交集读数与可执行裁决](research-moments.md) 进入。用 `python3 x/kg state hit-product` 恢复问题，用 `python3 x/kg run @M65-one` 验算一个乘积和，用 `python3 x/il/il.py replay x/il/M65.il` 重放四条可执行裁决。

### M67 · 按容量比较相同读数的两组

`balance` 把 `fiber` 或 `project` 后的样本变成可分组的表。`arms` 接受两份等长、非空、互斥的样本编号。分别比较每列直方图。`span 4 210` 额外把十进制起点展开成四个相距 210 的整数，跨两组一起计容量。冲突时 `valid=false`，没有极差字段。反射区间是否重合由调用方的几何条件判定。小表 `match k` 精确搜索，空集合返回 null，超出枚举预算时报错。

`invert` 对全部行、`nohit` 对指定行读取顺序为 `T0…T(2^d−1)` 的列，支持 1 至 8 位。只把各自的直方图交给反演器，不传目标标签。返回唯一有符号的零配对表与非负标记。适用范围是未指定地址的二进制字。推导与地址校验见 [M67](../../experiments/M67/RESULTS.md)。

```sh
python3 x/kg pulse site-trade --role opponent
python3 x/kg state support-price
python3 x/kg run @M67-start
python3 x/kg run @M67-overlap
python3 x/kg run @M67-sites
python3 x/kg run @M67-zero
python3 x/kg run @M67-decode
python3 x/kg run @M67-real-null
python3 x/kg run @M67-roll-null
python3 x/kg run @M67-transfer
python3 x/il/il.py replay x/il/M67.il
sh experiments/M67/replay.sh
```

[对照组](controls.jsonl) 显式列出任务中必须一起传递的证书、程序或样本。`state` 和 `pulse` 读同一快照。检查 `header.controls.complete`，为假时按 `ids` 一起扩大预算。紧张时可复用同一适用条件 `control_scope`，保留每项版本和复现入口。观察值的完整性单独由 `observations` 给出。[集合召回](https://arxiv.org/abs/2607.24165)按整组覆盖计数。

[数值] [冻结回放](../../experiments/M67/frames.json) 在 M67 开工版本的四个任务、四个角色上重放，覆盖包括核心、已登记数值、工具、动作和全组对照。4096 字节下旧分配完整 0/16，整组分配 14/16，再提取公共条件及缩短引用达到 16/16。3072 字节只能完整交付 6/16，十帧明确标缺。四个任务参与了策略调整。`frames.py --freeze` 输出当前快照的成本，保留原有 `costs.json` 可独立重放旧样本。`team.py` 在新增任务上分别复核正向价格、反向反演与对手置换，按当前证据合并。

索引提交前会再核对输入摘要。若构建中途发生新文件暂存等变化，丢弃本次临时库并自动重建一次。连续两次变化会报错，旧快照保持可读。格式错误直接报告。

## X30 · 两个报告能否共享同一个赋值

用 [同一向量上的双周期](research-X30.md) 复现从单模零解到联立正下界的例子。用 `python3 x/kg state joint-periods` 取交接，`python3 x/kg run @X30-join` 给出两行价格及达到它的赋值摘要。只想判正可用 `@X30-cuts`。任意一对周期可从 `reflect` 接 `independent`，乘积表不合格时结论仍是未知。不同偶数的存在性搜索要同时记录总尝试、入选数、命中数及不同偶数数。

普通边际用 M66 的 `layers`。有公开标记时可从 `panel` 接 `ladder`、`rankladder` 或 `opengrid`，再接 `relabel`、`seal` 和 `levels`。相邻形状可用 `chord`。撤去标记用 `shed`，后接 `cut8`。见 `python3 x/kg run @X30-primary` 和 `@X30-shed`。

`python3 x/il/il.py judge X30` 核对实验计划、问句、整数条件和裁决。`python3 x/il/il.py replay x/il/X30.il` 重新执行绑定了 expect 的程序。用 `sh experiments/X30/replay.sh` 重建算术读数并与保存的结果逐项比较。

在 M67 的整组对照上需要自动补齐时，用 `python3 x/kg pulse joint-periods --bytes 3072 --expand-to 4096`。只在已登记的数值或对照不齐时增加预算，每次至多翻倍。达到上限仍有缺项则报告编号。省略 `--expand-to` 仍严格使用初始上限。

## X32 · 根据前面的回答选择下一次观测

[两种否定的价值](research-X32.md) 给出偏序的构造、两种回答接口的必问点和新样本成本。相同选点程序可作用于单张表或整批的逐点最小值。保持顺序的条件须在当前任务上核对。下一次观测只用已取得的回答。

~~~sh
python3 x/kg state query-order
python3 x/kg prior --form fact:X32-order.lift
python3 x/kg frontier experiments/X32/example.json
echo '{"axes":[["divides",[6,12,18,36]]],"policy":"balance","tape":"10"}' | python3 x/kg frontier - --next
~~~

`--next` 返回候选点和各答复应追加的位。完成时 remaining 为零。完整重放给出每点的状态、三态必问点和只问中间层的分组证书。轴为 subset、divides、up、down 的有限直积，原坐标按细化方向排列。见 [X32](../../experiments/X32/RESULTS.md)。

## X34 · 统一项与可执行区别

[开工、内存包与语言](research-X34.md) 和 [算术实测](../../experiments/X34/RESULTS.md)。默认入口只读，按名称输出原始项及后继。`think pack` 输出文本包，`think unpack` 解码。词元计价另用 tiktoken。`think run` 只在指定了登记操作时求值。

~~~sh
python3 x/kg think
python3 x/kg think idea '同样的物理位置能否在放大以后重复使用' --alias fact:M67-packing.sites --bytes 8192
python3 x/kg think run term:coarse
python3 x/kg think run term:refine
python3 x/kg think follow il:652a76
python3 x/kg think pack --tier front
python3 x/kg think audit
~~~

取换元参数用 `think match term:inverse`。测试当前可续算的状态用 `think run term:tree-state`、`think run term:branch-state`。一个预算内只保留对下一步有用的区别。证据的原始地址保留，可用 `think get 编号 --raw` 逐一取回。

## X35 · 将提问和中断也作为研究对象

[五个操作及输入例](research-X35.md) · [同址测试、最小反例和选择器合成](../../experiments/X35/RESULTS.md)。`python3 x/kg state interrupt` 取数值和条件。`python3 x/kg think run term:first-site` 给下一地址，`term:break6` 给出做完再切换的额外代价，`term:hierarchy` 直接在两份子问题摘要上计算 64 层。

## X36 · 按已选操作补齐前例和后继

[输入与重放](research-X36.md) · [完整试验](../../experiments/X36/RESULTS.md)。有明确操作时用 `python3 x/kg think prepare --compact term:query`，完整块分次取，原页从 `think unpack` 解码。正观测取 `think cues`，共同决策取 `think run term:reader-keys`。全图判断包随主干增长，使用 `--tokens 128000 --literal-claims` 保留 IL 和 fact 的判断原句，超限会写出实测长度。

## X37–X42 · 先选题，再选择投入

交接用 `pulse`。还没有题目时，`open` 直接读，`horizon` 看改变过的方向，`laws` 看哪些前提反复出现。原句随来源而换，三个入口都不按旧指标给题目打分。已有灵感可从 `idea` 起步。

~~~sh
python3 x/kg think open --turn 0
python3 x/kg think open --turn 1 --bytes 96000 --read il:114c0f
python3 x/kg think horizon
python3 x/kg think laws
python3 x/kg think idea '同一个偶数能否在给定的一批不同的表里同时出现' --alias rev:M34a
python3 x/kg think laws term:base42 term:center42 term:shift42
python3 x/kg think run term:meet-four
python3 x/kg state many-sums
~~~

[无题选材、方向取舍和共同改写](research-X37.md) · [从一张表到整族与短程序](research-X38.md) · [量词换序与递推](research-X40.md) · [共同目标、首次失败和下一步](research-X42.md)。`open` 的历史原文有自己的状态与时点。`↳` 后的更正、试验、回顾随原句取回。`think get 编号 --raw` 查原件。`think run` 仅执行显式选中的登记运算。建议、条件与未核题录各自保留。

`think pack` 的默认 `mind` 仍取所有判断字段和全部文献卡的阅读状态、可用处、限制。`--papers primary` 排除二手题录，`--papers text` 只带正文和预印本卡，`--papers none` 只移走文献卡。三者均保留全部 IL、调研判断、方法、工具、程序、项及所选行之间的连接。包头列出省去的文献类别。完整出处留在 `think get fact:编号 --raw`。词元计价用含 tiktoken 的 Python，超限直接返回实测值。读整包前给当前推演留出空间。

~~~sh
python3 x/kg think pack --papers primary --tokens 150000 > x/kg/.cache/primary.txt
python3 x/kg think pack --papers text --literal-claims --tokens 150000 > x/kg/.cache/literal.txt
python3 x/kg think unpack term:meet-two fact:X42-eight.failure < x/kg/.cache/literal.txt
python3 -B experiments/X34/context.py --tokens
~~~

### X46–X49 · 让评估产生新试题

[固定字典的价与容量](../../experiments/X46/RESULTS.md) · [角色输入和交接](research-X49.md) · [最少观察的推导](../../experiments/X49/shadow.md)

```sh
python3 x/kg think review
python3 x/kg think review X49-R
python3 x/kg think review X46-J attack
printf '%s\n' '{"question":"旧试验全过的错误规律会是什么？"}' | python3 x/kg think review - invent
python3 x/kg think lift experiments/X46/example.json
python3 x/kg think panel experiments/X49/reviews/rare-transfer.json
python3 x/kg think run term:probe49
python3 x/kg think run term:probe49-left
python3 x/kg think run term:probe49-right
```

`think review` 读 `reviews.jsonl`，四种简报只发所需输入，不启动智能体。`think panel FILE|-` 接受 `{"worlds":["a","b","c"],"tests":[["x",[0,1,1],2],["y",[1,0,1],3]]}`。每题按列给出所有候选的可比较预测，末项为负载，缺省 1。可加 `"peak":2` 限单题上限、`"minimize_load":true` 在最少问数内再降总量、`"against":"a"` 仅判这一条。`complete=false` 时保留了分不开的相关候选，返回问题集只分开题库内可区分者。穷尽求解适合小表。

`think pack` 的词典在引用地址达到 4000 时将该行完整边表保留原文，别的行仍可用短地址。用 `think unpack` 读取，不跨快照复用行号。词元紧时用 `--papers text` 保留全文与预印本卡，或 `--papers none` 保留判断和操作再逐项取出处。文献卡号写 `reading_log`，待研究的问题与排除理由可另放 `reading_notes`。

## 从不可区分的世界出题

用 `python3 x/kg think blind` 取现树上的题和固定材料上的对手。`inventory_only` 只计库存。取 `think blind visible rev:AG53` 看哪项输入缺失，`think blind together o:I7` 看同一背景下不能同时改变的任务组，`think blind term:root term:census51` 看两条推演的共同原件。`think blind -` 接 JSON，输出分组、反例、新公式或干预计划。[操作与输入格式](research-X51.md)　[按问题找实验](../../experiments/X51/RESULTS.md)　[算子表](operations.json)

高密度工作包可先用 `python3 x/kg think pack --papers none --tokens 128000`。保留 IL、判断、工具、程序、规律、项的指定字段和包内关系，独立文献卡回到图谱查。相同适用域、相同文献字段允许反向指到已出现的槽，编号和边仍各自独立。用 `think unpack` 恢复。词元依 `o200k_base` 实测，预算约束整个输出，随内容变化重测。仅需开题时用 `think open --bytes 96000` 或 `think pack --tier front` 给推演留空间。

### X103 · 随前例库增长保留可读的地址和对照

超过字节限额时，`think pack` 摘要的 `prefix` 表示借用上条地址的前若干字符，`pack.parse` 还原全名。`decisions` 和 `mind` 超限时再试已有的单次替换词典，`mind` 保留 IL、事实的原命题和边。显式预算仍不够就报告所需空间。定向 `pulse` 在整组读数和对照仍放不下时，把认领清单换成带校验值的指针。完整清单读不带任务的 `pulse`。
