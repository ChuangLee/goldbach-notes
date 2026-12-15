# AI 怎样发现自己缺的观察

## X51 · 让方法、试题和出题方式轮流成为未知对象

[B] 2026-12-15　[实验](../../experiments/X51/RESULTS.md)　[程序项](terms/X51.jsonl)　[下注和结算](../il/X51.il)

[灵感] 遇到两个旧解释时，先找一个会让下一步决定不同的局面。同时保留它们在什么约束下才会混淆。逐对看不够。还要问能否在一次实验里分清整组，能否发现候选列表本身错了，能否构造真实样本。这些问题的答案可以再次当作被检验的对象。

**改变了下一轮操作的发现。** 有一类方法，每对之间的所有最简单试题都齐全，仍须逐个排除。让底层题目的答案多一种，在上层仍只问能不能解，最坏问数从 $m-1$ 变成 $\lceil\log_2m\rceil$。把考题按它能把**整组方法**分成哪两边来生成。选择这个方向来自重考本轮的第一版出题程序。[推导与重放](../../experiments/X51/interview.md)

### 入口

```sh
python3 x/kg think blind
python3 x/kg think blind tree
python3 x/kg think blind term:probe49 term:meet-seven
python3 x/kg think run term:metagap51
python3 x/kg think run term:pair51
python3 x/kg think schema
```

| 研究对象 | 选择实际会改变的决定 | 可执行入口 |
|---|---|---|
| 定理 | 同一组分支成功时，哪份前提应重审，是否漏了并存的第二条路 | `withdraw51`、`joint51`、`survival` |
| 工具 | 能否改写回旧公式，改写公式本身怎样恢复，模型能否自检 | `cheapest51`、`guard51`、`quotient` |
| 语言 | 一次取样后还可做哪些操作，能否给出多分类决定 | `gap51`、`repair51`、`respond51` |
| 直觉 | 删去当前候选来源后，下一条灵感是否仍吃原来的输入 | `think idea` 保留 shared 链，`think blind` 追输入 |
| 验证 | 两位评审通过率、逐对分辨、各级题数全同，下一题怎样使它们意见分开 | `examine`、`metagap51`、`interview.py` |

[证过] 把初始状态、合法行动、代价和答复列给机器。它可以在任意时刻停下，只按照先前的答复采取下一步。两种方法在固定预算下能处理的所有有限确定性分类任务相同，当且仅当它们的最精细可达分区族相同。保留各个预算的变化。可以跨行共用地址时，先在地址上形成联合量，再忘掉地址。改变观察的代价时重算，不能把用过一次的原件自动复制。

### 从失败到下一轮

1. 先把最想做的动作试在旧系统。保留最强旧操作，特别是给它同样原始信息重编。外部函数只见到本来允许的输入。
2. 若目标在某群世界内改变，令程序交回失败群、竞争程序或实际子表。若所有对都能分开，保留不能同时分开的群。去掉最有利的承诺再试。
3. 首选能直接从当前原始量生成的新操作。付费问数、原始格、预先筛选、外部数论估计分账。检查改写是否等价于一个早已知道的强工具。
4. 把生成操作的程序和验证程序也放在未知位置。找它的对手，问它复用了谁的输入。新规则返回原题和未参与选择的另一批对象。
5. 凭尝试结果改方向。一个新恒等式若也在标准奇偶对手上成立，继续追哪条估计会第一次区分它。

### 读一张实验表

`python3 x/kg think blind -` 读一份 JSON。直接给实验表返回 `reach`。给 `{"old":实验表,"new":实验表}` 返回 `gap`。给 `{"system":实验表,"task":逐世界目标值,"tests":候选}` 返回 `repair`。其他操作用 `{"op":"操作名","args":[...],"param":参数}`。可直接使用以下文件。

```sh
python3 x/kg think blind experiments/X51/one.json
python3 x/kg think blind experiments/X51/change.json
python3 -B experiments/X51/systems.py --check
python3 -B experiments/X51/interview.py --check
```

- `worlds` 的顺序固定。动作是 [模式,名称,价,逐世界答复,后继]。后继可以是单个模式、逐世界的模式、终止 null。默认起点为 @。初始模式不公开，免费答复单列在 given。行动只在所有仍可能的模式下都合法时才能发出。
- `reach` 给出非支配策略及重放树。`gap` 从旧到新，同时给失去和增加的任务数、最少标签见证、每个旧策略失手的世界对。不同任务只按分组计，改类名不重复计价。
- `examine` 的世界是多份 reach 报告。默认给逐对结果与各阶任务数。付费题是“能否做成这个决定”。同一分法选答案种类最少的底层题。设置 arity 限制种类，side 取 first、last 或 both 可复验旧出题法。只看见一次通过与否。这里对有限表的能力由精确搜索给出。
- `repair` 先同时读若干新问题，然后用原来的操作。先最小化新问题数，再最小化负载。原操作另有最坏路径预算。除 [名字,答复数组,负载] 外可提供 counts 的布尔表，或 stars 的逐色次数表。选择器看原始量和目标，候选生成器只看前者。拿返回值和公开答复序列交 `respond`，从空序列开始。
- `withdraw` 取全局最小支撑，按分支登记。每次在新副本撤去一组前提，问根命题是否仍有一条可用推导。对 `survival` 只交最初成功分支名数组和历次布尔回答。反事实输入是给哪些前提开绿灯，结论只描述此推理接口。
- `quotient` 吃有理数矩阵。旧列可稀疏。base 指已付费且张满旧空间的行。`support` 验证任意问单，不送初值。`cheapest` 在自由交易维数较小时枚举最省的问单。`guard` 把旧列和新列合起来，检查已经问过哪些相容条件、还能在哪些行上验证它们共同的假设。

[数值] `think blind` 当前视图逐次读主树与程序输入，另重放固定的对象。库存数字单列。可执行程序并未对全部文献断言自动生成语义或判定真伪。真实行、隐藏程序、合成标签与抽象容量各有自己的适用域。

### 由种子到整类，由“能否”到“差多少”

- `closure` 给 `tags`（行名到标签数组）、`edges`（两端和边色）、`seeds`（两个等长行集）。固定公共行，在给定池内检验所有同样大小的补全。公开总标签频数、边色直方图和度的多重集。生成深度至多五条边的连通简单图嵌入数，另在每个外来地址 `anchors` 汇总同一行命中标签的二项式矩。`retest` 在这些题全部生成后再收逐行目标。重算种子、全补全、整张边着色图和外来问法的能力。图同构证书留在前一步。
- `resolution` 只给非负有理格上限 `caps`、最高阶 `order`、可选递增非负整数位置 `sites`（首格零）。同一组 0 至最高阶幂矩还能容许多大零格差？返回上界公式及同矩两张表。把 `polynomial` 从低到高乘各个已读矩再加 `constant`，最坏误差正好是 `radius`。这里允许格内任意实质量。只许整数、另有共因子或地址约束时，要重新把两张表实现出来。

```sh
python3 x/kg think run term:closure51
python3 x/kg think run term:retest51
python3 x/kg think run term:resolution51
echo '{"op":"resolution","args":[{"order":1,"caps":[1,"1/2",1]}]}' | python3 x/kg think blind -
```

### 实际改变现树

[数值] `think blind` 将 `inventory_only` 与已执行的试题分开。`proof` 在现树上重算，`language`、`tool` 和 `validation` 重放明示域，`intuition` 追踪当前可执行项被登记的输入。先取短帧，按第一处意外的读数追溯 `run`。不要从没有发现依赖判定两个想法独立。

```sh
python3 x/kg think blind visible rev:AG53 rev:DM52 rev:QT54
python3 x/kg think blind together o:I7
python3 x/kg think blind filters
python3 x/kg think blind force
python3 x/kg think run term:coupled51
python3 x/kg think run term:replica51
```

1. `census` 从 `rev:R0` 进入。对现有的全局极小项，先保留原来获准的分支归属，再扣已知前提。提案的附加开关 `n:` 留在单独的试算层。`visibility` 比较现在能否读出、是否能在同一局面临时加前提读出、还缺哪些输入。`uncover` 核给定读数。
2. `intervene` 允许临时撤回。`filters` 挑选共同支撑的布尔筛选器，`routes` 从初始分支及筛选答复逐段还原。`stimulus` 允许反复回到同一起点、共同置入、一次取走所有位。`identify` 核验全部答复是否能来自同一起点。两个问题的回答单位不同。预算变化时参照[同价重编](../../experiments/X51/bridge.md)。
3. `copivot` 比较同一前提在同一背景中能一起改变哪些目标。`maximal` 是可同行动的最大组，`holes` 是删去任一成员便可行的障碍。`replica` 从想要的极大组反向生成程序。一般构造与单触发构造的最坏代价见[联动](../../experiments/X51/joint.md)。现树出现冲突时，用明确的 `forbidden` 集合重建允许域。
4. `think blind term:root term:census51` 比较声明的输入，包含无轮号的叶子与运行时的整树查询。先查交集，再实际改变共同来源。旧程序在同一材料上合成的奇偶判据随适用域增长失效，见[新旧读数](../../experiments/X51/sensor.md)。

**一次完整的倒造与回验。** 取三个目标，任意两项可以一起翻转，三项却不能。每个目标只用一条含 `x` 的触发项。输出 `tasks` 可直接给其他工具。按需改 `maximal` 及 `single`。

```sh
echo '{"op":"replica","args":[{"maximal":[["p","q"],["p","r"],["q","r"]],"single":true}]}' |
python3 x/kg think blind - |
python3 -c 'import json,sys; v=json.load(sys.stdin); print(json.dumps(dict(op="copivot",args=[dict(tasks=v["tasks"])],param=v["premise"])))' |
python3 x/kg think blind -
```

### 把联动带回数学

```sh
python3 x/kg think run term:mixtures51
python3 x/kg think run term:sensor51
python3 x/kg think run term:reopen51
python3 x/kg think run term:allwalks51
python3 x/kg think run term:uniques51
python3 x/kg think run term:crossover51
python3 x/kg think run term:density51
```

- `mixtures` 找到所有整数混合都可用的公式，或清分母给两袋。问“能不能添一个函数”时，`sensor` 把成功函数写成等式和排除式。把更多真行放回来，旧函数可能全部退化为重读目标。`tilings` 与 `histogram` 从有标签分拆消去对称性，对负有理权保留整数障碍。[同一权的有效域](../../experiments/X51/jack.md)
- `continuation` 用可达行基处理任意长度的有理矩阵语言。把局部读数的乘积放在合计之前，按照最低可用次数发明观测。`bounded` 按整数容量检查无放回，`tailspace` 按真实可用的类别比较两种语言的渐近能力。实际乘积能否在数论估计中取得，与能否在输入行上计算分开记录。[四段平衡样本](../../experiments/X51/tail.md)
- `freedom` 把未读坐标、整数容量与同时平移的代价放进同一张上三角表。取实松弛时保留误差量，取整数时重交见证。下一次改变的也可以是“先标全图还是先删行”。[先后次序](../../experiments/X51/boundary.md)

[五组回看](reviews.jsonl)用 `python3 x/kg think review X51-joint invent` 只取原题，也可用 `prior`、`attack`、`transfer` 分别取查新、反驳、迁移输入。`fuse` 给回整卡。题面裁切和独立收卷分开操作。固定实验、当时版本和现树入口见 [X51](../../experiments/X51/RESULTS.md)。
