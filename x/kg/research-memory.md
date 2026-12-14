# [B] X29 · 可执行的工作记忆

## X29 · 对照、动作与留出重放

[B] 演算入口 [X29](../../experiments/X29/)。把研究动作分成两种记录。IL 保存猜测、结算和下一次变异，`proc:` 保存从限定输入到读数的程序。`state` 取可恢复的事实与程序，`pulse` 选择这一步读哪些。图谱沿 `uses`、`calls`、`replay` 和 `grow:*` 连回反例、前例与来源。

### 一　恢复一项任务

```sh
python3 x/kg build
python3 x/kg pulse screen-control --role opponent
python3 x/kg state screen-control > x/kg/.cache/x29-state.json
python3 x/kg state screen-control --check x/kg/.cache/x29-state.json
python3 x/kg state screen-control --since x/kg/.cache/x29-state.json > x/kg/.cache/x29-delta.json
python3 x/kg apply x/kg/.cache/x29-state.json x/kg/.cache/x29-delta.json
python3 x/kg state fact:X29-screen.reduce
python3 x/kg prior '程序性记忆'
python3 x/kg grow fact:M62-cross.price --to fact:X29-screen.flip
```

- `state` 的 `cards` 按稳定编号寻址。数值带指标、目标、参数域、文件、SHA-256、取值路径。装载时逐一检查，已被勘误的输入须换成后继。`header.compare` 只在指标、目标和参数域相同才给出差值。`moves` 是起点、操作种类、终点、变换、适用条件。`proc:` 记录输入输出类型、展开指令和摘要。
- `pulse` 的 `observations` 指任务在 `uses` 中直接点名的活跃数值。优先同时放入原始事实卡，目标、动作或工具装不下时再提取共同目标和域，写进 `measurement_base`。短卡载荷依次为指标、值、目标的其余字段、域的其余字段、完整范围。`memory.readings(view)` 还原五项。原句、来源与文件位置按编号回到 `state` 读。标量比较区分零、假和缺项。
- 整组仍放不下时报告 `complete=false` 及缺失编号，避免读到一半对照。`pulse.frame_for_reads` 可以按指定编号扩大预算。`fuse` 复核实际引用。无直接数值的任务沿用 X26 的排序。工作帧与持久状态各有摘要，差分只应用于同一任务、角色及确切的旧摘要。

### 二　预算实验

[数值] [成本快照](../../experiments/X29/costs.json) 固定了当时的头部、候选编号和 UTF-8 字节数。只在 M62 的 `weight-audit` 调整选择策略。枚举成组读数、IL 动作、工具和角色材料的 24 种顺序，覆盖 2560、3072、3584、4096、4608 字节。先按 4096 内齐全帧数和角色材料计分，再按全预算表现、替换数打破平局，同分取首项。采用 `read move tool role`。在 M63 两个保留任务 `boundary-trade` 和 `mark-words` 上按四角色各跑一次。

|4096 字节|M62 齐全|M63 齐全|M63 数值卡|M63 被替换卡位|
|---|---:|---:|---:|---:|
|原次序|0/4|2/8|5/12|0|
|只把读数提前|2/4|6/8|12/12|15|
|选择出的次序|4/4|8/8|12/12|18|

齐全要求核心对象、全部直接数值卡、首条动作和首个点名工具都可见。核心含目标，主导和对手还需要对手世界，有登记案例或程序时各保留首项。计数衡量材料可用性。8 个帧来自两个任务，读数卡位按角色重复计。替换只作用于本次视图。[原始评分](../../experiments/X29/frames.json) 未用后加的共同条件压缩。`frames.py --live` 重新取当前卡片费用，`live.py` 另测包括压缩的现行端到端流程。保留旧快照，避免总线变化改写历史比较。

### 三　把操作编成程序

```sh
python3 x/kg run @X29-transfer
python3 x/kg run @X29-drop
python3 x/kg run @X29-collision
python3 x/kg run experiments/X29/examples.json --learn > x/kg/.cache/x29-library.json
python3 x/kg run x/kg/.cache/x29-library.json --index 4
python3 x/kg run @X29-transfer > x/kg/.cache/x29-receipt.json
python3 x/kg run @X29-transfer --check x/kg/.cache/x29-receipt.json
```

[程序表](procedures.jsonl) 存平坦指令、签名、摘要、适用条件与引用。`call` 在执行前静态展开，展开后至多 64 条，输入输出必须从 `start` 通到 `reading`。图谱构建只读程序表并核对展开。解释器接受固定操作及登记案例，不把输入当作脚本执行。`--check` 在当前环境重算整份回执。局部程序包只解析自己的定义。

- `panel key split [flip] control forget` 建立同一偶数的地址、组别、两端标记和对照。`forget` 之后只传容量和两份边际。`case` 直接读取已有报告。`filter couple price` 过滤、联立、汇总。`eligible=0` 与存在合格表但价格为零分开记录。
- `table drop solve` 从可验算的约束表删除一条具名约束后求解。`fiber project separate` 在反例表中只保留选定列，定位同读数异目标。指令类型见 [procedure.py](procedure.py)。
- [数值] [八个程序](../../experiments/X29/examples.json) 覆盖四个算术对照与四张 X28 表。逐一尝试跨程序重复的连续段，计入定义和调用开销，选出 `cut8 = filter(8) couple price`。紧凑 JSON 的定义加程序从 705 到 603 字节，逐个核对展开和运行结果。换到未参与提取的 X28 三行三列表得 10，换到 33554754 得 4282。[迁移记录](../../experiments/X29/learn.json) 使用名字 `cut8`，命令行自动学习默认名 `p`，名字影响字节计数。

复用动作参照 [Agent Workflow Memory](https://arxiv.org/abs/2409.07429) 和 [Stitch](https://arxiv.org/abs/2211.16605)。本次程序归纳只枚举无参数连续段。前例、差别和下一步保存在[记忆调研](surveys/X29-memory.json)。

### 四　先让对照攻击结论

[数值] [冻结方案](../../experiments/X29/plan.json) 从 $N=2^{25}+d$ 取连续偶偏移。发现段 258 至 288，验证段 290 至 320，留出段 322 至 384。令 $h=30030$，取 $x$ 为 $[\lfloor N/4\rfloor,\lfloor N/4\rfloor+\lfloor N/32\rfloor-4h)$ 中的奇数，两端都与 $h$ 互素。公开组别为 $\lfloor x/2\rfloor\bmod k$。两标记各问相应端点有无不超过给定阈值的真素因子。$k$ 取 1、16、64，两阈值各取 31、59、89、127、211，共 75 程序。

按四格最小容量八、两份边际各自非负过滤。[发现段](../../experiments/X29/train.json) 分别按相对全局和保标记对照的命中优势、总下界优势排序，前者选 $(1,211,211)$，后者选 $(16,31,211)$。验证段用保标记对照在两者中选择前者。测试入口先查方案和训练产物摘要。

|留出 32 枚|下界为正|下界合计|配对标签合计|落在右合标记上的右素标签|
|---|---:|---:|---:|---:|
|原整数|32|107537|217098|0|
|右列全局循环一步|0|0|217942|313136|
|同组同右标记内循环一步|32|107712|217017|0|
|每格内优先填左合位置|32|107537|107537|0|

三种变换只作用于右侧二值标签。全局错位破坏了标记，条件错位保留了标记。确定性错位借用[局部置换](https://arxiv.org/abs/2112.11666)的分组思路，这里只比较读数。[逐例核验](../../experiments/X29/audit.json) 对 32 张原表另求 X28 有理证书，最小格 9430 行。

每格内避让同时保持四格容量与两份报告。33554754 的配对数从 8853 降到 4282。把原表和避让各放一行，[64 行等权样本](fibers/X29-avoid.json)给定 $N$、容量及两份边际后仍有 1 比特条件熵。这个量描述配平的二值表。实际各整数的配对数只读原列。这里按中心小因子标记，M62 的远端分组另有条件。

### 五　反例改变执行路径

[推过] 每个格令 $D_{ij}=m_{ij}-L_{ij}-R_{ij}$，其中 $L,R$ 是两端分别为素的行数，$r,c$ 是 $D$ 的行列和。两份报告各可零配对重填时，[M62 容量割](../../experiments/M62/RESULTS.md)给出两行两列的最少配对数。记 $\bar i=1-i$，把该式改写为
$$
q=\max_{i,j}(r_{\bar i}-c_j-m_{\bar i\bar j})_+
 =\max_{i,j}(-D_{ij}-L_{\bar i\bar j}-R_{\bar i\bar j})_+ .
$$
每项等于单格缺口扣去对角格两端的素标签数。故 $q\le\max_{ij}(-D_{ij})_+$。普通容量可行性可查 [Fulkerson](https://doi.org/10.4153/CJM-1959-045-1)。这里读各格素标签是为了独立核对，定价只用边际与容量。

两端标记均保证本端合数时，只有 00 格能有负值，$D_{11}=m_{11}$。故 $q=(r_1-c_0-m_{11})_+=(-D_{00})_+$。在每格把右素尽量放在左合位置即可取到。[数值] [短式搜索](../../experiments/X29/rule.json)按[反例引导合成](https://arxiv.org/abs/1407.5397)的方式，从 577 个至多三项、系数为正负一的正部线性式中删去不合者。每格至多一行的 74 组多重集留下两个对称式，每格至多两行的 1272 组仍留下这两个。撤去保证，容量 $[[0,1],[1,1]]$、两边际均为 $[1,0]$ 即给出旧式 0、通式 1。

[数值] [下一批](../../experiments/X29/flip.json)取偏移 386 至 448。对 $d=1,\dots,7$，当 $\lfloor x/2\rfloor\bmod8<d$ 就翻转公开右标记。条件错位同时保持新旧右标记。224 张原表均在两格有实际配对，通式与条件错位各有 64 张价格为正，原式错 32 张。33554818 取 $d=7$ 时 01 格缺口 1606，对角格扣 886，得 720，旧式给零。现在 `flip` 和 `global` 自动回到通式。`real`、`right`、`avoid` 只在未翻转的公开标记上走短式。

### 六　重放与下一步

```sh
sh experiments/X29/replay.sh
python3 -B experiments/X29/live.py
python3 x/kg run @X29-flip
python3 x/kg/reuse.py --audit-all X29-
python3 x/kg grow --check-values
```

面板程序需要 NumPy，`replay.sh` 可用 `PYTHON` 选解释器。Mac 自动尝试本机 py312。Linux 的数值重放用 `tools/run-limited.sh sh experiments/X29/replay.sh`。重放比较冻结产物、程序表子集和[三路回件](../../experiments/X29/team.json)，最后打印当前任务集结果。仅用标准库即可执行已有表和反例查询。

[灵感] `il:f335c3` 进入三行三列。固定同一批地址，逐格至少八行。先算各格直接下界，查两份边际的总价能否超过最强的一格。保留原始合数标记的置换与同报告重排一起比较。[筛选调研](surveys/X29-screen.json) 登记了上述转移和反例。
