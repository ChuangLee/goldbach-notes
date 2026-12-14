# [B] X26 · 分路记忆与互补因子观测

## X26 · 工作帧、汇合、无标签合成

[推过] 一次只传一个任务，把预期操作塞进当前上下文。长记忆沿用 `x/il/*.il`、`x/kg/surveys`、`x/rev`、总线。一次性工作帧可删可重建。`logic.program` 仍独占证明边。

### 分路和汇合

```sh
python3 x/kg pulse
python3 x/kg pulse orientation --role forward
python3 x/kg pulse rev:M58joint --role opponent
python3 x/kg pulse cofactor-cut --role reverse
python3 x/kg recall 'common rank after forgetting the marks' --work M57 --peer 'price by depth'
python3 x/kg adversary
```

`pulse` 默认跟随 `next`，可用具体任务或图编号钉住对象。`--bytes` 默认 4096，计规范 UTF-8 JSON 和末尾换行。头部含任务、实际状态、成功及停止条件、当轮割集数、历史精选、待结编号和复盘总线号。`active` 是上次复盘号之后尚未见结果的认领，`carried` 是更早未配对的序号。每个证据单元按 `[摘要值,出处,内容]` 保存。装不下的整条跳过，头部太长时报出预算错误。需要全文时按号查 `find`、`prior`、`il.py fork`。前例卡附日期和边界。

| 角色 | 首选输入 | 输出 |
|---|---|---|
| forward | 同族操作、可运行工具、跨文件草案 | 改了哪个操作，在什么对象上复现 |
| reverse | 当前结构规则给出的未满足前提及带限判断 | 最少要增加哪一个读数 |
| opponent | 原始对手、否定行、界限和异议 | 能保持原有观测的反例，或最小冲突 |
| lead | 三路交错，优先保留任务对象、前例及工具 | 下一次变异，保留冲突 |

`need.goal` 取目标及声明输入中首个具有逻辑支撑的节点，在其未满足路线中优先取与任务重叠最多的一组。`routes=0` 表示缺少该范围的支撑。`adv:R19:RAT` 是原始读数，沿 `version-of` 到 `rev:RAT19`。`rewritten` 的读数仅指原句，`proposed` 对应自动入树的提议。`world:MF` 是评测对象。全局对照至多取一条 passes 和一条 kills，详情读 `adversary`。新方向在 `coords.jsonl` 里仿 `X26.anchor` 登记 `doc` 和 `uses`，即可生成同名研究节点。待接入的充分条件仍在 `x/rev/gen/*/nodes.jsonl` 声明 `adv` 和理由。

```sh
mkdir -p x/kg/.cache
python3 x/kg pulse orientation > x/kg/.cache/v1.json
python3 x/kg pulse orientation --bytes 3072 --since x/kg/.cache/v1.json > x/kg/.cache/step.json
python3 x/kg apply x/kg/.cache/v1.json x/kg/.cache/step.json > x/kg/.cache/v2.json
python3 experiments/X26/team.py --out x/kg/.cache/crew-X26
python3 x/kg fuse x/kg/.cache/crew-X26/*.reply.json
```

重跑 `team.py --out` 用新目录。直接运行 `team.py` 可在内存重放。三个本地计算角色并发执行，输入为同一份整数行。各自调查不接触同伴的作答。通用交接也可用三个独立会话，每路只投送相应工作帧。回件 JSON 如下，`base` 取帧的 `id`，`focus`、`role`、`limit` 取帧头，`reads` 只填实际使用的卡。

```json
{"focus":"task:orientation","role":"forward","base":"<frame.id>","limit":4096,"reads":["tool:X26-weave"],"grade":"数值","say":"三种剥离对应 40、128、72 条边","next":"换一整份整数表"}
```

`fuse` 在接收端重建三路，拒绝缺路、重复、混题、引用越界及陈旧证据。可在回件中另附原帧 `view`。若期间只变了其他认领，按实际读取卡、任务与关键头部复核。摘要校验覆盖卡正文、结算与勘误边、登记在项目路径内的工具源码。版本摘要用于一致性检查。外部文件、证明内容与执行环境各自另验。汇合保留三份分级和分歧。下一步由研究者选一项写进 IL。传输差分用 `header/unset` 和 `put/drop` 两对操作，接收端在准确的旧帧上重放并核对完整摘要。无变化只传 `base/id`。

### 记忆重放

[数值] [基线](../../experiments/X26/baseline.json) 在 `b514ad6` 上实测两条默认命令合计 28,778 字节。工作帧压缩的是启动阅读量，完整记录仍可按编号展开。新 [测量器](../../experiments/X26/benchmark.py) 扫全部登记任务，验证目标卡、对手、成功条件、停止条件与预算，并验证缩帧恢复。每个角色各有独立预算。

[历史题](../../experiments/X26/history.json) 从 `be4cc7e^` 到 `b514ad6`，只取新增 IL 中通过 `via/re/was` 指向父提交已有编号的判断。仅以新增正文查询，同行元数据及新边全部抹掉。`context` 起可以联读同文件同批新增正文，使用旧图的一跳、旧文件命中和未结状态。`anchored` 加父提交认领中指明的轮次，排除直接六位编号。`live` 也使用这些编号。多路按 $\sum 1/(2+\mathrm{rank})$ 融合，首名为 1，直接引用另加 .75。固定规则重放，命中表示至少找回一条实际引用，未标注的新联系另查。

| 方法 | 前 32 题前五 | 后 33 题前五 | 全部前五 | 全部前十 |
|---|---:|---:|---:|---:|
| 共词 | 11 | 14 | 25 | 27 |
| 稀有词与长度 | 9 | 16 | 25 | 28 |
| 加同批正文及旧图 | 11 | 20 | 31 | 35 |
| 加认领轮次 | 16 | 21 | 37 | 42 |
| 加直接编号 | 16 | 22 | 38 | 43 |

[数值] 另用后并入的 [M58 五题](../../experiments/X26/m58.json) 原样测。按认领轮次的前五中 1，前十中 5。开放直接编号后前五中 3。`recall` 默认给五条正文和五个候补编号。`--reserve 0` 只给正文。检索结果作为候选，读原文后再建立关系。

### 无标签算子

[推过] 输入只有互异整数 $n_i$ 与上界 $D$。程序 `3&11&33/%1..600/^7` 同时取 $a=3,11,33$。每个 $a$ 在每行枚举 $n_i/a=de,\ d\le e\le D$。两端都计入原始端点频数。对每个 $(a,d)$ 要求两种行色各占一半。当前原语专攻每格两次且每行覆盖的情形，欠覆盖及其他度型返回坐标。于是各格给 $z_i\oplus z_j=1$。

枚举 $m$，对所有配对只给一个共同的二值函数 $g$，加入

$$g(d\bmod m)\oplus g(e\bmod m)=z_i.$$

先消去余数位再读行色维数。冲突是若干原方程之和为 $0=1$。`--trace` 按零起点输出方程下标，先排 $(a,d)$，再按程序的因子顺序、升序行号、升序小端点排边。`anchor` 是异或后只剩第一行色位的证书。初始只有一个自由行色位时，`signatures` 分别取允许双向、强制第一位为 0、强制为 1 的最早模数，三种齐备就停。若原自由度不同，则记录首个可行解并搜至首次完全确定或范围结束。

[推过] 固定一份可行读数。翻转所有 $z_i$ 等价于求 $h(d)\oplus h(e)=1$，其中 $h$ 是两张余数表的差。因此另一方向也可读出当且仅当余数图二分。奇闭路会钉住方向。程序末位数字指定允许的最短奇围，省略等于 1。双层图从同一顶点的偶副本到奇副本最短路给出最短奇闭路。再次用原图 BFS 的同层边独立核查。[前例与具体范围](surveys/X26-weave.json) · [工作记忆前例](surveys/X26-memory.json)。

[数值] [M53](../../experiments/M53/RESULTS.md) 的算术表已按素性挑选。合成时只读 [24 个整数与 39725](../../experiments/X26/rows.json)。原表 240 条边有一个自由行色位。三种剥离共用一张表时，389 允许两向，399 与 409 各强制反向和正向。409 有自环。禁去长度小于 7 的奇闭路后仍有 463 和 515，两个图的奇围恰为 7。按 $n$ 升序，第一行 $N-n$ 为合数。515 的强制位 1 命中全部 24 行，463 强制位 0 全反。绝对取向随编码改变。下一次要在新表揭示前固定表和模数，并跨偶数留出整份输入。

```sh
python3 x/kg weave '3&11&33/%1..600/^7' experiments/X26/rows.json --trace
python3 x/kg grow fact:X23-trade.bit --to fact:X26-weave.flip
sh experiments/X26/replay.sh
```
